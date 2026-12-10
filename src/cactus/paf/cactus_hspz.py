#!/usr/bin/env python3

"""
Align two genomes with hspZ and lastz: cactus-hspz target.fa query.fa [options] > alignments.paf

hspZ (https://github.com/hillerlab/hspZ) does lastz's seeding and gap-free extension on GPUs, and stops there:
it writes the HSPs it finds as lastz segment files, and leaves the gapped extension to whoever runs it.  This
runs it, then lastz on each of its files (lastz --segments), several at a time, and writes their alignments
together -- what run_kegalign does for KegAlign, whose kegalign prints the lastz commands to run.

The two halves can be run apart, which is how cactus runs them: hspZ alone where there are GPUs
(--segmentsOut), and lastz alone, on what that left, where there need be none (--segmentsIn).

The options are lastz's, each given to the stage it belongs to (see usage()), so that a set of them reads
like the one cactus gives lastz itself.

Released under the MIT license, see LICENSE.txt
"""

import os
import re
import shutil
import struct
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

# lastz's options for the stages hspZ does in its place, each with hspZ run's name for it
HSPZ_OPTIONS = {'--seed': '--seed',
                '--step': '--step',
                '--notransition': '--notransition',
                '--xdrop': '--xdrop',
                '--hspthresh': '--hspthresh',
                '--noentropy': '--noentropy'}

# lastz's options for the gapped extension, which lastz still does.  --ambiguous is one of them only: lastz
# stops at an IUPAC code without it, where hspZ scores it as lastz's fill does (-100, and an N -1000), and hspZ
# given it scores every anchor exactly, without the sieve that makes it several times faster (use
# --hspz:ambiguous to give it to hspZ all the same)
LASTZ_OPTIONS = ['--ydrop', '--gappedthresh', '--inner', '--gap', '--ambiguous', '--format']

# The hits hspZ takes in one chunk (hspZ run --max-hits).  The HSPs it finds depend on where its chunks end, and
# left to itself it sizes them as KegAlign does, 4194304 for each GiB of the first GPU, so that two models of
# GPU give two sets of HSPs.  This is what it gives itself on a 12 GiB card (--hspz:max-hits=0 has it choose)
MAX_HITS = 12 * 4194304

# a segment file as hspZ names it: the query interval, query bin, reference bin and strand it is for, and its
# part if hspZ split it along the diagonal (--hspz:diagonal-partition)
SEGMENT_FILE = re.compile(r'tmp(\d+)\.block(\d+)\.r(\d+)\.(plus|minus)(?:\.split(\d+))?\.segments$')


def usage():
    return """usage: cactus-hspz <target> <query> [options]

Align the query to the target, each a FASTA or 2bit file, with hspZ for the seeding and gap-free extension
and lastz for the gapped extension.

  --gpus=<N>            GPUs for hspZ (default 1)
  --threads=<N>         threads, for hspZ's seeding and then as lastz jobs at once (default: all cores)
  --output=<file>       where to write the alignments (default: stdout)
  --segmentsOut=<dir>   run hspZ only, which is all that uses a GPU: leave its segment files in <dir>, which
                        must not exist, and write no alignments
  --segmentsIn=<dir>    run lastz only, on the segment files --segmentsOut left for these two genomes and options
  --workDir=<dir>       where to make a temporary directory (default: the current directory)

lastz options, by where they go:
  to hspZ:   {}
  to lastz:  {} (--format defaults to paf:wfmash, --gappedthresh to --hspthresh)
  to both:   --scores=<file> (hspZ takes its substitution scores, lastz its gap penalties too)
  --hspz:<option>[=<value>]   any other option of hspZ run, e.g. --hspz:diagonal-runs
  --lastz:<option>[=<value>]  any other option of lastz, e.g. --lastz:allocate:traceback=1.99G

hspZ is given --max-hits {}, for the same HSPs whatever the memory of the GPU, unless --hspz:max-hits says
otherwise (0: as much as the GPU allows).
""".format(' '.join(sorted(HSPZ_OPTIONS)), ' '.join(LASTZ_OPTIONS), MAX_HITS)


class HspzError(Exception):
    pass


def log(message):
    sys.stderr.write('cactus-hspz: {}\n'.format(message))
    sys.stderr.flush()


def parse_args(argv):
    """ The two genomes and the options, the lastz ones sorted into those for hspZ and those for lastz """
    opts = {'gpus': 1, 'threads': os.cpu_count() or 1, 'output': None, 'segments_out': None, 'segments_in': None,
            'work_dir': os.getcwd(), 'hspz': [], 'lastz': [], 'genomes': []}
    own = {'--gpus': ('gpus', int), '--threads': ('threads', int), '--output': ('output', str),
           '--segmentsOut': ('segments_out', str), '--segmentsIn': ('segments_in', str), '--workDir': ('work_dir', str)}
    given = {}
    for arg in argv:
        if not arg.startswith('--'):
            opts['genomes'].append(arg)
            continue
        name, has_value, value = arg.partition('=')
        given[name] = value
        if name in own:
            key, type_fn = own[name]
            try:
                opts[key] = type_fn(value)
            except ValueError:
                raise HspzError('{} needs a number, not "{}"'.format(name, value))
        elif name.startswith('--hspz:'):
            # hspZ takes an option's value as the next argument
            opts['hspz'] += ['--' + name[len('--hspz:'):]] + ([value] if has_value else [])
        elif name.startswith('--lastz:'):
            opts['lastz'].append('--' + arg[len('--lastz:'):])
        elif name in HSPZ_OPTIONS:
            opts['hspz'] += [HSPZ_OPTIONS[name]] + ([value] if has_value else [])
        elif name in LASTZ_OPTIONS:
            opts['lastz'].append(arg)
        elif name == '--scores':
            scores = os.path.abspath(value)
            opts['hspz'] += ['--scoring', scores]
            opts['lastz'].append('--scores=' + scores)
        else:
            raise HspzError('unknown option {}\n\n{}'.format(arg, usage()))
    if len(opts['genomes']) != 2:
        raise HspzError('expected a target and a query, got {}\n\n{}'.format(len(opts['genomes']), usage()))
    if opts['gpus'] < 1 or opts['threads'] < 1:
        raise HspzError('--gpus and --threads must be at least 1')
    if opts['segments_out'] is not None and (opts['segments_in'] is not None or opts['output'] is not None):
        raise HspzError('--segmentsOut runs hspZ only: it cannot be given with --segmentsIn or --output')
    if '--hspz:max-hits' not in given:
        opts['hspz'] += ['--max-hits', str(MAX_HITS)]
    if '--format' not in given:
        opts['lastz'].append('--format=paf:wfmash')
    # as lastz does: an alignment has to score what an HSP has to, unless told otherwise
    if '--gappedthresh' not in given and '--hspthresh' in given:
        opts['lastz'].append('--gappedthresh=' + given['--hspthresh'])
    return opts


def is_two_bit(path):
    with open(path, 'rb') as two_bit_file:
        return two_bit_file.read(4) in (b'\x43\x27\x41\x1a', b'\x1a\x41\x27\x43')


def two_bit_names(path):
    """ The names of a 2bit file's sequences, in the order it holds them """
    with open(path, 'rb') as two_bit_file:
        header = two_bit_file.read(16)
        byte_order = '<' if header[:4] == b'\x43\x27\x41\x1a' else '>'
        version, sequence_count = struct.unpack(byte_order + 'II', header[4:12])
        if version != 0:
            # version 1 is faToTwoBit -long's, for more than 4Gb of 2bit, which is 16Gb of sequence
            raise HspzError('{} is a version {} 2bit file, and lastz reads only version 0'.format(path, version))
        names = []
        for i in range(sequence_count):
            name_size = two_bit_file.read(1)[0]
            names.append(two_bit_file.read(name_size).decode())
            two_bit_file.seek(4, os.SEEK_CUR)
    return names


def make_two_bit(genome, name, work_dir):
    """ The genome as work_dir/name, a 2bit file: both hspZ and lastz read FASTA, but lastz reads the sequences
    a segment file names out of a 2bit file directly, where it would read through a whole FASTA file for them,
    once for every segment file.  2bit holds no IUPAC code but N -- faToTwoBit makes T of the rest """
    path = os.path.join(work_dir, name)
    if is_two_bit(genome):
        os.symlink(os.path.abspath(genome), path)
    else:
        run_command(['faToTwoBit', os.path.abspath(genome), path], work_dir)
    return path


def run_command(command, work_dir):
    """ Run a command in work_dir, with what it prints, to either stream, going to our stderr as it prints it:
    our stdout is the alignments'.  Returns the seconds it took """
    start = time.time()
    if shutil.which(command[0]) is None:
        raise HspzError('{} not found: it must be in the PATH'.format(command[0]))
    sys.stderr.flush()
    result = subprocess.run(command, cwd=work_dir, stdout=sys.stderr, stderr=sys.stderr)
    if result.returncode != 0:
        message = '{} exited {} (its messages are above)'.format(' '.join(command), result.returncode)
        if command[0] == 'hspZ':
            # what it does not have is the likeliest reason, where it has never run
            message += ('.  hspZ needs an NVIDIA GPU of the Turing generation or later (T4, RTX 20xx: not a V100 or '
                        'P100) and a driver of the 550 series or later.  KegAlign runs on older ones: '
                        '<blast gpuAligner="kegalign"> in the Cactus configuration')
        raise HspzError(message)
    return time.time() - start


def run_hspz(target_two_bit, query_two_bit, segments_dir, opts, work_dir):
    """ Run hspZ on the two genomes: a segment file per query interval, reference bin and strand it found HSPs
    for, in segments_dir (not made if it found none) """
    command = ['hspZ', 'run',
               '--reference', os.path.basename(target_two_bit),
               '--query', os.path.basename(query_two_bit),
               '--output', os.path.basename(segments_dir),
               '--gpus', str(opts['gpus']),
               '--threads', str(opts['threads'])] + opts['hspz']
    log('running {}'.format(' '.join(command)))
    return run_command(command, work_dir)


def segment_files(segments_dir):
    """ hspZ's segment files in the directory, in the order of the query intervals they are for.  Each is
    (path, strand), strand being lastz's "plus" or "minus" """
    files = []
    for name in os.listdir(segments_dir) if os.path.isdir(segments_dir) else []:
        match = SEGMENT_FILE.match(name)
        if match is None:
            if name.endswith('.segments'):
                raise HspzError('{} is not named as hspZ names a segment file'.format(name))
            continue
        interval, query_bin, target_bin, strand, part = match.groups()
        key = (int(query_bin), int(interval), int(target_bin), strand != 'plus', int(part) if part else 0)
        files.append((key, os.path.join(segments_dir, name), strand))
    return [(path, strand) for key, path, strand in sorted(files)]


def prepare_segments(segments_path, target_order, query_order, prefix):
    """ What lastz needs in order to extend a segment file's HSPs: the names of the target and of the query
    sequences in it, each in its genome's order, as <prefix>.targets and <prefix>.queries, and the segments by
    query in that order too, as <prefix>.segments.  lastz reads the named sequences only, and must find the
    segments' queries in the order it comes to them.  Returns the number of segments """
    by_query = {}
    targets = set()
    count = 0
    with open(segments_path) as segments_file:
        for line in segments_file:
            fields = line.split()
            if not fields or fields[0].startswith('#'):
                continue
            if len(fields) < 7:
                raise HspzError('{}: not a segment: {}'.format(segments_path, line.rstrip()))
            targets.add(fields[0])
            by_query.setdefault(fields[3], []).append(line)
            count += 1
    for names, order, genome in (targets, target_order, 'target'), (by_query, query_order, 'query'):
        unknown = [name for name in names if name not in order]
        if unknown:
            raise HspzError('{}: {} is not a sequence of the {}'.format(segments_path, unknown[0], genome))
    queries = sorted(by_query, key=query_order.__getitem__)
    with open(prefix + '.targets', 'w') as targets_file:
        targets_file.writelines(name + '\n' for name in sorted(targets, key=target_order.__getitem__))
    with open(prefix + '.queries', 'w') as queries_file:
        queries_file.writelines(name + '\n' for name in queries)
    with open(prefix + '.segments', 'w') as regrouped_file:
        for query in queries:
            regrouped_file.writelines(by_query[query])
    return count


def extend_segments(job, segments_path, strand, target_order, query_order, lastz_opts, work_dir):
    """ Run lastz's gapped extension on one of hspZ's segment files, returning the path of its alignments """
    prefix = os.path.join(work_dir, 'job{}'.format(job))
    count = prepare_segments(segments_path, target_order, query_order, prefix)
    alignments_path = prefix + '.out'
    if count == 0:
        open(alignments_path, 'w').close()
    else:
        # the names are of files in work_dir, where lastz runs: it takes the square brackets of a path for
        # its own.  [multiple] on the target is what makes lastz go by the segments' target names
        base = os.path.basename(prefix)
        command = ['lastz',
                   'target.2bit[multiple][subset={}.targets][nameparse=darkspace]'.format(base),
                   'query.2bit[subset={}.queries][nameparse=darkspace]'.format(base),
                   '--segments={}.segments'.format(base),
                   '--strand=' + strand] + lastz_opts
        with open(alignments_path, 'w') as alignments_file:
            result = subprocess.run(command, cwd=work_dir, stdout=alignments_file, stderr=subprocess.PIPE,
                                    universal_newlines=True)
        if result.returncode != 0:
            raise HspzError('{} exited {} on {}:\n{}'.format(' '.join(command), result.returncode,
                                                            os.path.basename(segments_path), result.stderr[-5000:]))
        if result.stderr:
            sys.stderr.write(result.stderr)
    for suffix in '.targets', '.queries', '.segments':
        os.remove(prefix + suffix)
    return alignments_path


def run_lastz(segments, target_two_bit, query_two_bit, opts, work_dir, output):
    """ Extend each of the segment files with lastz, opts['threads'] of them at a time, and write the
    alignments to output in the files' order """
    target_order = {name: i for i, name in enumerate(two_bit_names(target_two_bit))}
    query_order = {name: i for i, name in enumerate(two_bit_names(query_two_bit))}
    if shutil.which('lastz') is None:
        raise HspzError('lastz not found: it must be in the PATH')
    executor = ThreadPoolExecutor(max_workers=opts['threads'])
    try:
        futures = [executor.submit(extend_segments, job, path, strand, target_order, query_order, opts['lastz'],
                                   work_dir) for job, (path, strand) in enumerate(segments)]
        for future in futures:
            alignments_path = future.result()
            with open(alignments_path, 'rb') as alignments_file:
                shutil.copyfileobj(alignments_file, output)
            os.remove(alignments_path)
    finally:
        # after a failure, don't start the lastz jobs that are still waiting
        executor.shutdown(wait=True, cancel_futures=True)


def align(opts, work_dir, output):
    """ Run hspZ on the two genomes and then lastz on what it finds, writing the alignments to output -- or
    one of the two alone, hspZ leaving its segment files in --segmentsOut for the lastz of --segmentsIn """
    start = time.time()
    with ThreadPoolExecutor(max_workers=2) as executor:
        two_bits = list(executor.map(lambda genome: make_two_bit(genome[1], genome[0], work_dir),
                                     zip(('target.2bit', 'query.2bit'), opts['genomes'])))
    target_two_bit, query_two_bit = two_bits
    log('made 2bit files in {:.0f}s'.format(time.time() - start))

    if opts['segments_in'] is not None:
        segments_dir = os.path.abspath(opts['segments_in'])
        if not os.path.isdir(segments_dir):
            raise HspzError('--segmentsIn {} is not a directory'.format(segments_dir))
    else:
        segments_dir = os.path.join(work_dir, 'segments')
        log('hspZ took {:.0f}s'.format(run_hspz(target_two_bit, query_two_bit, segments_dir, opts, work_dir)))

    if opts['segments_out'] is not None:
        # an empty directory if hspZ found nothing, and so made none
        if os.path.isdir(segments_dir):
            shutil.move(segments_dir, opts['segments_out'])
        else:
            os.mkdir(opts['segments_out'])
        log('left {} segment files in {}'.format(len(segment_files(opts['segments_out'])), opts['segments_out']))
        return

    segments = segment_files(segments_dir)
    start = time.time()
    log('running lastz {} on {} segment files, {} at a time'.format(' '.join(opts['lastz']), len(segments),
                                                                    opts['threads']))
    run_lastz(segments, target_two_bit, query_two_bit, opts, work_dir, output)
    log('lastz took {:.0f}s'.format(time.time() - start))


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if not argv or '--help' in argv or '-h' in argv:
        sys.stderr.write(usage())
        return 0 if argv else 1
    work_dir = None
    try:
        opts = parse_args(argv)
        for genome in opts['genomes']:
            if not os.path.isfile(genome):
                raise HspzError('{} does not exist'.format(genome))
        if opts['segments_out'] is not None:
            opts['segments_out'] = os.path.abspath(opts['segments_out'])
            if os.path.lexists(opts['segments_out']):
                raise HspzError('--segmentsOut {} exists'.format(opts['segments_out']))
        work_dir = tempfile.mkdtemp(prefix='cactus-hspz-', dir=opts['work_dir'])
        if opts['output'] is None:
            align(opts, work_dir, sys.stdout.buffer)
            sys.stdout.buffer.flush()
        else:
            with open(opts['output'], 'wb') as output:
                align(opts, work_dir, output)
    except HspzError as e:
        sys.stderr.write('cactus-hspz: error: {}\n'.format(e))
        return 1
    finally:
        if work_dir is not None:
            shutil.rmtree(work_dir, ignore_errors=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
