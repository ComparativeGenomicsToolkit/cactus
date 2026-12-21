#!/usr/bin/env python3

"""
Align two genomes with hspZ and lastz: cactus-hspz target.fa query.fa [options] > alignments.paf

hspZ (https://github.com/hillerlab/hspZ) does lastz's seeding and gap-free extension on GPUs, and stops there:
it writes the HSPs it finds as lastz segment files, and leaves the gapped extension to whoever runs it.  This
runs it, then lastz on runs of its files (lastz --segments; see RUN_SEGMENT_BYTES), several at a time, and writes
their alignments together -- what run_kegalign does for KegAlign, whose kegalign prints the lastz commands to run.

The two halves can be run apart, which is how cactus runs them: hspZ alone where there are GPUs
(--segmentsOut), and lastz alone, on what that left, where there need be none (--segmentsIn).  hspZ's half leaves
the runs in batches (--batchSize), each of which can be given to a lastz half of its own; the alignments of the
batches, put together in their order, are what one lastz half on all of them would give.

lastz reads the genomes as hspZ binned them (PLAN_FILE): a 2bit file for each bin (BIN_FILE), of which a batch
has those its runs are of only, which on genomes of many chromosomes is a small part of them.  The files of each genome
are named for it (genome_names), so that a lastz's command line says what it aligns.

No HSP is lost without an error: hspZ's segment files must hold as many as it says it found (HSP_COUNT), and the
lastz half checks that it has every file the hspZ half left, as it left it (MANIFEST_FILE).

The options are lastz's, each given to the stage it belongs to (see usage()), so that a set of them reads
like the one cactus gives lastz itself.

The genomes can be of any size, as hspZ's can, but for their sequences, which must be no longer than lastz takes
(LASTZ_MAX_SEQUENCE, about 2.1 Gbp).  A segment file whose targets come to more than that is extended a part at
a time.

Released under the MIT license, see LICENSE.txt
"""

import errno
import hashlib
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

# The first word of a 2bit file, in the file's byte order
TWO_BIT_SIGNATURE = 0x1A412743

# lastz reads 2bit files of version 0 only, whose offsets are of 32 bits, and keeps its place in one in 32 bits too:
# 4 GiB of 2bit file, which is 16 Gbp of sequence.  A bigger genome is made into a 2bit file of version 1 (faToTwoBit
# -long), which hspZ reads; lastz reads its bins (BIN_FILE), each a file of version 0.  FASTA of more bytes than this,
# which has no more bases than bytes, could make more than 4 GiB of 2bit file
TWO_BIT_LONG_FASTA_BYTES = 14 * 10**9

# Where hspZ writes its plan (hspZ run --dump-plan), in the work directory: a line for each sequence of each genome,
# "reference" or "query", the bin it put it in, its name and its length.  Its bins are those of its segment files' names
PLAN_FILE = 'hspz-plan.tsv'
PLAN_SIDES = {'reference': 'target', 'query': 'query'}

# The two genomes, as this has them: hspZ's reference is the target
GENOMES = ('target', 'query')

# The characters of a genome's name (genome_names), which its files are named for: lastz takes the square brackets of
# a file's name for its own
GENOME_NAME = re.compile(r'^[A-Za-z0-9_][A-Za-z0-9._-]*$')

# A bin of a genome as lastz reads it: a 2bit file of version 0 with the bin's sequences, in the genome's order, named
# for the genome and the bin.  A run of lastz is on one bin of each genome, its segment files being of one reference bin
# and one query bin
BIN_FILE = '{}.bin{}.2bit'
BIN_FILE_NAME = re.compile(r'^(.+)\.bin(\d+)\.2bit$')

# The most bases lastz takes as one sequence: Cactus builds it with 31-bit positions (lastz --version says
# "sequence=31-bit"), of which it keeps a few for itself.  [multiple] has it put the targets it is given into one
# sequence, with a base between each two, which is counted here as one more base of each.  The targets of a segment
# file that come to more than this are extended a part at a time
LASTZ_MAX_SEQUENCE = 2**31 - 16

# What a lastz holds for each base of its sequences: it keeps each a second time, reversed, which it extends alignments
# to the left on (copy_reverse_of_string).  2.01 bytes a base of target and query by its maximum resident set, on
# salamander chromosomes of 2.146 Gbp, and on one of 0.369 against one of 2.146
LASTZ_BYTES_PER_BASE = 2.1

# What a lastz holds besides its sequences, 80 MB of which is its traceback
LASTZ_OVERHEAD = 2**27

# The segment files of one query bin, reference bin and strand differ in their query interval only, and a lastz on each
# would read the same sequences again: on salamanders, whose seeds were 230,435 files of 4,606 such groups, that was two
# thirds of the lastz half.  So lastz extends a run of them at once: consecutive files of one group, up to this many
# bytes, or one file if that is more.  It is the same whatever the machine, so that the alignments are
RUN_SEGMENT_BYTES = 16 * 2**20

# The seconds a lastz takes for each base of the sequences it reads (3.85 per Gbp measured on salamander chromosomes),
# and for each byte of segments it extends, which varies tenfold with what the segments are of, and with how many other
# lastz run beside it.  On salamanders (step 2, ydrop 3000, a pair at 0.034) it was 11 us on some; on pairs of
# chromosomes 63 to 90 of CPU time for jobs of 2.5 GB of segments on 16 cores, and for runs of one of them 53 to 73
# alone on a busy node, 75 to 117 sixteen at once, and 88 to 127 eight at once; on human and mouse as busco5 aligns them
# (step 1, ydrop 4000) up to 45.  For the walltime of a batch's lastz, which has to be enough, about the most a batch's
# runs come to between them
LASTZ_SECONDS_PER_BASE = 4e-9
LASTZ_SECONDS_PER_SEGMENT_BYTE = 120e-6

# The file --segmentsOut leaves beside hspZ's, with the most memory one lastz of --segmentsIn on them will need, in
# bytes, by the bins of its runs: for whoever has to give the lastz half its memory
LASTZ_MEMORY_FILE = 'lastz-memory'

# The file --segmentsOut leaves beside hspZ's with the work of the lastz half on them, in seconds of one core, by
# LASTZ_SECONDS_PER_BASE and LASTZ_SECONDS_PER_SEGMENT_BYTE: for whoever has to give it a walltime
LASTZ_WORK_FILE = 'lastz-work'

# The file --segmentsOut leaves beside hspZ's with the runs of them, in order: a line for each, its strand and its files
RUNS_FILE = 'runs'

# The directories --segmentsOut leaves, one for each batch of runs, in order (batch0, batch1, ...): each is what
# --segmentsIn takes, with the bins of the genomes its runs are of (BIN_FILE) in it too
BATCH_DIR = 'batch{}'

# A genome as hspZ reads it, made in the work directory, named for the genome
TWO_BIT_FILE = '{}.2bit'

# The file --segmentsOut leaves beside hspZ's with the names of the genomes, which their bins are named for: a line
# with the target's, and one with the query's
GENOMES_FILE = 'genomes'

# What hspZ prints at the end of a run, of the HSPs it found: its segment files hold a line for each
HSP_COUNT = re.compile(r'^#HSPs: (\d+)$')

# The file --segmentsOut leaves last: the name, size and SHA-256 of each other file it leaves, which --segmentsIn
# checks before lastz reads any of them.  In between, cactus tars them, Toil's job store holds the tar, and another
# machine unpacks it, and a file lost or cut short on the way would otherwise come out as fewer alignments and no
# error.  Its first line is MANIFEST_HEADER and the number of files, so that a manifest cut short is no manifest
MANIFEST_FILE = 'manifest'
MANIFEST_HEADER = '#cactus-hspz segments'


def usage():
    return """usage: cactus-hspz <target> <query> [options]

Align the query to the target, each a FASTA or 2bit file, with hspZ for the seeding and gap-free extension
and lastz for the gapped extension.

  --gpus=<N>            GPUs for hspZ (default 1)
  --threads=<N>         threads, for hspZ's seeding and then as lastz jobs at once (default: all cores)
  --output=<file>       where to write the alignments (default: stdout)
  --segmentsOut=<dir>   run hspZ only, which is all that uses a GPU: leave its segment files in <dir>, which
                        must not exist, and write no alignments.  They are in batches, <dir>/{batch}, each with
                        the bins of the genomes its runs are of ({bins}, each genome named for its file,
                        without the extension, in {genomes}), {memory} (the most memory
                        one lastz of --segmentsIn on it will need, in bytes), {work} (its work, in seconds
                        of one core) and {manifest} (the size and SHA-256 of each of its files)
  --batchSize=<bytes>   with --segmentsOut: batches of runs of up to that many bytes of segment files each, or of
                        one run where that is more (default: one batch)
  --segmentsIn=<dir>    run lastz only, on a batch --segmentsOut left, once all of it is there as it left it.
                        It has the genomes' bins: give no genomes
  --workDir=<dir>       where to make a temporary directory (default: the current directory)

lastz options, by where they go:
  to hspZ:   {}
  to lastz:  {} (--format defaults to paf:wfmash, --gappedthresh to --hspthresh)
  to both:   --scores=<file> (hspZ takes its substitution scores, lastz its gap penalties too)
  --hspz:<option>[=<value>]   any other option of hspZ run, e.g. --hspz:diagonal-runs
  --lastz:<option>[=<value>]  any other option of lastz, e.g. --lastz:allocate:traceback=1.99G

hspZ is given --max-hits {max_hits}, for the same HSPs whatever the memory of the GPU, unless --hspz:max-hits says
otherwise (0: as much as the GPU allows).
""".replace('{batch}', BATCH_DIR.format('<i>')).replace('{bins}', BIN_FILE.format('<genome>', '<n>')).replace(
        '{genomes}', GENOMES_FILE).replace(
        '{memory}', LASTZ_MEMORY_FILE).replace('{work}', LASTZ_WORK_FILE).replace('{manifest}', MANIFEST_FILE).format(
        ' '.join(sorted(HSPZ_OPTIONS)), ' '.join(LASTZ_OPTIONS), max_hits=MAX_HITS)


class HspzError(Exception):
    pass


def log(message):
    sys.stderr.write('cactus-hspz: {}\n'.format(message))
    sys.stderr.flush()


def parse_args(argv):
    """ The two genomes and the options, the lastz ones sorted into those for hspZ and those for lastz """
    opts = {'gpus': 1, 'threads': os.cpu_count() or 1, 'output': None, 'segments_out': None, 'segments_in': None,
            'batch_size': 0, 'work_dir': os.getcwd(), 'hspz': [], 'lastz': [], 'genomes': []}
    own = {'--gpus': ('gpus', int), '--threads': ('threads', int), '--output': ('output', str),
           '--segmentsOut': ('segments_out', str), '--segmentsIn': ('segments_in', str), '--workDir': ('work_dir', str),
           '--batchSize': ('batch_size', int)}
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
    if opts['segments_in'] is not None:
        # the genomes' bins are in the batch, as lastz reads them, and covered by its manifest
        if opts['genomes']:
            raise HspzError('--segmentsIn takes the genomes from the batch, which has their bins ({}): give none'.format(
                BIN_FILE.format('<genome>', '<n>')))
    elif len(opts['genomes']) != 2:
        raise HspzError('expected a target and a query, got {}\n\n{}'.format(len(opts['genomes']), usage()))
    if opts['gpus'] < 1 or opts['threads'] < 1:
        raise HspzError('--gpus and --threads must be at least 1')
    if opts['segments_out'] is not None and (opts['segments_in'] is not None or opts['output'] is not None):
        raise HspzError('--segmentsOut runs hspZ only: it cannot be given with --segmentsIn or --output')
    if opts['batch_size'] < 0 or (opts['batch_size'] and opts['segments_out'] is None):
        raise HspzError('--batchSize is for --segmentsOut, and cannot be less than 0')
    if '--hspz:max-hits' not in given:
        opts['hspz'] += ['--max-hits', str(MAX_HITS)]
    if '--format' not in given:
        opts['lastz'].append('--format=paf:wfmash')
    # as lastz does: an alignment has to score what an HSP has to, unless told otherwise
    if '--gappedthresh' not in given and '--hspthresh' in given:
        opts['lastz'].append('--gappedthresh=' + given['--hspthresh'])
    return opts


def two_bit_byte_order(header):
    """ The byte order of a 2bit file that starts with header, for struct: '<' or '>', or None if it is not one """
    for byte_order in '<', '>':
        if header[:4] == struct.pack(byte_order + 'I', TWO_BIT_SIGNATURE):
            return byte_order
    return None


def is_two_bit(path):
    with open(path, 'rb') as two_bit_file:
        return two_bit_byte_order(two_bit_file.read(4)) is not None


class TwoBit:
    """ A 2bit file of either version: the names of its sequences in the order it holds them, and for each the
    offset and size of its record and the sequence's length.  Version 1 (faToTwoBit -long) differs from version 0
    in the offsets only, which are of 64 bits """
    def __init__(self, path):
        self.path = path
        self.names, self.offsets, self.sizes, self.lengths = [], [], [], []
        with open(path, 'rb') as two_bit_file:
            header = two_bit_file.read(16)
            self.byte_order = two_bit_byte_order(header)
            if self.byte_order is None or len(header) < 16:
                raise HspzError('{} is not a 2bit file'.format(path))
            self.version, count = struct.unpack(self.byte_order + 'II', header[4:12])
            if self.version not in (0, 1):
                raise HspzError('{} is a 2bit file of version {}, and there are versions 0 and 1 only'.format(path, self.version))
            offset_format = struct.Struct(self.byte_order + ('Q' if self.version else 'I'))
            for i in range(count):
                self.names.append(two_bit_file.read(two_bit_file.read(1)[0]).decode())
                self.offsets.append(offset_format.unpack(two_bit_file.read(offset_format.size))[0])
            # a record is the sequence's length, its runs of N and its runs of lower case (a count and two words a
            # run for each), a word that is not used, and its bases, four to a byte
            for offset in self.offsets:
                two_bit_file.seek(offset)
                length, n_runs = struct.unpack(self.byte_order + 'II', two_bit_file.read(8))
                two_bit_file.seek(8 * n_runs, os.SEEK_CUR)
                mask_runs = struct.unpack(self.byte_order + 'I', two_bit_file.read(4))[0]
                self.lengths.append(length)
                self.sizes.append(16 + 8 * (n_runs + mask_runs) + (length + 3) // 4)

    def write(self, indices, path):
        """ The sequences of this file that are at indices (in its order), as a 2bit file of version 0 of their own at
        path, their records byte for byte """
        names = [self.names[i].encode() for i in indices]
        offset = 16 + sum(1 + len(name) + 4 for name in names)
        if offset + sum(self.sizes[i] for i in indices) > 2**32:
            raise HspzError('{} would be too big for a 2bit file of version 0, which is all lastz reads'.format(path))
        with open(path, 'wb') as part_file, open(self.path, 'rb') as two_bit_file:
            part_file.write(struct.pack(self.byte_order + 'IIII', TWO_BIT_SIGNATURE, 0, len(names), 0))
            for name, i in zip(names, indices):
                part_file.write(bytes([len(name)]) + name + struct.pack(self.byte_order + 'I', offset))
                offset += self.sizes[i]
            for i in indices:
                two_bit_file.seek(self.offsets[i])
                left = self.sizes[i]
                while left:
                    data = two_bit_file.read(min(left, 2**24))
                    if not data:
                        raise HspzError('{} ends in the record of {}'.format(self.path, self.names[i]))
                    part_file.write(data)
                    left -= len(data)


    def write_fasta(self, path):
        """ The file's sequences as FASTA at path, as faToTwoBit left them: their runs of N and of lower case as they
        were, and N for each IUPAC code, as lastz read them.  Each sequence is written in lines of
        FASTA_LINE_BASES """
        with open(self.path, 'rb') as two_bit_file, open(path, 'wb') as fasta_file:
            for name, offset in zip(self.names, self.offsets):
                two_bit_file.seek(offset)
                length, n_runs = struct.unpack(self.byte_order + 'II', two_bit_file.read(8))
                runs = struct.unpack('{}{}I'.format(self.byte_order, 2 * n_runs), two_bit_file.read(8 * n_runs))
                n_starts, n_sizes = runs[:n_runs], runs[n_runs:]
                mask_runs = struct.unpack(self.byte_order + 'I', two_bit_file.read(4))[0]
                runs = struct.unpack('{}{}I'.format(self.byte_order, 2 * mask_runs), two_bit_file.read(8 * mask_runs))
                mask_starts, mask_sizes = runs[:mask_runs], runs[mask_runs:]
                two_bit_file.read(4)
                packed = two_bit_file.read((length + 3) // 4)
                if len(packed) != (length + 3) // 4:
                    raise HspzError('{} ends in the record of {}'.format(self.path, name))
                # four bases a byte, the first in its two highest bits: each of the four by a table of its own
                sequence = bytearray(4 * len(packed))
                for i, table in enumerate(TWO_BIT_DECODE):
                    sequence[i::4] = packed.translate(table)
                del sequence[length:]
                for start, size in zip(n_starts, n_sizes):
                    sequence[start:start + size] = b'N' * size
                for start, size in zip(mask_starts, mask_sizes):
                    sequence[start:start + size] = sequence[start:start + size].lower()
                fasta_file.write(b'>' + name.encode() + b'\n')
                for start in range(0, length, FASTA_LINE_BASES):
                    fasta_file.write(sequence[start:start + FASTA_LINE_BASES])
                    fasta_file.write(b'\n')


# A 2bit file's bases, 0 to 3, and for each of the four in a byte, which it has from its highest two bits to its lowest,
# a table of the base it is by the byte (bytes.translate)
TWO_BIT_BASES = b'TCAG'
TWO_BIT_DECODE = [bytes(TWO_BIT_BASES[(byte >> shift) & 3] for byte in range(256)) for shift in (6, 4, 2, 0)]

# The bases on a line of the FASTA that TwoBit.write_fasta writes
FASTA_LINE_BASES = 2**20


def two_bit_names(path):
    """ The names of a 2bit file's sequences, in the order it holds them """
    return TwoBit(path).names


class LastzGenome:
    """ A genome as lastz reads it, in the bins of it it has (paths, BIN_FILEs of one genome), which it has lastz read
    in work_dir, where lastz runs.  files are their names, in the order of their bins, and sequences gives the place
    of each of their sequences, in that order and each bin's, the file it is in and its length """
    def __init__(self, paths, work_dir):
        paths = sorted(paths, key=lambda path: int(BIN_FILE_NAME.match(os.path.basename(path)).group(2)))
        self.files, self.sequences = [], {}
        for path in paths:
            name = os.path.basename(path)
            if os.path.dirname(os.path.abspath(path)) != os.path.abspath(work_dir):
                os.symlink(os.path.abspath(path), os.path.join(work_dir, name))
            two_bit = TwoBit(path)
            if two_bit.version != 0:
                raise HspzError('{} is a 2bit file of version {}, and lastz reads version 0 only'.format(path, two_bit.version))
            for sequence, length in zip(two_bit.names, two_bit.lengths):
                if sequence in self.sequences:
                    raise HspzError('{} is in two bins of a genome, {} and {}'.format(
                        sequence, self.files[self.sequences[sequence][1]], name))
                self.sequences[sequence] = (len(self.sequences), len(self.files), length)
            self.files.append(name)


def genome_names(paths):
    """ The names of the target and the query (paths, their files), which the files of them that hspZ and lastz read
    are named for: each its file's name without the extension, in the characters of GENOME_NAME.  Each is the genome
    it is (target or query) where it would be no name, and the two are the genome each is too where they would be the
    same.  No genome's TWO_BIT_FILE is a BIN_FILE """
    names = []
    for path, genome in zip(paths, GENOMES):
        name = re.sub(r'\.gz$', '', os.path.basename(path), flags=re.IGNORECASE)
        name = re.sub(r'\.(fa|fasta|fna|fas|2bit)$', '', name, flags=re.IGNORECASE)
        name = re.sub(r'[^A-Za-z0-9._-]', '_', name).lstrip('.-')
        names.append(re.sub(r'\.(bin\d+)$', r'_\1', name) or genome)
    if names[0] == names[1]:
        names = ['{}.{}'.format(name, genome) for name, genome in zip(names, GENOMES)]
    return names


def read_genomes(directory):
    """ The names of the target and the query, from the GENOMES_FILE in directory """
    path = os.path.join(directory, GENOMES_FILE)
    with open(path) as genomes_file:
        lines = genomes_file.read().split('\n')
    if len(lines) != 3 or lines[2] != '' or lines[0] == lines[1] or \
            not all(GENOME_NAME.match(name) for name in lines[:2]):
        raise HspzError('{} is not a file of the names of two genomes, a line each'.format(path))
    return lines[:2]


def lastz_genomes(directory, work_dir):
    """ The target and the query as lastz reads them, from the bins of them in directory, which are named for them in
    its GENOMES_FILE """
    bins = {name: [] for name in read_genomes(directory)}
    for name in sorted(os.listdir(directory)):
        match = BIN_FILE_NAME.match(name)
        if match is not None:
            if match.group(1) not in bins:
                raise HspzError('{} in {} is a bin of neither {} nor {}'.format(name, directory, *bins))
            bins[match.group(1)].append(os.path.join(directory, name))
    return [LastzGenome(paths, work_dir) for paths in bins.values()]


class Bins:
    """ hspZ's bins of the two genomes (target and query, TwoBits of them, whose names are names), by the plan it wrote
    (plan_path, PLAN_FILE): the sequences of each, by their index in their genome, in its order """
    def __init__(self, plan_path, target, query, names=GENOMES):
        self.genomes = {'target': target, 'query': query}
        self.names = dict(zip(GENOMES, names))
        indices = {genome: {name: i for i, name in enumerate(two_bit.names)} for genome, two_bit in self.genomes.items()}
        self.bins = {'target': {}, 'query': {}}
        binned = {'target': set(), 'query': set()}
        with open(plan_path) as plan_file:
            for line in plan_file:
                fields = line.rstrip('\n').split('\t')
                if len(fields) != 4 or fields[0] not in PLAN_SIDES or not fields[1].isdigit() or not fields[3].isdigit():
                    raise HspzError('{} is not a plan of hspZ\'s: {}'.format(plan_path, line.rstrip('\n')))
                genome, name = PLAN_SIDES[fields[0]], fields[2]
                i = indices[genome].get(name)
                if i is None or i in binned[genome]:
                    raise HspzError('hspZ\'s plan has {} {} of the {}, which has {}'.format(
                        'a sequence' if i is None else 'twice', name, genome, 'no such sequence' if i is None else 'one'))
                if int(fields[3]) != self.genomes[genome].lengths[i]:
                    raise HspzError('hspZ\'s plan has {} of the {} of {} bases, where it is of {}'.format(
                        name, genome, fields[3], self.genomes[genome].lengths[i]))
                binned[genome].add(i)
                self.bins[genome].setdefault(int(fields[1]), []).append(i)
        for genome, two_bit in self.genomes.items():
            if len(binned[genome]) != len(two_bit.names):
                raise HspzError('hspZ\'s plan has {} of the {} sequences of the {} in no bin'.format(
                    len(two_bit.names) - len(binned[genome]), len(two_bit.names), genome))
            for members in self.bins[genome].values():
                members.sort()

    def bases(self, genome, number):
        return sum(self.genomes[genome].lengths[i] for i in self.members(genome, number))

    def longest(self, genome, number):
        return max(self.genomes[genome].lengths[i] for i in self.members(genome, number))

    def members(self, genome, number):
        if number not in self.bins[genome]:
            raise HspzError('hspZ has segment files of a {} bin {}, which its plan does not have'.format(
                'reference' if genome == 'target' else genome, number))
        return self.bins[genome][number]

    def file(self, genome, number):
        """ The name of the bin's BIN_FILE """
        return BIN_FILE.format(self.names[genome], number)

    def write(self, genome, number, work_dir):
        """ The bin as lastz reads it, BIN_FILE in work_dir.  Returns its name """
        name = self.file(genome, number)
        try:
            self.genomes[genome].write(self.members(genome, number), os.path.join(work_dir, name))
        except HspzError as e:
            raise HspzError('{}: a smaller hspZ bin (--hspz:seq-block-size, --hspz:query-block-size) would do'.format(e))
        return name


def run_bins(names):
    """ The bins of the genomes a run of segment files is of, (target, query) """
    interval, query_bin, target_bin, strand, part = SEGMENT_FILE.match(os.path.basename(names[0])).groups()
    return int(target_bin), int(query_bin)


def write_bins(bins, runs, work_dir, threads):
    """ The bins the runs are of, as lastz reads them, in work_dir: the file_digest of each, by name """
    needed = sorted(set((genome, number) for strand, names in runs
                        for genome, number in zip(GENOMES, run_bins(names))))
    with ThreadPoolExecutor(max_workers=max(1, threads)) as executor:
        names = list(executor.map(lambda bin: bins.write(bin[0], bin[1], work_dir), needed))
    return dict(zip(names, digests(work_dir, names, threads)))


def check_lengths(two_bit, genome):
    """ hspZ finds HSPs on a sequence of any length, but lastz could extend none of them on one it does not take """
    for name, length in zip(two_bit.names, two_bit.lengths):
        if length + 1 > LASTZ_MAX_SEQUENCE:
            raise HspzError('{} of the {} is of {} bases, and lastz takes no sequence of more than {}'.format(
                name, genome, length, LASTZ_MAX_SEQUENCE - 1))


def lastz_memory(target_bases, longest_query):
    """ The most memory a lastz of a run will need, in bytes, by the bins it is of: it holds its targets, which are
    of its reference bin (target_bases, or as many as it takes at once), and one query at a time, each of them twice
    (LASTZ_BYTES_PER_BASE) """
    return int(LASTZ_BYTES_PER_BASE * (min(target_bases, LASTZ_MAX_SEQUENCE) + longest_query)) + LASTZ_OVERHEAD


def run_work(segment_bytes, target_bases, query_bases):
    """ The work of a lastz on a run of segment files of these many bytes, in seconds of one core: reading its
    sequences, which are its targets and its queries, at most the bins it is of (target_bases and query_bases), and
    extending the segments """
    return LASTZ_SECONDS_PER_BASE * (target_bases + query_bases) + LASTZ_SECONDS_PER_SEGMENT_BYTE * segment_bytes


def make_two_bit(genome, name, work_dir):
    """ The genome as work_dir/name, a 2bit file: both hspZ and lastz read FASTA, but lastz reads the sequences
    a segment file names out of a 2bit file directly, where it would read through a whole FASTA file for them,
    once for every segment file.  2bit holds no IUPAC code but N -- faToTwoBit makes N of the rest too.  A big genome
    is made into a 2bit file of version 1 (see TWO_BIT_LONG_FASTA_BYTES), which hspZ reads and lastz cannot: it reads
    the bins of the genome (Bins) """
    path = os.path.join(work_dir, name)
    if is_two_bit(genome):
        os.symlink(os.path.abspath(genome), path)
    else:
        long_offsets = ['-long'] if os.path.getsize(genome) > TWO_BIT_LONG_FASTA_BYTES else []
        run_command(['faToTwoBit'] + long_offsets + [os.path.abspath(genome), path], work_dir)
    return path


# where to get each of the tools that cactus-hspz runs, for when one is not in the PATH
TOOL_SOURCES = {
    'hspZ': 'It is in the binary release of Cactus and its GPU-enabled Docker image, and build-tools/downloadGpuTools '
            'builds it into a source checkout',
    'faToTwoBit': 'It is one of the UCSC tools that the binary release of Cactus leaves for you to download (see its '
                  'BIN-INSTALL.md): http://hgdownload.cse.ucsc.edu/admin/exe/linux.x86_64/faToTwoBit',
}


def run_command(command, work_dir, watch=None):
    """ Run a command in work_dir, with what it prints, to either stream, going to our stderr as it prints it:
    our stdout is the alignments'.  Each line it prints is given to watch too, if there is one.  Returns the
    seconds it took """
    start = time.time()
    if shutil.which(command[0]) is None:
        message = '{} not found: it must be in the PATH'.format(command[0])
        if command[0] in TOOL_SOURCES:
            message += '.  ' + TOOL_SOURCES[command[0]]
        raise HspzError(message)
    sys.stderr.flush()
    if watch is None:
        returncode = subprocess.run(command, cwd=work_dir, stdout=sys.stderr, stderr=sys.stderr).returncode
    else:
        with subprocess.Popen(command, cwd=work_dir, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                              universal_newlines=True, errors='replace') as process:
            for line in process.stdout:
                sys.stderr.write(line)
                sys.stderr.flush()
                watch(line)
        returncode = process.returncode
    if returncode != 0:
        message = '{} exited {} (its messages are above)'.format(' '.join(command), returncode)
        if command[0] == 'hspZ':
            # what it does not have is the likeliest reason, where it has never run
            message += ('.  hspZ needs an NVIDIA GPU of the Turing generation or later (T4, RTX 20xx: not a V100 or '
                        'P100) and a driver of the 550 series or later, and the hspZ of the binary release needs a C '
                        'library (glibc) of version 2.28 or later.  KegAlign runs on older GPUs: '
                        '<blast gpuAligner="kegalign"> in the Cactus configuration')
        raise HspzError(message)
    return time.time() - start


def run_hspz(target_two_bit, query_two_bit, segments_dir, opts, work_dir):
    """ Run hspZ on the two genomes: a segment file per query interval, reference bin and strand it found HSPs
    for, in segments_dir (not made if it found none), and its plan, PLAN_FILE in work_dir.  Returns the seconds it
    took, and the HSPs it says it found """
    command = ['hspZ', 'run',
               '--reference', os.path.basename(target_two_bit),
               '--query', os.path.basename(query_two_bit),
               '--output', os.path.basename(segments_dir),
               '--dump-plan', PLAN_FILE,
               '--gpus', str(opts['gpus']),
               '--threads', str(opts['threads'])] + opts['hspz']
    log('running {}'.format(' '.join(command)))
    counts = []
    seconds = run_command(command, work_dir, watch=lambda line: counts.extend(HSP_COUNT.findall(line.rstrip('\n'))))
    if len(counts) != 1:
        raise HspzError('hspZ did not say how many HSPs it found ("#HSPs: <n>"), which is what checks that its segment '
                        'files hold all of them')
    return seconds, int(counts[0])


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


def plan_runs(segments_dir, sizes):
    """ The runs of hspZ's segment files in segments_dir, which lastz extends a run at a time (RUN_SEGMENT_BYTES), in
    order: each (strand, names), of consecutive files of one query bin, reference bin and strand.  sizes has the
    bytes of each file, by name """
    files = []
    for name in os.listdir(segments_dir) if os.path.isdir(segments_dir) else []:
        match = SEGMENT_FILE.match(name)
        if match is None:
            if name.endswith('.segments'):
                raise HspzError('{} is not named as hspZ names a segment file'.format(name))
            continue
        interval, query_bin, target_bin, strand, part = match.groups()
        files.append(((int(query_bin), int(target_bin), strand != 'plus'), int(interval), int(part) if part else 0,
                      name, strand))
    runs, group, size = [], None, 0
    for key, interval, part, name, strand in sorted(files):
        if key != group or (size and size + sizes[name] > RUN_SEGMENT_BYTES):
            runs.append((strand, []))
            group, size = key, 0
        runs[-1][1].append(name)
        size += sizes[name]
    return runs


def read_runs(segments_dir):
    """ The runs of a batch, from its RUNS_FILE, each (strand, paths): they must be of each of its segment files once """
    runs_path = os.path.join(segments_dir, RUNS_FILE)
    with open(runs_path) as runs_file:
        lines = runs_file.read().split('\n')
    runs = []
    for line in lines[:-1]:
        strand, tab, names = line.partition('\t')
        if strand not in ('plus', 'minus') or not names:
            raise HspzError('{} is not a runs file: {}'.format(runs_path, line))
        runs.append((strand, names.split(' ')))
    if lines[-1] != '':
        raise HspzError('{} is not a whole runs file'.format(runs_path))
    named = sorted(name for strand, names in runs for name in names)
    there = sorted(os.path.basename(path) for path, strand in segment_files(segments_dir))
    if named != there:
        raise HspzError('the runs of {} are not of its {} segment files, each once'.format(segments_dir, len(there)))
    for strand, names in runs:
        if any(SEGMENT_FILE.match(name).group(4) != strand for name in names):
            raise HspzError('{} has a run of {} that is not all of that strand'.format(runs_path, strand))
    return [(strand, [os.path.join(segments_dir, name) for name in names]) for strand, names in runs]


def plan_batches(runs, sizes, batch_size):
    """ The runs in batches of consecutive runs, each of up to batch_size bytes of segment files, or of one run where
    that is more; all in one batch if batch_size is 0.  There is always one, which is empty if there are no runs """
    batches, size = [[]], 0
    for strand, names in runs:
        run_size = sum(sizes[name] for name in names)
        if batches[-1] and batch_size and size + run_size > batch_size:
            batches.append([])
            size = 0
        batches[-1].append((strand, names))
        size += run_size
    return batches


def move_file(path, new_path):
    """ Move a file: rename it, or where that cannot be (--segmentsOut on another filesystem than --workDir), copy it
    and remove it.  A copy cut short is an error here, or else one --segmentsIn finds by the MANIFEST_FILE """
    try:
        os.replace(path, new_path)
    except OSError as e:
        if e.errno != errno.EXDEV:
            raise
        shutil.copyfile(path, new_path)
        os.remove(path)


def link_or_copy(path, link_path):
    """ A hard link to the file at path (through a symbolic link), or where there can be none, a copy """
    try:
        os.link(os.path.realpath(path), link_path)
    except OSError:
        shutil.copyfile(path, link_path)


def write_batches(segments_dir, segments_out, batches, files, genomes, bins, bin_files, work_dir, opts):
    """ Leave the batches of hspZ's segment files, which are in segments_dir, in segments_out: a directory each with
    its files, its RUNS_FILE, LASTZ_MEMORY_FILE, LASTZ_WORK_FILE, GENOMES_FILE (of genomes, the names of the two), the
    bins of the genomes its runs are of (linked to those in work_dir, whose file_digest bin_files has) and, last, its
    MANIFEST_FILE.  files has the file_digest of hspZ's files, as check_hsps found them """
    os.mkdir(segments_out)
    for i, runs in enumerate(batches):
        batch_dir = os.path.join(segments_out, BATCH_DIR.format(i))
        os.mkdir(batch_dir)
        batch_files = {}
        work, memory = 0.0, LASTZ_OVERHEAD
        for strand, names in runs:
            for name in names:
                move_file(os.path.join(segments_dir, name), os.path.join(batch_dir, name))
                batch_files[name] = files[name]
            target_bin, query_bin = run_bins(names)
            work += run_work(sum(files[name][0] for name in names), bins.bases('target', target_bin),
                             bins.bases('query', query_bin))
            memory = max(memory, lastz_memory(bins.bases('target', target_bin), bins.longest('query', query_bin)))
            for name in bins.file('target', target_bin), bins.file('query', query_bin):
                if name not in batch_files:
                    link_or_copy(os.path.join(work_dir, name), os.path.join(batch_dir, name))
                    batch_files[name] = bin_files[name]
        with open(os.path.join(batch_dir, RUNS_FILE), 'w') as runs_file:
            runs_file.writelines('{}\t{}\n'.format(strand, ' '.join(names)) for strand, names in runs)
        with open(os.path.join(batch_dir, LASTZ_MEMORY_FILE), 'w') as memory_file:
            memory_file.write('{}\n'.format(memory))
        with open(os.path.join(batch_dir, LASTZ_WORK_FILE), 'w') as work_file:
            work_file.write('{}\n'.format(int(work) + 1))
        with open(os.path.join(batch_dir, GENOMES_FILE), 'w') as genomes_file:
            genomes_file.writelines(name + '\n' for name in genomes)
        write_manifest(batch_dir, batch_files, opts['threads'])


def file_digest(path):
    """ A file's size, SHA-256 (in hex) and lines """
    digest, size, lines = hashlib.sha256(), 0, 0
    with open(path, 'rb') as in_file:
        for block in iter(lambda: in_file.read(2**22), b''):
            digest.update(block)
            size += len(block)
            lines += block.count(b'\n')
    return size, digest.hexdigest(), lines


def digests(directory, names, threads):
    """ file_digest of each of the files in directory, threads at a time (hashlib lets go of the GIL) """
    with ThreadPoolExecutor(max_workers=max(1, threads)) as executor:
        return list(executor.map(lambda name: file_digest(os.path.join(directory, name)), names))


def check_hsps(segments_dir, hsps, threads):
    """ That hspZ's segment files in segments_dir hold the hsps HSPs it says it found, a line for each: that none
    was left out of them.  Returns the file_digest of each of the files there, by name """
    names = sorted(os.listdir(segments_dir)) if os.path.isdir(segments_dir) else []
    files = dict(zip(names, digests(segments_dir, names, threads)))
    lines = sum(files[os.path.basename(path)][2] for path, strand in segment_files(segments_dir))
    if lines != hsps:
        raise HspzError('hspZ says it found {} HSPs, and its segment files in {} hold {}'.format(hsps, segments_dir, lines))
    return files


def write_manifest(segments_dir, files, threads):
    """ The MANIFEST_FILE of the files in segments_dir, which are all hspZ's but the LASTZ_MEMORY_FILE.  files has
    the file_digest of hspZ's, as check_hsps found them """
    names = sorted(os.listdir(segments_dir))
    for name in names:
        if name == MANIFEST_FILE or not os.path.isfile(os.path.join(segments_dir, name)) or '\t' in name:
            raise HspzError('{} in {} is not one of the files hspZ leaves'.format(name, segments_dir))
    gone = sorted(set(files) - set(names))
    if gone:
        raise HspzError('{} is not in {}, where hspZ left it'.format(gone[0], segments_dir))
    files = dict(files)
    others = [name for name in names if name not in files]
    files.update(zip(others, digests(segments_dir, others, threads)))
    with open(os.path.join(segments_dir, MANIFEST_FILE), 'w') as manifest_file:
        manifest_file.write('{}\t{}\n'.format(MANIFEST_HEADER, len(names)))
        for name in names:
            manifest_file.write('{}\t{}\t{}\n'.format(name, *files[name][:2]))


def check_manifest(segments_dir, threads):
    """ That segments_dir has the files its MANIFEST_FILE names and no other, each of the size and SHA-256 it
    gives: they are what --segmentsOut left """
    manifest_path = os.path.join(segments_dir, MANIFEST_FILE)
    if not os.path.isfile(manifest_path):
        raise HspzError('{} has no {}, which --segmentsOut leaves last: it is not all that was left'.format(
            segments_dir, MANIFEST_FILE))
    with open(manifest_path) as manifest_file:
        entries = manifest_file.read().split('\n')
    try:
        header, count = entries[0].split('\t')
        if header != MANIFEST_HEADER or entries[-1] != '' or len(entries) != int(count) + 2:
            raise ValueError()
        listed = {}
        for line in entries[1:-1]:
            name, size, digest = line.split('\t')
            listed[name] = (int(size), digest)
    except ValueError:
        raise HspzError('{} is not a whole manifest'.format(manifest_path))
    names = sorted(name for name in os.listdir(segments_dir) if name != MANIFEST_FILE)
    missing, extra = sorted(set(listed) - set(names)), sorted(set(names) - set(listed))
    if missing:
        raise HspzError('{} of the {} files hspZ\'s half left are not in {}: {}'.format(
            len(missing), len(listed), segments_dir, ' '.join(missing[:5])))
    if extra:
        raise HspzError('{} has files hspZ\'s half did not leave: {}'.format(segments_dir, ' '.join(extra[:5])))
    for name, (size, digest, _) in zip(names, digests(segments_dir, names, threads)):
        if (size, digest) != listed[name]:
            raise HspzError('{} in {} is not as hspZ\'s half left it: {} bytes of SHA-256 {}, where it was {} of {}'.format(
                name, segments_dir, size, digest, *listed[name]))


def prepare_segments(segments_paths, target, query, prefix):
    """ What lastz needs in order to extend the HSPs of a segment file, or of several together (segments_paths;
    target and query are LastzGenomes): the names of the target and of the query sequences in them, each in its
    genome's order, as <run>.targets and <run>.queries, and the segments by query in that order too, as
    <run>.segments.  lastz reads the named sequences only, and must find the segments' queries in the order it comes
    to them.  The segments are extended in one run of lastz unless their
    sequences are in more than one of a genome's 2bit files, or its targets are more than lastz takes at once
    (LASTZ_MAX_SEQUENCE): a run for each file, and each set of targets lastz takes.  Returns the runs, each as the
    target's and the query's 2bit file and <run>, which is prefix.<i> """
    if isinstance(segments_paths, str):
        segments_paths = [segments_paths]
    by_query = {}
    targets = set()
    for segments_path in segments_paths:
        with open(segments_path) as segments_file:
            for line in segments_file:
                fields = line.split()
                if not fields or fields[0].startswith('#'):
                    continue
                if len(fields) < 7:
                    raise HspzError('{}: not a segment: {}'.format(segments_path, line.rstrip()))
                if not line.endswith('\n'):
                    line += '\n'
                targets.add(fields[0])
                by_query.setdefault(fields[3], []).append((fields[0], line))
    for names, genome, what in (targets, target, 'target'), (by_query, query, 'query'):
        unknown = [name for name in names if name not in genome.sequences]
        if unknown:
            raise HspzError('{}: {} is not a sequence of the {}'.format(' '.join(segments_paths), unknown[0], what))
    # the targets, in the genome's order, in sets of one file that lastz takes at once
    target_set, target_sets, bases = {}, [], 0
    for name in sorted(targets, key=lambda name: target.sequences[name][0]):
        order, part, length = target.sequences[name]
        if not target_sets or target_sets[-1] != part or bases + length + 1 > LASTZ_MAX_SEQUENCE:
            target_sets.append(part)
            bases = 0
        bases += length + 1
        target_set[name] = len(target_sets) - 1
    # a run for each set of targets and each of the query's files: its targets, and its segments by query
    runs = {}
    for name in sorted(by_query, key=lambda name: query.sequences[name][0]):
        query_part = query.sequences[name][1]
        for target_name, line in by_query[name]:
            run_targets, run_segments = runs.setdefault((target_set[target_name], query_part), (set(), {}))
            run_targets.add(target_name)
            run_segments.setdefault(name, []).append(line)
    prepared = []
    for i, (set_number, query_part) in enumerate(sorted(runs)):
        run_targets, run_segments = runs[(set_number, query_part)]
        run = '{}.{}'.format(prefix, i)
        with open(run + '.targets', 'w') as targets_file:
            targets_file.writelines(name + '\n' for name in sorted(run_targets, key=lambda name: target.sequences[name][0]))
        with open(run + '.queries', 'w') as queries_file:
            queries_file.writelines(name + '\n' for name in run_segments)
        with open(run + '.segments', 'w') as regrouped_file:
            for lines in run_segments.values():
                regrouped_file.writelines(lines)
        prepared.append((target.files[target_sets[set_number]], query.files[query_part], run))
    return prepared


def extend_segments(job, segments_paths, strand, target, query, lastz_opts, work_dir):
    """ Run lastz's gapped extension on a run of hspZ's segment files, returning the path of its alignments """
    prefix = os.path.join(work_dir, 'job{}'.format(job))
    alignments_path = prefix + '.out'
    what = os.path.basename(segments_paths[0]) + (' and {} more'.format(len(segments_paths) - 1)
                                                  if len(segments_paths) > 1 else '')
    with open(alignments_path, 'w') as alignments_file:
        for target_file, query_file, run in prepare_segments(segments_paths, target, query, prefix):
            # the names are of files in work_dir, where lastz runs: it takes the square brackets of a path for
            # its own.  [multiple] on the target is what makes lastz go by the segments' target names
            base = os.path.basename(run)
            command = ['lastz',
                       '{}[multiple][subset={}.targets][nameparse=darkspace]'.format(target_file, base),
                       '{}[subset={}.queries][nameparse=darkspace]'.format(query_file, base),
                       '--segments={}.segments'.format(base),
                       '--strand=' + strand] + lastz_opts
            # each run's lastz writes its alignments after the last's
            result = subprocess.run(command, cwd=work_dir, stdout=alignments_file, stderr=subprocess.PIPE,
                                    universal_newlines=True)
            if result.returncode != 0:
                raise HspzError('{} exited {} on {}:\n{}'.format(' '.join(command), result.returncode, what,
                                                                result.stderr[-5000:]))
            if result.stderr:
                sys.stderr.write(result.stderr)
            for suffix in '.targets', '.queries', '.segments':
                os.remove(run + suffix)
    return alignments_path


def run_lastz(runs, target, query, opts, work_dir, output):
    """ Extend each run of segment files with lastz, opts['threads'] runs at a time, the biggest first so that the
    last to finish are small ones, and write the alignments to output in the runs' order """
    if shutil.which('lastz') is None:
        raise HspzError('lastz not found: it must be in the PATH')
    sizes = [sum(os.path.getsize(path) for path in paths) for strand, paths in runs]
    executor = ThreadPoolExecutor(max_workers=opts['threads'])
    try:
        futures = {}
        for job in sorted(range(len(runs)), key=lambda job: (-sizes[job], job)):
            strand, paths = runs[job]
            futures[job] = executor.submit(extend_segments, job, paths, strand, target, query, opts['lastz'], work_dir)
        for future in (futures[job] for job in range(len(runs))):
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
    if opts['segments_in'] is not None:
        # the batch, the genomes' bins in it included, is checked before anything in it is read
        segments_dir = os.path.abspath(opts['segments_in'])
        if not os.path.isdir(segments_dir):
            raise HspzError('--segmentsIn {} is not a directory'.format(segments_dir))
        start = time.time()
        check_manifest(segments_dir, opts['threads'])
        log('checked the files in {} in {:.0f}s'.format(segments_dir, time.time() - start))
        runs = read_runs(segments_dir)
        target, query = lastz_genomes(segments_dir, work_dir)
    else:
        start = time.time()
        names = genome_names(opts['genomes'])
        with ThreadPoolExecutor(max_workers=2) as executor:
            two_bits = list(executor.map(lambda genome: TwoBit(make_two_bit(genome[1], TWO_BIT_FILE.format(genome[0]),
                                                                            work_dir)),
                                         zip(names, opts['genomes'])))
        target_two_bit, query_two_bit = two_bits
        log('made 2bit files in {:.0f}s'.format(time.time() - start))
        check_lengths(target_two_bit, 'target')
        check_lengths(query_two_bit, 'query')

        segments_dir = os.path.join(work_dir, 'segments')
        seconds, hsps = run_hspz(target_two_bit.path, query_two_bit.path, segments_dir, opts, work_dir)
        log('hspZ took {:.0f}s'.format(seconds))
        start = time.time()
        hspz_files = check_hsps(segments_dir, hsps, opts['threads'])
        log('checked that its segment files hold the {} HSPs it found in {:.0f}s'.format(hsps, time.time() - start))
        sizes = {name: digest[0] for name, digest in hspz_files.items()}
        runs = plan_runs(segments_dir, sizes)

        # the bins of the genomes that lastz will read, as hspZ made them
        start = time.time()
        bins = Bins(os.path.join(work_dir, PLAN_FILE), target_two_bit, query_two_bit, names) if runs else None
        bin_files = write_bins(bins, runs, work_dir, opts['threads'])
        log('wrote the {} bins of the genomes that the HSPs are of, {} bytes, in {:.0f}s'.format(
            len(bin_files), sum(digest[0] for digest in bin_files.values()), time.time() - start))

        if opts['segments_out'] is not None:
            start = time.time()
            batches = plan_batches(runs, sizes, opts['batch_size'])
            write_batches(segments_dir, opts['segments_out'], batches, hspz_files, names, bins, bin_files, work_dir, opts)
            log('left {} segment files of {} bytes in {} runs in {} batches in {}, with their {}, in {:.0f}s'.format(
                sum(len(names) for strand, names in runs), sum(sizes.values()), len(runs), len(batches),
                opts['segments_out'], MANIFEST_FILE, time.time() - start))
            return
        runs = [(strand, [os.path.join(segments_dir, name) for name in names]) for strand, names in runs]
        target, query = (LastzGenome([os.path.join(work_dir, name) for name in bin_files
                                      if BIN_FILE_NAME.match(name).group(1) == genome], work_dir)
                         for genome in names)

    start = time.time()
    log('running lastz {} on {} segment files in {} runs, {} at a time'.format(
        ' '.join(opts['lastz']), sum(len(paths) for strand, paths in runs), len(runs), opts['threads']))
    run_lastz(runs, target, query, opts, work_dir, output)
    log('lastz took {:.0f}s'.format(time.time() - start))


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    if not argv or '--help' in argv or '-h' in argv:
        sys.stderr.write(usage())
        return 0 if argv else 1
    work_dir = None
    try:
        opts = parse_args(argv)
        # those of --segmentsIn are in the batch, which its manifest checks
        for genome in opts['genomes'] if opts['segments_in'] is None else []:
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
