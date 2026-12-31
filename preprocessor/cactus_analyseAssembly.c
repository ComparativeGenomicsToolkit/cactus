/*
 * Copyright (C) 2009-2011 by Benedict Paten (benedictpaten@gmail.com)
 *
 * Released under the MIT license, see LICENSE.txt
 */

#include <assert.h>
#include <limits.h>
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#include <time.h>
#include <getopt.h>
#include <inttypes.h>
#include <sys/types.h>
#include <sys/param.h>
#include <sys/stat.h>
#include <dirent.h>
#include <math.h>
#include <ctype.h>
#include <zlib.h>

#include "bioioC.h"
#include "cactus.h"

void usage() {
    fprintf(stderr, "cactus_analyseAssembly [fastaFile]xN\n");
}

//We want to report number of sequences,
static stList *sequenceLengths;
static stList *repeatBaseCounts;
int64_t nCount;
static const char *fileNameForStats;
void setupStatsCollation(const char *fileName) {
    fileNameForStats = fileName;
    sequenceLengths = stList_construct3(0, (void (*)(void *))stIntTuple_destruct);
    repeatBaseCounts = stList_construct3(0, (void (*)(void *))stIntTuple_destruct);
    nCount = 0;
}

static void addSequenceStats(int64_t sequenceLength, int64_t repeatBaseCount) {
    stList_append(sequenceLengths, stIntTuple_construct1(sequenceLength));
    stList_append(repeatBaseCounts, stIntTuple_construct1(repeatBaseCount));
}

#define STATS_BLOCK_SIZE (1 << 16)

/*
 * The bytes of a fasta a block at a time, inflated if it is gzipped: one gzip stream, or several one after another,
 * as bgzip writes them.  This is sonLib's fastaBlockReader, which bioioC.c keeps to itself, so that a fasta is read
 * here as fastaReadToFunction reads it, and what it fails on fails here too: a gzipped fasta that ends part way
 * through, or that goes on after a gzip stream with anything but another.
 */
typedef struct _statsBlockReader {
    FILE *file;
    bool gzipped;
    bool firstBlockPending; // in holds the file's first block, read to see if it is gzipped
    size_t firstBlockLength;
    bool streamEnded; // the last gzip stream inflated has ended, so any more input starts another
    z_stream stream;
    unsigned char in[STATS_BLOCK_SIZE];
    unsigned char out[STATS_BLOCK_SIZE];
} StatsBlockReader;

static StatsBlockReader *statsBlockReader_construct(FILE *file) {
    StatsBlockReader *reader = st_calloc(1, sizeof(StatsBlockReader));
    reader->file = file;
    reader->firstBlockLength = fread(reader->in, 1, STATS_BLOCK_SIZE, file);
    reader->firstBlockPending = true;
    reader->gzipped = reader->firstBlockLength >= 2 && reader->in[0] == 0x1f && reader->in[1] == 0x8b;
    if (reader->gzipped) {
        if (inflateInit2(&reader->stream, 16 + MAX_WBITS) != Z_OK) { // 16: a gzip header and trailer
            st_errAbort("Unable to start reading the gzipped fasta input: %s\n", reader->stream.msg ? reader->stream.msg : "zlib error");
        }
        reader->stream.next_in = reader->in;
        reader->stream.avail_in = reader->firstBlockLength;
        reader->firstBlockPending = false;
    }
    return reader;
}

static void statsBlockReader_destruct(StatsBlockReader *reader) {
    if (reader->gzipped) {
        inflateEnd(&reader->stream);
    }
    free(reader);
}

static size_t statsBlockReader_read(StatsBlockReader *reader, unsigned char **block) {
    /*
     * Points block at the next bytes of the file, uncompressed, and returns how many there are: 0 at the end of the
     * file.
     */
    if (!reader->gzipped) {
        *block = reader->in;
        if (reader->firstBlockPending) {
            reader->firstBlockPending = false;
            return reader->firstBlockLength;
        }
        return fread(reader->in, 1, STATS_BLOCK_SIZE, reader->file);
    }
    reader->stream.next_out = reader->out;
    reader->stream.avail_out = STATS_BLOCK_SIZE;
    while (reader->stream.avail_out == STATS_BLOCK_SIZE) { // until some bytes come out
        if (reader->stream.avail_in == 0) {
            size_t n = fread(reader->in, 1, STATS_BLOCK_SIZE, reader->file);
            if (n == 0) {
                if (ferror(reader->file)) {
                    st_errAbort("Error reading the gzipped fasta input\n");
                }
                if (!reader->streamEnded) {
                    st_errAbort("The gzipped fasta input ends part way through: it is truncated\n");
                }
                break;
            }
            reader->stream.next_in = reader->in;
            reader->stream.avail_in = n;
        }
        if (reader->streamEnded) { // another gzip stream follows the one that ended
            inflateReset(&reader->stream);
            reader->streamEnded = false;
        }
        int ret = inflate(&reader->stream, Z_NO_FLUSH);
        if (ret == Z_STREAM_END) {
            reader->streamEnded = true;
        } else if (ret != Z_OK) {
            st_errAbort("Error inflating the gzipped fasta input: %s\n", reader->stream.msg ? reader->stream.msg : "zlib error");
        }
    }
    *block = reader->out;
    return STATS_BLOCK_SIZE - reader->stream.avail_out;
}

/*
 * What each character is in a sequence, for collateStats: a base (a letter or '-', the characters fastaReadToFunction
 * takes in a sequence), one that ends a run of bases (a separator, or the '>' of the next header) or, if neither, one
 * that is not allowed.  A base is masked if it is lower case, a gap or an N, as the stats have always counted it.
 */
enum { BASE = 1, MASKED = 2, N_BASE = 4, RUN_END = 8 };
static uint8_t characterKinds[256];

static void setupCharacterKinds(void) {
    for (int c = 0; c < 256; c++) {
        bool isN = c == 'N' || c == 'n';
        characterKinds[c] = (isalpha(c) || c == '-' ? BASE : 0) |
                            ((isalpha(c) || c == '-') && (tolower(c) == c || isN) ? MASKED : 0) |
                            (isN ? N_BASE : 0) |
                            (c == '\n' || c == ' ' || c == '\t' || c == '>' ? RUN_END : 0);
    }
}

/*
 * Collates the stats of a fasta as it is read, without holding any of its sequences.  Reading them with
 * fastaReadToFunction would hold each in turn, so the memory needed would be the longest sequence's: over 2 GB for a
 * salamander's longest chromosome.  The fasta is parsed by fastaReadToFunction's rules: anything before the first
 * '>' is skipped, a header runs to the end of its line, newlines, spaces and tabs in a sequence are dropped while any
 * other character must be a letter or '-', and a sequence ends at the next '>' or at the end of the file, including
 * one that is empty or whose header was cut short by the end of the file.
 */
static void collateStats(FILE *fasta) {
    StatsBlockReader *reader = statsBlockReader_construct(fasta);
    enum { beforeFirstHeader, inHeader, inSequence } state = beforeFirstHeader;
    int64_t headerLength = 0, sequenceLength = 0, repeatBaseCount = 0;
    unsigned char *block = NULL;
    size_t n;
    while ((n = statsBlockReader_read(reader, &block)) > 0) {
        for (size_t i = 0; i < n; i++) {
            unsigned char c = block[i];
            if (state == beforeFirstHeader) {
                if (c == '>') {
                    state = inHeader;
                    headerLength = 0;
                }
            } else if (state == inHeader) {
                if (c == '\n') {
                    state = inSequence;
                } else if (++headerLength >= STRING_ARRAY_SIZE) {
                    st_errAbort("Fasta header is longer than the %" PRIi64 " characters supported\n", (int64_t) STRING_ARRAY_SIZE - 1);
                }
            } else if (c == '>') {
                addSequenceStats(sequenceLength, repeatBaseCount);
                sequenceLength = repeatBaseCount = 0;
                state = inHeader;
                headerLength = 0;
            } else if (c != '\n' && c != ' ' && c != '\t') {
                // a run of sequence characters, up to the end of the block or the next separator, counted a table
                // lookup a character
                size_t j = i;
                int64_t ns = 0, masked = 0;
                for (; j < n; j++) {
                    uint8_t kind = characterKinds[block[j]];
                    if (!(kind & BASE)) {
                        if (kind & RUN_END) {
                            break;
                        }
                        st_errAbort("!!Got an unexpected character in input fasta sequence: '%c' \n", block[j]);
                    }
                    ns += (kind & N_BASE) != 0;
                    masked += (kind & MASKED) != 0;
                }
                sequenceLength += j - i;
                nCount += ns;
                repeatBaseCount += masked;
                i = j - 1;
            }
        }
    }
    if (state != beforeFirstHeader) {
        addSequenceStats(sequenceLength, repeatBaseCount);
    }
    statsBlockReader_destruct(reader);
}

void cleanupAndReportStatsCollection() {
    //Collate stats
    int64_t totalSequences = stList_length(sequenceLengths);
    int64_t totalLength = 0;
    int64_t repeatBaseCount = 0;
    stList_sort(sequenceLengths, (int (*)(const void *, const void *))stIntTuple_cmpFn);
    for(int64_t i=0; i<totalSequences; i++) {
        totalLength += stIntTuple_get(stList_get(sequenceLengths, i), 0);
        repeatBaseCount += stIntTuple_get(stList_get(repeatBaseCounts, i), 0);
    }
    int64_t medianSequenceLength = totalSequences > 0 ? stIntTuple_get(stList_get(sequenceLengths, totalSequences/2), 0) : 0;
    int64_t maxSequenceLength = totalSequences > 0 ? stIntTuple_get(stList_peek(sequenceLengths), 0) : 0;
    int64_t minSequenceLength = totalSequences > 0 ? stIntTuple_get(stList_get(sequenceLengths, 0), 0) : 0;
    int64_t n50 = 0;
    int64_t j=0;
    for(int64_t i=totalSequences-1; i>=0; i--) {
        n50 = stIntTuple_get(stList_get(sequenceLengths, i), 0);
        j += n50;
        if(j >= totalLength/2) {
            break;
        }
    }
    fprintf(stdout, "Input-sample: %s Total-sequences: %" PRIi64 " Total-length: %" PRIi64 " Proportion-repeat-masked: %f ProportionNs: %f Total-Ns: %" PRIi64 " N50: %" PRIi64 " Median-sequence-length: %" PRIi64 " Max-sequence-length: %" PRIi64 " Min-sequence-length: %" PRIi64 "\n",
            fileNameForStats, totalSequences, totalLength, ((double)repeatBaseCount)/totalLength, ((double)nCount)/totalLength, nCount, n50, medianSequenceLength, maxSequenceLength, minSequenceLength);
    //Cleanup
    stList_destruct(sequenceLengths);
    stList_destruct(repeatBaseCounts);
}


int main(int argc, char *argv[]) {
    if(argc == 1) {
        usage();
        return 0;
    }

    setupCharacterKinds();
    for (int64_t j = 1; j < argc; j++) {
        FILE *fileHandle;
        if (strcmp(argv[j], "-") == 0) {
            fileHandle = stdin;
        } else {
            fileHandle = fopen(argv[j], "r");
            if (fileHandle == NULL) {
                st_errnoAbort("Could not open input file %s", argv[j]);
            }
        }
        setupStatsCollation(argv[j]);
        collateStats(fileHandle);
        cleanupAndReportStatsCollection();
        fclose(fileHandle);
    }

    st_fcheck(stdout, "standard output");

    return 0;
}
