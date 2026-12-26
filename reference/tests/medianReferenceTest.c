/*
 * Released under the MIT license, see LICENSE.txt
 */

#include <stdlib.h>

#include "sonLib.h"
#include "CuTest.h"
#include "medianReference.h"

/*
 * Adds a sequence that goes through the given terms in turn: the nodes above chainNumber are
 * stubs, which a sequence can only start from or end at; of the others, a sequence that is to
 * end inside its last node has endsInside set.
 */
static void addWalk(MedianProblem *problem, int64_t genome, int64_t chainNumber, const int64_t *terms, int64_t termNumber,
        bool endsInside) {
    int64_t *ends = st_malloc(sizeof(int64_t) * 2 * termNumber);
    bool *leaving = st_malloc(sizeof(bool) * 2 * termNumber);
    int64_t length = 0;
    for (int64_t i = 0; i < termNumber; i++) {
        if (llabs(terms[i]) > chainNumber) { // A stub has the one end
            ends[length] = llabs(terms[i]);
            leaving[length++] = i == 0;
        } else {
            ends[length] = terms[i];
            leaving[length++] = 0;
            if (i + 1 < termNumber || !endsInside) {
                ends[length] = -terms[i];
                leaving[length++] = 1;
            }
        }
    }
    medianProblem_addThread(problem, genome, ends, leaving, length);
    free(ends);
    free(leaving);
}

static void checkOrder(CuTest *testCase, MedianProblem *problem, int64_t nodeNumber, const int64_t *expected) {
    const int64_t *order = medianProblem_getOrder(problem);
    for (int64_t i = 0; i < nodeNumber; i++) {
        CuAssertIntEquals(testCase, expected[i], order[i]);
    }
}

/*
 * Two genomes that differ by a node being elsewhere and the other way up, and a third, further
 * off and in pieces, that has the node as the first of them does but differs from both besides
 * (from a subproblem of the simulated mouse-rat ancestor, with human as the third).
 */
static void testMedianReference_outgroupDecides(CuTest *testCase) {
    for (int64_t withOutgroup = 0; withOutgroup < 2; withOutgroup++) {
        MedianProblem *problem = medianProblem_construct(6);
        int64_t sizes[] = { 8567, 4567, 358990, 35582 };
        for (int64_t i = 0; i < 4; i++) {
            medianProblem_setNodeSize(problem, i + 1, sizes[i]);
        }
        medianProblem_addInterval(problem, -5, 6);
        int64_t first = medianProblem_addGenome(problem, 0.90);
        int64_t second = medianProblem_addGenome(problem, 0.93);
        int64_t firstWalk[] = { 5, -2, -1, 4, -3, 6 };
        int64_t secondWalk[] = { 5, -2, 4, -3, 1, 6 };
        addWalk(problem, first, 4, firstWalk, 6, 0);
        addWalk(problem, second, 4, secondWalk, 6, 0);
        if (withOutgroup) {
            int64_t third = medianProblem_addGenome(problem, 0.66);
            int64_t thirdWalk1[] = { 5, -4, 1 }; // ends inside node 1
            int64_t ends[] = { 3, 6 }; // starts inside node 3
            bool leaving[] = { 1, 0 };
            addWalk(problem, third, 4, thirdWalk1, 3, 1);
            medianProblem_addThread(problem, third, ends, leaving, 2);
        }
        medianProblem_solve(problem);
        // Alone, the nearer of the two is followed; with the third, the one it agrees with
        int64_t expectedAlone[] = { -5, -2, 4, -3, 1, 6 }, expectedWithOutgroup[] = { -5, -2, -1, 4, -3, 6 };
        checkOrder(testCase, problem, 6, withOutgroup ? expectedWithOutgroup : expectedAlone);
        CuAssertDblEquals(testCase, medianProblem_getScore(problem), medianProblem_score(problem, medianProblem_getOrder(problem)), 1e-9);
        medianProblem_destruct(problem);
    }
}

/*
 * Outgroups that share one vote: three of them with the same arrangement outvote two genomes that agree
 * with one another when each counts for itself, and do not when they are marked as outgroups.
 */
static void testMedianReference_outgroupsShare(CuTest *testCase) {
    for (int64_t share = 0; share < 2; share++) {
        MedianProblem *problem = medianProblem_construct(6);
        medianProblem_addInterval(problem, -5, 6);
        int64_t ingroupWalk[] = { 5, 1, 2, 3, 4, 6 }, outgroupWalk[] = { 5, 1, -3, -2, 4, 6 };
        for (int64_t i = 0; i < 2; i++) {
            addWalk(problem, medianProblem_addGenome(problem, 0.99), 4, ingroupWalk, 6, 0);
        }
        for (int64_t i = 0; i < 3; i++) {
            int64_t outgroup = medianProblem_addGenome(problem, 0.95);
            addWalk(problem, outgroup, 4, outgroupWalk, 6, 0);
            if (share) {
                medianProblem_setOutgroup(problem, outgroup);
            }
        }
        medianProblem_solve(problem);
        int64_t expectedEach[] = { -5, 1, -3, -2, 4, 6 }, expectedShared[] = { -5, 1, 2, 3, 4, 6 };
        checkOrder(testCase, problem, 6, share ? expectedShared : expectedEach);
        // Each for itself: the outgroups have all five of their adjacencies and the others three of theirs.
        // Shared: the two have their five, and the outgroups three of theirs for a third of 0.95 each.
        CuAssertDblEquals(testCase, share ? 2 * 5 * 0.99 + 3 * 0.95 : 3 * 5 * 0.95 + 2 * 3 * 0.99, medianProblem_getScore(problem), 1e-9);
        medianProblem_destruct(problem);
    }
}

/*
 * A node that only some genomes have does not come between the nodes either side of it, for
 * those that do not.
 */
static void testMedianReference_missingNodes(CuTest *testCase) {
    MedianProblem *problem = medianProblem_construct(7);
    medianProblem_addInterval(problem, -6, 7);
    int64_t walk1[] = { 6, 1, 2, 3, 4, 5, 7 }, walk2[] = { 6, 1, 3, 5, 7 }, walk3[] = { 6, 1, -4, -3, 5, 7 };
    addWalk(problem, medianProblem_addGenome(problem, 1.0), 5, walk1, 7, 0);
    addWalk(problem, medianProblem_addGenome(problem, 1.0), 5, walk2, 5, 0);
    addWalk(problem, medianProblem_addGenome(problem, 1.0), 5, walk3, 6, 0);
    medianProblem_solve(problem);
    int64_t expected[] = { -6, 1, 2, 3, 4, 5, 7 };
    checkOrder(testCase, problem, 7, expected);
    // The first has its six adjacencies, the second its four, and the third three of its five: all but the two
    // either side of the pair of nodes it has the other way around
    CuAssertDblEquals(testCase, 13.0, medianProblem_getScore(problem), 1e-9);
    medianProblem_destruct(problem);
}

/*
 * Random problems: genomes made from an order by turning runs of it around, moving runs
 * elsewhere and leaving nodes out.
 */
static void rearrange(int64_t *terms, int64_t termNumber) {
    int64_t i = st_randomInt(0, termNumber), j = st_randomInt(i, termNumber);
    int64_t length = j - i + 1;
    int64_t *run = st_malloc(sizeof(int64_t) * length);
    bool invert = st_random() < 0.5;
    for (int64_t k = 0; k < length; k++) {
        run[k] = invert ? -terms[j - k] : terms[i + k];
    }
    if (st_random() < 0.5) { // Elsewhere
        int64_t restNumber = termNumber - length;
        for (int64_t k = i; k < restNumber; k++) {
            terms[k] = terms[k + length];
        }
        int64_t to = st_randomInt(0, restNumber + 1);
        for (int64_t k = restNumber - 1; k >= to; k--) {
            terms[k + length] = terms[k];
        }
        i = to;
    }
    for (int64_t k = 0; k < length; k++) {
        terms[i + k] = run[k];
    }
    free(run);
}

static void testMedianReference_random(CuTest *testCase) {
    for (int64_t test = 0; test < 300; test++) {
        int64_t chainNumber = st_randomInt(1, 60), intervalNumber = st_randomInt(1, 4);
        int64_t nodeNumber = chainNumber + 2 * intervalNumber, genomeNumber = st_randomInt(1, 6);
        // In some of the problems the genomes differ from the order only in the nodes they have
        int64_t rearrangementNumber = st_random() < 0.3 ? 0 : st_randomInt(1, 5);
        // And in some they all have every node, and only the last of them is rearranged
        bool oneRearranged = rearrangementNumber > 0 && genomeNumber >= 3 && st_random() < 0.5;
        MedianProblem *problem = medianProblem_construct(nodeNumber);

        // The order the genomes come from: the chains shared out among the intervals
        int64_t *trueOrder = st_malloc(sizeof(int64_t) * nodeNumber);
        int64_t *intervalStarts = st_malloc(sizeof(int64_t) * (intervalNumber + 1));
        int64_t *chains = st_malloc(sizeof(int64_t) * chainNumber);
        for (int64_t i = 0; i < chainNumber; i++) {
            chains[i] = (i + 1) * (st_random() < 0.5 ? -1 : 1);
            medianProblem_setNodeSize(problem, i + 1, st_randomInt(1, 5000));
        }
        for (int64_t i = chainNumber - 1; i > 0; i--) {
            int64_t j = st_randomInt(0, i + 1), k = chains[i];
            chains[i] = chains[j];
            chains[j] = k;
        }
        int64_t position = 0, used = 0;
        double fullScore = 0.0;
        for (int64_t i = 0; i < intervalNumber; i++) {
            int64_t first = chainNumber + 2 * i + 1, last = chainNumber + 2 * i + 2;
            int64_t length = i + 1 == intervalNumber ? chainNumber - used : st_randomInt(0, chainNumber - used + 1);
            medianProblem_addInterval(problem, -first, last);
            intervalStarts[i] = position;
            trueOrder[position++] = -first;
            for (int64_t j = 0; j < length; j++) {
                trueOrder[position++] = chains[used++];
            }
            trueOrder[position++] = last;
        }
        intervalStarts[intervalNumber] = position;
        CuAssertTrue(testCase, position == nodeNumber);

        for (int64_t genome = 0; genome < genomeNumber; genome++) {
            double weight = oneRearranged ? 1.0 : 0.2 + st_random();
            CuAssertTrue(testCase, medianProblem_addGenome(problem, weight) == genome);
            double keep = oneRearranged ? 1.0 : 0.5 + 0.5 * st_random();
            for (int64_t i = 0; i < intervalNumber; i++) {
                int64_t length = intervalStarts[i + 1] - intervalStarts[i];
                int64_t *walk = st_malloc(sizeof(int64_t) * length);
                int64_t walkLength = 0;
                walk[walkLength++] = -trueOrder[intervalStarts[i]];
                for (int64_t j = 1; j + 1 < length; j++) {
                    if (st_random() < keep) {
                        walk[walkLength++] = trueOrder[intervalStarts[i] + j];
                    }
                }
                if (walkLength > 2 && (oneRearranged ? genome + 1 == genomeNumber : 1)) {
                    for (int64_t j = 0; j < rearrangementNumber; j++) {
                        rearrange(walk + 1, walkLength - 1);
                    }
                }
                walk[walkLength++] = trueOrder[intervalStarts[i + 1] - 1];
                addWalk(problem, genome, chainNumber, walk, walkLength, 0);
                fullScore += weight * (walkLength - 1);
                free(walk);
            }
        }

        if (st_random() < 0.5) { // Without trying every order, however few there are
            medianProblem_setExactLimit(problem, 0);
        }
        medianProblem_solve(problem);

        // Every node once, and the intervals between their stubs
        const int64_t *order = medianProblem_getOrder(problem);
        bool *seen = st_calloc(nodeNumber + 1, sizeof(bool));
        int64_t stubsSeen = 0;
        for (int64_t i = 0; i < nodeNumber; i++) {
            int64_t node = llabs(order[i]);
            CuAssertTrue(testCase, node >= 1 && node <= nodeNumber && !seen[node]);
            seen[node] = 1;
            if (node > chainNumber) {
                CuAssertIntEquals(testCase, stubsSeen % 2 == 0 ? -(chainNumber + stubsSeen + 1) : chainNumber + stubsSeen + 1, order[i]);
                stubsSeen++;
            } else {
                CuAssertTrue(testCase, stubsSeen % 2 == 1);
            }
        }
        CuAssertIntEquals(testCase, 2 * intervalNumber, stubsSeen);
        free(seen);

        double score = medianProblem_getScore(problem);
        CuAssertDblEquals(testCase, score, medianProblem_score(problem, order), 1e-9);
        if (rearrangementNumber == 0) {
            // The order the genomes come from has every adjacency of every genome, and one that does is found
            CuAssertDblEquals(testCase, medianProblem_score(problem, trueOrder), score, 1e-6);
        }
        if (oneRearranged) {
            // The order of all the genomes but one is the best there is
            CuAssertTrue(testCase, score >= medianProblem_score(problem, trueOrder) - 1e-6);
        }
        st_logInfo("Median reference test %" PRIi64 ": %" PRIi64 " chains %" PRIi64 " intervals %" PRIi64 " genomes %" PRIi64
                " rearrangements: score %f, of the true order %f, of all adjacencies %f\n", test, chainNumber, intervalNumber,
                genomeNumber, rearrangementNumber, score, medianProblem_score(problem, trueOrder), fullScore);

        medianProblem_destruct(problem);
        free(trueOrder);
        free(intervalStarts);
        free(chains);
    }
}

/*
 * Small problems, of genomes that need have nothing in common: the order found is the best there
 * is, going by every order there is.
 */
static double bestOfAllOrders(MedianProblem *problem, int64_t *order, bool *used, int64_t chainNumber, int64_t position) {
    if (position == chainNumber + 1) {
        return medianProblem_score(problem, order);
    }
    double best = -1.0;
    for (int64_t node = 1; node <= chainNumber; node++) {
        if (!used[node]) {
            used[node] = 1;
            for (int64_t term = -node; term <= node; term += 2 * node) {
                order[position] = term;
                double score = bestOfAllOrders(problem, order, used, chainNumber, position + 1);
                best = score > best ? score : best;
            }
            used[node] = 0;
        }
    }
    return best;
}

static void testMedianReference_small(CuTest *testCase) {
    int64_t shortNumber = 0, testNumber = 300;
    for (int64_t test = 0; test < testNumber; test++) {
        int64_t chainNumber = st_randomInt(1, 6), genomeNumber = st_randomInt(1, 5);
        int64_t nodeNumber = chainNumber + 2, firstStub = chainNumber + 1, lastStub = chainNumber + 2;
        // The same problem twice: to be solved by trying every order, and without
        MedianProblem *problems[2];
        for (int64_t i = 0; i < 2; i++) {
            problems[i] = medianProblem_construct(nodeNumber);
            medianProblem_addInterval(problems[i], -firstStub, lastStub);
            medianProblem_setEndWeight(problems[i], test % 3 == 0 ? 0.5 : 0.0); // Chromosome ends count, in a third
            if (test % 4 == 1) { // And near adjacencies, in a quarter
                medianProblem_setNear(problems[i], 2000, test % 8 == 1, 0.5);
            }
        }
        medianProblem_setExactLimit(problems[1], 0);
        for (int64_t node = 1; node <= chainNumber; node++) {
            int64_t size = st_randomInt(1, 5000);
            medianProblem_setNodeSize(problems[0], node, size);
            medianProblem_setNodeSize(problems[1], node, size);
        }
        for (int64_t genome = 0; genome < genomeNumber; genome++) {
            double weight = 0.2 + st_random(), keep = 0.5 + 0.5 * st_random();
            medianProblem_addGenome(problems[0], weight);
            medianProblem_addGenome(problems[1], weight);
            // Some of the nodes, in any order
            int64_t *walk = st_malloc(sizeof(int64_t) * nodeNumber);
            int64_t walkLength = 1;
            for (int64_t node = 1; node <= chainNumber; node++) {
                if (st_random() < keep) {
                    walk[walkLength++] = st_random() < 0.5 ? node : -node;
                }
            }
            for (int64_t i = walkLength - 1; i > 1; i--) {
                int64_t j = st_randomInt(1, i + 1), k = walk[i];
                walk[i] = walk[j];
                walk[j] = k;
            }
            if (st_random() < 0.7) { // From stub to stub
                walk[0] = firstStub;
                walk[walkLength++] = lastStub;
                addWalk(problems[0], genome, chainNumber, walk, walkLength, 0);
                addWalk(problems[1], genome, chainNumber, walk, walkLength, 0);
            } else if (walkLength > 1) { // In two pieces, neither reaching a stub
                int64_t cut = st_randomInt(1, walkLength + 1);
                bool chromosomes = st_random() < 0.5; // The pieces are whole chromosomes
                for (int64_t i = 0; i < 2; i++) {
                    if (cut > 1) {
                        addWalk(problems[i], genome, chainNumber, walk + 1, cut - 1, 0);
                    }
                    if (cut < walkLength) {
                        addWalk(problems[i], genome, chainNumber, walk + cut, walkLength - cut, 0);
                    }
                    if (chromosomes) {
                        if (cut > 1) {
                            medianProblem_addEnd(problems[i], genome, walk[1]);
                            medianProblem_addEnd(problems[i], genome, -walk[cut - 1]);
                        }
                        if (cut < walkLength) {
                            medianProblem_addEnd(problems[i], genome, walk[cut]);
                            medianProblem_addEnd(problems[i], genome, -walk[walkLength - 1]);
                        }
                    }
                }
            }
            free(walk);
        }

        medianProblem_solve(problems[0]);
        medianProblem_solve(problems[1]);

        int64_t *order = st_malloc(sizeof(int64_t) * nodeNumber);
        bool *used = st_calloc(nodeNumber + 1, sizeof(bool));
        order[0] = -firstStub;
        order[chainNumber + 1] = lastStub;
        double best = bestOfAllOrders(problems[0], order, used, chainNumber, 1);
        CuAssertDblEquals(testCase, best, medianProblem_getScore(problems[0]), 1e-6);
        CuAssertDblEquals(testCase, best, medianProblem_score(problems[0], medianProblem_getOrder(problems[0])), 1e-6);
        CuAssertTrue(testCase, medianProblem_getScore(problems[1]) <= best + 1e-6);
        // Without trying every order, the best is not always found: but nearly always
        shortNumber += medianProblem_getScore(problems[1]) < best - 1e-6;
        free(order);
        free(used);
        medianProblem_destruct(problems[0]);
        medianProblem_destruct(problems[1]);
    }
    st_logInfo("Median reference small test: %" PRIi64 " of %" PRIi64 " problems not solved without trying every order\n",
            shortNumber, testNumber);
    CuAssertTrue(testCase, shortNumber * 10 <= testNumber);
}

/*
 * Chromosome ends.  Two nodes that the first genome has together in one chromosome, and the second
 * has as a chromosome each: a fusion in the one or a fission in the other.  A third genome, further
 * off, with no stubs of its own in the problem, decides: the order follows whichever of the two it
 * has the nodes like, and without it the weightier of the two.
 */
static void testMedianReference_chromosomeEnds(CuTest *testCase) {
    for (int64_t third = 0; third < 3; third++) { // None; with the nodes apart; with them together
        MedianProblem *problem = medianProblem_construct(8);
        medianProblem_setEndWeight(problem, 0.5);
        medianProblem_addInterval(problem, -3, 4);
        medianProblem_addInterval(problem, -5, 6);
        medianProblem_addInterval(problem, -7, 8);
        int64_t together = medianProblem_addGenome(problem, 1.0);
        int64_t apart = medianProblem_addGenome(problem, 0.99);
        int64_t togetherWalk[] = { 3, 1, 2, 4 }, apartWalk1[] = { 5, 1, 6 }, apartWalk2[] = { 7, 2, 8 };
        addWalk(problem, together, 2, togetherWalk, 4, 0);
        medianProblem_addEnd(problem, together, 1);
        medianProblem_addEnd(problem, together, -2);
        addWalk(problem, apart, 2, apartWalk1, 3, 0);
        addWalk(problem, apart, 2, apartWalk2, 3, 0);
        for (int64_t end = -2; end <= 2; end++) {
            if (end != 0) {
                medianProblem_addEnd(problem, apart, end);
            }
        }
        if (third > 0) {
            int64_t genome = medianProblem_addGenome(problem, 0.5);
            int64_t walk[] = { 1, 2 };
            if (third == 1) {
                addWalk(problem, genome, 2, walk, 1, 0);
                addWalk(problem, genome, 2, walk + 1, 1, 0);
                medianProblem_addEnd(problem, genome, -1);
                medianProblem_addEnd(problem, genome, 2);
            } else {
                addWalk(problem, genome, 2, walk, 2, 0);
            }
            medianProblem_addEnd(problem, genome, 1);
            medianProblem_addEnd(problem, genome, -2);
        }
        medianProblem_solve(problem);
        int64_t expectedTogether[] = { -3, 1, 2, 4, -5, 6, -7, 8 }, expectedApart[] = { -3, 4, -5, 1, 6, -7, 2, 8 };
        checkOrder(testCase, problem, 8, third == 1 ? expectedApart : expectedTogether);
        // Together: 2 for the first genome (two ends and the join), half of 0.99 twice for the second, and for
        // the third half of 0.5 twice, with its own 0.5 for the join when it has it.  Apart: 1, 1.98, and 1.
        double expectedScores[] = { 2.99, 3.98, 3.99 };
        CuAssertDblEquals(testCase, expectedScores[third], medianProblem_getScore(problem), 1e-4);
        CuAssertDblEquals(testCase, medianProblem_getScore(problem), medianProblem_score(problem, medianProblem_getOrder(problem)), 1e-9);
        medianProblem_destruct(problem);
    }
}

/*
 * Near adjacencies.  Two genomes have a small chain (2) in two places, between chains 1 and 3 and between
 * 4 and 5; a third has it in the first place only, and has 4 and 5 as chromosomes of their own.  The order
 * can have the small chain once, and it belongs between 1 and 3.  Going only by sequences that go straight
 * from one chain to the next, no genome then has 4 next to 5, and the third genome's two chromosomes are the
 * best there is; with near adjacencies the first two genomes have them together, by way of the small chain.
 */
static void testMedianReference_near(CuTest *testCase) {
    for (int64_t near = 0; near < 3; near++) { // Not; by the small chain being small; by its being a second copy, at any size
        MedianProblem *problem = medianProblem_construct(11);
        medianProblem_addInterval(problem, -6, 7);
        medianProblem_addInterval(problem, -8, 9);
        medianProblem_addInterval(problem, -10, 11);
        for (int64_t node = 1; node <= 5; node++) {
            medianProblem_setNodeSize(problem, node, node == 2 && near < 2 ? 50 : 10000);
        }
        if (near == 1) {
            medianProblem_setNear(problem, 100, 0, 0.5);
        } else if (near == 2) {
            medianProblem_setNear(problem, 0, 1, 0.5);
        }
        int64_t walk1[] = { 6, 1, 2, 3, 7 }, walk2[] = { 8, 4, 2, 5, 9 };
        for (int64_t i = 0; i < 2; i++) {
            int64_t genome = medianProblem_addGenome(problem, i == 0 ? 1.0 : 0.99);
            addWalk(problem, genome, 5, walk1, 5, 0);
            addWalk(problem, genome, 5, walk2, 5, 0);
        }
        int64_t third = medianProblem_addGenome(problem, 0.8);
        int64_t walk3[] = { 8, 5, 9 }, walk4[] = { 10, 4, 11 };
        addWalk(problem, third, 5, walk1, 5, 0);
        addWalk(problem, third, 5, walk3, 3, 0);
        addWalk(problem, third, 5, walk4, 3, 0);
        medianProblem_solve(problem);
        int64_t expectedApart[] = { -6, 1, 2, 3, 7, -8, 5, 9, -10, 4, 11 };
        int64_t expectedTogether[] = { -6, 1, 2, 3, 7, -8, 4, 5, 9, -10, 11 };
        checkOrder(testCase, problem, 11, near ? expectedTogether : expectedApart);
        // Apart: 5 for each of the first two genomes (their first chromosome, and 5 beside its stub) and 8 for
        // the third.  Together: 6 for each of the first two, and half as much again for 4 beside 5; 5 for the third
        CuAssertDblEquals(testCase, near ? 6.5 * 1.99 + 5 * 0.8 : 5 * 1.99 + 8 * 0.8, medianProblem_getScore(problem), 1e-9);
        CuAssertDblEquals(testCase, medianProblem_getScore(problem), medianProblem_score(problem, medianProblem_getOrder(problem)), 1e-9);
        medianProblem_destruct(problem);
    }
}

CuSuite *medianReferenceTestSuite(void) {
    CuSuite *suite = CuSuiteNew();
    SUITE_ADD_TEST(suite, testMedianReference_chromosomeEnds);
    SUITE_ADD_TEST(suite, testMedianReference_near);
    SUITE_ADD_TEST(suite, testMedianReference_outgroupDecides);
    SUITE_ADD_TEST(suite, testMedianReference_outgroupsShare);
    SUITE_ADD_TEST(suite, testMedianReference_missingNodes);
    SUITE_ADD_TEST(suite, testMedianReference_random);
    SUITE_ADD_TEST(suite, testMedianReference_small);
    return suite;
}
