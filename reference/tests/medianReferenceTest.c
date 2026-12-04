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
        MedianProblem *problem = medianProblem_construct(6, 0.0);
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
 * A node that only some genomes have does not come between the nodes either side of it, for
 * those that do not.
 */
static void testMedianReference_missingNodes(CuTest *testCase) {
    MedianProblem *problem = medianProblem_construct(7, 0.0);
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
        MedianProblem *problem = medianProblem_construct(nodeNumber, st_random() < 0.5 ? 0.0 : 1000.0);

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
            problems[i] = medianProblem_construct(nodeNumber, test % 2 == 0 ? 0.0 : 1000.0);
            medianProblem_addInterval(problems[i], -firstStub, lastStub);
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
                for (int64_t i = 0; i < 2; i++) {
                    if (cut > 1) {
                        addWalk(problems[i], genome, chainNumber, walk + 1, cut - 1, 0);
                    }
                    if (cut < walkLength) {
                        addWalk(problems[i], genome, chainNumber, walk + cut, walkLength - cut, 0);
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

CuSuite *medianReferenceTestSuite(void) {
    CuSuite *suite = CuSuiteNew();
    SUITE_ADD_TEST(suite, testMedianReference_outgroupDecides);
    SUITE_ADD_TEST(suite, testMedianReference_missingNodes);
    SUITE_ADD_TEST(suite, testMedianReference_random);
    SUITE_ADD_TEST(suite, testMedianReference_small);
    return suite;
}
