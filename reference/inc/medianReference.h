/*
 * Released under the MIT license, see LICENSE.txt
 */

/*
 * medianReference.h
 *
 * Orders the nodes of a reference problem as a weighted breakpoint median of the genomes.
 *
 * The nodes are numbered from 1.  A node has two ends, n and -n, and a place in an order is a
 * term: n or -n, the end met first when reading along the order (the other end, -term, is met
 * last).  The order is a set of intervals, each running between two stub nodes fixed in advance,
 * and every other node is put somewhere in one of them.
 *
 * A genome is a set of threads, each the node ends one of its sequences passes, in turn.  For a
 * genome the order is read with the nodes the genome does not have left out, and it scores the
 * genome's weight for each pair of nodes then next to one another that a thread of the genome
 * also goes between directly, by the same ends.  The order sought is the one that scores most,
 * summed over the genomes: the order with the fewest breakpoints against them, each counted by
 * its genome's weight.
 */

#ifndef MEDIAN_REFERENCE_H_
#define MEDIAN_REFERENCE_H_

#include <stdbool.h>
#include <stdint.h>

typedef struct _MedianProblem MedianProblem;

/*
 * sizeScale: a pair of adjacent nodes counts in full when both are at least this size, and in
 * proportion to the smaller when not (stubs have no size).  Zero or less: all pairs count alike.
 */
MedianProblem *medianProblem_construct(int64_t nodeNumber, double sizeScale);

void medianProblem_destruct(MedianProblem *problem);

/*
 * A node's size is the largest it is given.
 */
void medianProblem_setNodeSize(MedianProblem *problem, int64_t node, int64_t size);

/*
 * Returns the index of the new genome.
 */
int64_t medianProblem_addGenome(MedianProblem *problem, double weight);

/*
 * The node ends a sequence of the genome passes, in turn; leaving[i] is true if the sequence
 * leaves a node by ends[i] and false if it enters one by it.  The two alternate.
 */
void medianProblem_addThread(MedianProblem *problem, int64_t genome, const int64_t *ends, const bool *leaving,
        int64_t length);

/*
 * An interval of the order, from its first term to its last: two stub nodes.
 */
void medianProblem_addInterval(MedianProblem *problem, int64_t firstTerm, int64_t lastTerm);

/*
 * A problem whose nodes can be ordered in no more than this many ways gets the best order there
 * is, every one of them being tried or ruled out; a larger problem gets a good order, which may
 * not be the best.  By default a million: seven nodes between a pair of stubs.
 */
void medianProblem_setExactLimit(MedianProblem *problem, int64_t exactLimit);

/*
 * Orders the nodes.  To be called once, after everything has been added.
 */
void medianProblem_solve(MedianProblem *problem);

/*
 * The order found: a term for each node, the intervals one after another in the order they were
 * added, each from its first term to its last.
 */
const int64_t *medianProblem_getOrder(MedianProblem *problem);

/*
 * The score of the order found.
 */
double medianProblem_getScore(MedianProblem *problem);

/*
 * The score of any order of the nodes, laid out as medianProblem_getOrder gives it.  Once solved.
 */
double medianProblem_score(MedianProblem *problem, const int64_t *order);

#endif /* MEDIAN_REFERENCE_H_ */
