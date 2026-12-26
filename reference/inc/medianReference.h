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

MedianProblem *medianProblem_construct(int64_t nodeNumber);

void medianProblem_destruct(MedianProblem *problem);

/*
 * A node's size is the largest it is given: what near adjacencies (medianProblem_setNear) go by.  Where
 * sizes are given, the nodes are put into the order largest first.
 */
void medianProblem_setNodeSize(MedianProblem *problem, int64_t node, int64_t size);

/*
 * Returns the index of the new genome.
 */
int64_t medianProblem_addGenome(MedianProblem *problem, double weight);

/*
 * Outgroups sharing one vote.  The genomes marked as outgroups all bear witness to the same thing,
 * what lies above the ancestor the order is for, and together should count as one genome does and not as
 * several: two genomes below the ancestor that agree are then never outvoted from above, however many
 * outgroups there are.  At a pair of nodes each outgroup scores its weight times its share of the weights
 * of the outgroups that have both nodes: alone there it counts in full, and several there that agree count
 * for about what one would.  None or one marked, the default: every genome scores its weight everywhere.
 */
void medianProblem_setOutgroup(MedianProblem *problem, int64_t genome);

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
 * Chromosome ends.  With an end weight above zero, a genome also scores for each node end
 * that a chromosome of it ends beside (medianProblem_addEnd) and that the order has at the end of an
 * interval, next to a stub, whichever stub that is: its weight times the end weight.  At a half this
 * is the breakpoint distance of genomes with several chromosomes, in which a chromosome end the two
 * genomes share counts for half of an adjacency they share; an order then joins two nodes that one
 * genome has together only if the genomes whose chromosomes end at the two node ends do not outweigh
 * it.  A sequence that passes from a node end to a stub and does not end there (the stub is where it
 * leaves the problem) scores as before, for that stub alone.  Zero, the default: ends do not count.
 */
void medianProblem_setEndWeight(MedianProblem *problem, double endWeight);

/*
 * A chromosome of the genome ends beside this node end.  Ignored if the node is a stub.
 */
void medianProblem_addEnd(MedianProblem *problem, int64_t genome, int64_t end);

/*
 * Near adjacencies.  With a skip above zero, a genome also scores for a pair of nodes that the
 * order has next to one another and that a sequence of it goes between by way of other nodes: chains of no
 * more than skip bases in all (going by medianProblem_setNodeSize), which the order then has somewhere else.
 * It scores its weight times nearWeight.  A chain can be in only one place in the order, so a small one that
 * a genome has in several places (a repeat) is in the wrong place for all its copies but one, and one that
 * has moved is in the wrong place for some genome; either way the genome's two adjacencies with it there are
 * lost, but the chains either side of it are still neighbours in that genome, which is what this counts.
 * Without it the order has nothing to say that they belong together.  Zero, the default: only sequences that
 * go from one node straight to the other count.
 *
 * With copies, a chain that the genome passes more than once does not count towards the skip, whatever its
 * size: the order has it once, so every other copy the genome has is one it can be read without (as when two
 * genomes with duplicated genes are compared by an exemplar of each gene).  This is what joins the two sides
 * of the second copy of a large duplication.
 *
 * A genome's chromosome ends (medianProblem_addEnd) are then also taken to lie beside the node ends that the
 * chromosome reaches by way of such chains.
 */
void medianProblem_setNear(MedianProblem *problem, int64_t skip, bool copies, double nearWeight);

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
