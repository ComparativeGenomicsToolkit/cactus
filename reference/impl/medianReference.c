/*
 * Released under the MIT license, see LICENSE.txt
 */

/*
 * medianReference.c
 *
 * See medianReference.h for what is found.  How:
 *
 * (1) The nodes are put into the order one at a time: largest first if their sizes are given
 * (medianProblem_setNodeSize), in turn if not.  A node goes next to one of the nodes a genome
 * has beside it (of those already in the order), wherever that scores most: unless it would
 * score as much somewhere else, when it waits for other nodes to go in.
 *
 * (2) The order is then improved for as long as it can be: for each pair of nodes that a
 * genome has together and the order does not, the changes that would bring them together
 * (turning the run of the order between them around, or moving one of them over to the other,
 * alone, with the next few nodes of the order or with the run a genome has it in) are scored,
 * and the best made if it is a gain.
 *
 * (3) A problem small enough (see medianProblem_setExactLimit) then has all its orders searched,
 * branch and bound, starting from the score of the order (1) and (2) found: the order returned
 * is the best there is.  A larger problem has (1) and (2) done again with each of its weightiest
 * genomes followed in (1) wherever that genome has anything to say, and the best of the orders
 * is returned.
 *
 * Nothing here is random, and nothing is shared between problems: they can be solved at once.
 */

#include "medianReference.h"
#include "sonLib.h"

/*
 * The furthest to look along the order for the nearest node a genome has
 */
#define MAX_SCAN 1000

/*
 * The most nodes of the order to try moving together, besides the runs that a genome has
 */
#define MAX_RUN_LENGTH 10

/*
 * The most genomes to make an order after, besides the order made after them all
 */
#define MAX_GENOMES_FOLLOWED 3

/*
 * The most rounds of improvement
 */
#define MAX_ROUNDS 100

enum {
    CHAIN, FIRST_STUB, LAST_STUB
};

/*
 * A node end passed by a sequence.
 */
typedef struct _Item {
    int64_t end;
    int64_t previous, next; // in its thread, among the items of the nodes now in the order; -1 for none
    int32_t genome;
    int32_t thread;
    bool leaving;
} Item;

struct _MedianProblem {
    int64_t nodeNumber;
    int64_t *sizes; // of each node, its longest passage (medianProblem_setNodeSize); 0 if not given
    int64_t genomeNumber;
    double *weights; // of each genome
    Item *items;
    int64_t itemNumber, itemCapacity;
    int64_t *threadStarts; // the first item of each thread, and after the last the number of items
    int64_t threadNumber;
    int64_t *intervals; // the first and last term of each
    int64_t intervalNumber;
    // Made by solve
    int64_t *endItemStarts, *endItems; // the items on each end, ends indexed from -nodeNumber
    uint64_t *present; // a bit for each genome and node: the genome has the node
    int64_t *nodeGenomeStarts, *nodeGenomes; // the genomes that have each node
    char *kinds; // of each node
    int64_t *order; // a term for each node
    int64_t *positions; // of each node in the order
    int64_t *intervalOf; // the interval each node is in
    double score;
    bool solved;
    int64_t exactLimit;
    // Chromosome ends
    double endWeight;
    int64_t *endList; // genome and node end, of each
    int64_t endNumber, endCapacity;
    uint64_t *endsAt; // made by solve: a bit for each genome and node end, NULL if ends do not count
    bool *hasEnds; // of each genome
    // Near adjacencies
    bool near, nearCopies;
    int64_t nearSkip;
    double nearWeight;
    uint64_t *copied; // made by solve: a bit for each genome and node, the genome passes the node more than once; or NULL
    // Outgroups sharing one vote
    bool *outgroups; // of each genome
    int64_t outgroupNumber; // made by solve, as are the rest: the outgroups that share, 0 if none do
    int32_t *outgroupIndex; // of each genome among them, -1 if it is not one
    uint16_t *nodeOutgroups; // a bit for each outgroup that has the node (all of them, for a stub)
    double *shares; // for each outgroup and set of outgroups: its share of the weight of those of the set
};

/*
 * The most outgroups that share a vote: more than this and each scores its own weight
 */
#define MAX_SHARING_OUTGROUPS 10

/*
 * The most nodes a sequence is followed through for a near adjacency
 */
#define MAX_NEAR_NODES 50

/*
 * What a genome scores, as a share of its weight, for a chromosome end of it lying beside the very
 * stub its sequence ends at, over what it scores for the end lying beside any stub: so that, of
 * orders that are otherwise as good, the one with each chromosome between its own stubs is taken
 */
#define OWN_STUB_BONUS 1e-6

MedianProblem *medianProblem_construct(int64_t nodeNumber) {
    MedianProblem *p = st_calloc(1, sizeof(MedianProblem));
    p->nodeNumber = nodeNumber;
    p->sizes = st_calloc(nodeNumber + 1, sizeof(int64_t));
    p->exactLimit = 1000000;
    return p;
}

void medianProblem_destruct(MedianProblem *p) {
    free(p->sizes);
    free(p->weights);
    free(p->items);
    free(p->threadStarts);
    free(p->intervals);
    free(p->endItemStarts);
    free(p->endItems);
    free(p->present);
    free(p->nodeGenomeStarts);
    free(p->nodeGenomes);
    free(p->kinds);
    free(p->order);
    free(p->positions);
    free(p->intervalOf);
    free(p->endList);
    free(p->endsAt);
    free(p->hasEnds);
    free(p->copied);
    free(p->outgroups);
    free(p->outgroupIndex);
    free(p->nodeOutgroups);
    free(p->shares);
    free(p);
}

void medianProblem_setEndWeight(MedianProblem *p, double endWeight) {
    p->endWeight = endWeight;
}

void medianProblem_setNear(MedianProblem *p, int64_t skip, bool copies, double nearWeight) {
    p->nearSkip = skip > 0 ? skip : 0;
    p->nearCopies = copies;
    p->nearWeight = nearWeight;
    p->near = nearWeight > 0.0 && (skip > 0 || copies);
}

void medianProblem_addEnd(MedianProblem *p, int64_t genome, int64_t end) {
    assert(genome >= 0 && genome < p->genomeNumber);
    assert(end != 0 && llabs(end) <= p->nodeNumber);
    if (p->endNumber == p->endCapacity) {
        p->endCapacity = 2 * p->endCapacity + 16;
        p->endList = st_realloc(p->endList, sizeof(int64_t) * 2 * p->endCapacity);
    }
    p->endList[2 * p->endNumber] = genome;
    p->endList[2 * p->endNumber++ + 1] = end;
}

void medianProblem_setNodeSize(MedianProblem *p, int64_t node, int64_t size) {
    assert(node >= 1 && node <= p->nodeNumber);
    if (size > p->sizes[node]) {
        p->sizes[node] = size;
    }
}

int64_t medianProblem_addGenome(MedianProblem *p, double weight) {
    p->weights = st_realloc(p->weights, sizeof(double) * (p->genomeNumber + 1));
    p->weights[p->genomeNumber] = weight;
    p->outgroups = st_realloc(p->outgroups, sizeof(bool) * (p->genomeNumber + 1));
    p->outgroups[p->genomeNumber] = 0;
    return p->genomeNumber++;
}

void medianProblem_setOutgroup(MedianProblem *p, int64_t genome) {
    assert(genome >= 0 && genome < p->genomeNumber);
    p->outgroups[genome] = 1;
}

void medianProblem_addThread(MedianProblem *p, int64_t genome, const int64_t *ends, const bool *leaving,
        int64_t length) {
    assert(genome >= 0 && genome < p->genomeNumber);
    if (p->itemNumber + length > p->itemCapacity) {
        p->itemCapacity = 2 * (p->itemNumber + length) + 16;
        p->items = st_realloc(p->items, sizeof(Item) * p->itemCapacity);
    }
    for (int64_t i = 0; i < length; i++) {
        assert(ends[i] != 0 && llabs(ends[i]) <= p->nodeNumber);
        assert(i == 0 || leaving[i] != leaving[i - 1]);
        Item *item = &p->items[p->itemNumber + i];
        item->end = ends[i];
        item->genome = genome;
        item->thread = p->threadNumber;
        item->leaving = leaving[i];
        item->previous = i > 0 ? p->itemNumber + i - 1 : -1;
        item->next = i + 1 < length ? p->itemNumber + i + 1 : -1;
    }
    p->threadStarts = st_realloc(p->threadStarts, sizeof(int64_t) * (p->threadNumber + 2));
    p->threadStarts[p->threadNumber++] = p->itemNumber;
    p->itemNumber += length;
    p->threadStarts[p->threadNumber] = p->itemNumber;
}

void medianProblem_addInterval(MedianProblem *p, int64_t firstTerm, int64_t lastTerm) {
    p->intervals = st_realloc(p->intervals, sizeof(int64_t) * 2 * (p->intervalNumber + 1));
    p->intervals[2 * p->intervalNumber] = firstTerm;
    p->intervals[2 * p->intervalNumber + 1] = lastTerm;
    p->intervalNumber++;
}

void medianProblem_setExactLimit(MedianProblem *p, int64_t exactLimit) {
    p->exactLimit = exactLimit;
}

const int64_t *medianProblem_getOrder(MedianProblem *p) {
    assert(p->solved);
    return p->order;
}

double medianProblem_getScore(MedianProblem *p) {
    assert(p->solved);
    return p->score;
}

/*
 * Scoring
 */

static inline bool isPresent(MedianProblem *p, int64_t genome, int64_t node) {
    int64_t i = genome * (p->nodeNumber + 1) + node;
    return (p->present[i >> 6] >> (i & 63)) & 1;
}

static bool adjacent(MedianProblem *p, int64_t genome, int64_t end1, int64_t end2) {
    /*
     * True if a sequence of the genome goes from one end to the other, passing between them no
     * node that is in the order.
     */
    int64_t i = end1 + p->nodeNumber;
    for (int64_t j = p->endItemStarts[i]; j < p->endItemStarts[i + 1]; j++) {
        Item *item = &p->items[p->endItems[j]];
        if (item->genome == genome) {
            int64_t k = item->leaving ? item->next : item->previous;
            if (k >= 0 && p->items[k].end == end2 && p->items[k].leaving != item->leaving) {
                return 1;
            }
        }
    }
    return 0;
}

static inline bool isCopied(MedianProblem *p, int64_t genome, int64_t node) {
    /*
     * True if copies do not count and the genome passes the node more than once.
     */
    int64_t i = genome * (p->nodeNumber + 1) + node;
    return p->copied != NULL && ((p->copied[i >> 6] >> (i & 63)) & 1);
}

static int64_t passNode(MedianProblem *p, int64_t i, int64_t *passed) {
    /*
     * From an item by which a sequence comes to a node: the item by which it comes to the node after, once it
     * has gone through this one, whose size is added to passed.  Going back along the sequence if the item is
     * one that leaves its node.  -1 if the sequence does not go through the node (a stub; or it stops there)
     * or to another after it.
     */
    Item *item = &p->items[i];
    int64_t node = llabs(item->end);
    if (p->kinds[node] != CHAIN) {
        return -1;
    }
    int64_t j = item->leaving ? item->previous : item->next;
    if (j < 0 || p->items[j].end != -item->end || p->items[j].leaving == item->leaving) {
        return -1;
    }
    if (!isCopied(p, item->genome, node)) { // A copy does not count
        *passed += p->sizes[node] > 0 ? p->sizes[node] : 1;
    }
    int64_t k = item->leaving ? p->items[j].previous : p->items[j].next;
    return k >= 0 && p->items[k].leaving == item->leaving ? k : -1;
}

static bool nearlyAdjacent(MedianProblem *p, int64_t genome, int64_t end1, int64_t end2) {
    /*
     * True if a sequence of the genome goes from one end to the other by way of other nodes that are in the
     * order: chains of no more than nearSkip bases in all, not counting those the genome has more than once.
     */
    int64_t i = end1 + p->nodeNumber;
    for (int64_t j = p->endItemStarts[i]; j < p->endItemStarts[i + 1]; j++) {
        Item *item = &p->items[p->endItems[j]];
        if (item->genome == genome) {
            int64_t k = item->leaving ? item->next : item->previous, passed = 0;
            if (k < 0 || p->items[k].leaving == item->leaving) {
                continue;
            }
            for (int64_t steps = 0; steps < MAX_NEAR_NODES && (k = passNode(p, k, &passed)) >= 0 && passed <= p->nearSkip; steps++) {
                if (p->items[k].end == end2) {
                    return 1;
                }
            }
        }
    }
    return 0;
}

static inline bool hasEnd(MedianProblem *p, int64_t genome, int64_t end) {
    int64_t i = genome * (2 * p->nodeNumber + 1) + end + p->nodeNumber;
    return (p->endsAt[i >> 6] >> (i & 63)) & 1;
}

static inline double weightAt(MedianProblem *p, int64_t genome, int64_t node1, int64_t node2) {
    /*
     * What the genome weighs at a pair of nodes: an outgroup, its share of one vote among the outgroups
     * that have both.
     */
    if (p->outgroupNumber > 0 && p->outgroupIndex[genome] >= 0) {
        return p->weights[genome] * p->shares[(((int64_t) p->outgroupIndex[genome]) << p->outgroupNumber)
                | (p->nodeOutgroups[node1] & p->nodeOutgroups[node2])];
    }
    return p->weights[genome];
}

static double junction(MedianProblem *p, int64_t genome, int64_t term1, int64_t term2) {
    /*
     * What a genome scores for term2 coming after term1, with none of its nodes between.
     */
    if (p->endsAt != NULL) {
        bool stub1 = p->kinds[llabs(term1)] != CHAIN, stub2 = p->kinds[llabs(term2)] != CHAIN;
        // A node end beside a stub: an end of the order.  A chromosome of the genome ends there too?
        if (stub1 != stub2 && hasEnd(p, genome, stub1 ? term2 : -term1)) {
            return weightAt(p, genome, llabs(term1), llabs(term2))
                    * (p->endWeight + (adjacent(p, genome, -term1, term2) ? OWN_STUB_BONUS : 0.0));
        }
    }
    if (adjacent(p, genome, -term1, term2)) {
        return weightAt(p, genome, llabs(term1), llabs(term2));
    }
    if (p->near && nearlyAdjacent(p, genome, -term1, term2)) {
        return weightAt(p, genome, llabs(term1), llabs(term2)) * p->nearWeight;
    }
    return 0.0;
}

/*
 * Making the order, a node at a time
 */

/*
 * The most times to go through the nodes that have yet to be put in
 */
#define MAX_PASSES 50

typedef struct _Building {
    MedianProblem *p;
    int64_t *nextNode, *previousNode; // the order as a list of nodes; 0 for none
    int64_t *terms; // of each node in the order; 0 if not yet in it
    int64_t *nodeItemStarts, *nodeItems; // the items of each node, in the order they were added
    uint64_t *inOrder; // a bit for each item: its node is in the order
} Building;

static int64_t nearestItemInOrder(Building *b, int64_t item, int64_t step) {
    /*
     * The nearest item of the thread of an item, going by step, whose node is in the order; -1
     * if none.
     */
    MedianProblem *p = b->p;
    int64_t thread = p->items[item].thread;
    int64_t first = p->threadStarts[thread], last = p->threadStarts[thread + 1] - 1;
    int64_t i = item + step;
    while (i >= first && i <= last) {
        uint64_t word = b->inOrder[i >> 6];
        if (step > 0) {
            word >>= i & 63;
            if (word != 0) {
                i += __builtin_ctzll(word);
                return i <= last ? i : -1;
            }
            i = (i | 63) + 1;
        } else {
            word <<= 63 - (i & 63);
            if (word != 0) {
                i -= __builtin_clzll(word);
                return i >= first ? i : -1;
            }
            i = (i & ~((int64_t) 63)) - 1;
        }
    }
    return -1;
}

static void linkItem(Building *b, int64_t i) {
    /*
     * An item joins those of its thread whose nodes are in the order.
     */
    MedianProblem *p = b->p;
    Item *item = &p->items[i];
    item->previous = nearestItemInOrder(b, i, -1);
    item->next = nearestItemInOrder(b, i, 1);
    if (item->previous >= 0) {
        p->items[item->previous].next = i;
    }
    if (item->next >= 0) {
        p->items[item->next].previous = i;
    }
    b->inOrder[i >> 6] |= ((uint64_t) 1) << (i & 63);
}

static void unlinkItem(Building *b, int64_t i) {
    MedianProblem *p = b->p;
    Item *item = &p->items[i];
    if (item->previous >= 0) {
        p->items[item->previous].next = item->next;
    }
    if (item->next >= 0) {
        p->items[item->next].previous = item->previous;
    }
    item->previous = item->next = -1;
    b->inOrder[i >> 6] &= ~(((uint64_t) 1) << (i & 63));
}

static int64_t listScan(MedianProblem *p, int64_t *link, int64_t node, int64_t genome) {
    /*
     * The nearest node, from the given one along the links, that the genome has; 0 if none.
     */
    for (int64_t i = 0; node != 0 && i < MAX_SCAN; i++) {
        if (isPresent(p, genome, node)) {
            return node;
        }
        node = link[node];
    }
    return 0;
}

static double insertionGain(Building *b, int64_t previousNode, int64_t term) {
    /*
     * The change in score from putting the term after a node of the order.
     */
    MedianProblem *p = b->p;
    double gain = 0.0;
    for (int64_t i = p->nodeGenomeStarts[llabs(term)]; i < p->nodeGenomeStarts[llabs(term) + 1]; i++) {
        int64_t genome = p->nodeGenomes[i];
        int64_t before = listScan(p, b->previousNode, previousNode, genome);
        int64_t after = listScan(p, b->nextNode, b->nextNode[previousNode], genome);
        if (before != 0) {
            gain += junction(p, genome, b->terms[before], term);
        }
        if (after != 0) {
            gain += junction(p, genome, term, b->terms[after]);
        }
        if (before != 0 && after != 0) {
            gain -= junction(p, genome, b->terms[before], b->terms[after]);
        }
    }
    return gain;
}

static bool findPlace(Building *b, int64_t node, int64_t *bestPrevious, int64_t *bestTerm, double *bestGainOut, bool *tied) {
    /*
     * Where a node scores most, of the places beside the nodes that a genome has next to it
     * (among those in the order): the node of the order it would follow, its term, and what it
     * scores there.  Returns false if there are no such places.  Sets tied if another place
     * scores as much.
     */
    MedianProblem *p = b->p;
    double bestGain = 0.0;
    *bestPrevious = 0;
    *bestGainOut = 0.0;
    *tied = 0;
    for (int64_t j = b->nodeItemStarts[node]; j < b->nodeItemStarts[node + 1]; j++) {
        Item *item = &p->items[b->nodeItems[j]];
        int64_t k = item->leaving ? item->next : item->previous;
        if (k < 0 || p->items[k].leaving == item->leaving) {
            continue;
        }
        int64_t otherEnd = p->items[k].end, other = llabs(otherEnd);
        if (other == node) {
            continue;
        }
        assert(b->terms[other] != 0);
        int64_t previous, term;
        if (b->terms[other] == -otherEnd) { // The other node is passed out of by this end: the node follows it
            previous = other;
            term = item->end;
        } else { // The node comes before it
            previous = b->previousNode[other];
            term = -item->end;
        }
        if (previous == 0 || b->nextNode[previous] == 0) { // Can't be: a stub has only the end inside its interval
            continue;
        }
        if (previous == *bestPrevious && term == *bestTerm) {
            continue;
        }
        double gain = insertionGain(b, previous, term);
        if (*bestPrevious == 0 || gain > bestGain + 1e-9) { // Better
            *bestPrevious = previous;
            *bestTerm = term;
            bestGain = gain;
            *tied = 0;
        } else if (gain >= bestGain - 1e-9) { // As good, and somewhere else
            *tied = 1;
        }
    }
    *bestGainOut = bestGain;
    return *bestPrevious != 0;
}

typedef struct _SizedNode {
    int64_t size, node;
} SizedNode;

static int cmpSizedNodes(const void *a, const void *b) {
    const SizedNode *i = a, *j = b;
    // Largest first, and of equal sizes the lower numbered
    return i->size > j->size ? -1 : i->size < j->size ? 1 : i->node < j->node ? -1 : i->node > j->node ? 1 : 0;
}

static void buildOrder(MedianProblem *p) {
    Building building, *b = &building;
    int64_t n = p->nodeNumber;
    b->p = p;
    b->nextNode = st_calloc(n + 1, sizeof(int64_t));
    b->previousNode = st_calloc(n + 1, sizeof(int64_t));
    b->terms = st_calloc(n + 1, sizeof(int64_t));

    // The items of each node
    b->nodeItemStarts = st_calloc(n + 2, sizeof(int64_t));
    for (int64_t i = 0; i < p->itemNumber; i++) {
        b->nodeItemStarts[llabs(p->items[i].end) + 1]++;
    }
    for (int64_t i = 1; i <= n + 1; i++) {
        b->nodeItemStarts[i] += b->nodeItemStarts[i - 1];
    }
    b->nodeItems = st_malloc(sizeof(int64_t) * (p->itemNumber + 1));
    int64_t *filled = st_calloc(n + 1, sizeof(int64_t));
    for (int64_t i = 0; i < p->itemNumber; i++) {
        int64_t node = llabs(p->items[i].end);
        b->nodeItems[b->nodeItemStarts[node] + filled[node]++] = i;
    }
    free(filled);

    // The intervals, empty, and each thread cut down to the stubs it has
    for (int64_t i = 0; i < p->intervalNumber; i++) {
        int64_t first = p->intervals[2 * i], last = p->intervals[2 * i + 1];
        b->terms[llabs(first)] = first;
        b->terms[llabs(last)] = last;
        b->nextNode[llabs(first)] = llabs(last);
        b->previousNode[llabs(last)] = llabs(first);
    }
    b->inOrder = st_calloc(p->itemNumber / 64 + 1, sizeof(uint64_t));
    for (int64_t i = 0; i < p->itemNumber; i++) {
        p->items[i].previous = p->items[i].next = -1;
    }
    for (int64_t i = 0; i < p->itemNumber; i++) {
        if (p->kinds[llabs(p->items[i].end)] != CHAIN) {
            linkItem(b, i);
        }
    }

    // The other nodes, largest first (in turn if no sizes were given)
    int64_t pendingNumber = 0;
    SizedNode *pending = st_malloc(sizeof(SizedNode) * (n + 1));
    for (int64_t node = 1; node <= n; node++) {
        if (p->kinds[node] == CHAIN) {
            pending[pendingNumber].size = p->sizes[node];
            pending[pendingNumber++].node = node;
        }
    }
    qsort(pending, pendingNumber, sizeof(SizedNode), cmpSizedNodes);

    /*
     * Put the nodes into the order.  A node that would score as much in another place is left
     * for later, when the nodes put in since may tell the places apart.  When none can be put
     * in, the one that scores most is, in the first of its places; and the nodes are not gone
     * through for ever.
     */
    int64_t forced = 0;
    for (int64_t pass = 0; pendingNumber > 0; pass++) {
        int64_t left = 0, nextForced = 0;
        double nextForcedGain = 0.0;
        bool progress = 0;
        for (int64_t i = 0; i < pendingNumber; i++) {
            int64_t node = pending[i].node;

            // Into the threads
            for (int64_t j = b->nodeItemStarts[node]; j < b->nodeItemStarts[node + 1]; j++) {
                linkItem(b, b->nodeItems[j]);
            }

            int64_t previous, term;
            double gain;
            bool tied;
            bool found = findPlace(b, node, &previous, &term, &gain, &tied);
            if ((!found || tied) && node != forced && pass < MAX_PASSES) { // Not yet
                for (int64_t j = b->nodeItemStarts[node + 1] - 1; j >= b->nodeItemStarts[node]; j--) {
                    unlinkItem(b, b->nodeItems[j]);
                }
                if (nextForced == 0 || (found && gain > nextForcedGain)) {
                    nextForced = node;
                    nextForcedGain = found ? gain : -1.0;
                }
                pending[left++] = pending[i];
                continue;
            }
            if (!found) { // Nothing to go by
                previous = llabs(p->intervals[0]);
                term = node;
            }
            int64_t next = b->nextNode[previous];
            b->nextNode[previous] = node;
            b->previousNode[node] = previous;
            b->nextNode[node] = next;
            b->previousNode[next] = node;
            b->terms[node] = term;
            progress = 1;
        }
        pendingNumber = left;
        forced = progress ? 0 : nextForced;
    }
    free(pending);
    free(b->inOrder);

    // As an array
    int64_t position = 0;
    for (int64_t i = 0; i < p->intervalNumber; i++) {
        for (int64_t node = llabs(p->intervals[2 * i]); node != 0; node = b->nextNode[node]) {
            p->order[position] = b->terms[node];
            p->positions[node] = position++;
            p->intervalOf[node] = i;
        }
    }
    assert(position == n);

    free(b->nextNode);
    free(b->previousNode);
    free(b->terms);
    free(b->nodeItemStarts);
    free(b->nodeItems);
}

/*
 * Improving the order
 */

enum {
    REVERSE, MOVE
};

/*
 * A change to the order: the run of it from position i to j is turned around where it is, or
 * moved to in front of what is at position k (turned around on the way if invert).
 */
typedef struct _Change {
    int kind;
    int64_t i, j, k;
    bool invert;
} Change;

static int64_t changed(MedianProblem *p, const Change *c, int64_t position) {
    /*
     * The term at a position of the order once a change is made (NULL: as it is).
     */
    int64_t *o = p->order;
    if (c == NULL) {
        return o[position];
    }
    int64_t i = c->i, j = c->j, k = c->k, length = j - i + 1;
    if (c->kind == REVERSE) {
        return position < i || position > j ? o[position] : -o[i + j - position];
    }
    if (k < i) { // The run goes back
        if (position < k || position > j) {
            return o[position];
        }
        if (position < k + length) {
            return c->invert ? -o[j - (position - k)] : o[i + (position - k)];
        }
        return o[position - length];
    }
    assert(k > j + 1); // The run goes on
    if (position < i || position >= k) {
        return o[position];
    }
    if (position < k - length) {
        return o[position + length];
    }
    return c->invert ? -o[j - (position - (k - length))] : o[i + (position - (k - length))];
}

static int64_t scan(MedianProblem *p, const Change *c, int64_t position, int64_t step, int64_t genome) {
    /*
     * The nearest position, from the given one and going by step, of a node the genome has,
     * within the interval; -1 if none.
     */
    for (int64_t i = 0; i < MAX_SCAN && position >= 0 && position < p->nodeNumber; i++) {
        int64_t node = llabs(changed(p, c, position));
        if (isPresent(p, genome, node)) {
            return position;
        }
        if (p->kinds[node] == (step < 0 ? FIRST_STUB : LAST_STUB)) {
            return -1;
        }
        position += step;
    }
    return -1;
}

static double scoreAcross(MedianProblem *p, const Change *c, const int64_t *cuts, int64_t cutNumber) {
    /*
     * The score of everything that spans a cut of the order: a cut is given as the position
     * just after it.
     */
    double total = 0.0;
    for (int64_t genome = 0; genome < p->genomeNumber; genome++) {
        int64_t seen[3][2];
        int64_t seenNumber = 0;
        for (int64_t i = 0; i < cutNumber; i++) {
            int64_t before = scan(p, c, cuts[i] - 1, -1, genome);
            if (before < 0) {
                continue;
            }
            int64_t after = scan(p, c, cuts[i], 1, genome);
            if (after < 0) {
                continue;
            }
            bool repeat = 0;
            for (int64_t j = 0; j < seenNumber; j++) {
                repeat = repeat || (seen[j][0] == before && seen[j][1] == after);
            }
            if (!repeat) {
                seen[seenNumber][0] = before;
                seen[seenNumber++][1] = after;
                total += junction(p, genome, changed(p, c, before), changed(p, c, after));
            }
        }
    }
    return total;
}

static double changeGain(MedianProblem *p, const Change *c) {
    int64_t before[3], after[3], length = c->j - c->i + 1;
    int64_t cutNumber = 2;
    before[0] = after[0] = c->i;
    before[1] = after[1] = c->j + 1;
    if (c->kind == MOVE) {
        cutNumber = 3;
        before[2] = c->k;
        if (c->k < c->i) {
            after[0] = c->k;
            after[1] = c->k + length;
            after[2] = c->j + 1;
        } else {
            after[0] = c->i;
            after[1] = c->k - length;
            after[2] = c->k;
        }
    }
    return scoreAcross(p, c, after, cutNumber) - scoreAcross(p, NULL, before, cutNumber);
}

static int64_t makeChange(MedianProblem *p, const Change *c) {
    /*
     * Returns the number of terms rewritten.
     */
    int64_t *o = p->order;
    int64_t from = c->i, to = c->j;
    if (c->kind == MOVE) {
        from = c->k < c->i ? c->k : c->i;
        to = c->k < c->i ? c->j : c->k - 1;
        // The interval the run goes to is that of what it is put in front of
        int64_t interval = p->intervalOf[llabs(o[c->k])];
        for (int64_t i = c->i; i <= c->j; i++) {
            p->intervalOf[llabs(o[i])] = interval;
        }
    }
    int64_t length = to - from + 1;
    int64_t *terms = st_malloc(sizeof(int64_t) * length);
    for (int64_t i = 0; i < length; i++) {
        terms[i] = changed(p, c, from + i);
    }
    for (int64_t i = 0; i < length; i++) {
        o[from + i] = terms[i];
        p->positions[llabs(terms[i])] = from + i;
    }
    free(terms);
    return length;
}

static int64_t runEnd(MedianProblem *p, int64_t genome, int64_t position, int64_t step, int64_t stopNode) {
    /*
     * The far end of the run of the order, from a position and going by step, that the genome has
     * just so (with whatever it does not have in between).
     */
    for (int64_t i = 0; i < MAX_SCAN; i++) {
        int64_t next = scan(p, NULL, position + step, step, genome);
        if (next < 0) {
            break;
        }
        int64_t node = llabs(p->order[next]);
        if (p->kinds[node] != CHAIN || node == stopNode) {
            break;
        }
        if (!(step > 0 ? adjacent(p, genome, -p->order[position], p->order[next]) :
                adjacent(p, genome, -p->order[next], p->order[position]))) {
            break;
        }
        position = next;
    }
    return position;
}

static void consider(MedianProblem *p, const Change *c, Change *best, double *bestGain) {
    double gain = changeGain(p, c);
    if (gain > *bestGain) {
        *bestGain = gain;
        *best = *c;
    }
}

static void considerMoves(MedianProblem *p, int64_t fixedEnd, int64_t movedEnd, Change *best, double *bestGain) {
    /*
     * The changes that take the node of movedEnd over to the node of fixedEnd, so that the two
     * ends meet: the node alone, with the next few of the order beyond it, and with the run
     * that each genome has it in.
     */
    int64_t fixed = llabs(fixedEnd), moving = llabs(movedEnd);
    if (p->kinds[moving] != CHAIN) {
        return;
    }
    int64_t fixedPosition = p->positions[fixed], position = p->positions[moving];
    bool fixedFacesOn = p->order[fixedPosition] == -fixedEnd; // The fixed end is the one met last: what follows meets it
    bool movedFacesBack = p->order[position] == movedEnd; // The moved end is the one met first
    // What goes with the node lies beyond it, away from the end that is to meet the fixed one
    int64_t step = movedFacesBack ? 1 : -1;
    int64_t fars[MAX_RUN_LENGTH + 1], farNumber = 0;
    for (int64_t i = 0; i < MAX_RUN_LENGTH; i++) {
        int64_t node = llabs(p->order[position + step * i]);
        if (p->kinds[node] != CHAIN || node == fixed) {
            break;
        }
        fars[farNumber++] = position + step * i;
    }
    assert(farNumber > 0);
    Change c;
    c.kind = MOVE;
    c.k = fixedFacesOn ? fixedPosition + 1 : fixedPosition;
    // Coming after the fixed node the moved end must be met first, coming before it last
    c.invert = fixedFacesOn ? !movedFacesBack : movedFacesBack;
    for (int64_t i = 0; i < farNumber + p->genomeNumber; i++) {
        int64_t far;
        if (i < farNumber) {
            far = fars[i];
        } else {
            int64_t genome = i - farNumber;
            if (!isPresent(p, genome, moving)) {
                continue;
            }
            far = runEnd(p, genome, position, step, fixed);
            if (llabs(far - position) < farNumber) { // Tried already
                continue;
            }
        }
        c.i = far < position ? far : position;
        c.j = far > position ? far : position;
        if (c.k < c.i || c.k > c.j + 1) { // Not there already
            consider(p, &c, best, bestGain);
        }
    }
}

static bool orderHas(MedianProblem *p, int64_t itemIndex, int64_t otherIndex) {
    /*
     * True if the order has the end of one item next to the end of the other, as the genome of the
     * items reads it (with none of the genome's nodes between).
     */
    Item *item = &p->items[itemIndex];
    int64_t end1 = item->end, end2 = p->items[otherIndex].end;
    int64_t node1 = llabs(end1), node2 = llabs(end2);
    if (node1 == node2) {
        return 0;
    }
    int64_t position1 = p->positions[node1], position2 = p->positions[node2];
    bool facesOn1 = p->order[position1] == -end1, facesOn2 = p->order[position2] == -end2;
    if (facesOn1 == facesOn2) {
        return 0;
    }
    return (facesOn1 ? scan(p, NULL, position1 + 1, 1, item->genome) : scan(p, NULL, position1 - 1, -1, item->genome)) == position2;
}

static int64_t improve(MedianProblem *p, int64_t itemIndex, int64_t otherIndex) {
    /*
     * Tries to make the order agree with a genome where a sequence of it goes from one node to
     * another: from the end of one item to the end of the other.  Returns the number of terms
     * rewritten: zero if nothing was changed.
     */
    Item *item = &p->items[itemIndex];
    int64_t end1 = item->end, end2 = p->items[otherIndex].end;
    int64_t node1 = llabs(end1), node2 = llabs(end2);
    if (node1 == node2 || orderHas(p, itemIndex, otherIndex)) {
        return 0;
    }
    int64_t position1 = p->positions[node1], position2 = p->positions[node2];
    bool facesOn1 = p->order[position1] == -end1, facesOn2 = p->order[position2] == -end2;

    Change best;
    double bestGain = 1e-9;
    if (facesOn1 == facesOn2 && p->intervalOf[node1] == p->intervalOf[node2]) {
        // Turning around the run between them, with the further of the two (if they face on) or
        // the nearer (if back), brings the two ends together
        int64_t low = position1 < position2 ? position1 : position2;
        int64_t high = position1 < position2 ? position2 : position1;
        Change c;
        c.kind = REVERSE;
        c.i = facesOn1 ? low + 1 : low;
        c.j = facesOn1 ? high : high - 1;
        c.k = 0;
        c.invert = 0;
        if (p->kinds[llabs(p->order[c.i])] == CHAIN && p->kinds[llabs(p->order[c.j])] == CHAIN) { // As it will be
            consider(p, &c, &best, &bestGain);
        }
    }
    considerMoves(p, end1, end2, &best, &bestGain);
    considerMoves(p, end2, end1, &best, &bestGain);
    return bestGain > 1e-9 ? makeChange(p, &best) : 0;
}

static void improveOrder(MedianProblem *p) {
    /*
     * Each change made adds to the score, so this ends; and the work done is bounded as well,
     * as a change is not cheap when the order is very long.
     */
    int64_t work = 0, maxWork = 100000000 + 1000 * p->nodeNumber;
    for (int64_t round = 0; round < MAX_ROUNDS && work < maxWork; round++) {
        bool improved = 0;
        for (int64_t i = 0; i < p->itemNumber && work < maxWork; i++) {
            Item *item = &p->items[i];
            if (item->leaving && item->next >= 0 && !p->items[item->next].leaving) {
                int64_t rewritten = improve(p, i, item->next);
                /*
                 * And where it goes on to by way of small nodes, which the order may have elsewhere.  Only where
                 * the order does not have the sequence going straight on (the node it comes to next is then
                 * between the two); not to a node the genome has more than once, where copies do not count (the
                 * order has such a node wherever one of its copies is, and the sequence is followed past it); and
                 * until the order has the sequence going on to one of them.  Or every sequence would have
                 * MAX_NEAR_NODES changes scored at every node end, nearly all of them for nothing.
                 */
                if (p->near && !orderHas(p, i, item->next)) {
                    int64_t k = item->next, passed = 0;
                    for (int64_t steps = 0; steps < MAX_NEAR_NODES; steps++) {
                        k = passNode(p, k, &passed);
                        if (k < 0 || passed > p->nearSkip) {
                            break;
                        }
                        if (isCopied(p, item->genome, llabs(p->items[k].end))) {
                            continue;
                        }
                        rewritten += improve(p, i, k);
                        if (orderHas(p, i, k)) {
                            break;
                        }
                    }
                }
                work += rewritten;
                improved = improved || rewritten > 0;
            }
        }
        if (!improved) {
            break;
        }
    }
}

double medianProblem_score(MedianProblem *p, const int64_t *order) {
    assert(p->solved);
    double total = 0.0;
    for (int64_t genome = 0; genome < p->genomeNumber; genome++) {
        int64_t last = 0;
        for (int64_t i = 0; i < p->nodeNumber; i++) {
            int64_t term = order[i], node = llabs(term);
            if (p->kinds[node] == FIRST_STUB) {
                last = 0;
            }
            if (isPresent(p, genome, node)) {
                if (last != 0) {
                    total += junction(p, genome, last, term);
                }
                last = term;
            }
        }
    }
    return total;
}

/*
 * Small problems: the best order, by trying them all
 */

typedef struct _Search {
    MedianProblem *p;
    int64_t *terms, *best; // the order being made, and the best made
    double bestScore;
    int64_t *last; // for each genome, the last term of the interval being made that it has; 0 for none
    bool *used; // of each node
    int64_t chainsLeft;
    double *potential; // of each node, the most it can add to the score by coming next
    double left; // the potential of the nodes not yet in the order
    int64_t *undo, *carried; // for each position of the order, room for a number for each genome
} Search;

static double appendTerm(Search *search, int64_t term, int64_t *undo) {
    /*
     * Returns what the term adds to the score, coming next; undo gets what was last for each
     * of the genomes that have its node.
     */
    MedianProblem *p = search->p;
    int64_t node = llabs(term);
    double added = 0.0;
    for (int64_t i = p->nodeGenomeStarts[node]; i < p->nodeGenomeStarts[node + 1]; i++) {
        int64_t genome = p->nodeGenomes[i];
        *(undo++) = search->last[genome];
        if (search->last[genome] != 0) {
            added += junction(p, genome, search->last[genome], term);
        }
        search->last[genome] = term;
    }
    search->left -= search->potential[node];
    return added;
}

static void removeTerm(Search *search, int64_t term, const int64_t *undo) {
    MedianProblem *p = search->p;
    int64_t node = llabs(term);
    for (int64_t i = p->nodeGenomeStarts[node]; i < p->nodeGenomeStarts[node + 1]; i++) {
        search->last[p->nodeGenomes[i]] = *(undo++);
    }
    search->left += search->potential[node];
}

static void search(Search *s, int64_t interval, int64_t position, double score) {
    /*
     * Tries everything that can come next in an interval: any of the nodes not yet in the
     * order, either way round, or the end of the interval (and the start of the next).  Not
     * gone into when nothing that could come next would make an order better than the best.
     */
    MedianProblem *p = s->p;
    if (score + s->left <= s->bestScore + 1e-9) {
        return;
    }
    int64_t *undo = s->undo + position * (p->genomeNumber + 1);
    if (interval + 1 < p->intervalNumber || s->chainsLeft == 0) {
        int64_t last = p->intervals[2 * interval + 1];
        double closed = score + appendTerm(s, last, undo);
        s->terms[position] = last;
        if (interval + 1 == p->intervalNumber) {
            if (closed > s->bestScore + 1e-9) {
                s->bestScore = closed;
                memcpy(s->best, s->terms, sizeof(int64_t) * p->nodeNumber);
            }
        } else {
            // Nothing carries over from one interval to the next
            int64_t *carried = s->carried + position * (p->genomeNumber + 1);
            memcpy(carried, s->last, sizeof(int64_t) * p->genomeNumber);
            memset(s->last, 0, sizeof(int64_t) * p->genomeNumber);
            int64_t first = p->intervals[2 * (interval + 1)];
            s->terms[position + 1] = first;
            int64_t *undoFirst = s->undo + (position + 1) * (p->genomeNumber + 1);
            double added = appendTerm(s, first, undoFirst);
            search(s, interval + 1, position + 2, closed + added);
            removeTerm(s, first, undoFirst);
            memcpy(s->last, carried, sizeof(int64_t) * p->genomeNumber);
        }
        removeTerm(s, last, undo);
    }
    for (int64_t node = 1; node <= p->nodeNumber; node++) {
        if (p->kinds[node] == CHAIN && !s->used[node]) {
            s->used[node] = 1;
            s->chainsLeft--;
            for (int64_t term = node; term != 0; term = term == node ? -node : 0) {
                s->terms[position] = term;
                double added = appendTerm(s, term, undo);
                search(s, interval, position + 1, score + added);
                removeTerm(s, term, undo);
            }
            s->chainsLeft++;
            s->used[node] = 0;
        }
    }
}

static void setOrder(MedianProblem *p, const int64_t *order) {
    int64_t interval = -1;
    for (int64_t i = 0; i < p->nodeNumber; i++) {
        int64_t node = llabs(order[i]);
        interval += p->kinds[node] == FIRST_STUB;
        p->order[i] = order[i];
        p->positions[node] = i;
        p->intervalOf[node] = interval;
    }
}

static void searchOrders(MedianProblem *p) {
    /*
     * Replaces the order with the best there is, if it is not that already: of orders that score
     * the same, the one there already is kept.
     */
    Search s;
    int64_t n = p->nodeNumber;
    s.p = p;
    s.terms = st_calloc(n + 1, sizeof(int64_t));
    s.best = st_calloc(n + 1, sizeof(int64_t));
    memcpy(s.best, p->order, sizeof(int64_t) * n);
    s.bestScore = medianProblem_score(p, p->order);
    s.last = st_calloc(p->genomeNumber + 1, sizeof(int64_t));
    s.used = st_calloc(n + 1, sizeof(bool));
    s.undo = st_malloc(sizeof(int64_t) * (n + 2) * (p->genomeNumber + 1));
    s.carried = st_malloc(sizeof(int64_t) * (n + 2) * (p->genomeNumber + 1));
    s.chainsLeft = 0;

    /*
     * A node adds to the score, coming next, no more than the weight of each genome that goes
     * on from it to another node.
     */
    s.potential = st_calloc(n + 1, sizeof(double));
    bool *goesOn = st_calloc(p->genomeNumber + 1, sizeof(bool));
    for (int64_t node = 1; node <= n; node++) {
        s.chainsLeft += p->kinds[node] == CHAIN;
        if (p->kinds[node] == FIRST_STUB) { // Nothing comes before it
            continue;
        }
        for (int64_t end = -node; end <= node; end += 2 * node) {
            for (int64_t j = p->endItemStarts[end + n]; j < p->endItemStarts[end + n + 1]; j++) {
                Item *item = &p->items[p->endItems[j]];
                int64_t k = item->leaving ? item->next : item->previous;
                if (k >= 0 && p->items[k].leaving != item->leaving) {
                    goesOn[item->genome] = 1;
                }
            }
        }
        for (int64_t genome = 0; genome < p->genomeNumber; genome++) {
            if (goesOn[genome]) {
                s.potential[node] += p->weights[genome];
                goesOn[genome] = 0;
            } else if (p->endsAt != NULL && (p->kinds[node] == CHAIN ? hasEnd(p, genome, node) || hasEnd(p, genome, -node) : p->hasEnds[genome])) {
                // Or its chromosome end: the node's, beside the stub before it, or whichever a last stub comes beside
                s.potential[node] += p->weights[genome] * (p->endWeight + OWN_STUB_BONUS);
            }
        }
    }
    free(goesOn);
    s.left = 0.0;
    for (int64_t node = 1; node <= n; node++) {
        s.left += s.potential[node];
    }

    s.terms[0] = p->intervals[0];
    double added = appendTerm(&s, p->intervals[0], s.undo);
    search(&s, 0, 1, added);
    setOrder(p, s.best);
    free(s.terms);
    free(s.best);
    free(s.last);
    free(s.used);
    free(s.undo);
    free(s.carried);
    free(s.potential);
}

static bool fewOrders(int64_t chainNumber, int64_t intervalNumber, int64_t limit) {
    /*
     * True if the nodes can be ordered in no more than limit ways: any order of them, each
     * either way round, shared out in order among the intervals.
     */
    double orders = 1.0;
    for (int64_t i = 1; i <= chainNumber && orders <= limit; i++) {
        orders *= 2 * i;
    }
    for (int64_t i = 1; i < intervalNumber && orders <= limit; i++) {
        orders *= (double) (chainNumber + i) / i;
    }
    return orders <= limit;
}

static int cmpGenomesByWeight(const void *a, const void *b) {
    const SizedNode *i = a, *j = b; // The weight as a size, the genome as a node
    return cmpSizedNodes(i, j);
}

void medianProblem_solve(MedianProblem *p) {
    assert(!p->solved);
    int64_t n = p->nodeNumber;

    p->kinds = st_calloc(n + 1, sizeof(char));
    for (int64_t i = 0; i < p->intervalNumber; i++) {
        assert(p->kinds[llabs(p->intervals[2 * i])] == CHAIN && p->kinds[llabs(p->intervals[2 * i + 1])] == CHAIN);
        p->kinds[llabs(p->intervals[2 * i])] = FIRST_STUB;
        p->kinds[llabs(p->intervals[2 * i + 1])] = LAST_STUB;
    }
    int64_t chainNumber = n - 2 * p->intervalNumber;

    // The items on each end, and the nodes each genome has
    p->endItemStarts = st_calloc(2 * n + 3, sizeof(int64_t));
    for (int64_t i = 0; i < p->itemNumber; i++) {
        p->endItemStarts[p->items[i].end + n + 1]++;
    }
    for (int64_t i = 1; i <= 2 * n + 2; i++) {
        p->endItemStarts[i] += p->endItemStarts[i - 1];
    }
    p->endItems = st_malloc(sizeof(int64_t) * (p->itemNumber + 1));
    int64_t *filled = st_calloc(2 * n + 2, sizeof(int64_t));
    p->present = st_calloc((p->genomeNumber * (n + 1)) / 64 + 1, sizeof(uint64_t));
    for (int64_t i = 0; i < p->itemNumber; i++) {
        Item *item = &p->items[i];
        int64_t j = item->end + n;
        p->endItems[p->endItemStarts[j] + filled[j]++] = i;
        int64_t k = item->genome * (n + 1) + llabs(item->end);
        p->present[k >> 6] |= ((uint64_t) 1) << (k & 63);
    }
    free(filled);

    // Outgroups that share one vote: which of them has each node, and the share of each among any set of them
    int64_t outgroupNumber = 0;
    for (int64_t genome = 0; genome < p->genomeNumber; genome++) {
        outgroupNumber += p->outgroups[genome];
    }
    if (outgroupNumber >= 2 && outgroupNumber <= MAX_SHARING_OUTGROUPS) {
        p->outgroupNumber = outgroupNumber;
        p->outgroupIndex = st_malloc(sizeof(int32_t) * p->genomeNumber);
        double outgroupWeights[MAX_SHARING_OUTGROUPS];
        for (int64_t genome = 0, index = 0; genome < p->genomeNumber; genome++) {
            p->outgroupIndex[genome] = p->outgroups[genome] ? index : -1;
            if (p->outgroups[genome]) {
                outgroupWeights[index++] = p->weights[genome];
            }
        }
        p->nodeOutgroups = st_calloc(n + 1, sizeof(uint16_t));
        for (int64_t i = 0; i < p->itemNumber; i++) {
            if (p->outgroupIndex[p->items[i].genome] >= 0) {
                p->nodeOutgroups[llabs(p->items[i].end)] |= (uint16_t) (1 << p->outgroupIndex[p->items[i].genome]);
            }
        }
        for (int64_t node = 1; node <= n; node++) {
            if (p->kinds[node] != CHAIN) { // Beside a stub, the outgroups that have the node it is beside
                p->nodeOutgroups[node] = (uint16_t) ((1 << outgroupNumber) - 1);
            }
        }
        p->shares = st_malloc(sizeof(double) * (outgroupNumber << outgroupNumber));
        for (int64_t set = 0; set < (1 << outgroupNumber); set++) {
            double total = 0.0;
            for (int64_t index = 0; index < outgroupNumber; index++) {
                total += (set >> index) & 1 ? outgroupWeights[index] : 0.0;
            }
            for (int64_t index = 0; index < outgroupNumber; index++) {
                p->shares[(index << outgroupNumber) | set] = ((set >> index) & 1) && total > 0.0 ? outgroupWeights[index] / total : 1.0;
            }
        }
    }

    // The nodes each genome passes more than once: more than the two items of one passage
    if (p->near && p->nearCopies) {
        uint8_t *itemCounts = st_calloc(p->genomeNumber * (n + 1) + 1, sizeof(uint8_t));
        p->copied = st_calloc((p->genomeNumber * (n + 1)) / 64 + 1, sizeof(uint64_t));
        for (int64_t i = 0; i < p->itemNumber; i++) {
            int64_t k = p->items[i].genome * (n + 1) + llabs(p->items[i].end);
            if (itemCounts[k] < 3 && ++itemCounts[k] == 3) {
                p->copied[k >> 6] |= ((uint64_t) 1) << (k & 63);
            }
        }
        free(itemCounts);
    }

    // Chromosome ends: every genome is then taken to have every stub, so that an end of the order is one for each
    if (p->endWeight > 0.0 && p->endNumber > 0) {
        p->endsAt = st_calloc((p->genomeNumber * (2 * n + 1)) / 64 + 1, sizeof(uint64_t));
        p->hasEnds = st_calloc(p->genomeNumber + 1, sizeof(bool));
        bool any = 0;
        for (int64_t i = 0; i < p->endNumber; i++) {
            int64_t genome = p->endList[2 * i], end = p->endList[2 * i + 1];
            if (p->kinds[llabs(end)] == CHAIN) {
                int64_t k = genome * (2 * n + 1) + end + n;
                p->endsAt[k >> 6] |= ((uint64_t) 1) << (k & 63);
                p->hasEnds[genome] = 1;
                any = 1;
                if (p->near) {
                    /*
                     * And the node ends the chromosome comes to next, by way of chains that near adjacencies
                     * pass over: from each place a sequence of the genome starts or stops at this end (nothing
                     * beyond it but a stub).  The items are still linked as their sequences go.
                     */
                    for (int64_t j = p->endItemStarts[end + n]; j < p->endItemStarts[end + n + 1]; j++) {
                        Item *item = &p->items[p->endItems[j]];
                        int64_t beyond = item->leaving ? item->next : item->previous;
                        if (item->genome != genome || (beyond >= 0 && p->kinds[llabs(p->items[beyond].end)] == CHAIN)) {
                            continue;
                        }
                        int64_t l = p->endItems[j], passed = 0;
                        for (int64_t steps = 0; steps < MAX_NEAR_NODES && (l = passNode(p, l, &passed)) >= 0
                                && passed <= p->nearSkip; steps++) {
                            int64_t m = genome * (2 * n + 1) + p->items[l].end + n;
                            p->endsAt[m >> 6] |= ((uint64_t) 1) << (m & 63);
                        }
                    }
                }
            }
        }
        if (!any) {
            free(p->endsAt);
            p->endsAt = NULL;
        } else {
            for (int64_t node = 1; node <= n; node++) {
                if (p->kinds[node] != CHAIN) {
                    for (int64_t genome = 0; genome < p->genomeNumber; genome++) {
                        int64_t k = genome * (n + 1) + node;
                        p->present[k >> 6] |= ((uint64_t) 1) << (k & 63);
                    }
                }
            }
        }
    }

    // The genomes that have each node
    p->nodeGenomeStarts = st_calloc(n + 2, sizeof(int64_t));
    for (int64_t pass = 0; pass < 2; pass++) {
        int64_t total = 0;
        for (int64_t node = 1; node <= n; node++) {
            p->nodeGenomeStarts[node] = total;
            for (int64_t genome = 0; genome < p->genomeNumber; genome++) {
                if (isPresent(p, genome, node)) {
                    if (pass == 1) {
                        p->nodeGenomes[total] = genome;
                    }
                    total++;
                }
            }
        }
        p->nodeGenomeStarts[n + 1] = total;
        if (pass == 0) {
            p->nodeGenomes = st_malloc(sizeof(int64_t) * (total + 1));
        }
    }

    p->order = st_calloc(n + 1, sizeof(int64_t));
    p->positions = st_calloc(n + 1, sizeof(int64_t));
    p->intervalOf = st_calloc(n + 1, sizeof(int64_t));
    p->solved = 1;
    if (n == 0) {
        return;
    }
    assert(p->intervalNumber > 0 && chainNumber >= 0);

    if (fewOrders(chainNumber, p->intervalNumber, p->exactLimit)) {
        buildOrder(p);
        improveOrder(p);
        searchOrders(p);
        p->score = medianProblem_score(p, p->order);
        return;
    }

    /*
     * The order is made and improved more than once: with the genomes as they are, and then
     * with each of the weightiest of them followed wherever it has anything to say while the
     * order is made, as the best order may be nearer one genome than any other and far from
     * the order first made.  The best of them is kept.
     */
    SizedNode *genomes = st_malloc(sizeof(SizedNode) * (p->genomeNumber + 1));
    for (int64_t genome = 0; genome < p->genomeNumber; genome++) {
        genomes[genome].size = (int64_t) (p->weights[genome] * 1e9);
        genomes[genome].node = genome;
    }
    qsort(genomes, p->genomeNumber, sizeof(SizedNode), cmpGenomesByWeight);
    int64_t *bestOrder = st_malloc(sizeof(int64_t) * (n + 1));
    double bestScore = -1.0;
    for (int64_t start = 0; start <= p->genomeNumber && start <= MAX_GENOMES_FOLLOWED; start++) {
        if (start > 0) {
            p->weights[genomes[start - 1].node] *= 1e6;
        }
        buildOrder(p);
        if (start > 0) {
            p->weights[genomes[start - 1].node] /= 1e6;
        }
        improveOrder(p);
        double score = medianProblem_score(p, p->order);
        if (score > bestScore + 1e-9) {
            bestScore = score;
            memcpy(bestOrder, p->order, sizeof(int64_t) * n);
        }
    }
    setOrder(p, bestOrder);
    free(bestOrder);
    free(genomes);
    p->score = medianProblem_score(p, p->order);
}
