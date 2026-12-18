/*
 * Copyright (C) 2009-2011 by Benedict Paten (benedictpaten@gmail.com)
 *
 * Released under the MIT license, see LICENSE.txt
 */

/*
 * reference.h
 *
 *  Created on: 1 Apr 2010
 *      Author: benedictpaten
 *
 * Algorithms for building references for the cactus structure.
 */

#ifndef REFERENCE_H_
#define REFERENCE_H_

#include "cactus.h"
#include "stMatchingAlgorithms.h"

extern const char *REFERENCE_BUILDING_EXCEPTION;

/*
 * Overall coordination function.  Called on each layer of the flower hierarchy in turn, from the top, with the same
 * knownCanBreak, a hash (stHash_construct()) that keeps which flowers can break adjacencies, so that a flower takes
 * its parent's answer rather than working out every ancestor's again.  NULL works too, without that.
 */
void cactus_make_reference(stList *flowers, char *referenceEventString, CactusDisk *cactusDisk, CactusParams *params,
                           stHash *knownCanBreak);

/*
 * Construct a reference for the flower, top down.
 */
void buildReferenceTopDown(Flower *flower, const char *referenceEventHeader,
        int64_t permutations,
        stList *(*matchingAlgorithm)(stList *edges, int64_t nodeNumber),
        double (*temperature)(double),
        double theta,
        double phi,
        int64_t maxWalkForCalculatingZ, bool ignoreUnalignedGaps,
        double wiggle, int64_t numberOfNsForScaffoldGap,
        int64_t minNumberOfSequencesToSupportAdjacency, bool makeScaffolds);

double *calculateZ(Flower *flower, stHash *endsToNodes, double theta);

/*
 * Weights events by how informative they are for inferring the
 * reference event. Accounts for both distance and the sharing of
 * branches. Returns a hash of chosen events to weights.
 */
stHash *getEventWeighting(Event *referenceEvent, double phi,
                          stSet *chosenEvents);

/*
 * Get the reference sequences, dumping them to the given file handle.
 */
void getReferenceSequences(FILE *fileHandle, Flower *flower, char *referenceEventString);

#endif /* REFERENCE_H_ */
