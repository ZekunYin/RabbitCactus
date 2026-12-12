/*
 * Copyright (C) 2009-2011 by Benedict Paten (benedictpaten@gmail.com)
 *
 * Released under the MIT license, see LICENSE.txt
 */

#ifndef TRAVERSE_FLOWERS_H_
#define TRAVERSE_FLOWERS_H_

#include "sonLib.h"
#include "cactus.h"

/*
 * Used in bar recursion to recursively find all alignment subproblems
 * in the hierarchy for bar to complete.
 */
void extendFlowers(Flower *flower, stList *extendedFlowers, int64_t minFlowerSize);

/*
 * Parallel deterministic replacement for extendFlowers + compute_flower_length_hash + sort.
 */
stList *extendFlowersAndSortParallel(Flower *flower, int64_t minFlowerSize);

/*
 * Get all the child flowers of a given flower, putting them in children.
 */
void getChildFlowers(Flower *flower, stList *children);

/*
 * Returns a list of lists of the flowers, where the flowers in layer i are the children of those
 * in layer i-1 and the parents of those in layer i+1.
 */
stList *getFlowerHierarchyInLayers(Flower *rootFlower);

/*
 * Parallel deterministic sort of a flower layer in descending order of flower_getCapNumber
 * with ascending flower_getName tie-breaking (identical to flower_sizeCmpFn).
 */
void sortFlowerLayerByCapSizeParallel(stList *flowerLayer);

#endif /* TRAVERSE_FLOWERS_H_ */

