#ifndef RC_ENGINE_TREE_PLANNER_H_
#define RC_ENGINE_TREE_PLANNER_H_

#include "rc_xml_config.h"

#include <cstdint>
#include <optional>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

namespace rc_engine {

struct PhyloTree {
    struct Node {
        int         id = -1;
        int         parent = -1;
        std::string name;
        std::optional<double> weightToParent;
        std::vector<int> children;
        bool        alive = true;
    };

    int rootId = -1;
    std::vector<Node> nodes;
    std::unordered_map<std::string, int> nameToId;

    bool isLeaf(int id) const { return nodes[id].children.empty(); }
    int getNodeId(const std::string &name) const;
    bool hasNode(const std::string &name) const { return nameToId.find(name) != nameToId.end(); }

    std::vector<int> breadthFirstTraversal(int startNode = -1) const;
    std::vector<int> postOrderTraversal(int startNode = -1) const;
    std::vector<int> preOrderTraversal(int startNode = -1) const;
    std::vector<int> getLeaves(int startNode = -1) const;

    void rebuildNameMap();
    void nameUnlabeledInternalNodes(const std::string &prefix = "Anc", int startIdx = 0);
    void fillDefaultBranchLengths(double defaultLen);
    void checkValidProgressiveTree() const;

    std::string toNewick() const;
    static PhyloTree parseNewick(const std::string &newickStr, bool addImpliedRoots = true);
};

struct AncestorSubproblem {
    std::string eventName;
    int         bfsRank = 0;
    int         postOrderRank = 0;

    std::vector<std::string> ingroups;    /* Immediate children in left-to-right order */
    std::vector<std::string> outgroups;   /* Sorted by distance in scaled spanningTree */

    /* Pairwise distances in `scaledSpanningTree`:
     *   ingroupPairs: (ingroup_i, ingroup_j, dist) for i < j
     *   ingroupToOutgroupDist[ingroup][outgroup_k] = dist(ingroup, outgroup_k) */
    struct PairTaskSpec {
        std::string eventA;
        std::string eventB;
        double      distance = 0.0;
    };
    std::vector<PairTaskSpec> ingroupPairs;
    std::unordered_map<std::string, std::vector<PairTaskSpec>> ingroupOutgroupChains;

    double      ingroupMaxTwoBranchDivergence = 0.0; /* Sum of 2 longest child branches in scaledSpanningTree */
    std::string scaledSpanningNewick;                /* Passed to cactus_consolidated --seqFile */
    std::string unscaledHalSubtreeNewick;            /* Passed to halAppendCactusSubtree */
};

struct ProgressivePlan {
    PhyloTree origTree;              /* Unscaled named tree (used for HAL export) */
    PhyloTree reconstructionTree;    /* Scaled by branchScale only (for <reference reconstructionTree>) */
    PhyloTree scaledTree;            /* Scaled by branchScale + upweightAncestorDistances */

    std::string rootEvent;
    std::unordered_map<std::string, std::string> inputSeqMap; /* event -> local path */
    std::unordered_set<std::string> requiredEvents;           /* Leaf/input events needed for rootEvent */
    std::unordered_map<std::string, std::vector<std::string>> outgroupMap;

    std::vector<AncestorSubproblem> subproblemsPostOrder; /* Dependency order */
    std::vector<size_t>             bfsOrderIndices;      /* Indices into subproblemsPostOrder in BFS order from rootEvent */
};

ProgressivePlan buildProgressivePlan(const std::string &seqFilePath,
                                     CactusConfig &config,
                                     const std::string &overrideRoot = "",
                                     double branchScale = 1.0,
                                     const std::string &chromInfoPath = "");

/* Python-exact shortest round-trip float formatter (e.g. 0.05 -> "0.05", 1.0 -> "1.0") */
std::string formatPythonFloat(double v);

} // namespace rc_engine

#endif /* RC_ENGINE_TREE_PLANNER_H_ */
