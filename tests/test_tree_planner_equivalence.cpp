#include "rc_tree_planner.h"
#include "rc_xml_config.h"

#include <algorithm>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <queue>
#include <random>
#include <set>
#include <sstream>
#include <stdexcept>
#include <sys/resource.h>
#include <unistd.h>

namespace fs = std::filesystem;

/* ============================================================================
 * Verbatim Legacy O(N^3) Reference Implementation (from tag v7 / HEAD~0 pre-upgrade)
 * Used ONLY as the Mode 1A bit-exact oracle to prove 0-ULP equivalence!
 * ============================================================================ */
namespace rc_legacy_oracle {

using rc_engine::AncestorSubproblem;
using rc_engine::CactusConfig;
using rc_engine::PhyloTree;
using rc_engine::ProgressivePlan;
using rc_engine::XmlNode;

struct LegacyTreeMetrics {
    int n = 0;
    std::vector<std::vector<double>> dist;
    std::vector<std::vector<int>>    hops;
    std::vector<std::vector<int>>    lca;
    std::vector<int>                 depth;

    explicit LegacyTreeMetrics(const PhyloTree &t) : n(static_cast<int>(t.nodes.size())) {
        dist.assign(n, std::vector<double>(n, std::numeric_limits<double>::infinity()));
        hops.assign(n, std::vector<int>(n, 1000000));
        lca.assign(n, std::vector<int>(n, -1));
        depth.assign(n, 0);

        std::vector<double> rootDist(n, 0.0);
        std::vector<std::vector<int>> anc(n);
        for (int u : t.breadthFirstTraversal()) {
            if (t.nodes[u].parent >= 0) {
                int p = t.nodes[u].parent;
                depth[u]    = depth[p] + 1;
                rootDist[u] = rootDist[p] + t.nodes[u].weightToParent.value_or(0.0);
                anc[u]      = anc[p];
            }
            anc[u].push_back(u);
        }

        auto allNodes = t.breadthFirstTraversal();
        for (int u : allNodes) {
            for (int v : allNodes) {
                size_t k = 0;
                size_t lim = std::min(anc[u].size(), anc[v].size());
                while (k < lim && anc[u][k] == anc[v][k]) ++k;
                int w = anc[u][k - 1];
                lca[u][v]  = w;
                dist[u][v] = (rootDist[u] - rootDist[w]) + (rootDist[v] - rootDist[w]);
                hops[u][v] = (depth[u] - depth[w]) + (depth[v] - depth[w]);
            }
        }
    }

    bool onSamePath(int u, int v) const {
        return lca[u][v] == u || lca[u][v] == v;
    }

    std::vector<std::pair<int, int>> getUndirectedPathEdges(const PhyloTree &t, int u, int v) const {
        int w = lca[u][v];
        std::vector<int> leftPath, rightPath;
        for (int x = u; x != w; x = t.nodes[x].parent) leftPath.push_back(x);
        leftPath.push_back(w);
        for (int x = v; x != w; x = t.nodes[x].parent) rightPath.push_back(x);
        std::reverse(rightPath.begin(), rightPath.end());
        leftPath.insert(leftPath.end(), rightPath.begin(), rightPath.end());

        std::vector<std::pair<int, int>> edges;
        for (size_t i = 0; i + 1 < leftPath.size(); ++i) {
            int a = std::min(leftPath[i], leftPath[i + 1]);
            int b = std::max(leftPath[i], leftPath[i + 1]);
            edges.emplace_back(a, b);
        }
        return edges;
    }
};

static bool isDagWithExtraEdges(int numNodes, const std::vector<std::vector<int>> &adj) {
    std::vector<int> state(numNodes, 0);
    auto dfs = [&](auto &self, int u) -> bool {
        state[u] = 1;
        for (int v : adj[u]) {
            if (state[v] == 1) return false;
            if (state[v] == 0 && !self(self, v)) return false;
        }
        state[u] = 2;
        return true;
    };
    for (int i = 0; i < numNodes; ++i) {
        if (state[i] == 0 && !dfs(dfs, i)) return false;
    }
    return true;
}

class LegacyGreedyOutgroup {
public:
    LegacyGreedyOutgroup(const PhyloTree &tree, int subRootId, const std::string &chromInfoPath)
        : t_(tree), metrics_(tree), n_(static_cast<int>(tree.nodes.size())) {
        dagAdj_.resize(n_);
        for (int u : t_.breadthFirstTraversal()) {
            for (int c : t_.nodes[u].children) dagAdj_[u].push_back(c);
        }
        if (subRootId >= 0 && subRootId != t_.rootId) {
            std::unordered_set<int> good;
            for (int x : t_.postOrderTraversal(subRootId)) good.insert(x);
            for (int x : t_.postOrderTraversal()) {
                if (!t_.isLeaf(x) && good.find(x) == good.end()) invalidSet_.insert(x);
            }
        }
        if (!chromInfoPath.empty()) loadChromInfo(chromInfoPath);
    }

    void greedy(std::optional<int> threshold,
                const std::unordered_set<std::string> *candidateSet,
                double candidateChildFrac,
                int maxNumOutgroups,
                int extraChromOutgroups,
                double overlapPenalty,
                double cladeDiscount) {
        (void)extraChromOutgroups;
        std::vector<int> htable(n_, 0);
        auto computeH = [&](auto &self, int u, std::vector<bool> &vis) -> void {
            vis[u] = true;
            int mx = -1;
            for (int c : dagAdj_[u]) {
                if (!vis[c]) self(self, c, vis);
                if (htable[c] > mx) mx = htable[c];
            }
            htable[u] = (dagAdj_[u].empty()) ? 0 : (mx + 1);
        };
        {
            std::vector<bool> vis(n_, false);
            computeH(computeH, t_.rootId, vis);
        }

        const double cladeFactor = (cladeDiscount > 0.0) ? (1.0 - std::min(cladeDiscount, 0.9999)) : 1.0;
        auto cladeScale = [&](int source, int sink) -> double {
            if (cladeDiscount <= 0.0) return 1.0;
            int w = metrics_.lca[source][sink];
            if (w < 0 || w == source) return 1.0;
            int tier = metrics_.hops[source][w];
            if (tier <= 1) return 1.0;
            return 1.0 / std::pow(cladeFactor, tier - 1);
        };

        auto inCandidateSet = [&](int node) -> bool {
            if (!candidateSet || candidateSet->empty()) return true;
            const std::string &nm = t_.nodes[node].name;
            if (candidateSet->count(nm)) return true;
            auto leaves = t_.getLeaves(node);
            if (leaves.empty()) return false;
            int hit = 0;
            for (int lf : leaves) {
                if (candidateSet->count(t_.nodes[lf].name)) ++hit;
            }
            return (static_cast<double>(hit) / static_cast<double>(leaves.size())) >= candidateChildFrac;
        };

        std::vector<std::set<std::string>> nodeChroms(n_);
        bool anyChroms = !chromMap_.empty();
        if (anyChroms) {
            for (const auto &kv : chromMap_) {
                int id = t_.getNodeId(kv.first);
                nodeChroms[id].insert(kv.second.begin(), kv.second.end());
            }
            for (int u : t_.postOrderTraversal()) {
                if (t_.nodes[u].parent >= 0 && !nodeChroms[u].empty()) {
                    int p = t_.nodes[u].parent;
                    nodeChroms[p].insert(nodeChroms[u].begin(), nodeChroms[u].end());
                }
            }
        }

        auto checkChromSatisfied = [&](int nodeId) -> bool {
            if (nodeChroms[nodeId].empty()) return true;
            std::set<std::string> cov;
            auto it = ogMap_.find(t_.nodes[nodeId].name);
            if (it != ogMap_.end()) {
                for (const auto &pr : it->second) {
                    int ogId = t_.getNodeId(pr.first);
                    cov.insert(nodeChroms[ogId].begin(), nodeChroms[ogId].end());
                }
            }
            return std::includes(cov.begin(), cov.end(),
                                 nodeChroms[nodeId].begin(), nodeChroms[nodeId].end());
        };

        std::vector<bool> sourceSatisfied(n_, true);
        for (int u : t_.postOrderTraversal()) {
            if (!nodeChroms[u].empty() && !t_.isLeaf(u)) sourceSatisfied[u] = false;
        }

        struct CandPair { double dist; int source; int sink; };
        std::vector<CandPair> globalPairs;
        for (int s = 0; s < n_; ++s) {
            if (!t_.nodes[s].alive || s == t_.rootId) continue;
            for (int k = 0; k < n_; ++k) {
                if (!t_.nodes[k].alive || k == t_.rootId) continue;
                globalPairs.push_back({metrics_.dist[s][k], s, k});
            }
        }
        std::stable_sort(globalPairs.begin(), globalPairs.end(), [&](const CandPair &a, const CandPair &b) {
            return (a.dist * cladeScale(a.source, a.sink)) < (b.dist * cladeScale(b.source, b.sink));
        });

        std::vector<std::vector<CandPair>> pairsBySource(n_);
        for (const auto &cp : globalPairs) pairsBySource[cp.source].push_back(cp);

        std::unordered_set<int> finished;
        std::vector<std::map<std::pair<int, int>, double>> edgeScales(n_);

        auto getAdjustedDist = [&](int source, int sink) -> double {
            double base = 0.0;
            if (edgeScales[source].empty()) {
                base = metrics_.dist[source][sink];
            } else {
                for (auto [a, b] : metrics_.getUndirectedPathEdges(t_, source, sink)) {
                    int child = (t_.nodes[a].parent == b) ? a : b;
                    double w = t_.nodes[child].weightToParent.value_or(0.0);
                    auto itS = edgeScales[source].find({a, b});
                    double sc = (itS != edgeScales[source].end()) ? itS->second : 1.0;
                    base += w * sc;
                }
            }
            if (cladeDiscount > 0.0) base *= cladeScale(source, sink);
            return base;
        };

        for (int node : t_.postOrderTraversal()) {
            auto &ordered = pairsBySource[node];
            bool needsResort = false;
            size_t idx = 0;
            while (idx < ordered.size()) {
                int source = ordered[idx].source;
                if (needsResort && overlapPenalty > 0.0) {
                    std::stable_sort(ordered.begin() + static_cast<ptrdiff_t>(idx), ordered.end(),
                                     [&](const CandPair &a, const CandPair &b) {
                                         return getAdjustedDist(source, a.sink) < getAdjustedDist(source, b.sink);
                                     });
                    needsResort = false;
                }

                CandPair cand = ordered[idx++];
                source = cand.source;
                int sink = cand.sink;
                const std::string &sourceName = t_.nodes[source].name;
                const std::string &sinkName   = t_.nodes[sink].name;
                double dist = cand.dist;

                if (dagAdj_[source].empty()) finished.insert(source);
                if (ogMap_.count(sourceName) && sourceSatisfied[source] &&
                    static_cast<int>(ogMap_[sourceName].size()) >= maxNumOutgroups) {
                    finished.insert(source);
                }
                if (invalidSet_.count(sink)) continue;
                if (!inCandidateSet(sink)) continue;
                if (threshold.has_value() && !t_.isLeaf(sink) &&
                    (htable[sink] - htable[source] + 1 > *threshold)) {
                    continue;
                }

                bool samePathWithSucc = false;
                for (int x : dagAdj_[source]) {
                    if (metrics_.onSamePath(x, sink)) { samePathWithSucc = true; break; }
                }
                if (samePathWithSucc) continue;

                if (!finished.count(source) && !metrics_.onSamePath(source, sink)) {
                    dagAdj_[source].push_back(sink);
                    if (isDagWithExtraEdges(n_, dagAdj_)) {
                        htable[source] = std::max(htable[source], htable[sink] + 1);
                        bool already = false;
                        for (const auto &ex : ogMap_[sourceName]) {
                            if (ex.first == sinkName) { already = true; break; }
                        }
                        if (already) continue;
                        ogMap_[sourceName].emplace_back(sinkName, dist);
                        if (overlapPenalty > 0.0) {
                            for (auto ek : metrics_.getUndirectedPathEdges(t_, source, sink)) {
                                double cur = edgeScales[source].count(ek) ? edgeScales[source][ek] : 1.0;
                                edgeScales[source][ek] = cur * overlapPenalty;
                            }
                            needsResort = true;
                        }
                        sourceSatisfied[source] = checkChromSatisfied(source);
                        if (static_cast<int>(ogMap_[sourceName].size()) >= maxNumOutgroups && sourceSatisfied[source]) {
                            finished.insert(source);
                        }
                    } else {
                        dagAdj_[source].pop_back();
                    }
                }
            }
        }

        for (auto &kv : ogMap_) {
            int sId = t_.getNodeId(kv.first);
            std::stable_sort(kv.second.begin(), kv.second.end(),
                             [&](const std::pair<std::string, double> &a, const std::pair<std::string, double> &b) {
                                 double ka = (cladeDiscount <= 0.0) ? a.second : (a.second * cladeScale(sId, t_.getNodeId(a.first)));
                                 double kb = (cladeDiscount <= 0.0) ? b.second : (b.second * cladeScale(sId, t_.getNodeId(b.first)));
                                 return ka < kb;
                             });
        }
    }

    std::unordered_map<std::string, std::vector<std::string>> takeOutgroupNames() const {
        std::unordered_map<std::string, std::vector<std::string>> res;
        for (const auto &kv : ogMap_) {
            auto &vec = res[kv.first];
            for (const auto &p : kv.second) vec.push_back(p.first);
        }
        return res;
    }

private:
    const PhyloTree &t_;
    LegacyTreeMetrics metrics_;
    int n_;
    std::vector<std::vector<int>> dagAdj_;
    std::unordered_set<int> invalidSet_;
    std::unordered_map<std::string, std::vector<std::string>> chromMap_;
    std::unordered_map<std::string, std::vector<std::pair<std::string, double>>> ogMap_;

    void loadChromInfo(const std::string &path) {
        std::ifstream ifs(path);
        std::string line;
        while (std::getline(ifs, line)) {
            std::istringstream iss(line);
            std::string gName, csv;
            if (!(iss >> gName)) continue;
            std::vector<std::string> chrs;
            if (iss >> csv) {
                std::stringstream ss(csv);
                std::string item;
                while (std::getline(ss, item, ',')) {
                    if (!item.empty()) chrs.push_back(item);
                }
            }
            chromMap_[gName] = std::move(chrs);
        }
    }
};

static PhyloTree legacyBuildAncestorScaledTree(const PhyloTree &orig,
                                               const std::string &rootName,
                                               std::optional<double> maxDiv,
                                               double branchScale,
                                               bool upweightAncestors) {
    PhyloTree scaled = orig;
    int rId = scaled.getNodeId(rootName);

    if (branchScale != 1.0) {
        for (int u : scaled.breadthFirstTraversal(rId)) {
            if (u != rId && scaled.nodes[u].parent >= 0 && scaled.nodes[u].weightToParent.has_value()) {
                scaled.nodes[u].weightToParent = (*scaled.nodes[u].weightToParent) * branchScale;
            }
        }
    }

    if (upweightAncestors && maxDiv.has_value()) {
        std::unordered_map<std::string, double> heightMap;
        for (int leaf : scaled.breadthFirstTraversal(rId)) {
            if (!scaled.isLeaf(leaf)) continue;
            double dist = 0.0;
            int cur = leaf;
            for (;;) {
                const std::string &nm = scaled.nodes[cur].name;
                if (dist >= heightMap[nm]) {
                    heightMap[nm] = dist;
                } else {
                    break;
                }
                if (scaled.nodes[cur].parent < 0 || nm == rootName) break;
                dist += scaled.nodes[cur].weightToParent.value_or(0.0);
                cur = scaled.nodes[cur].parent;
            }
        }
        for (int u : scaled.breadthFirstTraversal(rId)) {
            const std::string &nm = scaled.nodes[u].name;
            if (u != rId && scaled.nodes[u].parent >= 0 && heightMap.count(nm) &&
                scaled.nodes[u].weightToParent.has_value()) {
                double len = *scaled.nodes[u].weightToParent;
                if (len < *maxDiv) {
                    scaled.nodes[u].weightToParent = std::min(*maxDiv, len + heightMap[nm]);
                }
            }
        }
    }
    return scaled;
}

static PhyloTree legacyExtractImmediateStarSubtree(const PhyloTree &mcTree, const std::string &eventName) {
    int rId = mcTree.getNodeId(eventName);
    PhyloTree sub;
    sub.rootId = 0;
    sub.nodes.push_back(PhyloTree::Node{0, -1, eventName, std::nullopt, {}, true});
    for (int c : mcTree.nodes[rId].children) {
        if (!mcTree.nodes[c].alive) continue;
        int nid = static_cast<int>(sub.nodes.size());
        sub.nodes.push_back(PhyloTree::Node{nid, 0, mcTree.nodes[c].name, mcTree.nodes[c].weightToParent, {}, true});
        sub.nodes[0].children.push_back(nid);
    }
    sub.rebuildNameMap();
    return sub;
}

static PhyloTree legacyExtractSpanningSubtree(const PhyloTree &scaledTree,
                                              const std::string &eventName,
                                              const std::vector<std::string> &outgroups) {
    int rootId = scaledTree.getNodeId(eventName);
    LegacyTreeMetrics tm(scaledTree);

    std::vector<int> targetNodes;
    for (int c : scaledTree.nodes[rootId].children) {
        if (scaledTree.nodes[c].alive) targetNodes.push_back(c);
    }
    for (const auto &og : outgroups) targetNodes.push_back(scaledTree.getNodeId(og));
    std::unordered_set<int> targetSet(targetNodes.begin(), targetNodes.end());

    std::unordered_set<int> included;
    if (outgroups.empty()) {
        included.insert(rootId);
        for (int c : targetNodes) included.insert(c);
    } else if (!targetNodes.empty()) {
        int s0 = targetNodes[0];
        included.insert(s0);
        for (size_t i = 1; i < targetNodes.size(); ++i) {
            int t = targetNodes[i];
            int w = tm.lca[s0][t];
            for (int x = s0; x != w; x = scaledTree.nodes[x].parent) included.insert(x);
            included.insert(w);
            for (int x = t; x != w; x = scaledTree.nodes[x].parent) included.insert(x);
        }
    }

    PhyloTree span = scaledTree;
    for (size_t i = 0; i < span.nodes.size(); ++i) {
        if (!included.count(static_cast<int>(i))) span.nodes[i].alive = false;
    }
    for (auto &nd : span.nodes) {
        std::vector<int> kept;
        for (int c : nd.children) {
            if (span.nodes[c].alive) kept.push_back(c);
        }
        nd.children = std::move(kept);
    }
    while (!span.nodes[span.rootId].alive ||
           (span.nodes[span.rootId].children.size() == 1 && !targetSet.count(span.rootId) && span.rootId != rootId)) {
        if (!span.nodes[span.rootId].alive) {
            for (size_t i = 0; i < span.nodes.size(); ++i) {
                if (span.nodes[i].alive && (span.nodes[i].parent < 0 || !span.nodes[span.nodes[i].parent].alive)) {
                    span.rootId = static_cast<int>(i);
                    span.nodes[i].parent = -1;
                    span.nodes[i].weightToParent = std::nullopt;
                    break;
                }
            }
            break;
        } else {
            int onlyChild = span.nodes[span.rootId].children[0];
            span.nodes[span.rootId].alive = false;
            span.rootId = onlyChild;
            span.nodes[onlyChild].parent = -1;
            span.nodes[onlyChild].weightToParent = std::nullopt;
        }
    }

    bool modified = true;
    while (modified) {
        modified = false;
        for (size_t i = 0; i < span.nodes.size(); ++i) {
            int u = static_cast<int>(i);
            if (!span.nodes[u].alive || u == span.rootId) continue;
            if (span.nodes[u].parent >= 0 && span.nodes[u].children.size() == 1 &&
                !targetSet.count(u) && u != rootId) {
                int p = span.nodes[u].parent;
                int c = span.nodes[u].children[0];
                double d1 = span.nodes[u].weightToParent.value_or(0.0);
                double d2 = span.nodes[c].weightToParent.value_or(0.0);
                span.nodes[c].parent = p;
                span.nodes[c].weightToParent = d1 + d2;
                for (int &pc : span.nodes[p].children) {
                    if (pc == u) { pc = c; break; }
                }
                span.nodes[u].alive = false;
                span.nodes[u].children.clear();
                modified = true;
                break;
            }
        }
    }

    for (int tNode : targetNodes) {
        if (span.nodes[tNode].alive) {
            auto markDeadBelow = [&](auto &self, int x) -> void {
                for (int ch : span.nodes[x].children) {
                    span.nodes[ch].alive = false;
                    self(self, ch);
                }
                span.nodes[x].children.clear();
            };
            markDeadBelow(markDeadBelow, tNode);
        }
    }

    PhyloTree clean;
    auto compactRec = [&](auto &self, int oldU, int newParent) -> int {
        int newId = static_cast<int>(clean.nodes.size());
        clean.nodes.push_back(PhyloTree::Node{
            newId, newParent, span.nodes[oldU].name,
            (newParent < 0) ? std::nullopt : span.nodes[oldU].weightToParent, {}, true
        });
        if (newParent >= 0) clean.nodes[newParent].children.push_back(newId);
        else clean.rootId = newId;
        for (int oldC : span.nodes[oldU].children) {
            if (span.nodes[oldC].alive) self(self, oldC, newId);
        }
        return newId;
    };
    compactRec(compactRec, span.rootId, -1);
    clean.nameUnlabeledInternalNodes("thisPrefixShouldNeverAppear");
    clean.rebuildNameMap();
    return clean;
}

ProgressivePlan buildLegacyProgressivePlan(const std::string &seqFilePath,
                                           CactusConfig &config,
                                           const std::string &overrideRoot,
                                           double branchScale,
                                           const std::string &chromInfoPath) {
    std::ifstream ifs(seqFilePath);
    std::string newickAccum;
    bool gotNewick = false;
    std::unordered_map<std::string, std::string> rawPathMap;
    std::unordered_set<std::string> ogCandidates;

    std::string line;
    while (std::getline(ifs, line)) {
        size_t s = 0;
        while (s < line.size() && std::isspace(static_cast<unsigned char>(line[s]))) ++s;
        size_t e = line.size();
        while (e > s && std::isspace(static_cast<unsigned char>(line[e - 1]))) --e;
        if (s == e || line[s] == '#') continue;
        std::string trimmed = line.substr(s, e - s);
        if (!gotNewick) {
            newickAccum += trimmed;
            if (newickAccum.find(';') != std::string::npos) gotNewick = true;
            continue;
        }
        std::istringstream iss(trimmed);
        std::string name, seqPath;
        if (!(iss >> name >> seqPath)) continue;
        if (!name.empty() && name[0] == '*') {
            name = name.substr(1);
            ogCandidates.insert(name);
        }
        rawPathMap[name] = seqPath;
    }

    ProgressivePlan plan;
    plan.origTree = PhyloTree::parseNewick(newickAccum, false);
    plan.origTree.fillDefaultBranchLengths(config.defaultBranchLen);
    plan.origTree.nameUnlabeledInternalNodes(config.defaultInternalNodePrefix, 0);
    plan.origTree.checkValidProgressiveTree();

    plan.rootEvent = overrideRoot.empty()
        ? plan.origTree.nodes[plan.origTree.rootId].name
        : overrideRoot;
    const int subRootId = plan.origTree.getNodeId(plan.rootEvent);

    LegacyGreedyOutgroup gog(plan.origTree, subRootId, chromInfoPath);
    const bool preference = (config.outgroupStrategy == "greedyPreference" ||
                             config.outgroupStrategy == "greedyLeavesPreference");
    const bool leavesOnly = (config.outgroupStrategy == "greedyLeaves" ||
                             config.outgroupStrategy == "greedyLeavesPreference");

    if (preference && !ogCandidates.empty()) {
        gog.greedy(config.outgroupThreshold, &ogCandidates, config.outgroupAncestorQualityFrac,
                   config.maxNumOutgroups, config.extraChromOutgroups,
                   config.outgroupOverlapPenalty, config.outgroupCladeDiscount);
    }
    if (leavesOnly) {
        std::unordered_set<std::string> allLeaves;
        for (int lf : plan.origTree.getLeaves()) allLeaves.insert(plan.origTree.nodes[lf].name);
        gog.greedy(config.outgroupThreshold, &allLeaves, 2.0,
                   config.maxNumOutgroups, config.extraChromOutgroups,
                   config.outgroupOverlapPenalty, config.outgroupCladeDiscount);
    } else if (config.outgroupStrategy != "none") {
        gog.greedy(config.outgroupThreshold, nullptr, config.outgroupAncestorQualityFrac,
                   config.maxNumOutgroups, config.extraChromOutgroups,
                   config.outgroupOverlapPenalty, config.outgroupCladeDiscount);
    }
    plan.outgroupMap = gog.takeOutgroupNames();

    std::unordered_set<std::string> travEvents;
    for (int u : plan.origTree.postOrderTraversal(subRootId)) {
        const std::string &nm = plan.origTree.nodes[u].name;
        travEvents.insert(nm);
        auto itOg = plan.outgroupMap.find(nm);
        if (itOg != plan.outgroupMap.end()) {
            for (const auto &og : itOg->second) travEvents.insert(og);
        }
    }
    for (const auto &kv : rawPathMap) {
        if (travEvents.count(kv.first) && !kv.second.empty()) {
            plan.inputSeqMap[kv.first] = kv.second;
            plan.requiredEvents.insert(kv.first);
        }
    }

    plan.reconstructionTree = (branchScale == 1.0)
        ? plan.origTree
        : legacyBuildAncestorScaledTree(plan.origTree, plan.rootEvent, std::nullopt, branchScale, false);
    if (XmlNode *refNode = config.root->findChild("reference")) {
        refNode->setAttr("reconstructionTree", plan.reconstructionTree.toNewick());
    }

    plan.scaledTree = (branchScale != 1.0 || config.upweightAncestorDistances)
        ? legacyBuildAncestorScaledTree(plan.origTree, plan.rootEvent, config.divFive,
                                        branchScale, config.upweightAncestorDistances)
        : plan.origTree;

    std::unordered_map<std::string, int> bfsRankMap;
    {
        int r = 0;
        for (int u : plan.origTree.breadthFirstTraversal(subRootId)) {
            if (!plan.origTree.isLeaf(u)) bfsRankMap[plan.origTree.nodes[u].name] = r++;
        }
    }

    int poRank = 0;
    for (int u : plan.scaledTree.postOrderTraversal(plan.scaledTree.getNodeId(plan.rootEvent))) {
        if (plan.scaledTree.isLeaf(u)) continue;
        AncestorSubproblem sp;
        sp.eventName     = plan.scaledTree.nodes[u].name;
        sp.bfsRank       = bfsRankMap.at(sp.eventName);
        sp.postOrderRank = poRank++;
        for (int c : plan.scaledTree.nodes[u].children) sp.ingroups.push_back(plan.scaledTree.nodes[c].name);
        std::vector<std::string> rawOgs;
        if (plan.outgroupMap.count(sp.eventName)) rawOgs = plan.outgroupMap.at(sp.eventName);

        PhyloTree spanTree = legacyExtractSpanningSubtree(plan.scaledTree, sp.eventName, rawOgs);
        sp.scaledSpanningNewick     = spanTree.toNewick();
        sp.unscaledHalSubtreeNewick = legacyExtractImmediateStarSubtree(plan.origTree, sp.eventName).toNewick();

        LegacyTreeMetrics spanMetrics(spanTree);
        int ancSpanId = spanTree.getNodeId(sp.eventName);

        sp.outgroups = rawOgs;
        std::stable_sort(sp.outgroups.begin(), sp.outgroups.end(),
                         [&](const std::string &a, const std::string &b) {
                             return spanMetrics.dist[ancSpanId][spanTree.getNodeId(a)] <
                                    spanMetrics.dist[ancSpanId][spanTree.getNodeId(b)];
                         });

        for (size_t i = 0; i < sp.ingroups.size(); ++i) {
            for (size_t j = i + 1; j < sp.ingroups.size(); ++j) {
                int idA = spanTree.getNodeId(sp.ingroups[i]);
                int idB = spanTree.getNodeId(sp.ingroups[j]);
                sp.ingroupPairs.push_back({sp.ingroups[i], sp.ingroups[j], spanMetrics.dist[idA][idB]});
            }
        }
        for (const auto &ig : sp.ingroups) {
            int idIg = spanTree.getNodeId(ig);
            auto &vec = sp.ingroupOutgroupChains[ig];
            for (const auto &og : sp.outgroups) {
                int idOg = spanTree.getNodeId(og);
                vec.push_back({ig, og, spanMetrics.dist[idIg][idOg]});
            }
        }
        std::vector<double> childLens;
        for (int c : spanTree.nodes[ancSpanId].children) {
            childLens.push_back(spanTree.nodes[c].weightToParent.value_or(0.0));
        }
        std::sort(childLens.begin(), childLens.end(), std::greater<double>());
        if (childLens.size() >= 2) sp.ingroupMaxTwoBranchDivergence = childLens[0] + childLens[1];

        plan.subproblemsPostOrder.push_back(std::move(sp));
    }

    plan.bfsOrderIndices.resize(plan.subproblemsPostOrder.size());
    for (size_t i = 0; i < plan.subproblemsPostOrder.size(); ++i) plan.bfsOrderIndices[i] = i;
    std::sort(plan.bfsOrderIndices.begin(), plan.bfsOrderIndices.end(),
              [&](size_t a, size_t b) {
                  return plan.subproblemsPostOrder[a].bfsRank < plan.subproblemsPostOrder[b].bfsRank;
              });
    return plan;
}

} // namespace rc_legacy_oracle

namespace {

static bool bitExactDouble(double a, double b) {
    return std::memcmp(&a, &b, sizeof(double)) == 0;
}

static void assertBitExactPlans(const rc_engine::ProgressivePlan &oldP,
                                const rc_engine::ProgressivePlan &newP,
                                const std::string &caseLabel) {
    auto fail = [&](const std::string &msg) {
        std::cerr << "[FAIL] " << caseLabel << ": " << msg << "\n";
        std::exit(1);
    };

    if (oldP.rootEvent != newP.rootEvent) fail("rootEvent mismatch");
    if (oldP.origTree.toNewick() != newP.origTree.toNewick()) fail("origTree Newick mismatch");
    if (oldP.reconstructionTree.toNewick() != newP.reconstructionTree.toNewick()) fail("reconstructionTree mismatch");
    if (oldP.scaledTree.toNewick() != newP.scaledTree.toNewick()) fail("scaledTree mismatch");
    if (oldP.outgroupMap != newP.outgroupMap) fail("outgroupMap mismatch");
    if (oldP.inputSeqMap != newP.inputSeqMap) fail("inputSeqMap mismatch");
    if (oldP.requiredEvents != newP.requiredEvents) fail("requiredEvents mismatch");
    if (oldP.bfsOrderIndices != newP.bfsOrderIndices) fail("bfsOrderIndices mismatch");
    if (oldP.subproblemsPostOrder.size() != newP.subproblemsPostOrder.size()) fail("subproblems size mismatch");

    for (size_t i = 0; i < oldP.subproblemsPostOrder.size(); ++i) {
        const auto &a = oldP.subproblemsPostOrder[i];
        const auto &b = newP.subproblemsPostOrder[i];
        if (a.eventName != b.eventName) fail("sp.eventName mismatch at " + std::to_string(i));
        if (a.bfsRank != b.bfsRank || a.postOrderRank != b.postOrderRank) fail("sp rank mismatch");
        if (a.ingroups != b.ingroups) fail("sp.ingroups mismatch at " + a.eventName);
        if (a.outgroups != b.outgroups) fail("sp.outgroups mismatch at " + a.eventName);
        if (a.scaledSpanningNewick != b.scaledSpanningNewick) {
            fail("sp.scaledSpanningNewick mismatch at " + a.eventName + "\n  old=" + a.scaledSpanningNewick +
                 "\n  new=" + b.scaledSpanningNewick);
        }
        if (a.unscaledHalSubtreeNewick != b.unscaledHalSubtreeNewick) fail("sp.unscaledHalSubtreeNewick mismatch");
        if (!bitExactDouble(a.ingroupMaxTwoBranchDivergence, b.ingroupMaxTwoBranchDivergence)) {
            fail("sp.ingroupMaxTwoBranchDivergence ULP mismatch at " + a.eventName);
        }
        if (a.ingroupPairs.size() != b.ingroupPairs.size()) fail("ingroupPairs size mismatch");
        for (size_t j = 0; j < a.ingroupPairs.size(); ++j) {
            if (a.ingroupPairs[j].eventA != b.ingroupPairs[j].eventA ||
                a.ingroupPairs[j].eventB != b.ingroupPairs[j].eventB ||
                !bitExactDouble(a.ingroupPairs[j].distance, b.ingroupPairs[j].distance)) {
                fail("ingroupPairs entry mismatch at " + a.eventName);
            }
        }
        if (a.ingroupOutgroupChains.size() != b.ingroupOutgroupChains.size()) fail("chains size mismatch");
        for (const auto &kv : a.ingroupOutgroupChains) {
            auto it = b.ingroupOutgroupChains.find(kv.first);
            if (it == b.ingroupOutgroupChains.end() || it->second.size() != kv.second.size()) {
                fail("chains key mismatch at " + a.eventName);
            }
            for (size_t j = 0; j < kv.second.size(); ++j) {
                if (kv.second[j].eventA != it->second[j].eventA ||
                    kv.second[j].eventB != it->second[j].eventB ||
                    !bitExactDouble(kv.second[j].distance, it->second[j].distance)) {
                    fail("chains dist ULP mismatch at " + a.eventName);
                }
            }
        }
    }
}

/* Generate diverse phylogenetic trees (random coalescent, caterpillar, zero-branch ties, polytomies) */
static std::string genRandomTree(int numLeaves,
                                 std::mt19937_64 &rng,
                                 bool allowZeroTies,
                                 bool allowPolytomy,
                                 bool caterpillar,
                                 bool allowNegEdge = false) {
    std::uniform_real_distribution<double> uDist(0.005, 0.25);
    std::uniform_int_distribution<int> tieCoin(0, 3);
    auto sampleLen = [&]() -> std::string {
        double v = uDist(rng);
        if (allowZeroTies) {
            int c = tieCoin(rng);
            if (c == 0) v = 0.0;
            else if (c == 1) v = 0.05; /* exact quantized ties! */
            else if (c == 2) v = 0.10;
        }
        if (allowNegEdge && tieCoin(rng) == 0) {
            v = -0.001;
        }
        std::ostringstream oss;
        oss << std::fixed << std::setprecision(4) << v;
        return oss.str();
    };

    std::vector<std::string> subtrees;
    subtrees.reserve(static_cast<size_t>(numLeaves));
    for (int i = 0; i < numLeaves; ++i) {
        subtrees.push_back("sp" + std::to_string(i) + ":" + sampleLen());
    }

    if (caterpillar) {
        std::string cur = "(" + subtrees[0] + "," + subtrees[1] + ")";
        for (int i = 2; i < numLeaves; ++i) {
            cur = "(" + cur + ":" + sampleLen() + "," + subtrees[static_cast<size_t>(i)] + ")";
        }
        return cur + ";";
    }

    while (subtrees.size() > 1) {
        int arity = 2;
        if (allowPolytomy && subtrees.size() >= 4 && (rng() % 4 == 0)) {
            arity = 3 + static_cast<int>(rng() % 2);
            arity = std::min<int>(arity, static_cast<int>(subtrees.size()));
        }
        std::string merged = "(";
        for (int k = 0; k < arity; ++k) {
            size_t idx = rng() % subtrees.size();
            if (k > 0) merged.push_back(',');
            merged += subtrees[idx];
            subtrees[idx] = std::move(subtrees.back());
            subtrees.pop_back();
        }
        merged.push_back(')');
        if (!subtrees.empty()) {
            merged += ":" + sampleLen();
        }
        subtrees.push_back(std::move(merged));
    }
    return subtrees[0] + ";";
}

} // namespace

int main() {
    fs::path tmpDir = fs::temp_directory_path() / ("rc_planner_equiv_" + std::to_string(::getpid()));
    fs::create_directories(tmpDir);

    std::mt19937_64 rng(20261211ULL);
    int totalVerified = 0;

    /* 1. Real 10-Bird Newick tree + 100 adversarial & randomized test cases */
    const std::string birds10Newick =
        "((((((taeGut1:0.0644,ficAlb1:0.0604):0.0252,geoFor1:0.0721):0.0521,melUnd1:0.1306):0.0285,"
        "(falPer1:0.1011,aquChr1:0.0954):0.0195):0.0178,((galGal4:0.0413,melGal1:0.0488):0.1045,"
        "anaPla1:0.1211):0.0389):0.0825,strCam1:0.1812);";

    {
        fs::path sf = tmpDir / "birds10.seq";
        {
            std::ofstream ofs(sf);
            ofs << birds10Newick << "\n";
            for (const char *sp : {"taeGut1", "ficAlb1", "geoFor1", "melUnd1", "falPer1",
                                   "aquChr1", "galGal4", "melGal1", "anaPla1", "strCam1"}) {
                ofs << sp << "\t/dummy/" << sp << ".fa\n";
            }
        }
        for (const char *strat : {"greedy", "greedyLeaves", "greedyPreference", "greedyLeavesPreference", "none"}) {
            auto cfgOld = rc_engine::CactusConfig::load();
            auto cfgNew = rc_engine::CactusConfig::load();
            cfgOld.outgroupStrategy = strat;
            cfgNew.outgroupStrategy = strat;
            auto pOld = rc_legacy_oracle::buildLegacyProgressivePlan(sf.string(), cfgOld, "", 1.0, "");
            auto pNew = rc_engine::buildProgressivePlan(sf.string(), cfgNew, "", 1.0, "");
            assertBitExactPlans(pOld, pNew, std::string("10-Bird/") + strat);
            ++totalVerified;
        }
    }

    const std::vector<std::string> strategies = {
        "greedy", "greedyLeaves", "greedyPreference", "greedyLeavesPreference", "none"
    };
    const std::vector<double> penalties = {0.0, 0.5, 2.0, 5.0};
    const std::vector<double> discounts = {0.0, 0.25, 0.6};

    for (int tc = 0; tc < 100; ++tc) {
        int nLeaves = (tc < 40) ? (5 + (tc % 35)) : ((tc < 85) ? (40 + (tc % 80)) : (150 + (tc - 85) * 10));
        bool allowZeroTies = (tc % 2 == 0);
        bool allowPolytomy = (tc % 3 == 0);
        bool caterpillar   = (tc % 11 == 0);
        bool allowNeg      = (tc == 99);

        std::string nw = genRandomTree(nLeaves, rng, allowZeroTies, allowPolytomy, caterpillar, allowNeg);
        fs::path sf = tmpDir / ("case_" + std::to_string(tc) + ".seq");
        fs::path cf = tmpDir / ("case_" + std::to_string(tc) + ".chrom");
        bool useChrom = (tc % 5 == 0);
        {
            std::ofstream ofs(sf);
            ofs << nw << "\n";
            for (int i = 0; i < nLeaves; ++i) {
                bool star = (tc % 4 == 0) && (i % 3 == 0);
                ofs << (star ? "*" : "") << "sp" << i << "\t/dummy/sp" << i << ".fa\n";
            }
        }
        if (useChrom) {
            std::ofstream cofs(cf);
            cofs << "sp0\tX,Y\n";
            cofs << "sp" << (nLeaves / 2) << "\tX\n";
            cofs << "sp" << (nLeaves - 1) << "\tY\n";
        }

        auto cfgOld = rc_engine::CactusConfig::load();
        auto cfgNew = rc_engine::CactusConfig::load();
        const std::string &strat = strategies[static_cast<size_t>(tc) % strategies.size()];
        double pen  = penalties[static_cast<size_t>(tc) % penalties.size()];
        double disc = discounts[static_cast<size_t>(tc) % discounts.size()];
        int maxOg   = 1 + (tc % 4);
        double bScale = (tc % 7 == 0) ? 1.35 : 1.0;
        std::optional<int> thresh = (tc % 3 == 0) ? std::optional<int>(1 + (tc % 3)) : std::nullopt;

        for (auto *cfg : {&cfgOld, &cfgNew}) {
            cfg->outgroupStrategy       = strat;
            cfg->outgroupOverlapPenalty = pen;
            cfg->outgroupCladeDiscount  = disc;
            cfg->maxNumOutgroups        = maxOg;
            cfg->outgroupThreshold      = thresh;
            if (tc % 6 == 0) cfg->upweightAncestorDistances = !cfg->upweightAncestorDistances;
        }

        std::string subRoot = "";
        if (tc % 9 == 0 && nLeaves >= 12) {
            auto probe = rc_engine::PhyloTree::parseNewick(nw, false);
            probe.nameUnlabeledInternalNodes(cfgOld.defaultInternalNodePrefix, 0);
            for (const auto &nd : probe.nodes) {
                if (nd.id != probe.rootId && !probe.isLeaf(nd.id)) {
                    subRoot = nd.name;
                    break;
                }
            }
        }

        auto pOld = rc_legacy_oracle::buildLegacyProgressivePlan(
            sf.string(), cfgOld, subRoot, bScale, useChrom ? cf.string() : "");
        auto pNew = rc_engine::buildProgressivePlan(
            sf.string(), cfgNew, subRoot, bScale, useChrom ? cf.string() : "");
        assertBitExactPlans(pOld, pNew, "Case#" + std::to_string(tc) + "(N=" + std::to_string(nLeaves) + ")");
        ++totalVerified;
    }

    std::cout << "[OK] Verified 100% 0-ULP bit-exact ProgressivePlan equivalence across "
              << totalVerified << " diverse/adversarial trees!\n";

    /* 2. B10K Scaling Benchmark: N = 10, 100, 1,000, 10,000 leaves! */
    for (int N : {10, 100, 1000, 10000}) {
        std::string nw = genRandomTree(N, rng, /*allowZeroTies=*/false, /*allowPolytomy=*/false, /*caterpillar=*/false);
        fs::path sf = tmpDir / ("scale_" + std::to_string(N) + ".seq");
        {
            std::ofstream ofs(sf);
            ofs << nw << "\n";
            for (int i = 0; i < N; ++i) {
                ofs << "sp" << i << "\t/dummy/sp" << i << ".fa\n";
            }
        }
        auto cfg = rc_engine::CactusConfig::load();
        auto t0 = std::chrono::steady_clock::now();
        auto plan = rc_engine::buildProgressivePlan(sf.string(), cfg, "", 1.0, "");
        auto t1 = std::chrono::steady_clock::now();
        double sec = std::chrono::duration<double>(t1 - t0).count();

        struct rusage ru{};
        getrusage(RUSAGE_SELF, &ru);
        double rssMib = static_cast<double>(ru.ru_maxrss) / 1024.0;

        std::cout << "[BENCH] N=" << std::setw(5) << N
                  << " | ancestors=" << std::setw(5) << plan.subproblemsPostOrder.size()
                  << " | plan_wall=" << std::fixed << std::setprecision(4) << sec << " s"
                  << " | peak_rss=" << std::setprecision(1) << rssMib << " MiB\n";

        assert(static_cast<int>(plan.subproblemsPostOrder.size()) == N - 1);
        if (N == 10000 && sec > 2.0) {
            std::cerr << "[FAIL] N=10000 tree planning exceeded 2.0s budget: " << sec << "s\n";
            return 1;
        }
    }

    /* Also test N = 10,000 worst-case deep caterpillar (depth = 10,000) to prove zero stack overflow! */
    {
        const int N = 10000;
        std::string nw = genRandomTree(N, rng, false, false, /*caterpillar=*/true);
        fs::path sf = tmpDir / "caterpillar_10000.seq";
        {
            std::ofstream ofs(sf);
            ofs << nw << "\n";
            for (int i = 0; i < N; ++i) ofs << "sp" << i << "\t/dummy/sp" << i << ".fa\n";
        }
        auto cfg = rc_engine::CactusConfig::load();
        auto t0 = std::chrono::steady_clock::now();
        auto plan = rc_engine::buildProgressivePlan(sf.string(), cfg, "", 1.0, "");
        auto t1 = std::chrono::steady_clock::now();
        double sec = std::chrono::duration<double>(t1 - t0).count();
        std::cout << "[BENCH] N=10000 deep caterpillar (depth=10000) | ancestors=" << plan.subproblemsPostOrder.size()
                  << " | plan_wall=" << std::fixed << std::setprecision(4) << sec << " s (0 stack overflow!)\n";
        assert(static_cast<int>(plan.subproblemsPostOrder.size()) == N - 1);
    }

    fs::remove_all(tmpDir);
    return 0;
}
