#include "rc_tree_planner.h"

#include <algorithm>
#include <cassert>
#include <charconv>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>
#include <map>
#include <queue>
#include <set>
#include <sstream>
#include <stdexcept>

namespace rc_engine {

std::string formatPythonFloat(double v) {
    if (std::isnan(v)) return "nan";
    if (std::isinf(v)) return v < 0 ? "-inf" : "inf";
    if (v == 0.0) return "0.0";
    char buf[64];
    auto [ptr, ec] = std::to_chars(buf, buf + sizeof(buf), v);
    if (ec != std::errc()) {
        std::ostringstream oss;
        oss << v;
        return oss.str();
    }
    std::string s(buf, static_cast<size_t>(ptr - buf));
    if (s.find('.') == std::string::npos && s.find('e') == std::string::npos && s.find('E') == std::string::npos) {
        s += ".0";
    }
    return s;
}

int PhyloTree::getNodeId(const std::string &name) const {
    auto it = nameToId.find(name);
    if (it == nameToId.end()) {
        throw std::runtime_error("Event name not found in phylogenetic tree: " + name);
    }
    return it->second;
}

std::vector<int> PhyloTree::breadthFirstTraversal(int startNode) const {
    std::vector<int> order;
    int s = (startNode >= 0) ? startNode : rootId;
    if (s < 0 || !nodes[s].alive) return order;
    std::queue<int> q;
    q.push(s);
    while (!q.empty()) {
        int u = q.front();
        q.pop();
        if (!nodes[u].alive) continue;
        order.push_back(u);
        for (int c : nodes[u].children) {
            if (nodes[c].alive) q.push(c);
        }
    }
    return order;
}

namespace {

static void postOrderRec(const PhyloTree &t, int u, std::vector<int> &out) {
    if (u < 0 || !t.nodes[u].alive) return;
    for (int c : t.nodes[u].children) {
        postOrderRec(t, c, out);
    }
    out.push_back(u);
}

static void preOrderRec(const PhyloTree &t, int u, std::vector<int> &out) {
    if (u < 0 || !t.nodes[u].alive) return;
    out.push_back(u);
    for (int c : t.nodes[u].children) {
        preOrderRec(t, c, out);
    }
}

static void writeNewickRec(const PhyloTree &t, int u, bool isRoot, std::string &out) {
    const auto &nd = t.nodes[u];
    std::vector<int> liveChildren;
    for (int c : nd.children) {
        if (t.nodes[c].alive) liveChildren.push_back(c);
    }
    if (!liveChildren.empty()) {
        out.push_back('(');
        for (size_t i = 0; i < liveChildren.size(); ++i) {
            if (i > 0) out.push_back(',');
            writeNewickRec(t, liveChildren[i], false, out);
        }
        out.push_back(')');
    }
    if (!nd.name.empty()) {
        bool hasWs = false;
        for (char ch : nd.name) {
            if (std::isspace(static_cast<unsigned char>(ch))) { hasWs = true; break; }
        }
        if (hasWs) out.push_back('"');
        out += nd.name;
        if (hasWs) out.push_back('"');
    }
    if (!isRoot && nd.weightToParent.has_value()) {
        out.push_back(':');
        out += formatPythonFloat(*nd.weightToParent);
    }
}

} // namespace

std::vector<int> PhyloTree::postOrderTraversal(int startNode) const {
    std::vector<int> out;
    postOrderRec(*this, (startNode >= 0) ? startNode : rootId, out);
    return out;
}

std::vector<int> PhyloTree::preOrderTraversal(int startNode) const {
    std::vector<int> out;
    preOrderRec(*this, (startNode >= 0) ? startNode : rootId, out);
    return out;
}

std::vector<int> PhyloTree::getLeaves(int startNode) const {
    std::vector<int> out;
    for (int u : breadthFirstTraversal(startNode)) {
        bool hasLiveChild = false;
        for (int c : nodes[u].children) {
            if (nodes[c].alive) { hasLiveChild = true; break; }
        }
        if (!hasLiveChild) out.push_back(u);
    }
    return out;
}

void PhyloTree::rebuildNameMap() {
    nameToId.clear();
    for (int u : breadthFirstTraversal()) {
        if (!nodes[u].name.empty()) {
            nameToId[nodes[u].name] = u;
        }
    }
}

void PhyloTree::nameUnlabeledInternalNodes(const std::string &prefix, int startIdx) {
    auto bfs = breadthFirstTraversal();
    std::unordered_set<std::string> existing;
    int numInternal = 0;
    for (int u : bfs) {
        if (!nodes[u].name.empty()) existing.insert(nodes[u].name);
        if (!isLeaf(u)) ++numInternal;
    }
    int width = (numInternal > 0) ? (static_cast<int>(std::log10(static_cast<double>(numInternal))) + 1) : 0;
    int count = startIdx;
    for (int u : bfs) {
        if (!isLeaf(u)) {
            while (nodes[u].name.empty()) {
                std::string digits = std::to_string(count++);
                if (static_cast<int>(digits.size()) < width) {
                    digits.insert(0, static_cast<size_t>(width - static_cast<int>(digits.size())), '0');
                }
                std::string cand = prefix + digits;
                if (existing.insert(cand).second) {
                    nodes[u].name = cand;
                }
            }
        }
    }
    rebuildNameMap();
}

void PhyloTree::fillDefaultBranchLengths(double defaultLen) {
    for (int u : breadthFirstTraversal()) {
        if (u != rootId && nodes[u].parent >= 0 && !nodes[u].weightToParent.has_value()) {
            nodes[u].weightToParent = defaultLen;
        }
    }
}

void PhyloTree::checkValidProgressiveTree() const {
    for (int u : postOrderTraversal()) {
        int liveChildren = 0;
        for (int c : nodes[u].children) {
            if (nodes[c].alive) {
                ++liveChildren;
                double bl = nodes[c].weightToParent.value_or(0.0);
                if (bl > 25.0) {
                    throw std::runtime_error("Branch length " + std::to_string(bl) + " between " +
                                             nodes[u].name + " and " + nodes[c].name + " exceeds 25.0 cap");
                }
            }
        }
        if (liveChildren == 1) {
            throw std::runtime_error("Unary (degree-2) ancestor node '" + nodes[u].name + "' is not allowed");
        }
    }
}

std::string PhyloTree::toNewick() const {
    if (rootId < 0 || !nodes[rootId].alive) return ";";
    std::string out;
    writeNewickRec(*this, rootId, true, out);
    out.push_back(';');
    return out;
}

PhyloTree PhyloTree::parseNewick(const std::string &newickStr, bool addImpliedRoots) {
    /* Strip whitespace outside quotes */
    std::string s;
    s.reserve(newickStr.size());
    bool inQuote = false;
    char quoteChar = '\0';
    for (char c : newickStr) {
        if ((c == '\'' || c == '"') && (!inQuote || c == quoteChar)) {
            if (!inQuote) { inQuote = true; quoteChar = c; }
            else { inQuote = false; }
        } else if (inQuote || !std::isspace(static_cast<unsigned char>(c))) {
            s.push_back(c);
        }
    }
    if (s.empty() || s.back() != ';') {
        throw std::runtime_error("Invalid Newick string (must end with ';'): " + newickStr);
    }

    std::unordered_map<size_t, size_t> bracketMatch;
    std::vector<size_t> st;
    for (size_t i = 0; i + 1 < s.size(); ++i) {
        if (s[i] == '(') st.push_back(i);
        else if (s[i] == ')') {
            if (st.empty()) throw std::runtime_error("Unmatched ')' in Newick: " + newickStr);
            bracketMatch[st.back()] = i;
            st.pop_back();
        }
    }
    if (!st.empty()) throw std::runtime_error("Unmatched '(' in Newick: " + newickStr);

    PhyloTree tree;
    auto addNodeRec = [&](auto &self, size_t start, size_t len, int parentId) -> int {
        std::vector<std::pair<size_t, size_t>> childRanges;
        if (len > 0 && s[start] == '(') {
            size_t closeIdx = bracketMatch.at(start);
            size_t chLen    = closeIdx - start - 1;
            size_t curStart = start + 1;
            size_t end      = start + 1 + chLen;
            for (size_t i = curStart; i <= end; ++i) {
                if (i == end || s[i] == ',') {
                    childRanges.emplace_back(curStart, i - curStart);
                    curStart = i + 1;
                } else if (s[i] == '(') {
                    i = bracketMatch.at(i);
                }
            }
            start = closeIdx + 1;
            len -= (chLen + 2);
        }

        std::string labelAndWeight = s.substr(start, len);
        std::string name;
        std::optional<double> weight;
        if (labelAndWeight != ";") {
            size_t colon = labelAndWeight.find(':');
            if (colon == std::string::npos) {
                name = labelAndWeight;
            } else {
                name = labelAndWeight.substr(0, colon);
                std::string wStr = labelAndWeight.substr(colon + 1);
                if (!wStr.empty()) {
                    weight = std::stod(wStr);
                }
            }
        }

        int id = static_cast<int>(tree.nodes.size());
        tree.nodes.push_back(Node{id, parentId, name, weight, {}, true});

        if (parentId >= 0) {
            tree.nodes[parentId].children.push_back(id);
        } else {
            int root = id;
            if (weight.has_value() && addImpliedRoots) {
                root = static_cast<int>(tree.nodes.size());
                tree.nodes.push_back(Node{root, -1, "", std::nullopt, {id}, true});
                tree.nodes[id].parent = root;
            }
            tree.rootId = root;
        }

        for (const auto &cr : childRanges) {
            self(self, cr.first, cr.second, id);
        }
        return id;
    };

    addNodeRec(addNodeRec, 0, s.size() - 1, -1);
    tree.rebuildNameMap();
    return tree;
}

namespace {

/* Compute all-pairs undirected tree path, distance, hop count, and LCA */
struct TreeMetrics {
    int n = 0;
    std::vector<std::vector<double>> dist;
    std::vector<std::vector<int>>    hops;
    std::vector<std::vector<int>>    lca;
    std::vector<int>                 depth;

    explicit TreeMetrics(const PhyloTree &t) : n(static_cast<int>(t.nodes.size())) {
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

    bool isAncestorOrSame(int u, int v) const {
        return lca[u][v] == u;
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
    std::vector<int> state(numNodes, 0); /* 0 = unvisited, 1 = visiting, 2 = done */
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

/* Exact replica of GreedyOutgroup in cactus/progressive/outgroup.py */
class CppGreedyOutgroup {
public:
    CppGreedyOutgroup(const PhyloTree &tree, int subRootId, const std::string &chromInfoPath)
        : t_(tree), metrics_(tree), n_(static_cast<int>(tree.nodes.size())) {
        dagAdj_.resize(n_);
        for (int u : t_.breadthFirstTraversal()) {
            for (int c : t_.nodes[u].children) {
                dagAdj_[u].push_back(c);
            }
        }
        if (subRootId >= 0 && subRootId != t_.rootId) {
            std::unordered_set<int> good;
            for (int x : t_.postOrderTraversal(subRootId)) good.insert(x);
            for (int x : t_.postOrderTraversal()) {
                if (!t_.isLeaf(x) && good.find(x) == good.end()) {
                    invalidSet_.insert(x);
                }
            }
        }
        if (!chromInfoPath.empty()) {
            loadChromInfo(chromInfoPath);
        }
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

        /* Build node_chroms union bottom-up */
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
            if (!nodeChroms[u].empty() && !t_.isLeaf(u)) {
                sourceSatisfied[u] = false;
            }
        }

        /* Build orderedPairs per source in exact BFS node insertion order (matching NetworkX dm.items()) */
        auto allBfs = t_.breadthFirstTraversal();
        /* Note: NXNewick assigns node IDs 0..N-1 in pre-order DFS! Let's iterate 0..n_-1 to match nxDg node dict order! */
        struct CandPair {
            double dist;
            int    source;
            int    sink;
        };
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
        for (const auto &cp : globalPairs) {
            pairsBySource[cp.source].push_back(cp);
        }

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
                    if (metrics_.onSamePath(x, sink)) {
                        samePathWithSucc = true;
                        break;
                    }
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
    TreeMetrics metrics_;
    int n_;
    std::vector<std::vector<int>> dagAdj_;
    std::unordered_set<int> invalidSet_;
    std::unordered_map<std::string, std::vector<std::string>> chromMap_;
    std::unordered_map<std::string, std::vector<std::pair<std::string, double>>> ogMap_;

    void loadChromInfo(const std::string &path) {
        std::ifstream ifs(path);
        if (!ifs) throw std::runtime_error("Unable to open --chromInfo file: " + path);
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

/* Exact replica of get_ancestor_scaled_tree in progressive_decomposition.py */
static PhyloTree buildAncestorScaledTree(const PhyloTree &orig,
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

/* Exact replica of get_subtree(..., include_outgroups=false) for halAppendCactusSubtree */
static PhyloTree extractImmediateStarSubtree(const PhyloTree &mcTree, const std::string &eventName) {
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

/* Exact replica of get_spanning_subtree(scaledTree, eventName, outgroupMap) */
static PhyloTree extractSpanningSubtree(const PhyloTree &scaledTree,
                                        const std::string &eventName,
                                        const std::vector<std::string> &outgroups) {
    int rootId = scaledTree.getNodeId(eventName);
    TreeMetrics tm(scaledTree);

    std::vector<int> targetNodes;
    for (int c : scaledTree.nodes[rootId].children) {
        if (scaledTree.nodes[c].alive) targetNodes.push_back(c);
    }
    for (const auto &og : outgroups) {
        targetNodes.push_back(scaledTree.getNodeId(og));
    }
    std::unordered_set<int> targetSet(targetNodes.begin(), targetNodes.end());

    /* Mark all nodes on undirected paths between targetNodes[0] and targetNodes[1..] */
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

    /* Copy induced directed subgraph and contract degree-2 (in_degree==1 && out_degree==1) non-target nodes */
    PhyloTree span = scaledTree;
    for (size_t i = 0; i < span.nodes.size(); ++i) {
        if (!included.count(static_cast<int>(i))) {
            span.nodes[i].alive = false;
        }
    }
    for (auto &nd : span.nodes) {
        std::vector<int> kept;
        for (int c : nd.children) {
            if (span.nodes[c].alive) kept.push_back(c);
        }
        nd.children = std::move(kept);
    }
    /* Find top-most alive root in `span` */
    while (!span.nodes[span.rootId].alive ||
           (span.nodes[span.rootId].children.size() == 1 && !targetSet.count(span.rootId) && span.rootId != rootId)) {
        if (!span.nodes[span.rootId].alive) {
            /* Find unique alive node with no alive parent */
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
            span.nodes[ span.rootId ].alive = false;
            span.rootId = onlyChild;
            span.nodes[onlyChild].parent = -1;
            span.nodes[onlyChild].weightToParent = std::nullopt;
        }
    }

    /* Contract internal unary nodes (in_degree == 1 && out_degree == 1 && node not in targetSet && node != rootId) */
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

    /* Strip any children below `targetSet` (e.g. if an ancestral outgroup was selected, it acts as a leaf in this subproblem!) */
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

    /* Compact alive nodes so TreeMetrics works cleanly on 0..M-1 */
    PhyloTree clean;
    auto compactRec = [&](auto &self, int oldU, int newParent) -> int {
        int newId = static_cast<int>(clean.nodes.size());
        clean.nodes.push_back(PhyloTree::Node{
            newId,
            newParent,
            span.nodes[oldU].name,
            (newParent < 0) ? std::nullopt : span.nodes[oldU].weightToParent,
            {},
            true
        });
        if (newParent >= 0) {
            clean.nodes[newParent].children.push_back(newId);
        } else {
            clean.rootId = newId;
        }
        for (int oldC : span.nodes[oldU].children) {
            if (span.nodes[oldC].alive) {
                self(self, oldC, newId);
            }
        }
        return newId;
    };
    compactRec(compactRec, span.rootId, -1);
    clean.nameUnlabeledInternalNodes("thisPrefixShouldNeverAppear");
    clean.rebuildNameMap();
    return clean;
}

static std::string stripFileScheme(const std::string &rawPath, const std::filesystem::path &seqFileDir) {
    std::string p = rawPath;
    if (p.rfind("file://", 0) == 0) {
        p = p.substr(7);
    }
    std::filesystem::path fp(p);
    if (fp.is_relative() && !std::filesystem::exists(fp)) {
        std::filesystem::path cand = seqFileDir / fp;
        if (std::filesystem::exists(cand)) {
            return cand.string();
        }
    }
    return p;
}

} // namespace

ProgressivePlan buildProgressivePlan(const std::string &seqFilePath,
                                     CactusConfig &config,
                                     const std::string &overrideRoot,
                                     double branchScale,
                                     const std::string &chromInfoPath) {
    std::ifstream ifs(seqFilePath);
    if (!ifs) {
        throw std::runtime_error("Unable to open Cactus seqFile: " + seqFilePath);
    }
    const std::filesystem::path seqDir = std::filesystem::absolute(seqFilePath).parent_path();

    std::string newickAccum;
    bool gotNewick = false;
    std::unordered_map<std::string, std::string> rawPathMap;
    std::unordered_set<std::string> ogCandidates;

    std::string line;
    while (std::getline(ifs, line)) {
        /* Trim leading/trailing whitespace */
        size_t s = 0;
        while (s < line.size() && std::isspace(static_cast<unsigned char>(line[s]))) ++s;
        size_t e = line.size();
        while (e > s && std::isspace(static_cast<unsigned char>(line[e - 1]))) --e;
        if (s == e || line[s] == '#') continue;
        std::string trimmed = line.substr(s, e - s);

        if (!gotNewick) {
            newickAccum += trimmed;
            if (newickAccum.find(';') != std::string::npos) {
                gotNewick = true;
            }
            continue;
        }

        std::istringstream iss(trimmed);
        std::string name, seqPath;
        if (!(iss >> name >> seqPath)) continue;
        if (!name.empty() && name[0] == '*') {
            name = name.substr(1);
            ogCandidates.insert(name);
        }
        rawPathMap[name] = stripFileScheme(seqPath, seqDir);
    }
    if (!gotNewick) {
        throw std::runtime_error("No valid Newick tree ending with ';' found in seqFile: " + seqFilePath);
    }

    ProgressivePlan plan;
    plan.origTree = PhyloTree::parseNewick(newickAccum, /*addImpliedRoots=*/false);
    plan.origTree.fillDefaultBranchLengths(config.defaultBranchLen);
    plan.origTree.nameUnlabeledInternalNodes(config.defaultInternalNodePrefix, 0);
    plan.origTree.checkValidProgressiveTree();

    plan.rootEvent = overrideRoot.empty()
        ? plan.origTree.nodes[plan.origTree.rootId].name
        : overrideRoot;
    const int subRootId = plan.origTree.getNodeId(plan.rootEvent);
    if (plan.origTree.isLeaf(subRootId)) {
        throw std::runtime_error("Genome specified with --root ('" + plan.rootEvent + "') is a leaf; must be internal");
    }

    /* Compute greedy outgroups matching compute_outgroups() in progressive_decomposition.py */
    CppGreedyOutgroup gog(plan.origTree, subRootId, chromInfoPath);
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

    /* Determine required input sequences (matches get_event_set(..., subtree=False)) */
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

    /* Build reconstructionTree and scaledTree, and stamp reconstructionTree into config.root! */
    plan.reconstructionTree = (branchScale == 1.0)
        ? plan.origTree
        : buildAncestorScaledTree(plan.origTree, plan.rootEvent, std::nullopt, branchScale, false);
    if (XmlNode *refNode = config.root->findChild("reference")) {
        refNode->setAttr("reconstructionTree", plan.reconstructionTree.toNewick());
    }

    plan.scaledTree = (branchScale != 1.0 || config.upweightAncestorDistances)
        ? buildAncestorScaledTree(plan.origTree, plan.rootEvent, config.divFive,
                                  branchScale, config.upweightAncestorDistances)
        : plan.origTree;

    /* Build all AncestorSubproblems in post-order + BFS index map */
    std::unordered_map<std::string, int> bfsRankMap;
    {
        int r = 0;
        for (int u : plan.origTree.breadthFirstTraversal(subRootId)) {
            if (!plan.origTree.isLeaf(u)) {
                bfsRankMap[plan.origTree.nodes[u].name] = r++;
            }
        }
    }

    int poRank = 0;
    for (int u : plan.scaledTree.postOrderTraversal(plan.scaledTree.getNodeId(plan.rootEvent))) {
        if (plan.scaledTree.isLeaf(u)) continue;
        AncestorSubproblem sp;
        sp.eventName     = plan.scaledTree.nodes[u].name;
        sp.bfsRank       = bfsRankMap.at(sp.eventName);
        sp.postOrderRank = poRank++;

        for (int c : plan.scaledTree.nodes[u].children) {
            sp.ingroups.push_back(plan.scaledTree.nodes[c].name);
        }
        std::vector<std::string> rawOgs;
        if (plan.outgroupMap.count(sp.eventName)) {
            rawOgs = plan.outgroupMap.at(sp.eventName);
        }

        PhyloTree spanTree = extractSpanningSubtree(plan.scaledTree, sp.eventName, rawOgs);
        sp.scaledSpanningNewick     = spanTree.toNewick();
        sp.unscaledHalSubtreeNewick = extractImmediateStarSubtree(plan.origTree, sp.eventName).toNewick();

        TreeMetrics spanMetrics(spanTree);
        int ancSpanId = spanTree.getNodeId(sp.eventName);

        /* Sort outgroups from closest to furthest in `spanTree` (matches local_alignment.py:100) */
        sp.outgroups = rawOgs;
        std::stable_sort(sp.outgroups.begin(), sp.outgroups.end(),
                         [&](const std::string &a, const std::string &b) {
                             return spanMetrics.dist[ancSpanId][spanTree.getNodeId(a)] <
                                    spanMetrics.dist[ancSpanId][spanTree.getNodeId(b)];
                         });

        /* Ingroup pairwise distances in `spanTree` (matches get_event_pairs(ancestor_event, ingroup_events)) */
        for (size_t i = 0; i < sp.ingroups.size(); ++i) {
            for (size_t j = i + 1; j < sp.ingroups.size(); ++j) {
                int idA = spanTree.getNodeId(sp.ingroups[i]);
                int idB = spanTree.getNodeId(sp.ingroups[j]);
                sp.ingroupPairs.push_back({sp.ingroups[i], sp.ingroups[j], spanMetrics.dist[idA][idB]});
            }
        }

        /* Ingroup -> Outgroups distance chains */
        for (const auto &ig : sp.ingroups) {
            int idIg = spanTree.getNodeId(ig);
            auto &vec = sp.ingroupOutgroupChains[ig];
            for (const auto &og : sp.outgroups) {
                int idOg = spanTree.getNodeId(og);
                vec.push_back({ig, og, spanMetrics.dist[idIg][idOg]});
            }
        }

        /* Sum of two longest child branches of `ancSpanId` in `spanTree` (matches ingroup_divergence) */
        std::vector<double> childLens;
        for (int c : spanTree.nodes[ancSpanId].children) {
            childLens.push_back(spanTree.nodes[c].weightToParent.value_or(0.0));
        }
        std::sort(childLens.begin(), childLens.end(), std::greater<double>());
        if (childLens.size() >= 2) {
            sp.ingroupMaxTwoBranchDivergence = childLens[0] + childLens[1];
        }

        plan.subproblemsPostOrder.push_back(std::move(sp));
    }

    plan.bfsOrderIndices.resize(plan.subproblemsPostOrder.size());
    for (size_t i = 0; i < plan.subproblemsPostOrder.size(); ++i) {
        plan.bfsOrderIndices[i] = i;
    }
    std::sort(plan.bfsOrderIndices.begin(), plan.bfsOrderIndices.end(),
              [&](size_t a, size_t b) {
                  return plan.subproblemsPostOrder[a].bfsRank < plan.subproblemsPostOrder[b].bfsRank;
              });

    return plan;
}

} // namespace rc_engine
