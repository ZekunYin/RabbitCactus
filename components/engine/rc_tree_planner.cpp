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

static void postOrderRec(const PhyloTree &t, int startU, std::vector<int> &out) {
    if (startU < 0 || !t.nodes[startU].alive) return;
    struct Frame { int u; size_t nextChild; };
    std::vector<Frame> st;
    st.push_back({startU, 0});
    while (!st.empty()) {
        auto &f = st.back();
        const auto &ch = t.nodes[f.u].children;
        bool pushed = false;
        while (f.nextChild < ch.size()) {
            int c = ch[f.nextChild++];
            if (c >= 0 && t.nodes[c].alive) {
                st.push_back({c, 0});
                pushed = true;
                break;
            }
        }
        if (!pushed) {
            out.push_back(f.u);
            st.pop_back();
        }
    }
}

static void preOrderRec(const PhyloTree &t, int startU, std::vector<int> &out) {
    if (startU < 0 || !t.nodes[startU].alive) return;
    std::vector<int> st;
    st.push_back(startU);
    while (!st.empty()) {
        int u = st.back();
        st.pop_back();
        if (u < 0 || !t.nodes[u].alive) continue;
        out.push_back(u);
        const auto &ch = t.nodes[u].children;
        for (size_t i = ch.size(); i > 0; --i) {
            int c = ch[i - 1];
            if (c >= 0 && t.nodes[c].alive) st.push_back(c);
        }
    }
}

static void writeNewickRec(const PhyloTree &t, int startU, bool startIsRoot, std::string &out) {
    struct Frame {
        int u;
        bool isRoot;
        size_t nextChild;
        std::vector<int> liveChildren;
    };
    std::vector<Frame> st;
    auto makeFrame = [&](int u, bool isRoot) -> Frame {
        Frame f{u, isRoot, 0, {}};
        for (int c : t.nodes[u].children) {
            if (t.nodes[c].alive) f.liveChildren.push_back(c);
        }
        return f;
    };
    st.push_back(makeFrame(startU, startIsRoot));
    while (!st.empty()) {
        auto &f = st.back();
        if (!f.liveChildren.empty() && f.nextChild < f.liveChildren.size()) {
            if (f.nextChild == 0) out.push_back('(');
            else out.push_back(',');
            int c = f.liveChildren[f.nextChild++];
            st.push_back(makeFrame(c, false));
            continue;
        }
        if (!f.liveChildren.empty()) {
            out.push_back(')');
        }
        const auto &nd = t.nodes[f.u];
        if (!nd.name.empty()) {
            bool hasWs = false;
            for (char ch : nd.name) {
                if (std::isspace(static_cast<unsigned char>(ch))) { hasWs = true; break; }
            }
            if (hasWs) out.push_back('"');
            out += nd.name;
            if (hasWs) out.push_back('"');
        }
        if (!f.isRoot && nd.weightToParent.has_value()) {
            out.push_back(':');
            out += formatPythonFloat(*nd.weightToParent);
        }
        st.pop_back();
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

    std::vector<size_t> bracketMatch(s.size(), 0);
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
    struct ParseTask {
        size_t start;
        size_t len;
        int parentId;
    };
    std::vector<ParseTask> tasks;
    tasks.push_back({0, s.size() - 1, -1});

    while (!tasks.empty()) {
        ParseTask cur = tasks.back();
        tasks.pop_back();
        size_t start = cur.start;
        size_t len = cur.len;
        int parentId = cur.parentId;

        std::vector<std::pair<size_t, size_t>> childRanges;
        if (len > 0 && s[start] == '(') {
            size_t closeIdx = bracketMatch[start];
            size_t chLen    = closeIdx - start - 1;
            size_t curStart = start + 1;
            size_t end      = start + 1 + chLen;
            for (size_t i = curStart; i <= end; ++i) {
                if (i == end || s[i] == ',') {
                    childRanges.emplace_back(curStart, i - curStart);
                    curStart = i + 1;
                } else if (s[i] == '(') {
                    i = bracketMatch[i];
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

        for (size_t i = childRanges.size(); i > 0; --i) {
            tasks.push_back({childRanges[i - 1].first, childRanges[i - 1].second, id});
        }
    }
    tree.rebuildNameMap();
    return tree;
}

namespace {

/* O(N log N) Binary-Lifting & Euler-Tour Tree Metrics (0-ULP identical distances to legacy O(N^2) TreeMetrics) */
struct FastTreeMetrics {
    int n = 0;
    int logN = 1;
    bool allNonNegativeWeights = true;
    std::vector<int> depth;
    std::vector<double> rootDist;
    std::vector<int> tin;
    std::vector<int> tout;
    std::vector<int> childOrderInParent;
    std::vector<std::vector<int>> up;

    explicit FastTreeMetrics(const PhyloTree &t) : n(static_cast<int>(t.nodes.size())) {
        while ((1 << logN) <= std::max(1, n)) ++logN;
        depth.assign(n, 0);
        rootDist.assign(n, 0.0);
        tin.assign(n, 0);
        tout.assign(n, 0);
        childOrderInParent.assign(n, 0);
        up.assign(static_cast<size_t>(logN), std::vector<int>(n, 0));
        if (n == 0) return;

        for (int i = 0; i < n; ++i) {
            up[0][i] = i;
        }
        for (int u : t.breadthFirstTraversal()) {
            if (t.nodes[u].parent >= 0 && t.nodes[t.nodes[u].parent].alive) {
                int p = t.nodes[u].parent;
                double w = t.nodes[u].weightToParent.value_or(0.0);
                if (w < 0.0) allNonNegativeWeights = false;
                depth[u]    = depth[p] + 1;
                rootDist[u] = rootDist[p] + w;
                up[0][u]    = p;
            } else {
                up[0][u] = u;
            }
            for (size_t ci = 0; ci < t.nodes[u].children.size(); ++ci) {
                int c = t.nodes[u].children[ci];
                if (c >= 0 && c < n) {
                    childOrderInParent[c] = static_cast<int>(ci);
                }
            }
        }

        for (int k = 1; k < logN; ++k) {
            const auto &prev = up[static_cast<size_t>(k - 1)];
            auto &cur = up[static_cast<size_t>(k)];
            for (int u = 0; u < n; ++u) {
                cur[u] = prev[prev[u]];
            }
        }

        /* Iterative Euler tour for O(1) ancestor/same-path checks */
        int timer = 0;
        if (t.rootId >= 0 && t.rootId < n && t.nodes[t.rootId].alive) {
            struct Frame { int u; size_t nextIdx; };
            std::vector<Frame> st;
            st.push_back({t.rootId, 0});
            tin[t.rootId] = ++timer;
            while (!st.empty()) {
                auto &f = st.back();
                const auto &ch = t.nodes[f.u].children;
                bool pushed = false;
                while (f.nextIdx < ch.size()) {
                    int c = ch[f.nextIdx++];
                    if (c >= 0 && t.nodes[c].alive) {
                        tin[c] = ++timer;
                        st.push_back({c, 0});
                        pushed = true;
                        break;
                    }
                }
                if (!pushed) {
                    tout[f.u] = timer;
                    st.pop_back();
                }
            }
        }
    }

    inline bool isAncestorOrSame(int u, int v) const {
        return tin[u] <= tin[v] && tout[v] <= tout[u];
    }

    inline bool onSamePath(int u, int v) const {
        return isAncestorOrSame(u, v) || isAncestorOrSame(v, u);
    }

    inline int lca(int u, int v) const {
        if (isAncestorOrSame(u, v)) return u;
        if (isAncestorOrSame(v, u)) return v;
        int cur = u;
        for (int k = logN - 1; k >= 0; --k) {
            int cand = up[static_cast<size_t>(k)][cur];
            if (!isAncestorOrSame(cand, v)) {
                cur = cand;
            }
        }
        return up[0][cur];
    }

    inline double distWithLca(int u, int v, int w) const {
        return (rootDist[u] - rootDist[w]) + (rootDist[v] - rootDist[w]);
    }

    inline double dist(int u, int v) const {
        return distWithLca(u, v, lca(u, v));
    }

    inline int hopsWithLca(int u, int v, int w) const {
        return (depth[u] - depth[w]) + (depth[v] - depth[w]);
    }

    inline int hops(int u, int v) const {
        return hopsWithLca(u, v, lca(u, v));
    }

    /* Returns lower (child) endpoint of each undirected edge along u -> ... -> lca -> ... -> v in exact path order */
    std::vector<int> getUndirectedPathEdgeChildren(const PhyloTree &t, int u, int v) const {
        int w = lca(u, v);
        std::vector<int> edgeChildren;
        for (int x = u; x != w; x = t.nodes[x].parent) {
            edgeChildren.push_back(x);
        }
        size_t rightBegin = edgeChildren.size();
        for (int x = v; x != w; x = t.nodes[x].parent) {
            edgeChildren.push_back(x);
        }
        std::reverse(edgeChildren.begin() + static_cast<ptrdiff_t>(rightBegin), edgeChildren.end());
        return edgeChildren;
    }
};

/* Exact replica of GreedyOutgroup in cactus/progressive/outgroup.py, upgraded to O(N log N) */
class CppGreedyOutgroup {
public:
    CppGreedyOutgroup(const PhyloTree &tree, int subRootId, const std::string &chromInfoPath)
        : t_(tree), metrics_(tree), n_(static_cast<int>(tree.nodes.size())) {
        dagAdj_.resize(n_);
        invalidMask_.assign(n_, 0);
        for (int u : t_.breadthFirstTraversal()) {
            for (int c : t_.nodes[u].children) {
                dagAdj_[u].push_back(c);
            }
        }
        if (subRootId >= 0 && subRootId != t_.rootId) {
            std::vector<uint8_t> good(n_, 0);
            for (int x : t_.postOrderTraversal(subRootId)) good[x] = 1;
            for (int x : t_.postOrderTraversal()) {
                if (!t_.isLeaf(x) && !good[x]) {
                    invalidMask_[x] = 1;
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
        if (n_ <= 0) return;

        auto postOrderAll = t_.postOrderTraversal();

        /* 1. Iterative post-order DAG height table (exact match to original computeH) */
        std::vector<int> htable(n_, 0);
        {
            std::vector<uint8_t> state(n_, 0);
            struct HFrame { int u; size_t idx; };
            std::vector<HFrame> st;
            if (t_.rootId >= 0 && t_.rootId < n_) {
                st.push_back({t_.rootId, 0});
                state[t_.rootId] = 1;
            }
            while (!st.empty()) {
                auto &f = st.back();
                const auto &adj = dagAdj_[f.u];
                bool pushed = false;
                while (f.idx < adj.size()) {
                    int c = adj[f.idx++];
                    if (!state[c]) {
                        state[c] = 1;
                        st.push_back({c, 0});
                        pushed = true;
                        break;
                    }
                }
                if (!pushed) {
                    int mx = -1;
                    for (int c : adj) {
                        if (htable[c] > mx) mx = htable[c];
                    }
                    htable[f.u] = adj.empty() ? 0 : (mx + 1);
                    st.pop_back();
                }
            }
        }

        const double cladeFactor = (cladeDiscount > 0.0) ? (1.0 - std::min(cladeDiscount, 0.9999)) : 1.0;
        auto cladeScaleWithLca = [&](int source, int w) -> double {
            if (cladeDiscount <= 0.0) return 1.0;
            if (w < 0 || w == source) return 1.0;
            int tier = metrics_.depth[source] - metrics_.depth[w];
            if (tier <= 1) return 1.0;
            return 1.0 / std::pow(cladeFactor, tier - 1);
        };
        auto cladeScale = [&](int source, int sink) -> double {
            if (cladeDiscount <= 0.0) return 1.0;
            return cladeScaleWithLca(source, metrics_.lca(source, sink));
        };

        /* 2. O(N) bottom-up candidateSet qualification (replaces O(N) getLeaves per candidate test) */
        std::vector<uint8_t> isCandSink(n_, 1);
        if (candidateSet && !candidateSet->empty()) {
            std::vector<int> subLeaves(n_, 0);
            std::vector<int> subHits(n_, 0);
            for (int u : postOrderAll) {
                bool liveChild = false;
                for (int c : t_.nodes[u].children) {
                    if (t_.nodes[c].alive) {
                        liveChild = true;
                        subLeaves[u] += subLeaves[c];
                        subHits[u]   += subHits[c];
                    }
                }
                if (!liveChild) {
                    subLeaves[u] = 1;
                    subHits[u]   = candidateSet->count(t_.nodes[u].name) ? 1 : 0;
                }
                if (candidateSet->count(t_.nodes[u].name)) {
                    isCandSink[u] = 1;
                } else if (subLeaves[u] == 0) {
                    isCandSink[u] = 0;
                } else {
                    isCandSink[u] = ((static_cast<double>(subHits[u]) / static_cast<double>(subLeaves[u])) >=
                                     candidateChildFrac)
                                        ? 1
                                        : 0;
                }
            }
        }

        /* 3. Build node_chroms union bottom-up when --chromInfo is provided */
        std::vector<std::set<std::string>> nodeChroms;
        bool anyChroms = !chromMap_.empty();
        if (anyChroms) {
            nodeChroms.resize(n_);
            for (const auto &kv : chromMap_) {
                int id = t_.getNodeId(kv.first);
                nodeChroms[id].insert(kv.second.begin(), kv.second.end());
            }
            for (int u : postOrderAll) {
                if (t_.nodes[u].parent >= 0 && !nodeChroms[u].empty()) {
                    int p = t_.nodes[u].parent;
                    nodeChroms[p].insert(nodeChroms[u].begin(), nodeChroms[u].end());
                }
            }
        }

        auto checkChromSatisfied = [&](int nodeId) -> bool {
            if (!anyChroms || nodeChroms[nodeId].empty()) return true;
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

        std::vector<uint8_t> sourceSatisfied(n_, 1);
        if (anyChroms) {
            for (int u : postOrderAll) {
                if (!nodeChroms[u].empty() && !t_.isLeaf(u)) {
                    sourceSatisfied[u] = 0;
                }
            }
        }

        /* 4. Fast incremental DAG cycle detector: adding (source -> sink) forms a cycle iff sink reaches source.
         *    For leaf sinks (dagAdj_[sink].empty()), returns false in O(1) (1 instruction)! */
        std::vector<uint32_t> reachVis(n_, 0);
        uint32_t reachStamp = 0;
        std::vector<int> reachStack;
        auto wouldCreateCycle = [&](int source, int sink) -> bool {
            if (sink == source) return true;
            if (dagAdj_[sink].empty()) return false;
            if (++reachStamp == 0) {
                std::fill(reachVis.begin(), reachVis.end(), 0);
                reachStamp = 1;
            }
            reachStack.clear();
            reachVis[sink] = reachStamp;
            reachStack.push_back(sink);
            while (!reachStack.empty()) {
                int u = reachStack.back();
                reachStack.pop_back();
                for (int v : dagAdj_[u]) {
                    if (v == source) return true;
                    if (!dagAdj_[v].empty() && reachVis[v] != reachStamp) {
                        reachVis[v] = reachStamp;
                        reachStack.push_back(v);
                    }
                }
            }
            return false;
        };

        /* Reusable per-source scratch buffers for O(log N) best-first tree Dijkstra */
        std::vector<double> edgeWeight(n_, 0.0);
        for (int u = 0; u < n_; ++u) {
            edgeWeight[u] = t_.nodes[u].weightToParent.value_or(0.0);
        }
        std::vector<double> edgeScaleOnChild(n_, 1.0);
        std::vector<int> dirtyScaleEdges;
        std::vector<uint32_t> dijkstraVis(n_, 0);
        std::vector<uint32_t> consumedVis(n_, 0);
        uint32_t dijkstraStamp = 0;
        uint32_t consumedStamp = 0;

        struct ScaleSnapshot {
            std::vector<std::pair<int, double>> overrides; /*empty => initial unpenalized key0*/
        };

        auto evalHistoricalKey = [&](int source, int sink, const ScaleSnapshot &snap) -> double {
            int w = metrics_.lca(source, sink);
            double base = 0.0;
            if (snap.overrides.empty()) {
                base = metrics_.distWithLca(source, sink, w);
            } else {
                for (int ch : metrics_.getUndirectedPathEdgeChildren(t_, source, sink)) {
                    double sc = 1.0;
                    for (const auto &ov : snap.overrides) {
                        if (ov.first == ch) { sc = ov.second; break; }
                    }
                    base += edgeWeight[ch] * sc;
                }
            }
            if (cladeDiscount > 0.0) base *= cladeScaleWithLca(source, w);
            return base;
        };

        auto tryAcceptCandidate = [&](int source,
                                      int sink,
                                      double rawDist,
                                      bool &sourceFinished,
                                      bool &triggeredResort) {
            const std::string &sourceName = t_.nodes[source].name;
            const std::string &sinkName   = t_.nodes[sink].name;

            if (dagAdj_[source].empty()) sourceFinished = true;
            auto itExisting = ogMap_.find(sourceName);
            if (itExisting != ogMap_.end() && sourceSatisfied[source] &&
                static_cast<int>(itExisting->second.size()) >= maxNumOutgroups) {
                sourceFinished = true;
            }
            if (invalidMask_[sink]) return;
            if (!isCandSink[sink]) return;
            if (threshold.has_value() && !t_.isLeaf(sink) &&
                (htable[sink] - htable[source] + 1 > *threshold)) {
                return;
            }

            for (int x : dagAdj_[source]) {
                if (metrics_.onSamePath(x, sink)) {
                    return;
                }
            }

            if (!sourceFinished && !metrics_.onSamePath(source, sink)) {
                if (!wouldCreateCycle(source, sink)) {
                    dagAdj_[source].push_back(sink);
                    htable[source] = std::max(htable[source], htable[sink] + 1);
                    auto &ogVec = ogMap_[sourceName];
                    for (const auto &ex : ogVec) {
                        if (ex.first == sinkName) return;
                    }
                    ogVec.emplace_back(sinkName, rawDist);
                    if (overlapPenalty > 0.0) {
                        for (int ch : metrics_.getUndirectedPathEdgeChildren(t_, source, sink)) {
                            if (edgeScaleOnChild[ch] == 1.0) {
                                dirtyScaleEdges.push_back(ch);
                            }
                            edgeScaleOnChild[ch] *= overlapPenalty;
                        }
                        triggeredResort = true;
                    }
                    sourceSatisfied[source] = checkChromSatisfied(source) ? 1 : 0;
                    if (static_cast<int>(ogVec.size()) >= maxNumOutgroups && sourceSatisfied[source]) {
                        sourceFinished = true;
                    }
                }
            }
        };

        const bool canUseMonotoneTreeDijkstra =
            metrics_.allNonNegativeWeights && (cladeDiscount >= 0.0) && (overlapPenalty >= 0.0);

        struct HeapItem {
            double key;
            int node;
            int lca;
            double pathAcc;
            bool operator>(const HeapItem &o) const {
                if (key != o.key) return key > o.key;
                return node > o.node;
            }
        };
        std::priority_queue<HeapItem, std::vector<HeapItem>, std::greater<HeapItem>> minHeap;
        std::vector<HeapItem> tieBucket;

        for (int source : postOrderAll) {
            if (!t_.nodes[source].alive || source == t_.rootId) continue;
            /* Leaves never take outgroups (dagAdj_[leaf] is empty -> immediately finished) */
            if (dagAdj_[source].empty()) continue;

            const std::string &sourceName = t_.nodes[source].name;
            auto itPre = ogMap_.find(sourceName);
            if (itPre != ogMap_.end() && sourceSatisfied[source] &&
                static_cast<int>(itPre->second.size()) >= maxNumOutgroups) {
                continue;
            }

            /* Reset sparse edgeScales from previous source in O(|dirty|) */
            for (int ch : dirtyScaleEdges) edgeScaleOnChild[ch] = 1.0;
            dirtyScaleEdges.clear();

            if (!canUseMonotoneTreeDijkstra) {
                /* Fallback for non-standard negative branch weights: exact O(N log N) per-source vector sort */
                struct FallbackCand { double rawDist; int sink; };
                std::vector<FallbackCand> ordered;
                ordered.reserve(static_cast<size_t>(n_));
                for (int k = 0; k < n_; ++k) {
                    if (!t_.nodes[k].alive || k == t_.rootId) continue;
                    ordered.push_back({metrics_.dist(source, k), k});
                }
                auto curKey = [&](int sink, double rawD) -> double {
                    double base = dirtyScaleEdges.empty() ? rawD : 0.0;
                    if (!dirtyScaleEdges.empty()) {
                        for (int ch : metrics_.getUndirectedPathEdgeChildren(t_, source, sink)) {
                            base += edgeWeight[ch] * edgeScaleOnChild[ch];
                        }
                    }
                    return (cladeDiscount > 0.0) ? (base * cladeScale(source, sink)) : base;
                };
                std::stable_sort(ordered.begin(), ordered.end(), [&](const FallbackCand &a, const FallbackCand &b) {
                    return (a.rawDist * cladeScale(source, a.sink)) < (b.rawDist * cladeScale(source, b.sink));
                });
                bool sourceFinished = false;
                bool needsResort = false;
                size_t idx = 0;
                while (idx < ordered.size() && !sourceFinished) {
                    if (needsResort && overlapPenalty > 0.0) {
                        std::stable_sort(ordered.begin() + static_cast<ptrdiff_t>(idx), ordered.end(),
                                         [&](const FallbackCand &a, const FallbackCand &b) {
                                             return curKey(a.sink, a.rawDist) < curKey(b.sink, b.rawDist);
                                         });
                        needsResort = false;
                    }
                    FallbackCand cand = ordered[idx++];
                    tryAcceptCandidate(source, cand.sink, cand.rawDist, sourceFinished, needsResort);
                }
                continue;
            }

            /* Fast exact O(log N) best-first tree search from `source` */
            if (++consumedStamp == 0) {
                std::fill(consumedVis.begin(), consumedVis.end(), 0);
                consumedStamp = 1;
            }
            std::vector<ScaleSnapshot> scaleHistory;
            bool sourceFinished = false;

            while (!sourceFinished) {
                const bool useEdgeScales = !dirtyScaleEdges.empty();
                if (++dijkstraStamp == 0) {
                    std::fill(dijkstraVis.begin(), dijkstraVis.end(), 0);
                    dijkstraStamp = 1;
                }
                while (!minHeap.empty()) minHeap.pop();

                auto makeItem = [&](int v, int wLca, double pathAcc) -> HeapItem {
                    double base = useEdgeScales ? pathAcc : metrics_.distWithLca(source, v, wLca);
                    double key  = (cladeDiscount > 0.0) ? (base * cladeScaleWithLca(source, wLca)) : base;
                    return HeapItem{key, v, wLca, pathAcc};
                };

                auto expandNeighbors = [&](const HeapItem &cur) {
                    int u = cur.node;
                    int p = t_.nodes[u].parent;
                    if (p >= 0 && t_.nodes[p].alive && dijkstraVis[p] != dijkstraStamp) {
                        dijkstraVis[p] = dijkstraStamp;
                        /* Stepping up to parent(u) only occurs while u is an ancestor-or-same of source => new LCA is p */
                        double nextAcc = cur.pathAcc + edgeWeight[u] * edgeScaleOnChild[u];
                        minHeap.push(makeItem(p, p, nextAcc));
                    }
                    for (int c : t_.nodes[u].children) {
                        if (c >= 0 && t_.nodes[c].alive && dijkstraVis[c] != dijkstraStamp) {
                            dijkstraVis[c] = dijkstraStamp;
                            double nextAcc = cur.pathAcc + edgeWeight[c] * edgeScaleOnChild[c];
                            minHeap.push(makeItem(c, cur.lca, nextAcc));
                        }
                    }
                };

                dijkstraVis[source] = dijkstraStamp;
                minHeap.push(makeItem(source, source, 0.0));

                bool restartForResort = false;
                while (!minHeap.empty() && !sourceFinished && !restartForResort) {
                    const double minK = minHeap.top().key;
                    tieBucket.clear();
                    while (!minHeap.empty() && minHeap.top().key == minK) {
                        HeapItem top = minHeap.top();
                        minHeap.pop();
                        tieBucket.push_back(top);
                        expandNeighbors(top);
                    }

                    if (tieBucket.size() > 1) {
                        if (scaleHistory.empty()) {
                            std::sort(tieBucket.begin(), tieBucket.end(),
                                      [](const HeapItem &a, const HeapItem &b) { return a.node < b.node; });
                        } else {
                            std::sort(tieBucket.begin(), tieBucket.end(),
                                      [&](const HeapItem &a, const HeapItem &b) {
                                          for (size_t r = scaleHistory.size(); r > 0; --r) {
                                              double ka = evalHistoricalKey(source, a.node, scaleHistory[r - 1]);
                                              double kb = evalHistoricalKey(source, b.node, scaleHistory[r - 1]);
                                              if (ka != kb) return ka < kb;
                                          }
                                          return a.node < b.node;
                                      });
                        }
                    }

                    for (const HeapItem &hn : tieBucket) {
                        if (hn.node == t_.rootId) continue;
                        if (consumedVis[hn.node] == consumedStamp) continue;
                        consumedVis[hn.node] = consumedStamp;

                        ScaleSnapshot preSnap;
                        if (overlapPenalty > 0.0) {
                            preSnap.overrides.reserve(dirtyScaleEdges.size());
                            for (int ch : dirtyScaleEdges) {
                                preSnap.overrides.emplace_back(ch, edgeScaleOnChild[ch]);
                            }
                        }

                        bool triggeredResort = false;
                        double rawDist = metrics_.distWithLca(source, hn.node, hn.lca);
                        tryAcceptCandidate(source, hn.node, rawDist, sourceFinished, triggeredResort);

                        if (sourceFinished) break;
                        if (triggeredResort && overlapPenalty > 0.0) {
                            scaleHistory.push_back(std::move(preSnap));
                            restartForResort = true;
                            break;
                        }
                    }
                }

                if (!restartForResort) {
                    /* Heap exhausted without finding more valid outgroups */
                    break;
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
    FastTreeMetrics metrics_;
    int n_;
    std::vector<std::vector<int>> dagAdj_;
    std::vector<uint8_t> invalidMask_;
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

/* Exact replica of get_ancestor_scaled_tree in progressive_decomposition.py (O(N) bottom-up height) */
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
        const size_t n = scaled.nodes.size();
        std::vector<double> subHeight(n, 0.0);
        std::vector<uint8_t> hasLeaf(n, 0);
        for (int u : scaled.postOrderTraversal(rId)) {
            if (scaled.isLeaf(u)) {
                hasLeaf[static_cast<size_t>(u)] = 1;
                subHeight[static_cast<size_t>(u)] = 0.0;
            } else {
                for (int c : scaled.nodes[u].children) {
                    if (c >= 0 && scaled.nodes[c].alive && hasLeaf[static_cast<size_t>(c)]) {
                        hasLeaf[static_cast<size_t>(u)] = 1;
                        double cand = subHeight[static_cast<size_t>(c)] + scaled.nodes[c].weightToParent.value_or(0.0);
                        if (cand > subHeight[static_cast<size_t>(u)]) {
                            subHeight[static_cast<size_t>(u)] = cand;
                        }
                    }
                }
            }
        }
        for (int u : scaled.breadthFirstTraversal(rId)) {
            if (u != rId && scaled.nodes[u].parent >= 0 && hasLeaf[static_cast<size_t>(u)] &&
                scaled.nodes[u].weightToParent.has_value()) {
                double len = *scaled.nodes[u].weightToParent;
                if (len < *maxDiv) {
                    scaled.nodes[u].weightToParent = std::min(*maxDiv, len + subHeight[static_cast<size_t>(u)]);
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

struct SpanExtractScratch {
    std::vector<uint32_t> incMark;
    std::vector<uint32_t> targetMark;
    std::vector<int> oldToLocal;
    uint32_t curGen = 0;

    explicit SpanExtractScratch(size_t n) : incMark(n, 0), targetMark(n, 0), oldToLocal(n, -1) {}

    void nextGen() {
        if (++curGen == 0) {
            std::fill(incMark.begin(), incMark.end(), 0);
            std::fill(targetMark.begin(), targetMark.end(), 0);
            curGen = 1;
        }
    }
};

/* Exact O(|path|) replica of get_spanning_subtree(scaledTree, eventName, outgroupMap) */
static PhyloTree extractSpanningSubtree(const PhyloTree &scaledTree,
                                        const FastTreeMetrics &tm,
                                        SpanExtractScratch &scratch,
                                        const std::string &eventName,
                                        const std::vector<std::string> &outgroups) {
    const int rootId = scaledTree.getNodeId(eventName);
    scratch.nextGen();
    const uint32_t gen = scratch.curGen;

    std::vector<int> targetNodes;
    targetNodes.reserve(scaledTree.nodes[rootId].children.size() + outgroups.size());
    for (int c : scaledTree.nodes[rootId].children) {
        if (scaledTree.nodes[c].alive) {
            targetNodes.push_back(c);
            scratch.targetMark[static_cast<size_t>(c)] = gen;
        }
    }
    for (const auto &og : outgroups) {
        int ogId = scaledTree.getNodeId(og);
        targetNodes.push_back(ogId);
        scratch.targetMark[static_cast<size_t>(ogId)] = gen;
    }

    /* Mark all nodes on undirected paths between targetNodes[0] and targetNodes[1..] */
    std::vector<int> includedVec;
    auto markInc = [&](int x) {
        if (scratch.incMark[static_cast<size_t>(x)] != gen) {
            scratch.incMark[static_cast<size_t>(x)] = gen;
            includedVec.push_back(x);
        }
    };

    if (outgroups.empty()) {
        markInc(rootId);
        for (int c : targetNodes) markInc(c);
    } else if (!targetNodes.empty()) {
        int s0 = targetNodes[0];
        markInc(s0);
        for (size_t i = 1; i < targetNodes.size(); ++i) {
            int t = targetNodes[i];
            int w = tm.lca(s0, t);
            for (int x = s0; x != w; x = scaledTree.nodes[x].parent) markInc(x);
            markInc(w);
            for (int x = t; x != w; x = scaledTree.nodes[x].parent) markInc(x);
        }
    }

    const bool origRootIncluded = (scaledTree.rootId >= 0 &&
                                   scratch.incMark[static_cast<size_t>(scaledTree.rootId)] == gen);
    if (!origRootIncluded && scaledTree.rootId >= 0) {
        includedVec.push_back(scaledTree.rootId); /* dead placeholder at local index so root contraction matches 100% */
    }
    std::sort(includedVec.begin(), includedVec.end());

    /* Build compact local subgraph `span` containing ONLY `includedVec` in ascending original ID order */
    const int M = static_cast<int>(includedVec.size());
    PhyloTree span;
    span.nodes.resize(static_cast<size_t>(M));
    for (int k = 0; k < M; ++k) {
        int oldU = includedVec[static_cast<size_t>(k)];
        scratch.oldToLocal[static_cast<size_t>(oldU)] = k;
        bool isAlive = (scratch.incMark[static_cast<size_t>(oldU)] == gen) && scaledTree.nodes[oldU].alive;
        span.nodes[static_cast<size_t>(k)] = PhyloTree::Node{
            k,
            -1,
            scaledTree.nodes[oldU].name,
            scaledTree.nodes[oldU].weightToParent,
            {},
            isAlive
        };
    }
    span.rootId = (scaledTree.rootId >= 0) ? scratch.oldToLocal[static_cast<size_t>(scaledTree.rootId)] : 0;

    for (int k = 0; k < M; ++k) {
        int oldU = includedVec[static_cast<size_t>(k)];
        int oldP = scaledTree.nodes[oldU].parent;
        if (oldP >= 0) {
            int locP = scratch.oldToLocal[static_cast<size_t>(oldP)];
            if (locP >= 0) {
                span.nodes[static_cast<size_t>(k)].parent = locP;
                if (span.nodes[static_cast<size_t>(k)].alive) {
                    span.nodes[static_cast<size_t>(locP)].children.push_back(k);
                }
            }
        }
    }
    for (int k = 0; k < M; ++k) {
        auto &ch = span.nodes[static_cast<size_t>(k)].children;
        if (ch.size() > 1) {
            std::sort(ch.begin(), ch.end(), [&](int a, int b) {
                return tm.childOrderInParent[includedVec[static_cast<size_t>(a)]] <
                       tm.childOrderInParent[includedVec[static_cast<size_t>(b)]];
            });
        }
    }

    const int locEventRootId = (rootId >= 0) ? scratch.oldToLocal[static_cast<size_t>(rootId)] : -1;
    auto isLocTarget = [&](int locU) -> bool {
        int oldU = includedVec[static_cast<size_t>(locU)];
        return scratch.targetMark[static_cast<size_t>(oldU)] == gen;
    };

    /* Find top-most alive root in `span` (exact match to legacy lines 770-790) */
    while (!span.nodes[span.rootId].alive ||
           (span.nodes[span.rootId].children.size() == 1 && !isLocTarget(span.rootId) &&
            span.rootId != locEventRootId)) {
        if (!span.nodes[span.rootId].alive) {
            for (int i = 0; i < M; ++i) {
                if (span.nodes[i].alive && (span.nodes[i].parent < 0 || !span.nodes[span.nodes[i].parent].alive)) {
                    span.rootId = i;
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

    /* Contract internal unary nodes in ascending-ID order (0-ULP identical left-associative d1 + d2) */
    bool modified = true;
    while (modified) {
        modified = false;
        for (int u = 0; u < M; ++u) {
            if (!span.nodes[u].alive || u == span.rootId) continue;
            if (span.nodes[u].parent >= 0 && span.nodes[u].children.size() == 1 &&
                !isLocTarget(u) && u != locEventRootId) {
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

    /* Strip any children below `targetSet` */
    std::vector<int> deadStack;
    for (int oldT : targetNodes) {
        int locT = scratch.oldToLocal[static_cast<size_t>(oldT)];
        if (locT >= 0 && span.nodes[locT].alive) {
            deadStack.push_back(locT);
            while (!deadStack.empty()) {
                int x = deadStack.back();
                deadStack.pop_back();
                for (int ch : span.nodes[x].children) {
                    span.nodes[ch].alive = false;
                    deadStack.push_back(ch);
                }
                span.nodes[x].children.clear();
            }
        }
    }

    /* Reset scratch mapping in O(M) */
    for (int oldU : includedVec) {
        scratch.oldToLocal[static_cast<size_t>(oldU)] = -1;
    }

    /* Compact alive nodes into 0..K-1 */
    PhyloTree clean;
    struct CompactFrame { int oldU; int newParent; };
    std::vector<CompactFrame> cst;
    cst.push_back({span.rootId, -1});
    while (!cst.empty()) {
        CompactFrame f = cst.back();
        cst.pop_back();
        int newId = static_cast<int>(clean.nodes.size());
        clean.nodes.push_back(PhyloTree::Node{
            newId,
            f.newParent,
            span.nodes[f.oldU].name,
            (f.newParent < 0) ? std::nullopt : span.nodes[f.oldU].weightToParent,
            {},
            true
        });
        if (f.newParent >= 0) {
            clean.nodes[f.newParent].children.push_back(newId);
        } else {
            clean.rootId = newId;
        }
        const auto &ch = span.nodes[f.oldU].children;
        for (size_t i = ch.size(); i > 0; --i) {
            int oldC = ch[i - 1];
            if (span.nodes[oldC].alive) {
                cst.push_back({oldC, newId});
            }
        }
    }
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

    const FastTreeMetrics scaledMetrics(plan.scaledTree);
    SpanExtractScratch spanScratch(plan.scaledTree.nodes.size());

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

        PhyloTree spanTree = extractSpanningSubtree(plan.scaledTree, scaledMetrics, spanScratch, sp.eventName, rawOgs);
        sp.scaledSpanningNewick     = spanTree.toNewick();
        sp.unscaledHalSubtreeNewick = extractImmediateStarSubtree(plan.origTree, sp.eventName).toNewick();

        FastTreeMetrics spanMetrics(spanTree);
        int ancSpanId = spanTree.getNodeId(sp.eventName);

        /* Sort outgroups from closest to furthest in `spanTree` (matches local_alignment.py:100) */
        sp.outgroups = rawOgs;
        std::stable_sort(sp.outgroups.begin(), sp.outgroups.end(),
                         [&](const std::string &a, const std::string &b) {
                             return spanMetrics.dist(ancSpanId, spanTree.getNodeId(a)) <
                                    spanMetrics.dist(ancSpanId, spanTree.getNodeId(b));
                         });

        /* Ingroup pairwise distances in `spanTree` (matches get_event_pairs(ancestor_event, ingroup_events)) */
        for (size_t i = 0; i < sp.ingroups.size(); ++i) {
            for (size_t j = i + 1; j < sp.ingroups.size(); ++j) {
                int idA = spanTree.getNodeId(sp.ingroups[i]);
                int idB = spanTree.getNodeId(sp.ingroups[j]);
                sp.ingroupPairs.push_back({sp.ingroups[i], sp.ingroups[j], spanMetrics.dist(idA, idB)});
            }
        }

        /* Ingroup -> Outgroups distance chains */
        for (const auto &ig : sp.ingroups) {
            int idIg = spanTree.getNodeId(ig);
            auto &vec = sp.ingroupOutgroupChains[ig];
            for (const auto &og : sp.outgroups) {
                int idOg = spanTree.getNodeId(og);
                vec.push_back({ig, og, spanMetrics.dist(idIg, idOg)});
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
