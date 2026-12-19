#include "../../include/rc_core/rc_paffy_api.h"

#include <algorithm>
#include <atomic>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <omp.h>
#include <set>
#include <string>
#include <string_view>
#include <thread>
#include <unordered_map>
#include <vector>

extern "C" {
#include "../consolidated/deps/paffy/inc/paf.h"
}

struct RcPaffySeqMap {
    std::unordered_map<std::string, std::string> seqs;
};

namespace {

struct GapParams {
    int64_t open_cost;
    int64_t extend_cost;
};

static int64_t rc_gap_cost_fn(int64_t q_gap, int64_t t_gap, void *ctx) {
    const GapParams *gp = static_cast<const GapParams *>(ctx);
    return (q_gap + t_gap == 0) ? 0 : (gp->open_cost + gp->extend_cost * (q_gap + t_gap));
}

static inline int intcmp64(int64_t a, int64_t b) {
    return (a > b) ? 1 : ((a < b) ? -1 : 0);
}

static inline int64_t rc_paf_chain_weight(const Paf *p) {
    const int64_t floor_w = (p->num_matches > 0) ? p->num_matches : 1;
    return (p->score > floor_w) ? p->score : floor_w;
}

static inline void rc_invert_query_strand(Paf *p) {
    const int64_t s = p->query_start;
    p->query_start = -p->query_end;
    p->query_end   = -s;
}

static int paf_cmp_by_score_only_desc(const void *a, const void *b) {
    const Paf *p1 = static_cast<const Paf *>(a);
    const Paf *p2 = static_cast<const Paf *>(b);
    return intcmp64(p2->score, p1->score);
}

struct RcChainInputItem {
    Paf     *paf;
    size_t   orig_idx;
    uint64_t strand_ord;
};

struct RcChainNode {
    Paf         *paf;
    int64_t      score;
    RcChainNode *pChain;
    size_t       orig_idx;
    uint64_t     strand_ord;
    uint8_t      claimed;
};

struct RcBucketActiveLess {
    bool operator()(const RcChainNode *a, const RcChainNode *b) const {
        const Paf *p1 = a->paf;
        const Paf *p2 = b->paf;
        if (p1->target_end != p2->target_end) return p1->target_end < p2->target_end;
        if (p1->query_end != p2->query_end) return p1->query_end < p2->query_end;
        if (p1->query_start != p2->query_start) return p1->query_start < p2->query_start;
        if (p1->target_start != p2->target_start) return p1->target_start < p2->target_start;
        return a->strand_ord < b->strand_ord;
    }
};

struct RcBucketChainScoreGreater {
    bool operator()(const RcChainNode *c1, const RcChainNode *c2) const {
        if (c1->score != c2->score) return c1->score > c2->score;
        const Paf *p1 = c1->paf;
        const Paf *p2 = c2->paf;
        if (p1->query_start != p2->query_start) return p1->query_start > p2->query_start;
        if (p1->target_start != p2->target_start) return p1->target_start > p2->target_start;
        if (p1->query_end != p2->query_end) return p1->query_end > p2->query_end;
        if (p1->target_end != p2->target_end) return p1->target_end > p2->target_end;
        return c1->strand_ord > c2->strand_ord;
    }
};

struct RcGlobalChainScoreGreater {
    bool operator()(const RcChainNode *c1, const RcChainNode *c2) const {
        if (c1->score != c2->score) return c1->score > c2->score;
        const Paf *p1 = c1->paf;
        const Paf *p2 = c2->paf;
        if (p1->query_start != p2->query_start) return p1->query_start > p2->query_start;
        if (p1->target_start != p2->target_start) return p1->target_start > p2->target_start;
        if (p1->query_end != p2->query_end) return p1->query_end > p2->query_end;
        if (p1->target_end != p2->target_end) return p1->target_end > p2->target_end;
        int tk = std::strcmp(p1->target_name, p2->target_name);
        if (tk != 0) return tk > 0;
        return c1->strand_ord > c2->strand_ord;
    }
};

struct SvPairHash {
    size_t operator()(const std::pair<std::string_view, std::string_view> &k) const noexcept {
        size_t h1 = std::hash<std::string_view>{}(k.first);
        size_t h2 = std::hash<std::string_view>{}(k.second);
        return h1 ^ (h2 + 0x9e3779b97f4a7c15ULL + (h1 << 6) + (h1 >> 2));
    }
};

static int64_t compute_exact_chain_score(const RcChainNode *head, const GapParams &gp) {
    const Paf *p = head->paf;
    int64_t total_score = rc_paf_chain_weight(p);
    const RcChainNode *cur = head;
    while (cur->pChain != nullptr) {
        const Paf *q = p;
        p = cur->pChain->paf;
        const int64_t qg = q->query_start - p->query_end;
        const int64_t tg = q->target_start - p->target_end;
        const int64_t g  = (qg + tg == 0) ? 0 : (gp.open_cost + gp.extend_cost * (qg + tg));
        total_score += rc_paf_chain_weight(p) - g;
        cur = cur->pChain;
    }
    return total_score;
}

static void rc_chain_one_strand_parallel(const std::vector<RcChainInputItem> &items,
                                         const GapParams &gp,
                                         int64_t max_gap_length,
                                         int threads,
                                         int64_t &chain_id,
                                         std::vector<std::pair<Paf *, size_t>> &out_ordered) {
    if (items.empty()) return;

    std::unordered_map<std::pair<std::string_view, std::string_view>, size_t, SvPairHash> bMap;
    bMap.reserve(items.size() / 8u + 16u);
    std::vector<std::vector<RcChainInputItem>> buckets;
    for (const auto &it : items) {
        std::pair<std::string_view, std::string_view> key{it.paf->query_name, it.paf->target_name};
        auto [mit, ins] = bMap.emplace(key, buckets.size());
        if (ins) buckets.emplace_back();
        buckets[mit->second].push_back(it);
    }

    const size_t nBuckets = buckets.size();
    std::vector<size_t> bucketOff(nBuckets + 1u, 0);
    for (size_t b = 0; b < nBuckets; ++b) {
        bucketOff[b + 1u] = bucketOff[b] + buckets[b].size();
    }

    std::vector<RcChainNode> nodeArena(items.size());
    std::vector<std::vector<RcChainNode *>> bucketPeeled(nBuckets);

    const int useThreads = std::max(1, std::min<int>(threads, static_cast<int>(nBuckets)));
    #pragma omp parallel for num_threads(useThreads) schedule(dynamic, 1)
    for (size_t b = 0; b < nBuckets; ++b) {
        auto &bItems = buckets[b];
        const size_t K = bItems.size();
        std::sort(bItems.begin(), bItems.end(), [](const RcChainInputItem &x, const RcChainInputItem &y) {
            const Paf *p1 = x.paf;
            const Paf *p2 = y.paf;
            if (p1->query_start != p2->query_start) return p1->query_start < p2->query_start;
            if (p1->query_end != p2->query_end) return p1->query_end < p2->query_end;
            if (p1->target_start != p2->target_start) return p1->target_start < p2->target_start;
            if (p1->target_end != p2->target_end) return p1->target_end < p2->target_end;
            return x.strand_ord < y.strand_ord;
        });

        RcChainNode *nodes = &nodeArena[bucketOff[b]];
        std::set<RcChainNode *, RcBucketActiveLess> active;
        std::vector<std::set<RcChainNode *, RcBucketActiveLess>::iterator> toRemove;
        toRemove.reserve(64);

        Paf probePaf{};
        probePaf.query_end    = INT64_MAX;
        probePaf.query_start  = INT64_MAX;
        probePaf.target_start = INT64_MAX;
        RcChainNode probeNode{&probePaf, 0, nullptr, 0, UINT64_MAX, 0};

        for (size_t k = 0; k < K; ++k) {
            Paf *paf = bItems[k].paf;
            const int64_t w = rc_paf_chain_weight(paf);
            RcChainNode *cur = &nodes[k];
            cur->paf        = paf;
            cur->score      = w;
            cur->pChain     = nullptr;
            cur->orig_idx   = bItems[k].orig_idx;
            cur->strand_ord = bItems[k].strand_ord;
            cur->claimed    = 0;

            probePaf.target_end = paf->target_start;
            auto it = active.upper_bound(&probeNode);
            toRemove.clear();

            while (it != active.begin()) {
                --it;
                RcChainNode *pChain = *it;
                const Paf *pp = pChain->paf;

                if (paf->query_start < pp->query_end) {
                    continue;
                }
                if (paf->query_start - pp->query_end > max_gap_length) {
                    toRemove.push_back(it);
                    continue;
                }
                if (paf->target_start < pp->target_end) {
                    continue;
                }
                if (paf->target_start - pp->target_end > max_gap_length) {
                    break;
                }
                const int64_t qg = paf->query_start - pp->query_end;
                const int64_t tg = paf->target_start - pp->target_end;
                const int64_t g  = (qg + tg == 0) ? 0 : (gp.open_cost + gp.extend_cost * (qg + tg));
                const int64_t cand_score = w + pChain->score - g;
                if (g < w && cand_score > cur->score) {
                    cur->score  = cand_score;
                    cur->pChain = pChain;
                }
            }

            active.insert(cur);
            for (auto erIt : toRemove) {
                active.erase(erIt);
            }
        }

        std::vector<RcChainNode *> order(K);
        for (size_t k = 0; k < K; ++k) order[k] = &nodes[k];
        std::sort(order.begin(), order.end(), RcBucketChainScoreGreater{});

        auto &peeled = bucketPeeled[b];
        for (RcChainNode *head : order) {
            if (head->claimed) continue;
            head->claimed = 1;
            peeled.push_back(head);
            RcChainNode *walk = head;
            while (walk->pChain != nullptr) {
                if (walk->pChain->claimed) {
                    walk->pChain = nullptr;
                    break;
                }
                walk = walk->pChain;
                walk->claimed = 1;
            }
        }
    }

    size_t totPeeled = 0;
    for (const auto &v : bucketPeeled) totPeeled += v.size();
    std::vector<RcChainNode *> allPeeled;
    allPeeled.reserve(totPeeled);
    for (auto &v : bucketPeeled) {
        allPeeled.insert(allPeeled.end(), v.begin(), v.end());
    }
    std::sort(allPeeled.begin(), allPeeled.end(), RcGlobalChainScoreGreater{});

    out_ordered.reserve(items.size());
    for (RcChainNode *head : allPeeled) {
        const int64_t cscore = compute_exact_chain_score(head, gp);
        const int64_t cid    = chain_id++;
        for (RcChainNode *c = head; c != nullptr; c = c->pChain) {
            c->paf->chain_id    = cid;
            c->paf->chain_score = cscore;
            out_ordered.emplace_back(c->paf, c->orig_idx);
        }
    }
}

/* 100% bit-exact OpenMP parallel replacement for single-threaded `paf_chain` */
static stList *rc_paffy_chain_parallel(const std::vector<Paf *> &in_pafs,
                                       const GapParams &gp,
                                       int64_t max_gap_length,
                                       float percentage_to_trim,
                                       int threads) {
    stList *res = stList_construct();
    if (in_pafs.empty()) return res;

    const size_t n = in_pafs.size();
    std::vector<int64_t> trims(n, 0);

    #pragma omp parallel for num_threads(threads) schedule(static)
    for (size_t i = 0; i < n; ++i) {
        Paf *p = in_pafs[i];
        int64_t max_q_trim = (p->query_end - p->query_start) * percentage_to_trim;
        int64_t max_t_trim = (p->target_end - p->target_start) * percentage_to_trim;
        int64_t trim = ((max_q_trim < max_t_trim) ? max_q_trim : max_t_trim) / 2;
        p->query_start  += trim;
        p->query_end    -= trim;
        p->target_start += trim;
        p->target_end   -= trim;
        trims[i]         = trim;
        if (!p->same_strand) {
            rc_invert_query_strand(p);
        }
    }

    std::vector<RcChainInputItem> posItems;
    std::vector<RcChainInputItem> negItems;
    posItems.reserve(n);
    negItems.reserve(n);
    uint64_t posOrd = 0, negOrd = 0;
    for (size_t i = 0; i < n; ++i) {
        Paf *p = in_pafs[i];
        if (p) {
            if (p->same_strand) posItems.push_back(RcChainInputItem{p, i, posOrd++});
            else                negItems.push_back(RcChainInputItem{p, i, negOrd++});
        }
    }

    int64_t chain_id = 0;
    std::vector<std::pair<Paf *, size_t>> posOut, negOut;
    rc_chain_one_strand_parallel(posItems, gp, max_gap_length, threads, chain_id, posOut);
    rc_chain_one_strand_parallel(negItems, gp, max_gap_length, threads, chain_id, negOut);

    #pragma omp parallel for num_threads(threads) schedule(static)
    for (size_t i = 0; i < posOut.size(); ++i) {
        Paf *p = posOut[i].first;
        const int64_t tr = trims[posOut[i].second];
        p->query_start  -= tr;
        p->query_end    += tr;
        p->target_start -= tr;
        p->target_end   += tr;
        paf_check(p);
    }

    #pragma omp parallel for num_threads(threads) schedule(static)
    for (size_t i = 0; i < negOut.size(); ++i) {
        Paf *p = negOut[i].first;
        rc_invert_query_strand(p);
        const int64_t tr = trims[negOut[i].second];
        p->query_start  -= tr;
        p->query_end    += tr;
        p->target_start -= tr;
        p->target_end   += tr;
        paf_check(p);
    }

    for (const auto &pr : posOut) stList_append(res, pr.first);
    for (const auto &pr : negOut) stList_append(res, pr.first);
    stList_sort(res, paf_cmp_by_score_only_desc);
    return res;
}

/* Exact match to paf_tile.c:28 paf_cmp_by_descending_score */
static int paf_cmp_by_descending_score_exact(const void *a, const void *b) {
    const Paf *p1 = static_cast<const Paf *>(a);
    const Paf *p2 = static_cast<const Paf *>(b);
    return p1->chain_score > p2->chain_score ? -1 : (p1->chain_score < p2->chain_score ? 1 :
                                                     (p1->score > p2->score ? -1 :
                                                      (p1->score < p2->score ? 1 : 0)));
}

static int64_t compute_median_tile_level(const uint16_t *counts, Paf *paf) {
    uint16_t max_level = 0;
    for (int64_t k = paf->query_start; k < paf->query_end; ++k) {
        if (counts[k] > max_level) max_level = counts[k];
    }
    std::vector<int64_t> level_counts(static_cast<size_t>(max_level) + 2u, 0);
    int64_t i = 0, matches = 0;
    for (int64_t ci = 0; ci < cigar_count(paf->cigar); ++ci) {
        CigarRecord *c = cigar_get(paf->cigar, ci);
        if (c->op != query_delete) {
            if (c->op != query_insert) {
                for (int64_t j = 0; j < c->length; ++j) {
                    int64_t k = paf->same_strand ? (paf->query_start + i + j)
                                                 : (paf->query_end - 1 - (i + j));
                    level_counts[counts[k]]++;
                    matches++;
                }
            }
            i += c->length;
        }
    }
    if (matches == 0) {
        return INT16_MAX;
    }
    int64_t acc = 0;
    for (int64_t lv = 0; lv <= max_level; ++lv) {
        acc += level_counts[static_cast<size_t>(lv)];
        if (acc >= matches / 2.0) {
            return lv;
        }
    }
    return INT16_MAX;
}

static Paf *clone_paf_record(const Paf *src) {
    char *s = paf_print(const_cast<Paf *>(src));
    Paf *cp = paf_parse(s, false);
    std::free(s);
    return cp;
}

static void serialize_paf_vector_parallel(const std::vector<Paf *> &kept,
                                          int threads,
                                          char **out_paf_buf,
                                          size_t *out_len) {
    const size_t nKept = kept.size();
    if (nKept == 0) {
        char *empty = static_cast<char *>(std::calloc(1, 1));
        *out_paf_buf = empty;
        *out_len     = 0;
        return;
    }
    std::vector<char *> printed(nKept, nullptr);
    std::vector<size_t> lengths(nKept, 0);

    #pragma omp parallel for num_threads(threads) schedule(dynamic, 256)
    for (size_t i = 0; i < nKept; ++i) {
        char *s = paf_print(kept[i]);
        lengths[i] = std::strlen(s);
        printed[i] = s;
        paf_destruct(kept[i]);
    }

    size_t totalBytes = 0;
    std::vector<size_t> offsets(nKept, 0);
    for (size_t i = 0; i < nKept; ++i) {
        offsets[i] = totalBytes;
        totalBytes += lengths[i] + 1u;
    }

    char *outBuf = static_cast<char *>(std::malloc(totalBytes + 1u));
    if (!outBuf) {
        for (char *s : printed) { if (s) std::free(s); }
        *out_paf_buf = nullptr;
        *out_len     = 0;
        return;
    }
    #pragma omp parallel for num_threads(threads) schedule(static)
    for (size_t i = 0; i < nKept; ++i) {
        std::memcpy(outBuf + offsets[i], printed[i], lengths[i]);
        outBuf[offsets[i] + lengths[i]] = '\n';
        std::free(printed[i]);
    }
    outBuf[totalBytes] = '\0';
    *out_paf_buf = outBuf;
    *out_len     = totalBytes;
}

} // namespace

extern "C" int rc_paffy_pipeline_mem(const char *in_paf_buf,
                                     size_t in_len,
                                     const RcPaffyChainParams *params,
                                     char **out_paf_buf,
                                     size_t *out_len) {
    if (!out_paf_buf || !out_len) return -1;
    *out_paf_buf = nullptr;
    *out_len     = 0;

    RcPaffyChainParams cfg;
    if (params) {
        cfg = *params;
    } else {
        rc_paffy_params_init_default(&cfg);
    }
    const int threads = (cfg.threads > 0) ? cfg.threads : omp_get_max_threads();

    if (!in_paf_buf || in_len == 0) {
        char *empty = static_cast<char *>(std::calloc(1, 1));
        *out_paf_buf = empty;
        *out_len     = 0;
        return 0;
    }

    /* 1. Index line spans and parse PAF records in parallel (keep CIGAR as string for fast chaining) */
    std::vector<std::pair<const char *, size_t>> lines;
    {
        const char *p   = in_paf_buf;
        const char *end = in_paf_buf + in_len;
        while (p < end) {
            const char *nl = static_cast<const char *>(std::memchr(p, '\n', static_cast<size_t>(end - p)));
            const char *le = nl ? nl : end;
            size_t l = static_cast<size_t>(le - p);
            if (l > 0 && p[l - 1] == '\r') --l;
            if (l > 0) lines.emplace_back(p, l);
            p = nl ? (nl + 1) : end;
        }
    }

    const size_t nLines = lines.size();
    std::vector<Paf *> parsed(nLines, nullptr);
    #pragma omp parallel num_threads(threads)
    {
        std::string lineBuf;
        #pragma omp for schedule(dynamic, 256)
        for (size_t i = 0; i < nLines; ++i) {
            lineBuf.assign(lines[i].first, lines[i].second);
            parsed[i] = paf_parse(&lineBuf[0], /*parse_cigar_string=*/false);
        }
    }

    /* 2. Exact OpenMP parallel `paffy chain` (preserves global chain_id numbering and stList_sort order) */
    GapParams gp{cfg.chain_gap_open, cfg.chain_gap_extend};
    std::vector<Paf *> validIn;
    validIn.reserve(nLines);
    for (size_t i = 0; i < nLines; ++i) {
        if (parsed[i]) validIn.push_back(parsed[i]);
    }
    stList *chainedList = rc_paffy_chain_parallel(validIn, gp, cfg.max_gap_length, cfg.trim_fraction_chain, threads);

    /* 3. Exact `paffy tile` with OpenMP per-query parallelism */
    if (cfg.do_tile && stList_length(chainedList) > 0) {
        stList_sort(chainedList, paf_cmp_by_descending_score_exact);
        const int64_t nChained = stList_length(chainedList);

        std::unordered_map<std::string, size_t> qMap;
        std::vector<std::vector<Paf *>> qBuckets;
        for (int64_t i = 0; i < nChained; ++i) {
            Paf *p = static_cast<Paf *>(stList_get(chainedList, i));
            auto [it, ins] = qMap.emplace(p->query_name, qBuckets.size());
            if (ins) qBuckets.emplace_back();
            qBuckets[it->second].push_back(p);
        }

        #pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
        for (size_t q = 0; q < qBuckets.size(); ++q) {
            auto &vec = qBuckets[q];
            const int64_t qLen = vec[0]->query_length;
            std::vector<uint16_t> counts(static_cast<size_t>(qLen), 0);
            SequenceCountArray sca;
            sca.name   = vec[0]->query_name;
            sca.length = qLen;
            sca.counts = counts.data();
            for (Paf *p : vec) {
                Cigar *cig = (p->cigar != nullptr) ? p->cigar : cigar_parse(p->cigar_string);
                p->cigar = cig;
                increase_alignment_level_counts(&sca, p);
                p->tile_level = compute_median_tile_level(counts.data(), p);
                if (p->type == '\0' && p->tile_level != -1) {
                    p->type = (p->tile_level > 1) ? 'S' : 'P';
                }
                if (!cfg.do_trim_tails) {
                    cigar_destruct(cig);
                    p->cigar = nullptr;
                }
            }
        }
    }

    const int64_t nRecs = stList_length(chainedList);
    std::vector<Paf *> work(static_cast<size_t>(nRecs));
    for (int64_t i = 0; i < nRecs; ++i) {
        work[static_cast<size_t>(i)] = static_cast<Paf *>(stList_get(chainedList, i));
    }
    stList_setDestructor(chainedList, nullptr);
    stList_destruct(chainedList);

    /* 4. Parallel `paffy trim` */
    if (cfg.do_trim_tails && !work.empty()) {
        #pragma omp parallel for num_threads(threads) schedule(dynamic, 256)
        for (size_t i = 0; i < work.size(); ++i) {
            Paf *p = work[i];
            if (p->cigar == nullptr && p->cigar_string != nullptr) {
                p->cigar = cigar_parse(p->cigar_string);
                std::free(p->cigar_string);
                p->cigar_string = nullptr;
            }
            if (cfg.trim_by_identity) {
                paf_trim_unreliable_tails(p, cfg.trim_identity_frac, cfg.trim_end_frac);
            } else {
                paf_trim_end_fraction(p, cfg.trim_end_frac);
            }
        }
    }

    /* 5. Optional full Cactus `chain_tile_trim_filter_one_contig` secondary/primary rechain + score filter */
    if (cfg.cactus_filter_mode) {
        std::vector<Paf *> outOrder;
        outOrder.reserve(work.size());

        std::vector<Paf *> primariesIn;
        for (Paf *p : work) {
            /* Match paf_filter.c:129 exact NaN behavior when paffy trim shrinks an alignment to 0 aligned bases! */
            int64_t matches = 0, mismatches = 0, qi = 0, qd = 0, qib = 0, qdb = 0;
            if (p->cigar == nullptr && p->cigar_string != nullptr) {
                p->cigar = cigar_parse(p->cigar_string);
            }
            paf_stats_calc(p, &matches, &mismatches, &qi, &qd, &qib, &qdb, true);
            const bool zeroAligned = ((matches + mismatches) == 0);

            /* Ensure cigar_string is synchronized if trimmed */
            if (p->cigar != nullptr) {
                Paf *flat = clone_paf_record(p);
                paf_destruct(p);
                p = flat;
            }
            if (zeroAligned || p->tile_level > 1) {
                if (cfg.output_secondary_alignments) {
                    p->type = 'S';
                    outOrder.push_back(p);
                } else {
                    paf_destruct(p);
                }
            } else {
                primariesIn.push_back(p);
            }
        }

        if (!primariesIn.empty()) {
            stList *pRechained = rc_paffy_chain_parallel(primariesIn, gp, cfg.max_gap_length, cfg.trim_fraction_chain, threads);

            const int64_t m = stList_length(pRechained);
            std::vector<Paf *> demoted;
            for (int64_t i = 0; i < m; ++i) {
                Paf *p = static_cast<Paf *>(stList_get(pRechained, i));
                if (p->chain_score >= cfg.min_primary_chain_score) {
                    p->type = 'P';
                    outOrder.push_back(p);
                } else if (cfg.output_secondary_alignments) {
                    p->type = 'S';
                    if (p->tile_level == 1) p->tile_level = 2;
                    demoted.push_back(p);
                } else {
                    paf_destruct(p);
                }
            }
            for (Paf *d : demoted) outOrder.push_back(d);
            stList_setDestructor(pRechained, nullptr);
            stList_destruct(pRechained);
        }

        serialize_paf_vector_parallel(outOrder, threads, out_paf_buf, out_len);
        return 0;
    }

    /* Standard filter by max_tile_level if requested (preserving exact pipeline order!) */
    std::vector<Paf *> kept;
    kept.reserve(work.size());
    for (Paf *p : work) {
        if (cfg.max_tile_level > 0 && p->tile_level > cfg.max_tile_level) {
            paf_destruct(p);
        } else {
            kept.push_back(p);
        }
    }

    serialize_paf_vector_parallel(kept, threads, out_paf_buf, out_len);
    return 0;
}

extern "C" RcPaffySeqMap *rc_paffy_seqmap_from_mem(const char *fasta_buf, size_t fasta_len) {
    auto *m = new RcPaffySeqMap();
    if (!fasta_buf || fasta_len == 0) return m;

    const char *p   = fasta_buf;
    const char *end = fasta_buf + fasta_len;
    std::string curHeader;
    std::string curSeq;
    bool haveHeader = false;

    while (p < end) {
        const char *nl = static_cast<const char *>(std::memchr(p, '\n', static_cast<size_t>(end - p)));
        const char *le = nl ? nl : end;
        size_t len = static_cast<size_t>(le - p);

        if (len > 0 && p[0] == '>') {
            if (haveHeader) {
                m->seqs[curHeader] = std::move(curSeq);
                curSeq.clear();
            }
            size_t hlen = len - 1;
            if (hlen > 0 && p[1 + hlen - 1] == '\r') --hlen;
            curHeader.assign(p + 1, hlen);
            haveHeader = true;
        } else if (haveHeader && len > 0) {
            /* Fast path: no spaces or tabs on sequence line */
            bool hasWs = false;
            for (size_t k = 0; k < len; ++k) {
                char c = p[k];
                if (c == ' ' || c == '\t' || c == '\r') { hasWs = true; break; }
            }
            if (!hasWs) {
                curSeq.append(p, len);
            } else {
                for (size_t k = 0; k < len; ++k) {
                    char c = p[k];
                    if (c != ' ' && c != '\t' && c != '\r') curSeq.push_back(c);
                }
            }
        }
        p = nl ? (nl + 1) : end;
    }
    if (haveHeader) {
        m->seqs[curHeader] = std::move(curSeq);
    }
    return m;
}

extern "C" RcPaffySeqMap *rc_paffy_seqmap_load_fasta(const char *fasta_path) {
    if (!fasta_path) return nullptr;
    FILE *fp = std::fopen(fasta_path, "rb");
    if (!fp) return nullptr;
    if (std::fseek(fp, 0, SEEK_END) != 0) {
        std::fclose(fp);
        return nullptr;
    }
    long sz = std::ftell(fp);
    if (sz < 0) {
        std::fclose(fp);
        return nullptr;
    }
    std::rewind(fp);
    std::string buf(static_cast<size_t>(sz), '\0');
    if (sz > 0) {
        size_t nr = std::fread(&buf[0], 1, static_cast<size_t>(sz), fp);
        buf.resize(nr);
    }
    std::fclose(fp);
    return rc_paffy_seqmap_from_mem(buf.data(), buf.size());
}

extern "C" void rc_paffy_seqmap_destroy(RcPaffySeqMap *map) {
    delete map;
}

namespace {

static inline void dechunk_coords_inplace(char **contig_ptr, int64_t *start, int64_t *end, int64_t *length) {
    char *contig = *contig_ptr;
    char *p_last = std::strrchr(contig, '|');
    if (p_last != nullptr && p_last > contig) {
        char *end1 = nullptr;
        long long off_start = std::strtoll(p_last + 1, &end1, 10);
        if (end1 != p_last + 1 && *end1 == '\0') {
            *p_last = '\0';
            char *p_prev = std::strrchr(contig, '|');
            if (p_prev != nullptr) {
                char *end2 = nullptr;
                long long orig_len = std::strtoll(p_prev + 1, &end2, 10);
                if (end2 != p_prev + 1 && *end2 == '\0') {
                    *p_prev = '\0';
                    *start += static_cast<int64_t>(off_start);
                    *end   += static_cast<int64_t>(off_start);
                    *length = static_cast<int64_t>(orig_len);
                    return;
                }
            }
            *p_last = '|';
        }
    }
    Interval *iv = decode_fasta_header(contig);
    std::free(*contig_ptr);
    *contig_ptr = iv->name;
    *start += iv->start;
    *end   += iv->start;
    *length = iv->length;
    std::free(iv);
}

static inline const char *lookup_seq_two_maps(const std::string &name,
                                              const RcPaffySeqMap *primary,
                                              const RcPaffySeqMap *secondary) {
    if (primary) {
        auto it = primary->seqs.find(name);
        if (it != primary->seqs.end()) return it->second.c_str();
    }
    if (secondary && secondary != primary) {
        auto it = secondary->seqs.find(name);
        if (it != secondary->seqs.end()) return it->second.c_str();
    }
    return nullptr;
}

} // namespace

extern "C" int rc_paffy_left_align_dechunk_mem(const char *in_paf_buf,
                                               size_t in_len,
                                               const RcPaffySeqMap *target_seqs,
                                               const RcPaffySeqMap *query_seqs,
                                               int align_mode,
                                               bool dechunk_query,
                                               bool dechunk_target,
                                               int threads,
                                               char **out_paf_buf,
                                               size_t *out_len) {
    if (!out_paf_buf || !out_len) return -1;
    *out_paf_buf = nullptr;
    *out_len     = 0;

    if (!in_paf_buf || in_len == 0) {
        char *empty = static_cast<char *>(std::calloc(1, 1));
        *out_paf_buf = empty;
        *out_len     = 0;
        return 0;
    }

    const int useThreads = (threads > 0) ? threads : static_cast<int>(std::max(1u, std::thread::hardware_concurrency()));

    std::vector<std::pair<const char *, size_t>> lines;
    {
        const char *p   = in_paf_buf;
        const char *end = in_paf_buf + in_len;
        while (p < end) {
            const char *nl = static_cast<const char *>(std::memchr(p, '\n', static_cast<size_t>(end - p)));
            const char *le = nl ? nl : end;
            size_t l = static_cast<size_t>(le - p);
            if (l > 0 && p[l - 1] == '\r') --l;
            if (l > 0) lines.emplace_back(p, l);
            p = nl ? (nl + 1) : end;
        }
    }

    const size_t nLines = lines.size();
    if (nLines == 0) {
        char *empty = static_cast<char *>(std::calloc(1, 1));
        *out_paf_buf = empty;
        *out_len     = 0;
        return 0;
    }

    std::vector<char *> printed(nLines, nullptr);
    std::vector<size_t> lengths(nLines, 0);
    std::atomic<int> errCode{0};

    /* Fuse parse -> canonical/left_align -> dechunk -> paf_print in a single std::thread pass
     * (100% re-entrant across concurrent socket coordinator threads, zero libgomp contention!) */
    const size_t kChunk = 256;
    const size_t nChunks = (nLines + kChunk - 1) / kChunk;
    const size_t nWorkers = (useThreads > 1 && nChunks > 1)
                                ? std::min<size_t>(static_cast<size_t>(useThreads), nChunks)
                                : 1u;
    std::atomic<size_t> nextChunk{0};

    auto workerFn = [&]() {
        std::string lineBuf;
        for (;;) {
            size_t cid = nextChunk.fetch_add(1, std::memory_order_relaxed);
            if (cid >= nChunks) break;
            if (errCode.load(std::memory_order_relaxed) != 0) break;
            const size_t beg = cid * kChunk;
            const size_t end = std::min(nLines, beg + kChunk);
            for (size_t i = beg; i < end; ++i) {
                if (std::memchr(lines[i].first, '\0', lines[i].second) != nullptr ||
                    std::memchr(lines[i].first, '\t', lines[i].second) == nullptr) {
                    errCode.store(-4, std::memory_order_relaxed);
                    break;
                }
                lineBuf.assign(lines[i].first, lines[i].second);
                Paf *paf = paf_parse(&lineBuf[0], /*parse_cigar_string=*/true);
                if (align_mode != RC_PAFFY_NO_ALIGN && paf->cigar != nullptr) {
                    const char *qSeq = lookup_seq_two_maps(paf->query_name, query_seqs, target_seqs);
                    const char *tSeq = lookup_seq_two_maps(paf->target_name, target_seqs, query_seqs);
                    if (!qSeq || !tSeq) {
                        errCode.store(-2, std::memory_order_relaxed);
                        paf_destruct(paf);
                        break;
                    }
                    if (align_mode == RC_PAFFY_CANONICAL_ALIGN) {
                        (void)paf_canonical_align(paf, const_cast<char *>(qSeq), const_cast<char *>(tSeq));
                    } else {
                        (void)paf_left_align(paf, const_cast<char *>(qSeq), const_cast<char *>(tSeq));
                    }
                    paf_check(paf);
                }
                if (dechunk_query) {
                    dechunk_coords_inplace(&paf->query_name, &paf->query_start, &paf->query_end, &paf->query_length);
                }
                if (dechunk_target) {
                    dechunk_coords_inplace(&paf->target_name, &paf->target_start, &paf->target_end, &paf->target_length);
                }
                if (dechunk_query || dechunk_target) {
                    paf_check(paf);
                }
                char *s = paf_print(paf);
                lengths[i] = std::strlen(s);
                printed[i] = s;
                paf_destruct(paf);
            }
        }
    };

    if (nWorkers == 1) {
        workerFn();
    } else {
        std::vector<std::thread> pool;
        pool.reserve(nWorkers - 1);
        for (size_t w = 1; w < nWorkers; ++w) pool.emplace_back(workerFn);
        workerFn();
        for (auto &th : pool) th.join();
    }

    int finalErr = errCode.load(std::memory_order_relaxed);
    if (finalErr != 0) {
        for (char *s : printed) {
            if (s) std::free(s);
        }
        return finalErr;
    }

    size_t totalBytes = 0;
    std::vector<size_t> offsets(nLines, 0);
    for (size_t i = 0; i < nLines; ++i) {
        offsets[i] = totalBytes;
        totalBytes += lengths[i] + 1u;
    }

    char *outBuf = static_cast<char *>(std::malloc(totalBytes + 1u));
    if (!outBuf) {
        for (char *s : printed) { if (s) std::free(s); }
        return -5;
    }
    if (nWorkers == 1 || totalBytes < (4ULL << 20)) {
        for (size_t i = 0; i < nLines; ++i) {
            std::memcpy(outBuf + offsets[i], printed[i], lengths[i]);
            outBuf[offsets[i] + lengths[i]] = '\n';
            std::free(printed[i]);
        }
    } else {
        std::atomic<size_t> nextCopy{0};
        auto copyFn = [&]() {
            for (;;) {
                size_t cid = nextCopy.fetch_add(1, std::memory_order_relaxed);
                if (cid >= nChunks) break;
                const size_t beg = cid * kChunk;
                const size_t end = std::min(nLines, beg + kChunk);
                for (size_t i = beg; i < end; ++i) {
                    std::memcpy(outBuf + offsets[i], printed[i], lengths[i]);
                    outBuf[offsets[i] + lengths[i]] = '\n';
                    std::free(printed[i]);
                }
            }
        };
        std::vector<std::thread> pool;
        pool.reserve(nWorkers - 1);
        for (size_t w = 1; w < nWorkers; ++w) pool.emplace_back(copyFn);
        copyFn();
        for (auto &th : pool) th.join();
    }
    outBuf[totalBytes] = '\0';
    *out_paf_buf = outBuf;
    *out_len     = totalBytes;
    return 0;
}

extern "C" int rc_paffy_left_align_dechunk_bpaf(const RcBpafBlock *in_bpaf,
                                                const RcPaffySeqMap *target_seqs,
                                                const RcPaffySeqMap *query_seqs,
                                                int align_mode,
                                                bool dechunk_query,
                                                bool dechunk_target,
                                                int threads,
                                                char **out_paf_buf,
                                                size_t *out_len) {
    if (!out_paf_buf || !out_len) return -1;
    *out_paf_buf = nullptr;
    *out_len     = 0;

    if (!in_bpaf || in_bpaf->num_records == 0) {
        char *empty = static_cast<char *>(std::calloc(1, 1));
        *out_paf_buf = empty;
        *out_len     = 0;
        return 0;
    }

    const size_t nRecs = in_bpaf->num_records;
    const int useThreads = (threads > 0) ? threads : static_cast<int>(std::max(1u, std::thread::hardware_concurrency()));

    std::vector<char *> printed(nRecs, nullptr);
    std::vector<size_t> lengths(nRecs, 0);
    std::atomic<int> errCode{0};

    const size_t kChunk   = 256;
    const size_t nChunks  = (nRecs + kChunk - 1) / kChunk;
    const size_t nWorkers = (useThreads > 1 && nChunks > 1)
                                ? std::min<size_t>(static_cast<size_t>(useThreads), nChunks)
                                : 1u;
    std::atomic<size_t> nextChunk{0};

    auto workerFn = [&]() {
        for (;;) {
            size_t cid = nextChunk.fetch_add(1, std::memory_order_relaxed);
            if (cid >= nChunks) break;
            if (errCode.load(std::memory_order_relaxed) != 0) break;
            const size_t beg = cid * kChunk;
            const size_t end = std::min(nRecs, beg + kChunk);
            for (size_t i = beg; i < end; ++i) {
                const RcBpafRecord &rec = in_bpaf->records[i];
                if (rec.q_contig_id >= in_bpaf->num_names || rec.t_contig_id >= in_bpaf->num_names) {
                    errCode.store(-3, std::memory_order_relaxed);
                    break;
                }
                const char *qNameRaw = in_bpaf->name_arena + in_bpaf->name_offsets[rec.q_contig_id];
                const char *tNameRaw = in_bpaf->name_arena + in_bpaf->name_offsets[rec.t_contig_id];

                Paf *paf = static_cast<Paf *>(st_calloc(1, sizeof(Paf)));
                paf->query_name      = stString_copy(qNameRaw);
                paf->query_length    = static_cast<int64_t>(rec.q_len);
                paf->query_start     = static_cast<int64_t>(rec.q_start);
                paf->query_end       = static_cast<int64_t>(rec.q_end);
                paf->same_strand     = (rec.strand == 0);
                paf->target_name     = stString_copy(tNameRaw);
                paf->target_length   = static_cast<int64_t>(rec.t_len);
                paf->target_start    = static_cast<int64_t>(rec.t_start);
                paf->target_end      = static_cast<int64_t>(rec.t_end);
                paf->num_matches     = static_cast<int64_t>(rec.matches);
                paf->num_bases       = static_cast<int64_t>(rec.block_len);
                paf->mapping_quality = static_cast<int64_t>(rec.mapq);
                paf->score           = static_cast<int64_t>(rec.score);
                paf->tile_level      = -1;
                paf->chain_id        = static_cast<int64_t>(rec.chain_id);
                paf->chain_score     = static_cast<int64_t>(rec.chain_score);

                if (rec.cigar_n_ops > 0) {
                    Cigar *cig = static_cast<Cigar *>(st_malloc(sizeof(Cigar)));
                    cig->recs  = static_cast<CigarRecord *>(st_malloc(static_cast<size_t>(rec.cigar_n_ops) * sizeof(CigarRecord)));
                    cig->length   = static_cast<int64_t>(rec.cigar_n_ops);
                    cig->start    = 0;
                    cig->capacity = static_cast<int64_t>(rec.cigar_n_ops);
                    const uint32_t *ops = in_bpaf->cigar_pool + rec.cigar_offset;
                    for (uint32_t ci = 0; ci < rec.cigar_n_ops; ++ci) {
                        uint32_t w = ops[ci];
                        cig->recs[ci].length = static_cast<int64_t>(w >> 4);
                        switch (static_cast<RcCigarOp>(w & 0xFu)) {
                            case RC_CIGAR_EQ: cig->recs[ci].op = sequence_match; break;
                            case RC_CIGAR_X:  cig->recs[ci].op = sequence_mismatch; break;
                            case RC_CIGAR_I:  cig->recs[ci].op = query_insert; break;
                            case RC_CIGAR_D:  cig->recs[ci].op = query_delete; break;
                            default:          cig->recs[ci].op = match; break;
                        }
                    }
                    paf->cigar = cig;
                }

                if (align_mode != RC_PAFFY_NO_ALIGN && paf->cigar != nullptr) {
                    const char *qSeq = lookup_seq_two_maps(paf->query_name, query_seqs, target_seqs);
                    const char *tSeq = lookup_seq_two_maps(paf->target_name, target_seqs, query_seqs);
                    if (!qSeq || !tSeq) {
                        errCode.store(-2, std::memory_order_relaxed);
                        paf_destruct(paf);
                        break;
                    }
                    if (align_mode == RC_PAFFY_CANONICAL_ALIGN) {
                        (void)paf_canonical_align(paf, const_cast<char *>(qSeq), const_cast<char *>(tSeq));
                    } else {
                        (void)paf_left_align(paf, const_cast<char *>(qSeq), const_cast<char *>(tSeq));
                    }
                    paf_check(paf);
                }
                if (dechunk_query) {
                    dechunk_coords_inplace(&paf->query_name, &paf->query_start, &paf->query_end, &paf->query_length);
                }
                if (dechunk_target) {
                    dechunk_coords_inplace(&paf->target_name, &paf->target_start, &paf->target_end, &paf->target_length);
                }
                if (dechunk_query || dechunk_target) {
                    paf_check(paf);
                }
                char *s = paf_print(paf);
                lengths[i] = std::strlen(s);
                printed[i] = s;
                paf_destruct(paf);
            }
        }
    };

    if (nWorkers == 1) {
        workerFn();
    } else {
        std::vector<std::thread> pool;
        pool.reserve(nWorkers - 1);
        for (size_t w = 1; w < nWorkers; ++w) pool.emplace_back(workerFn);
        workerFn();
        for (auto &th : pool) th.join();
    }

    int finalErr = errCode.load(std::memory_order_relaxed);
    if (finalErr != 0) {
        for (char *s : printed) {
            if (s) std::free(s);
        }
        return finalErr;
    }

    size_t totalBytes = 0;
    std::vector<size_t> offsets(nRecs, 0);
    for (size_t i = 0; i < nRecs; ++i) {
        offsets[i] = totalBytes;
        totalBytes += lengths[i] + 1u;
    }

    char *outBuf = static_cast<char *>(std::malloc(totalBytes + 1u));
    if (!outBuf) {
        for (char *s : printed) { if (s) std::free(s); }
        return -5;
    }
    if (nWorkers == 1 || totalBytes < (4ULL << 20)) {
        for (size_t i = 0; i < nRecs; ++i) {
            std::memcpy(outBuf + offsets[i], printed[i], lengths[i]);
            outBuf[offsets[i] + lengths[i]] = '\n';
            std::free(printed[i]);
        }
    } else {
        std::atomic<size_t> nextCopy{0};
        auto copyFn = [&]() {
            for (;;) {
                size_t cid = nextCopy.fetch_add(1, std::memory_order_relaxed);
                if (cid >= nChunks) break;
                const size_t beg = cid * kChunk;
                const size_t end = std::min(nRecs, beg + kChunk);
                for (size_t i = beg; i < end; ++i) {
                    std::memcpy(outBuf + offsets[i], printed[i], lengths[i]);
                    outBuf[offsets[i] + lengths[i]] = '\n';
                    std::free(printed[i]);
                }
            }
        };
        std::vector<std::thread> pool;
        pool.reserve(nWorkers - 1);
        for (size_t w = 1; w < nWorkers; ++w) pool.emplace_back(copyFn);
        copyFn();
        for (auto &th : pool) th.join();
    }
    outBuf[totalBytes] = '\0';
    *out_paf_buf = outBuf;
    *out_len     = totalBytes;
    return 0;
}

namespace {

struct OrderedFastaRec {
    std::string name;
    std::string seq;
};

static bool load_ordered_fasta_file(const char *fasta_path, std::vector<OrderedFastaRec> &out) {
    out.clear();
    if (!fasta_path) return false;
    FILE *fp = std::fopen(fasta_path, "rb");
    if (!fp) return false;
    if (std::fseek(fp, 0, SEEK_END) != 0) {
        std::fclose(fp);
        return false;
    }
    long sz = std::ftell(fp);
    if (sz < 0) {
        std::fclose(fp);
        return false;
    }
    std::rewind(fp);
    std::string buf(static_cast<size_t>(sz), '\0');
    if (sz > 0) {
        size_t nr = std::fread(&buf[0], 1, static_cast<size_t>(sz), fp);
        buf.resize(nr);
    }
    std::fclose(fp);

    const char *p   = buf.data();
    const char *end = p + buf.size();
    bool haveHdr = false;
    OrderedFastaRec cur;
    while (p < end) {
        const char *nl = static_cast<const char *>(std::memchr(p, '\n', static_cast<size_t>(end - p)));
        const char *le = nl ? nl : end;
        size_t len = static_cast<size_t>(le - p);
        if (len > 0 && p[len - 1] == '\r') --len;
        if (len > 0 && p[0] == '>') {
            if (haveHdr) {
                out.push_back(std::move(cur));
                cur = OrderedFastaRec{};
            }
            cur.name.assign(p + 1, len - 1);
            haveHdr = true;
        } else if (haveHdr && len > 0) {
            bool hasWs = false;
            for (size_t k = 0; k < len; ++k) {
                if (p[k] == ' ' || p[k] == '\t') { hasWs = true; break; }
            }
            if (!hasWs) {
                cur.seq.append(p, len);
            } else {
                for (size_t k = 0; k < len; ++k) {
                    if (p[k] != ' ' && p[k] != '\t') cur.seq.push_back(p[k]);
                }
            }
        }
        p = nl ? (nl + 1) : end;
    }
    if (haveHdr) {
        out.push_back(std::move(cur));
    }
    return true;
}

static void index_paf_lines(const char *buf, size_t len, std::vector<std::pair<const char *, size_t>> &lines) {
    lines.clear();
    if (!buf || len == 0) return;
    const char *p   = buf;
    const char *end = buf + len;
    while (p < end) {
        const char *nl = static_cast<const char *>(std::memchr(p, '\n', static_cast<size_t>(end - p)));
        const char *le = nl ? nl : end;
        size_t l = static_cast<size_t>(le - p);
        if (l > 0 && p[l - 1] == '\r') --l;
        if (l > 0) lines.emplace_back(p, l);
        p = nl ? (nl + 1) : end;
    }
}

static inline void mark_cigar_query_cov_binary(const Paf *paf, uint8_t *cov, size_t cov_len) {
    const char *cg = paf->cigar_string;
    if (!cg) return;
    int64_t q_off = 0;
    while (*cg) {
        int64_t len = 0;
        while (*cg >= '0' && *cg <= '9') {
            len = len * 10 + (*cg - '0');
            ++cg;
        }
        char op = *cg;
        if (!op) break;
        ++cg;
        if (op != 'D') {
            if (op != 'I' && len > 0) {
                int64_t sk = paf->same_strand ? (paf->query_start + q_off)
                                              : (paf->query_end - q_off - len);
                if (sk >= 0 && static_cast<size_t>(sk + len) <= cov_len) {
                    std::memset(cov + sk, 1, static_cast<size_t>(len));
                }
            }
            q_off += len;
        }
    }
}

static inline void mark_cigar_target_cov_binary(const Paf *paf, uint8_t *cov, size_t cov_len) {
    const char *cg = paf->cigar_string;
    if (!cg) return;
    int64_t t_off = 0;
    while (*cg) {
        int64_t len = 0;
        while (*cg >= '0' && *cg <= '9') {
            len = len * 10 + (*cg - '0');
            ++cg;
        }
        char op = *cg;
        if (!op) break;
        ++cg;
        if (op != 'I') {
            if (op != 'D' && len > 0) {
                int64_t sk = paf->target_start + t_off;
                if (sk >= 0 && static_cast<size_t>(sk + len) <= cov_len) {
                    std::memset(cov + sk, 1, static_cast<size_t>(len));
                }
            }
            t_off += len;
        }
    }
}

/* Exact match to sonLib `fastaWrite(..., lineLength=100)` + `faffy extract` header `name|seq_len|start` */
static void append_extracted_fasta_interval(std::string &dst,
                                            const std::string &seq_name,
                                            const std::string &seq,
                                            int64_t start,
                                            int64_t end) {
    char hdr[512];
    const int64_t seq_len = static_cast<int64_t>(seq.size());
    int hn = std::snprintf(hdr, sizeof(hdr), ">%s|%lld|%lld\n",
                           seq_name.c_str(),
                           static_cast<long long>(seq_len),
                           static_cast<long long>(start));
    if (hn > 0 && static_cast<size_t>(hn) < sizeof(hdr)) {
        dst.append(hdr, static_cast<size_t>(hn));
    } else {
        dst.push_back('>');
        dst += seq_name;
        dst.push_back('|');
        dst += std::to_string(seq_len);
        dst.push_back('|');
        dst += std::to_string(start);
        dst.push_back('\n');
    }
    const int64_t sub_len = end - start;
    const char *s = seq.data() + start;
    for (int64_t i = 0; i < sub_len; i += 100) {
        int64_t l = (i + 100 > sub_len) ? (sub_len - i) : 100;
        dst.append(s + i, static_cast<size_t>(l));
        dst.push_back('\n');
    }
}

} // namespace

extern "C" int rc_paffy_invert_mem(const char *in_paf_buf,
                                   size_t in_len,
                                   int threads,
                                   char **out_paf_buf,
                                   size_t *out_len) {
    if (!out_paf_buf || !out_len) return -1;
    *out_paf_buf = nullptr;
    *out_len     = 0;
    const int useThreads = (threads > 0) ? threads : omp_get_max_threads();

    std::vector<std::pair<const char *, size_t>> lines;
    index_paf_lines(in_paf_buf, in_len, lines);
    if (lines.empty()) {
        *out_paf_buf = static_cast<char *>(std::calloc(1, 1));
        *out_len     = 0;
        return 0;
    }

    const size_t nLines = lines.size();
    std::vector<Paf *> recs(nLines, nullptr);
    #pragma omp parallel num_threads(useThreads)
    {
        std::string lineBuf;
        #pragma omp for schedule(dynamic, 256)
        for (size_t i = 0; i < nLines; ++i) {
            lineBuf.assign(lines[i].first, lines[i].second);
            Paf *p = paf_parse(&lineBuf[0], /*parse_cigar_string=*/true);
            paf_invert(p);
            paf_check(p);
            recs[i] = p;
        }
    }

    serialize_paf_vector_parallel(recs, useThreads, out_paf_buf, out_len);
    return 0;
}

extern "C" int rc_paffy_trim_ingroups_extract_mem(const char *in_paf_buf,
                                                  size_t in_len,
                                                  const char *query_fasta_path,
                                                  int64_t bed_min_size,
                                                  int64_t flank,
                                                  int threads,
                                                  char **out_fasta_buf,
                                                  size_t *out_len) {
    if (!out_fasta_buf || !out_len || !query_fasta_path) return -1;
    *out_fasta_buf = nullptr;
    *out_len       = 0;
    const int useThreads = (threads > 0) ? threads : omp_get_max_threads();
    const int64_t kExtractDefaultMinSize = 100; /* fasta_extract.c:19 default min_size */

    std::vector<OrderedFastaRec> qSeqs;
    if (!load_ordered_fasta_file(query_fasta_path, qSeqs)) return -2;
    if (qSeqs.empty()) {
        *out_fasta_buf = static_cast<char *>(std::calloc(1, 1));
        *out_len       = 0;
        return 0;
    }

    /* Sort contigs lexicographically to match `faffy extract` `interval_cmp` output order */
    std::sort(qSeqs.begin(), qSeqs.end(), [](const OrderedFastaRec &a, const OrderedFastaRec &b) {
        return std::strcmp(a.name.c_str(), b.name.c_str()) < 0;
    });

    std::unordered_map<std::string_view, size_t> qIdxMap;
    qIdxMap.reserve(qSeqs.size() * 2u + 8u);
    for (size_t i = 0; i < qSeqs.size(); ++i) {
        qIdxMap.emplace(qSeqs[i].name, i);
    }

    std::vector<std::pair<const char *, size_t>> lines;
    index_paf_lines(in_paf_buf, in_len, lines);
    std::vector<Paf *> parsed(lines.size(), nullptr);
    if (!lines.empty()) {
        #pragma omp parallel num_threads(useThreads)
        {
            std::string lineBuf;
            #pragma omp for schedule(dynamic, 256)
            for (size_t i = 0; i < lines.size(); ++i) {
                lineBuf.assign(lines[i].first, lines[i].second);
                parsed[i] = paf_parse(&lineBuf[0], /*parse_cigar_string=*/false);
            }
        }
    }

    std::vector<std::vector<const Paf *>> perContigPafs(qSeqs.size());
    for (const Paf *p : parsed) {
        if (!p) continue;
        auto it = qIdxMap.find(p->query_name);
        if (it != qIdxMap.end()) {
            perContigPafs[it->second].push_back(p);
        }
    }

    std::vector<std::string> perContigOut(qSeqs.size());
    const int cThreads = std::max(1, std::min<int>(useThreads, static_cast<int>(qSeqs.size())));
    #pragma omp parallel for num_threads(cThreads) schedule(dynamic, 1)
    for (size_t ci = 0; ci < qSeqs.size(); ++ci) {
        const auto &rec   = qSeqs[ci];
        const int64_t len = static_cast<int64_t>(rec.seq.size());
        const auto &pvec  = perContigPafs[ci];
        auto &outStr      = perContigOut[ci];

        if (pvec.empty()) {
            /* `paffy to_bed` write_missing_fasta_seqs emits [0, len), then `faffy extract` checks >= 100 */
            if (len >= kExtractDefaultMinSize) {
                append_extracted_fasta_interval(outStr, rec.name, rec.seq, 0, len);
            }
            continue;
        }

        std::vector<uint8_t> cov(static_cast<size_t>(len), 0);
        for (const Paf *p : pvec) {
            mark_cigar_query_cov_binary(p, cov.data(), cov.size());
        }

        const int64_t minBed = (bed_min_size > 1) ? bed_min_size : 1;
        bool havePrev = false;
        int64_t p_start = 0, p_end = 0;

        for (int64_t i = 0; i < len; ) {
            if (cov[static_cast<size_t>(i)] != 0) {
                ++i;
                continue;
            }
            int64_t j = i + 1;
            while (j < len && cov[static_cast<size_t>(j)] == 0) ++j;
            if (j - i >= minBed && j - i >= kExtractDefaultMinSize) {
                int64_t exp_i = (i - flank > 0) ? (i - flank) : 0;
                int64_t exp_j = (j + flank <= len) ? (j + flank) : len;
                if (havePrev) {
                    if (p_end >= exp_i) {
                        if (exp_j > p_end) p_end = exp_j;
                    } else {
                        append_extracted_fasta_interval(outStr, rec.name, rec.seq, p_start, p_end);
                        p_start = exp_i;
                        p_end   = exp_j;
                    }
                } else {
                    havePrev = true;
                    p_start  = exp_i;
                    p_end    = exp_j;
                }
            }
            i = j;
        }
        if (havePrev) {
            append_extracted_fasta_interval(outStr, rec.name, rec.seq, p_start, p_end);
        }
    }

    #pragma omp parallel for num_threads(useThreads) schedule(static)
    for (size_t i = 0; i < parsed.size(); ++i) {
        if (parsed[i]) paf_destruct(parsed[i]);
    }

    size_t totalBytes = 0;
    for (const auto &s : perContigOut) totalBytes += s.size();
    char *buf = static_cast<char *>(std::malloc(totalBytes + 1u));
    size_t off = 0;
    for (const auto &s : perContigOut) {
        if (!s.empty()) {
            std::memcpy(buf + off, s.data(), s.size());
            off += s.size();
        }
    }
    buf[totalBytes] = '\0';
    *out_fasta_buf = buf;
    *out_len       = totalBytes;
    return 0;
}

extern "C" int rc_paffy_trim_outgroups_upconvert_mem(const char *in_paf_buf,
                                                     size_t in_len,
                                                     const char *const *og_fasta_paths,
                                                     const char *const *trimmed_og_out_paths,
                                                     size_t num_outgroups,
                                                     int64_t flank,
                                                     int threads,
                                                     char **out_paf_buf,
                                                     size_t *out_len) {
    if (!out_paf_buf || !out_len) return -1;
    *out_paf_buf = nullptr;
    *out_len     = 0;
    const int useThreads = (threads > 0) ? threads : omp_get_max_threads();

    /* 1. Load all outgroup FASTAs in parallel and sort each outgroup's contigs lexicographically */
    std::vector<std::vector<OrderedFastaRec>> ogFastas(num_outgroups);
    std::atomic<int> loadErr{0};
    #pragma omp parallel for num_threads(std::max(1, std::min<int>(useThreads, static_cast<int>(num_outgroups)))) schedule(dynamic, 1)
    for (size_t oi = 0; oi < num_outgroups; ++oi) {
        if (!og_fasta_paths[oi] || !trimmed_og_out_paths[oi] || !load_ordered_fasta_file(og_fasta_paths[oi], ogFastas[oi])) {
            loadErr.store(-2, std::memory_order_relaxed);
            continue;
        }
        std::sort(ogFastas[oi].begin(), ogFastas[oi].end(), [](const OrderedFastaRec &a, const OrderedFastaRec &b) {
            return std::strcmp(a.name.c_str(), b.name.c_str()) < 0;
        });
    }
    if (loadErr.load() != 0) return loadErr.load();

    struct OgContigRef {
        size_t og_idx;
        size_t contig_idx;
    };
    std::vector<OgContigRef> flatOgContigs;
    std::unordered_map<std::string_view, size_t> ogNameMap;
    for (size_t oi = 0; oi < num_outgroups; ++oi) {
        for (size_t ci = 0; ci < ogFastas[oi].size(); ++ci) {
            ogNameMap.emplace(ogFastas[oi][ci].name, flatOgContigs.size());
            flatOgContigs.push_back(OgContigRef{oi, ci});
        }
    }

    /* 2. Parse chained PAF once in parallel (keeping CIGAR unparsed string for fast upconvert serialization!) */
    std::vector<std::pair<const char *, size_t>> lines;
    index_paf_lines(in_paf_buf, in_len, lines);
    const size_t nLines = lines.size();
    std::vector<Paf *> pafs(nLines, nullptr);
    if (nLines > 0) {
        #pragma omp parallel num_threads(useThreads)
        {
            std::string lineBuf;
            #pragma omp for schedule(dynamic, 256)
            for (size_t i = 0; i < nLines; ++i) {
                lineBuf.assign(lines[i].first, lines[i].second);
                pafs[i] = paf_parse(&lineBuf[0], /*parse_cigar_string=*/false);
            }
        }
    }

    /* 3. Route ONLY outgroup-touching PAF alignments (query=0, target=1) to their outgroup contig */
    const size_t nOgContigs = flatOgContigs.size();
    std::vector<std::vector<std::pair<const Paf *, uint8_t>>> ogTouches(nOgContigs);
    for (const Paf *p : pafs) {
        if (!p) continue;
        auto qit = ogNameMap.find(p->query_name);
        if (qit != ogNameMap.end()) {
            ogTouches[qit->second].emplace_back(p, 0u);
        }
        auto tit = ogNameMap.find(p->target_name);
        if (tit != ogNameMap.end()) {
            ogTouches[tit->second].emplace_back(p, 1u);
        }
    }

    struct UpconvFrag {
        int64_t     start;
        int64_t     end;
        int64_t     orig_len;
        std::string new_name;
    };
    std::vector<std::vector<UpconvFrag>> contigFrags(nOgContigs);
    std::vector<std::string> contigTrimFa(nOgContigs);

    /* 4. Mark binary coverage, extract flanked intervals (`minSize=1`), and build upconvert index in parallel */
    if (nOgContigs > 0) {
        const int cThreads = std::max(1, std::min<int>(useThreads, static_cast<int>(nOgContigs)));
        #pragma omp parallel for num_threads(cThreads) schedule(dynamic, 1)
        for (size_t fi = 0; fi < nOgContigs; ++fi) {
            const auto &touches = ogTouches[fi];
            if (touches.empty()) continue;
            const auto &ref   = flatOgContigs[fi];
            const auto &rec   = ogFastas[ref.og_idx][ref.contig_idx];
            const int64_t len = static_cast<int64_t>(rec.seq.size());
            if (len <= 0) continue;

            std::vector<uint8_t> cov(static_cast<size_t>(len), 0);
            for (const auto &pr : touches) {
                if (pr.second == 0u) mark_cigar_query_cov_binary(pr.first, cov.data(), cov.size());
                else                 mark_cigar_target_cov_binary(pr.first, cov.data(), cov.size());
            }

            auto &frags  = contigFrags[fi];
            auto &outStr = contigTrimFa[fi];
            bool havePrev = false;
            int64_t p_start = 0, p_end = 0;

            for (int64_t i = 0; i < len; ) {
                if (cov[static_cast<size_t>(i)] == 0) {
                    ++i;
                    continue;
                }
                int64_t j = i + 1;
                while (j < len && cov[static_cast<size_t>(j)] != 0) ++j;
                int64_t exp_i = (i - flank > 0) ? (i - flank) : 0;
                int64_t exp_j = (j + flank <= len) ? (j + flank) : len;
                if (havePrev) {
                    if (p_end >= exp_i) {
                        if (exp_j > p_end) p_end = exp_j;
                    } else {
                        append_extracted_fasta_interval(outStr, rec.name, rec.seq, p_start, p_end);
                        frags.push_back(UpconvFrag{
                            p_start, p_end, len,
                            rec.name + "|" + std::to_string(len) + "|" + std::to_string(p_start)
                        });
                        p_start = exp_i;
                        p_end   = exp_j;
                    }
                } else {
                    havePrev = true;
                    p_start  = exp_i;
                    p_end    = exp_j;
                }
                i = j;
            }
            if (havePrev) {
                append_extracted_fasta_interval(outStr, rec.name, rec.seq, p_start, p_end);
                frags.push_back(UpconvFrag{
                    p_start, p_end, len,
                    rec.name + "|" + std::to_string(len) + "|" + std::to_string(p_start)
                });
            }
        }
    }

    /* 5. Write trimmed outgroup FASTA files in parallel */
    std::vector<size_t> ogContigBeg(num_outgroups + 1u, 0);
    for (size_t oi = 0; oi < num_outgroups; ++oi) {
        ogContigBeg[oi + 1u] = ogContigBeg[oi] + ogFastas[oi].size();
    }
    std::atomic<int> writeErr{0};
    #pragma omp parallel for num_threads(std::max(1, std::min<int>(useThreads, static_cast<int>(num_outgroups)))) schedule(dynamic, 1)
    for (size_t oi = 0; oi < num_outgroups; ++oi) {
        FILE *fp = std::fopen(trimmed_og_out_paths[oi], "wb");
        if (!fp) {
            writeErr.store(-3, std::memory_order_relaxed);
            continue;
        }
        for (size_t fi = ogContigBeg[oi]; fi < ogContigBeg[oi + 1u]; ++fi) {
            const auto &s = contigTrimFa[fi];
            if (!s.empty()) {
                if (std::fwrite(s.data(), 1, s.size(), fp) != s.size()) {
                    writeErr.store(-4, std::memory_order_relaxed);
                    break;
                }
            }
        }
        std::fclose(fp);
    }
    if (writeErr.load() != 0) {
        for (Paf *p : pafs) { if (p) paf_destruct(p); }
        return writeErr.load();
    }

    /* Free raw outgroup sequence buffers immediately before upconvert serialization */
    for (auto &s : contigTrimFa) { std::string().swap(s); }

    /* 6. Parallel in-place `paffy upconvert` coordinate rewrite + PAF serialization */
    auto fixOneSide = [&](char **name_ptr, int64_t *start, int64_t *end, int64_t *length) {
        auto it = ogNameMap.find(*name_ptr);
        if (it == ogNameMap.end()) return;
        const auto &frags = contigFrags[it->second];
        if (frags.empty()) return;
        const int64_t qs = *start;
        size_t lo = 0, hi = frags.size();
        while (lo < hi) {
            size_t mid = lo + ((hi - lo) >> 1);
            if (qs < frags[mid].start) {
                hi = mid;
            } else if (qs <= frags[mid].end) {
                const auto &f = frags[mid];
                char *nn = static_cast<char *>(std::malloc(f.new_name.size() + 1u));
                std::memcpy(nn, f.new_name.data(), f.new_name.size() + 1u);
                std::free(*name_ptr);
                *name_ptr = nn;
                *start  -= f.start;
                *end    -= f.start;
                *length  = f.orig_len;
                return;
            } else {
                lo = mid + 1u;
            }
        }
    };

    #pragma omp parallel for num_threads(useThreads) schedule(dynamic, 256)
    for (size_t i = 0; i < nLines; ++i) {
        Paf *p = pafs[i];
        if (!p) continue;
        fixOneSide(&p->query_name,  &p->query_start,  &p->query_end,  &p->query_length);
        fixOneSide(&p->target_name, &p->target_start, &p->target_end, &p->target_length);
        paf_check(p);
    }

    serialize_paf_vector_parallel(pafs, useThreads, out_paf_buf, out_len);
    return 0;
}
