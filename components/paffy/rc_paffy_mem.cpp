#include "../../include/rc_core/rc_paffy_api.h"

#include <algorithm>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <omp.h>
#include <string>
#include <unordered_map>
#include <vector>

extern "C" {
#include "../consolidated/deps/paffy/inc/paf.h"
}

namespace {

struct GapParams {
    int64_t open_cost;
    int64_t extend_cost;
};

static int64_t rc_gap_cost_fn(int64_t q_gap, int64_t t_gap, void *ctx) {
    const GapParams *gp = static_cast<const GapParams *>(ctx);
    return (q_gap + t_gap == 0) ? 0 : (gp->open_cost + gp->extend_cost * (q_gap + t_gap));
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

    /* 2. Exact `paffy chain` (preserves global chain_id numbering and stList_sort order) */
    GapParams gp{cfg.chain_gap_open, cfg.chain_gap_extend};
    stList *inList = stList_construct();
    for (size_t i = 0; i < nLines; ++i) {
        if (parsed[i]) stList_append(inList, parsed[i]);
    }
    stList *chainedList = paf_chain(inList, rc_gap_cost_fn, &gp, cfg.max_gap_length, cfg.trim_fraction_chain);
    stList_setDestructor(inList, nullptr);
    stList_destruct(inList);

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
            stList *pIn = stList_construct();
            for (Paf *p : primariesIn) stList_append(pIn, p);
            stList *pRechained = paf_chain(pIn, rc_gap_cost_fn, &gp, cfg.max_gap_length, cfg.trim_fraction_chain);
            stList_setDestructor(pIn, nullptr);
            stList_destruct(pIn);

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
