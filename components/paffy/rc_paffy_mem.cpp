#include "../../include/rc_core/rc_paffy_api.h"

#include <algorithm>
#include <atomic>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <omp.h>
#include <string>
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
            curHeader.assign(p + 1, len - 1);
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
