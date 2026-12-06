#include "rc_red_engine.h"

#include <array>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <iostream>
#include <limits>
#include <memory>
#include <omp.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <vector>

#include "src/nonltr/ChromDetectorMaxima.h"
#include "src/nonltr/ChromListMaker.h"
#include "src/nonltr/Chromosome.h"
#include "src/nonltr/ChromosomeOneDigit.h"
#include "src/nonltr/EnrichmentMarkovView.h"
#include "src/nonltr/HMM.h"
#include "src/nonltr/KmerHashTable.h"
#include "src/nonltr/LocationListCollection.h"
#include "src/nonltr/Scanner.h"
#include "src/nonltr/Scorer.h"
#include "src/utility/Location.h"
#include "src/utility/Util.h"
#include "src/exception/InvalidInputException.h"
#include "src/exception/InvalidStateException.h"

using namespace std;
using namespace nonltr;
using namespace utility;
using namespace exception;

namespace rc_red {
namespace {

struct SeqSourceRecord {
    int         fileIdx      = 0;
    int         recIdxInFile = 0;
    std::string header;
    const char *mmapBodyPtr  = nullptr;
    size_t      mmapBodyLen  = 0;
    bool        hadSequence  = false;

    /* Alternative: backed by RcSeqStore in memory */
    const RcSeqStore *memStore    = nullptr;
    uint32_t          memContigId = 0;
};

struct MappedFile {
    std::string path;
    std::string nickName;
    const char *data = nullptr;
    size_t      size = 0;
    int         fd   = -1;

    ~MappedFile() {
        if (data && data != MAP_FAILED && size > 0) {
            munmap(const_cast<char *>(data), size);
        }
        if (fd >= 0) {
            close(fd);
        }
    }
};

static std::string extractNickName(const std::string &path) {
    size_t slash = path.find_last_of(Util::fileSeparator);
    size_t dot   = path.find_last_of('.');
    size_t start = (slash == std::string::npos) ? 0 : (slash + 1);
    if (dot == std::string::npos || dot < start) {
        return path.substr(start);
    }
    return path.substr(start, dot - start);
}

static std::unique_ptr<MappedFile> openMappedFile(const std::string &path) {
    auto mf      = std::make_unique<MappedFile>();
    mf->path     = path;
    mf->nickName = extractNickName(path);
    mf->fd       = open(path.c_str(), O_RDONLY);
    if (mf->fd < 0) {
        throw InvalidInputException("Cannot open FASTA file: " + path);
    }
    struct stat st;
    if (fstat(mf->fd, &st) != 0) {
        throw InvalidStateException("fstat failed on: " + path);
    }
    mf->size = static_cast<size_t>(st.st_size);
    if (mf->size > 0) {
        void *p = mmap(nullptr, mf->size, PROT_READ, MAP_PRIVATE, mf->fd, 0);
        if (p == MAP_FAILED) {
            throw InvalidStateException("mmap failed on: " + path);
        }
        mf->data = static_cast<const char *>(p);
    }
    return mf;
}

static void indexMappedFasta(int fileIdx, const MappedFile &mf, std::vector<SeqSourceRecord> &out) {
    const char *p   = mf.data;
    const char *end = mf.data + mf.size;
    int recIdx = 0;

    while (p < end) {
        const char *nl = static_cast<const char *>(memchr(p, '\n', static_cast<size_t>(end - p)));
        const char *le = nl ? nl : end;
        size_t lineLen = static_cast<size_t>(le - p);
        if (lineLen > 0 && p[lineLen - 1] == '\r') {
            --lineLen;
        }
        if (lineLen > 0 && p[0] == '>') {
            SeqSourceRecord rec;
            rec.fileIdx      = fileIdx;
            rec.recIdxInFile = recIdx++;
            rec.header.assign(p, lineLen);
            const char *bp = nl ? (nl + 1) : end;
            rec.mmapBodyPtr = bp;
            bool hasSeq = false;
            while (bp < end) {
                const char *bnl = static_cast<const char *>(memchr(bp, '\n', static_cast<size_t>(end - bp)));
                const char *ble = bnl ? bnl : end;
                size_t blen = static_cast<size_t>(ble - bp);
                if (blen > 0 && bp[blen - 1] == '\r') {
                    --blen;
                }
                if (blen > 0) {
                    if (bp[0] == '>') {
                        break;
                    }
                    hasSeq = true;
                }
                bp = bnl ? (bnl + 1) : end;
            }
            rec.mmapBodyLen = static_cast<size_t>(bp - rec.mmapBodyPtr);
            rec.hadSequence = hasSeq;
            out.push_back(std::move(rec));
            p = bp;
            continue;
        }
        p = nl ? (nl + 1) : end;
    }
}

static void materializeRecordSeq(const SeqSourceRecord &rec, std::string &seqOut) {
    seqOut.clear();
    if (!rec.hadSequence) {
        return;
    }
    if (rec.memStore != nullptr) {
        const RcSeqStore *st = rec.memStore;
        const RcContigMeta &cm = st->contigs[rec.memContigId];
        seqOut.resize(cm.length);
        char *dst = &seqOut[0];
        static const char DEC_UPPER[4] = {'A', 'C', 'G', 'T'};
        static const char DEC_LOWER[4] = {'a', 'c', 'g', 't'};
        const uint64_t baseOff = cm.base_offset;
        for (uint64_t i = 0; i < cm.length; ++i) {
            const uint64_t g = baseOff + i;
            const bool isAmb  = ((st->ambig_1bit[g >> 6] >> (g & 63)) & 1ULL) != 0;
            const bool isSoft = ((st->softmask_1bit[g >> 6] >> (g & 63)) & 1ULL) != 0;
            if (isAmb) {
                dst[i] = isSoft ? 'n' : 'N';
            } else {
                const uint8_t code = (st->dna_2bit[g >> 2] >> ((g & 3) * 2)) & 3u;
                dst[i] = isSoft ? DEC_LOWER[code] : DEC_UPPER[code];
            }
        }
        if (st->num_iupac_exc > 0) {
            const uint64_t endOff = baseOff + cm.length;
            auto it = std::lower_bound(
                st->iupac_exc, st->iupac_exc + st->num_iupac_exc, baseOff,
                [](const RcIupacException &e, uint64_t pos) { return e.global_pos < pos; });
            for (; it != st->iupac_exc + st->num_iupac_exc && it->global_pos < endOff; ++it) {
                const uint64_t localPos = it->global_pos - baseOff;
                const bool isSoft = ((st->softmask_1bit[it->global_pos >> 6] >> (it->global_pos & 63)) & 1ULL) != 0;
                char c = static_cast<char>(it->ascii_upper);
                if (isSoft && c >= 'A' && c <= 'Z') {
                    c = static_cast<char>(c - 'A' + 'a');
                }
                dst[localPos] = c;
            }
        }
        return;
    }

    seqOut.reserve(rec.mmapBodyLen);
    const char *p   = rec.mmapBodyPtr;
    const char *end = rec.mmapBodyPtr + rec.mmapBodyLen;
    while (p < end) {
        const char *nl = static_cast<const char *>(memchr(p, '\n', static_cast<size_t>(end - p)));
        const char *le = nl ? nl : end;
        size_t len = static_cast<size_t>(le - p);
        if (len > 0 && p[len - 1] == '\r') {
            --len;
        }
        if (len > 0) {
            seqOut.append(p, len);
        }
        p = nl ? (nl + 1) : end;
    }
}

/* ---- Deterministic Parallel SketchMasker (100% bit-exact with SketchMasker.cpp) ---- */

struct SketchSeed {
    const char *name;
    int         span;
    bool        ry;
    double      scale;
    int         floorVal;
    int         gap;
    int         minHigh;
};

struct SketchEncoding {
    uint8_t code[256];
    SketchEncoding() {
        std::memset(code, 4, sizeof(code));
        code[(unsigned char)'A'] = code[(unsigned char)'a'] = 0;
        code[(unsigned char)'C'] = code[(unsigned char)'c'] = 1;
        code[(unsigned char)'G'] = code[(unsigned char)'g'] = 2;
        code[(unsigned char)'T'] = code[(unsigned char)'t'] = 3;
    }
};
static const SketchEncoding SK_ENC;

static inline uint64_t skMix64(uint64_t x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    x ^= x >> 31;
    return x;
}

static inline uint64_t skEvenBits(uint64_t x) {
    x &= 0x5555555555555555ULL;
    x = (x | (x >> 1)) & 0x3333333333333333ULL;
    x = (x | (x >> 2)) & 0x0F0F0F0F0F0F0F0FULL;
    x = (x | (x >> 4)) & 0x00FF00FF00FF00FFULL;
    x = (x | (x >> 8)) & 0x0000FFFF0000FFFFULL;
    x = (x | (x >> 16)) & 0x00000000FFFFFFFFULL;
    return x;
}

static inline bool skLowComplexity(uint64_t fwd, int span, bool ry) {
    for (int per = 1; per <= 4; ++per) {
        int n = span - per;
        uint64_t m = (n >= 32) ? ~0ULL : ((1ULL << (2 * n)) - 1ULL);
        uint64_t d = (fwd ^ (fwd >> (2 * per))) & m;
        int nd = __builtin_popcountll((d | (d >> 1)) & 0x5555555555555555ULL & m);
        if (nd * 100 < 35 * n) {
            return true;
        }
    }
    if (ry) {
        uint64_t r = skEvenBits(fwd);
        for (int per = 1; per <= 4; ++per) {
            int n = span - per;
            uint64_t m = (1ULL << n) - 1ULL;
            int nd = __builtin_popcountll((r ^ (r >> per)) & m);
            if (nd * 100 < 22 * n) {
                return true;
            }
        }
    }
    return false;
}

static inline void atomicSatInc8(uint8_t *cell) {
    uint8_t old = __atomic_load_n(cell, __ATOMIC_RELAXED);
    while (old < 255u) {
        if (__atomic_compare_exchange_n(cell, &old, static_cast<uint8_t>(old + 1u), true,
                                        __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
            break;
        }
    }
}

static inline void atomicSatInc16(uint16_t *cell) {
    uint16_t old = __atomic_load_n(cell, __ATOMIC_RELAXED);
    while (old < 65535u) {
        if (__atomic_compare_exchange_n(cell, &old, static_cast<uint16_t>(old + 1u), true,
                                        __ATOMIC_RELAXED, __ATOMIC_RELAXED)) {
            break;
        }
    }
}

static void mergeIntervalVectors(std::vector<std::pair<int, int>> &a,
                                 const std::vector<std::pair<int, int>> &b) {
    if (b.empty()) {
        return;
    }
    std::vector<std::pair<int, int>> out;
    out.reserve(a.size() + b.size());
    size_t i = 0, j = 0;
    while (i < a.size() || j < b.size()) {
        const std::pair<int, int> &next =
            (j == b.size() || (i < a.size() && a[i].first <= b[j].first)) ? a[i++] : b[j++];
        if (!out.empty() && next.first <= out.back().second) {
            out.back().second = std::max(out.back().second, next.second);
        } else {
            out.push_back(next);
        }
    }
    a.swap(out);
}

static void countSketchWindow(const char *s, long winStart, long winEnd, int K, bool ry,
                              uint64_t spanMask, uint64_t MM, int width,
                              uint8_t *a8, uint8_t *b8, uint16_t *a16, uint16_t *b16) {
    constexpr int BATCH    = 8192;
    constexpr int PREFETCH = 24;
    uint32_t i1[BATCH], i2[BATCH];
    /* Start K-1 bases earlier so the seed ending at winStart has full history */
    const long scanStart = std::max(0L, winStart - (K - 1));
    uint64_t fwd = 0, rc = 0;
    int run = 0, nb = 0;

    for (long j = scanStart; j <= winEnd; ++j) {
        if (j < winEnd) {
            uint8_t b = SK_ENC.code[(unsigned char)s[j]];
            if (b > 3) {
                run = 0;
                fwd = rc = 0;
                continue;
            }
            fwd = ((fwd << 2) | b) & spanMask;
            rc  = (rc >> 2) | ((uint64_t)(b ^ 3) << (2 * (K - 1)));
            ++run;
            if (j < winStart || run < K || skLowComplexity(fwd, K, ry)) {
                continue;
            }
            uint64_t kf = ry ? skEvenBits(fwd) : fwd;
            uint64_t kr = ry ? skEvenBits(rc) : rc;
            uint64_t h  = skMix64(kf < kr ? kf : kr);
            i1[nb] = static_cast<uint32_t>(h & MM);
            i2[nb] = static_cast<uint32_t>((h >> 32) & MM);
            ++nb;
        }
        if (nb == BATCH || (j == winEnd && nb > 0)) {
            if (width == 1) {
                for (int q = 0; q < nb; ++q) {
                    if (q + PREFETCH < nb) {
                        __builtin_prefetch(a8 + i1[q + PREFETCH], 1);
                        __builtin_prefetch(b8 + i2[q + PREFETCH], 1);
                    }
                    atomicSatInc8(a8 + i1[q]);
                    atomicSatInc8(b8 + i2[q]);
                }
            } else {
                for (int q = 0; q < nb; ++q) {
                    if (q + PREFETCH < nb) {
                        __builtin_prefetch(a16 + i1[q + PREFETCH], 1);
                        __builtin_prefetch(b16 + i2[q + PREFETCH], 1);
                    }
                    atomicSatInc16(a16 + i1[q]);
                    atomicSatInc16(b16 + i2[q]);
                }
            }
            nb = 0;
        }
    }
}

static void scoreSketchRecord(const char *s, long n, const SketchSeed &seed,
                              uint32_t C, uint64_t spanMask, uint64_t MM, int width,
                              const uint8_t *a8, const uint8_t *b8,
                              const uint16_t *a16, const uint16_t *b16,
                              int threadsForSingleRecord,
                              std::vector<std::pair<int, int>> &found) {
    constexpr int  BATCH    = 8192;
    constexpr int  PREFETCH = 24;
    constexpr long BLOCK    = 1L << 22;
    const int K = seed.span;
    found.clear();
    if (n < K) {
        return;
    }

    if (threadsForSingleRecord > 1 && n > BLOCK * 2) {
        const long numBlocks = (n + BLOCK - 1) / BLOCK;
        std::vector<uint8_t> hiFlags(static_cast<size_t>(n), 0);
        #pragma omp parallel for num_threads(threadsForSingleRecord) schedule(static)
        for (long bi = 0; bi < numBlocks; ++bi) {
            const long b0  = bi * BLOCK;
            const long end = std::min(n, b0 + BLOCK);
            const long scanStart = std::max(0L, b0 - (K - 1));
            uint32_t i1[BATCH], i2[BATCH], ip[BATCH];
            uint64_t fwd = 0, rc = 0;
            int run = 0, nb = 0;
            for (long pos = scanStart; pos < end; ++pos) {
                uint8_t b = SK_ENC.code[(unsigned char)s[pos]];
                if (b > 3) {
                    run = 0;
                    fwd = rc = 0;
                    continue;
                }
                fwd = ((fwd << 2) | b) & spanMask;
                rc  = (rc >> 2) | ((uint64_t)(b ^ 3) << (2 * (K - 1)));
                ++run;
                if (pos < b0 || run < K || skLowComplexity(fwd, K, seed.ry)) {
                    continue;
                }
                uint64_t kf = seed.ry ? skEvenBits(fwd) : fwd;
                uint64_t kr = seed.ry ? skEvenBits(rc) : rc;
                uint64_t h  = skMix64(kf < kr ? kf : kr);
                i1[nb] = static_cast<uint32_t>(h & MM);
                i2[nb] = static_cast<uint32_t>((h >> 32) & MM);
                ip[nb] = static_cast<uint32_t>(pos - b0);
                ++nb;
                if (nb == BATCH) {
                    for (int q = 0; q < nb; ++q) {
                        uint32_t x = (width == 1) ? a8[i1[q]] : a16[i1[q]];
                        uint32_t y = (width == 1) ? b8[i2[q]] : b16[i2[q]];
                        if ((x < y ? x : y) >= C) {
                            hiFlags[static_cast<size_t>(b0 + ip[q])] = 1;
                        }
                    }
                    nb = 0;
                }
            }
            for (int q = 0; q < nb; ++q) {
                uint32_t x = (width == 1) ? a8[i1[q]] : a16[i1[q]];
                uint32_t y = (width == 1) ? b8[i2[q]] : b16[i2[q]];
                if ((x < y ? x : y) >= C) {
                    hiFlags[static_cast<size_t>(b0 + ip[q])] = 1;
                }
            }
        }
        long cs = -1, ce = -1;
        int  cn = 0;
        for (long pos = K - 1; pos < n; ++pos) {
            const long S  = pos - (K - 1);
            const bool hi = (hiFlags[static_cast<size_t>(pos)] != 0);
            if (hi && cs >= 0 && S <= ce + seed.gap) {
                if (S + K > ce) ce = S + K;
                ++cn;
                continue;
            }
            if (cs >= 0 && hi) {
                if (cn >= seed.minHigh) {
                    found.emplace_back(static_cast<int>(cs), static_cast<int>(std::min(ce, n)));
                }
                cs = -1;
            }
            if (hi) {
                cs = S;
                ce = S + K;
                cn = 1;
            }
        }
        if (cs >= 0 && cn >= seed.minHigh) {
            found.emplace_back(static_cast<int>(cs), static_cast<int>(std::min(ce, n)));
        }
        return;
    }

    std::vector<uint32_t> i1(BATCH), i2(BATCH), ip(BATCH);
    std::vector<uint32_t> cb(BLOCK);
    long cs = -1, ce = -1;
    int  cn = 0, run = 0, nb = 0;
    uint64_t fwd = 0, rc = 0;

    for (long b0 = 0; b0 < n; b0 += BLOCK) {
        const long len = std::min(BLOCK, n - b0);
        for (long j = 0; j < len; ++j) {
            cb[j] = 0;
            uint8_t b = SK_ENC.code[(unsigned char)s[b0 + j]];
            if (b > 3) {
                run = 0;
                fwd = rc = 0;
                continue;
            }
            fwd = ((fwd << 2) | b) & spanMask;
            rc  = (rc >> 2) | ((uint64_t)(b ^ 3) << (2 * (K - 1)));
            if (++run < K || skLowComplexity(fwd, K, seed.ry)) {
                continue;
            }
            uint64_t kf = seed.ry ? skEvenBits(fwd) : fwd;
            uint64_t kr = seed.ry ? skEvenBits(rc) : rc;
            uint64_t h  = skMix64(kf < kr ? kf : kr);
            i1[nb] = static_cast<uint32_t>(h & MM);
            i2[nb] = static_cast<uint32_t>((h >> 32) & MM);
            ip[nb] = static_cast<uint32_t>(j);
            ++nb;
            if (nb == BATCH || j == len - 1) {
                for (int q = 0; q < nb; ++q) {
                    uint32_t x, y;
                    if (width == 1) {
                        if (q + PREFETCH < nb) {
                            __builtin_prefetch(a8 + i1[q + PREFETCH], 0);
                            __builtin_prefetch(b8 + i2[q + PREFETCH], 0);
                        }
                        x = a8[i1[q]];
                        y = b8[i2[q]];
                    } else {
                        if (q + PREFETCH < nb) {
                            __builtin_prefetch(a16 + i1[q + PREFETCH], 0);
                            __builtin_prefetch(b16 + i2[q + PREFETCH], 0);
                        }
                        x = a16[i1[q]];
                        y = b16[i2[q]];
                    }
                    cb[ip[q]] = x < y ? x : y;
                }
                nb = 0;
            }
        }
        for (int q = 0; q < nb; ++q) {
            uint32_t x = (width == 1) ? a8[i1[q]] : a16[i1[q]];
            uint32_t y = (width == 1) ? b8[i2[q]] : b16[i2[q]];
            cb[ip[q]] = x < y ? x : y;
        }
        nb = 0;
        for (long j = 0; j < len; ++j) {
            const long S = b0 + j - (K - 1);
            if (S < 0) continue;
            const bool hi = (cb[j] >= C);
            if (hi && cs >= 0 && S <= ce + seed.gap) {
                if (S + K > ce) ce = S + K;
                ++cn;
                continue;
            }
            if (cs >= 0 && hi) {
                if (cn >= seed.minHigh) {
                    found.emplace_back(static_cast<int>(cs), static_cast<int>(std::min(ce, n)));
                }
                cs = -1;
            }
            if (hi) {
                cs = S;
                ce = S + K;
                cn = 1;
            }
        }
    }
    if (cs >= 0 && cn >= seed.minHigh) {
        found.emplace_back(static_cast<int>(cs), static_cast<int>(std::min(ce, n)));
    }
}

static inline bool isLargeRecord(const SeqSourceRecord &rec) {
    constexpr size_t LARGE_THRESH = 64ULL << 20;
    if (rec.memStore != nullptr) {
        return rec.memStore->contigs[rec.memContigId].length >= LARGE_THRESH;
    }
    return rec.mmapBodyLen >= LARGE_THRESH;
}

static void runParallelSketchMasker(const std::vector<SeqSourceRecord> &records,
                                    int threads,
                                    bool verbose,
                                    std::vector<std::vector<std::pair<int, int>>> &outRegions) {
    constexpr double REFERENCE_SIZE = 5.923e9;
    const size_t nRec = records.size();
    outRegions.assign(nRec, {});

    std::vector<size_t> largeIdx, smallIdx;
    for (size_t r = 0; r < nRec; ++r) {
        if (!records[r].hadSequence) continue;
        if (isLargeRecord(records[r])) largeIdx.push_back(r);
        else smallIdx.push_back(r);
    }

    long rawGenomeSize = 0;
    #pragma omp parallel num_threads(threads) reduction(+:rawGenomeSize)
    {
        std::string seq;
        #pragma omp for schedule(dynamic, 1)
        for (size_t r = 0; r < nRec; ++r) {
            if (records[r].hadSequence) {
                materializeRecordSeq(records[r], seq);
                rawGenomeSize += static_cast<long>(seq.size());
            }
        }
    }

    if (verbose) {
        cout << endl << endl << "Stage 0: Sketch ..." << endl;
    }
    if (rawGenomeSize == 0) {
        if (verbose) {
            cout << "Sketch: no sequence, nothing to mask." << endl;
        }
        return;
    }

    int bits = static_cast<int>(std::ceil(std::log2(static_cast<double>(rawGenomeSize)))) + 1;
    bits = std::max(20, std::min(30, bits));

    const SketchSeed seeds[2] = {
        {"16-mer", 16, false, 128.0, 16, 20, 3},
        {"32-base purine/pyrimidine pattern", 32, true, 64.0, 8, 20, 6}
    };

    for (int si = 0; si < 2; ++si) {
        const SketchSeed &seed = seeds[si];
        const int K = seed.span;
        long c = std::lround(seed.scale * static_cast<double>(rawGenomeSize) / REFERENCE_SIZE);
        const uint32_t C = static_cast<uint32_t>(std::min(65535L, std::max(static_cast<long>(seed.floorVal), c)));
        const int width = (C <= 255u) ? 1 : 2;
        const uint64_t M  = 1ULL << bits;
        const uint64_t MM = M - 1ULL;
        const uint64_t spanMask = (K == 32) ? ~0ULL : ((1ULL << (2 * K)) - 1ULL);

        if (verbose) {
            cout << "Sketch: " << seed.name << ", genome " << rawGenomeSize << " bp, threshold " << C
                 << ", table 2x2^" << bits << " cells of " << width << " byte(s)" << endl;
        }

        void *table = std::calloc(static_cast<size_t>(M * 2ULL), static_cast<size_t>(width));
        if (!table) {
            throw InvalidStateException("Could not allocate the sketch table.");
        }
        uint8_t  *a8  = static_cast<uint8_t *>(table);
        uint8_t  *b8  = a8 + M;
        uint16_t *a16 = static_cast<uint16_t *>(table);
        uint16_t *b16 = a16 + M;

        /* 1. Count phase: tile large chromosomes across all threads, batch small scaffolds across threads */
        {
            std::string seq;
            for (size_t r : largeIdx) {
                materializeRecordSeq(records[r], seq);
                const long n = static_cast<long>(seq.size());
                constexpr long TILE = 1L << 22;
                const long nTiles = (n + TILE - 1) / TILE;
                #pragma omp parallel for num_threads(threads) schedule(static)
                for (long ti = 0; ti < nTiles; ++ti) {
                    const long ws = ti * TILE;
                    const long we = std::min(n, ws + TILE);
                    countSketchWindow(seq.data(), ws, we, K, seed.ry, spanMask, MM, width, a8, b8, a16, b16);
                }
            }
        }
        if (!smallIdx.empty()) {
            #pragma omp parallel num_threads(threads)
            {
                std::string seq;
                #pragma omp for schedule(dynamic, 1)
                for (size_t idx = 0; idx < smallIdx.size(); ++idx) {
                    const size_t r = smallIdx[idx];
                    materializeRecordSeq(records[r], seq);
                    countSketchWindow(seq.data(), 0, static_cast<long>(seq.size()),
                                      K, seed.ry, spanMask, MM, width, a8, b8, a16, b16);
                }
            }
        }

        /* 2. Score & chain phase */
        long masked = 0, added = 0;
        {
            std::string seq;
            std::vector<std::pair<int, int>> found;
            for (size_t r : largeIdx) {
                materializeRecordSeq(records[r], seq);
                scoreSketchRecord(seq.data(), static_cast<long>(seq.size()), seed, C, spanMask, MM, width,
                                  a8, b8, a16, b16, threads, found);
                auto &kept = outRegions[r];
                long before = 0, after = 0;
                for (const auto &iv : kept) before += iv.second - iv.first;
                for (const auto &iv : found) masked += iv.second - iv.first;
                mergeIntervalVectors(kept, found);
                for (const auto &iv : kept) after += iv.second - iv.first;
                added += (after - before);
            }
        }
        if (!smallIdx.empty()) {
            #pragma omp parallel num_threads(threads) reduction(+:masked, added)
            {
                std::string seq;
                std::vector<std::pair<int, int>> found;
                #pragma omp for schedule(dynamic, 1)
                for (size_t idx = 0; idx < smallIdx.size(); ++idx) {
                    const size_t r = smallIdx[idx];
                    materializeRecordSeq(records[r], seq);
                    scoreSketchRecord(seq.data(), static_cast<long>(seq.size()), seed, C, spanMask, MM, width,
                                      a8, b8, a16, b16, 1, found);
                    auto &kept = outRegions[r];
                    long before = 0, after = 0;
                    for (const auto &iv : kept) before += iv.second - iv.first;
                    for (const auto &iv : found) masked += iv.second - iv.first;
                    mergeIntervalVectors(kept, found);
                    for (const auto &iv : kept) after += iv.second - iv.first;
                    added += (after - before);
                }
            }
        }

        std::free(table);
        if (verbose) {
            cout << "Sketch: " << seed.name << " masks " << masked << " bp ("
                 << (100.0 * masked / rawGenomeSize) << "% of the genome), "
                 << added << " bp of it not masked by an earlier seed" << endl;
        }
    }
}

/* ---- Reverse complement helper identical to TableBuilder.cpp ---- */
static inline unsigned long rcKey(unsigned long key, int k) {
    uint32_t x = static_cast<uint32_t>(key) ^ static_cast<uint32_t>((1UL << (2 * k)) - 1UL);
    x = ((x >> 2) & 0x33333333u) | ((x & 0x33333333u) << 2);
    x = ((x >> 4) & 0x0F0F0F0Fu) | ((x & 0x0F0F0F0Fu) << 4);
    x = ((x >> 8) & 0x00FF00FFu) | ((x & 0x00FF00FFu) << 8);
    x = (x >> 16) | (x << 16);
    return static_cast<unsigned long>(x >> (32 - 2 * k));
}

static void findHighKmersParallel(const KmerHashTable<unsigned long, int> *kmerTable,
                                  int k, double capPct, int threads,
                                  bool verbose,
                                  std::vector<unsigned long> &highKmersOut) {
    const int *values = kmerTable->getValues();
    const unsigned long size = const_cast<KmerHashTable<unsigned long, int> *>(kmerTable)->getMaxTableSize();
    constexpr long histMax = 1L << 20;
    std::vector<long> hist(histMax + 1, 0);
    long distinct = 0;

    #pragma omp parallel num_threads(threads) reduction(+:distinct)
    {
        std::vector<long> tlHist(histMax + 1, 0);
        #pragma omp for schedule(static)
        for (unsigned long x = 0; x < size; ++x) {
            unsigned long y = rcKey(x, k);
            if (y < x) continue;
            long c = static_cast<long>(values[x]) + (y == x ? 0L : static_cast<long>(values[y]));
            if (c > 0) {
                tlHist[c < histMax ? c : histMax]++;
                distinct++;
            }
        }
        #pragma omp critical
        {
            for (long i = 0; i <= histMax; ++i) hist[i] += tlHist[i];
        }
    }

    const long target = static_cast<long>(std::ceil(capPct / 100.0 * distinct));
    long cumulative = 0;
    long capThreshold = histMax;
    for (long c = 0; c <= histMax; ++c) {
        cumulative += hist[c];
        if (cumulative >= target) {
            capThreshold = c;
            break;
        }
    }

    highKmersOut.assign(size / 64 + 1, 0UL);
    long flagged = 0;
    #pragma omp parallel for num_threads(threads) schedule(static) reduction(+:flagged)
    for (unsigned long x = 0; x < size; ++x) {
        unsigned long y = rcKey(x, k);
        if (y < x) continue;
        long c = static_cast<long>(values[x]) + (y == x ? 0L : static_cast<long>(values[y]));
        if (c > capThreshold) {
            __atomic_fetch_or(&highKmersOut[x >> 6], 1UL << (x & 63), __ATOMIC_RELAXED);
            __atomic_fetch_or(&highKmersOut[y >> 6], 1UL << (y & 63), __ATOMIC_RELAXED);
            flagged++;
        }
    }

    if (verbose) {
        cout << "Count cap: the " << capPct << " percentile of " << distinct
             << " distinct k-mers is a count of " << capThreshold << "; "
             << flagged << " k-mers counted above it will be masked." << endl;
    }
}

/* Format masked FASTA record directly into string buffer (matches Scanner::printMaskedRegions) */
static void formatMaskedRecordToString(const std::string &header,
                                       const std::string &upperSeq,
                                       const std::vector<ILocation *> &regions,
                                       std::string &outBuf) {
    static const auto lowerLut = []() {
        std::array<char, 256> t{};
        for (int i = 0; i < 256; ++i) {
            t[i] = (i >= 'A' && i <= 'Z') ? static_cast<char>(i - 'A' + 'a') : static_cast<char>(i);
        }
        return t;
    }();

    const int len  = static_cast<int>(upperSeq.size());
    const int step = 50;
    outBuf.clear();
    outBuf.reserve(header.size() + 1 + static_cast<size_t>(len) + static_cast<size_t>(len / step + 2));
    outBuf.append(header);
    outBuf.push_back('\n');

    const char *src = upperSeq.data();
    const int regionCount = static_cast<int>(regions.size());
    int rIdx     = 0;
    int curStart = (regionCount > 0) ? regions[0]->getStart() : len;
    int curEnd   = (regionCount > 0) ? regions[0]->getEnd()   : len;

    for (int i = 0; i < len; i += step) {
        const int e = std::min(len - 1, i + step - 1);
        for (int k = i; k <= e; ++k) {
            while (k > curEnd && rIdx + 1 < regionCount) {
                ++rIdx;
                curStart = regions[rIdx]->getStart();
                curEnd   = regions[rIdx]->getEnd();
            }
            char c = src[k];
            if (k >= curStart && k <= curEnd) {
                c = lowerLut[(unsigned char)c];
            }
            outBuf.push_back(c);
        }
        outBuf.push_back('\n');
    }
}

static void formatRptRecordToString(const std::string &header,
                                    const std::vector<ILocation *> &regions,
                                    int frmt,
                                    std::string &outBuf) {
    outBuf.clear();
    if (regions.empty()) return;
    outBuf.reserve(regions.size() * (header.size() + 24));
    char tmp[64];
    for (size_t j = 0; j < regions.size(); ++j) {
        outBuf.append(header);
        if (frmt == Scanner::FRMT_POS) {
            int n = std::snprintf(tmp, sizeof(tmp), ":%d-%d\n",
                                  regions[j]->getStart(), regions[j]->getEnd() + 1);
            outBuf.append(tmp, static_cast<size_t>(n));
        } else {
            int n = std::snprintf(tmp, sizeof(tmp), "\t%d\t%d\n",
                                  regions[j]->getStart(), regions[j]->getEnd() + 1);
            outBuf.append(tmp, static_cast<size_t>(n));
        }
    }
}

struct CoreRedRunConfig {
    int    wordLen     = 0;     /* 0 = auto */
    int    bgOrder     = -1;    /* -1 = auto */
    int    gaussianHw  = 0;     /* 0 = auto */
    double threshold   = 2.0;
    int    minObs      = 3;
    int    minCopy     = 0;
    double capPct      = 0.0;
    bool   useSketch   = false;
    int    frmt        = Scanner::FRMT_POS;
    int    threads     = 1;
    bool   verbose     = true;

    std::string mskDir;
    std::string rptDir;
    std::string cndDir;
    std::string scoDir;
    std::string tblFile;
    std::string hmoFile;
};

static void executeCoreRed(const std::vector<MappedFile *> &trainFiles,
                           const std::vector<MappedFile *> &allScanFiles,
                           const std::vector<SeqSourceRecord> &trainRecords,
                           const std::vector<SeqSourceRecord> &scanRecords,
                           CoreRedRunConfig &cfg,
                           RcSeqStore *inPlaceStore,
                           uint64_t *newlyMaskedOut) {
    const int threads = std::max(1, cfg.threads);
    const size_t nTrain = trainRecords.size();

    /* ---- Pass 0: Measure effective genome length, GC, and scorable status in parallel ---- */
    long genomeLength = 0;
    long genomeGc     = 0;
    int  anyScorableInt = 0;

    if (cfg.wordLen <= 0 || cfg.gaussianHw <= 0) {
        if (cfg.verbose && cfg.wordLen <= 0) {
            cout << "Calculating the length, k, of the k-mer based on the input genome ... " << endl;
        }
        if (cfg.verbose && cfg.gaussianHw <= 0) {
            cout << "Calculating GC content ..." << endl;
        }
    }

    #pragma omp parallel num_threads(threads) reduction(+:genomeLength, genomeGc) reduction(|:anyScorableInt)
    {
        std::string seq;
        #pragma omp for schedule(dynamic, 1)
        for (size_t r = 0; r < nTrain; ++r) {
            if (!trainRecords[r].hadSequence) continue;
            materializeRecordSeq(trainRecords[r], seq);
            std::string hdr = trainRecords[r].header;
            bool had = true;
            Chromosome *chrom = ChromListMaker::makeChrom(hdr, seq, had);
            genomeLength += chrom->getEffectiveSize();
            genomeGc     += chrom->getGcContent();
            if (Scorer::hasScorableSegment(chrom)) {
                anyScorableInt |= 1;
            }
            delete chrom;
        }
    }
    const bool noScorable = (anyScorableInt == 0);

    if (cfg.wordLen <= 0) {
        if (genomeLength == 0 && !noScorable) {
            throw InvalidStateException("Genome length is zero. Cannot calculate k-mer length.");
        }
        double temp = genomeLength > 0 ? (std::log(static_cast<double>(genomeLength)) / std::log(4.0)) : 0.0;
        int k = static_cast<int>(std::floor(temp));
        if (cfg.verbose) cout << "The recommended k is " << k << "." << endl;
        if (k > 15) {
            if (cfg.verbose) cout << "Due to a memory constraint, k is set to 15." << endl;
            k = 15;
        }
        if (k < 12) {
            if (cfg.verbose) cout << "Due to a statistical consideration, k is set to 12." << endl;
            k = 12;
        }
        if (cfg.verbose) cout << endl;
        cfg.wordLen = k;
    }

    if (cfg.bgOrder < 0) {
        cfg.bgOrder = static_cast<int>(std::floor(cfg.wordLen / 2.0)) - 1;
        if (cfg.verbose) cout << "Using the default background order: " << cfg.bgOrder << "." << endl;
    }

    if (cfg.gaussianHw <= 0) {
        double gc = (genomeLength > 0) ? (100.0 * static_cast<double>(genomeGc) / static_cast<double>(genomeLength)) : 50.0;
        int w = (gc < 33.0 || gc > 67.0) ? 40 : 20;
        if (cfg.verbose) cout << "Using the default half width: " << w << " based on the GC content of " << gc << endl;
        cfg.gaussianHw = w;
    }

    const int    k      = cfg.wordLen;
    const int    order  = cfg.bgOrder;
    const double sWidth = static_cast<double>(cfg.gaussianHw);
    double       t      = cfg.threshold;
    if (static_cast<int>(t) == 1) {
        t = 1.5;
        if (cfg.verbose) cout << "The base of the logarithmic function is adjusted." << endl;
    }

    /* Clean old output directories just like RepeatsDetector.cpp */
    if (!cfg.mskDir.empty()) Util::deleteFilesUnderDirectory(cfg.mskDir);
    if (!cfg.rptDir.empty()) Util::deleteFilesUnderDirectory(cfg.rptDir);
    if (!cfg.scoDir.empty()) Util::deleteFilesUnderDirectory(cfg.scoDir);
    if (!cfg.hmoFile.empty()) Util::deleteFile(cfg.hmoFile);
    if (!cfg.tblFile.empty()) Util::deleteFile(cfg.tblFile);

    /* ---- Stage 0: Parallel SketchMasker ---- */
    std::vector<std::vector<std::pair<int, int>>> sketchRegions;
    if (cfg.useSketch && !noScorable) {
        runParallelSketchMasker(trainRecords, threads, cfg.verbose, sketchRegions);
    }

    /* ---- Stage 1, 2, 3: Parallel TableBuilder + Trainer ---- */
    std::unique_ptr<EnrichmentMarkovView<unsigned long, int>> kmerView;
    std::unique_ptr<HMM> hmm;
    std::vector<unsigned long> highKmers;
    const bool hasCap = (!noScorable && cfg.capPct > 0.0);

    if (!noScorable) {
        if (cfg.verbose) {
            cout << endl << endl << "Stage 1: Building the table ..." << endl;
        }
        kmerView = std::make_unique<EnrichmentMarkovView<unsigned long, int>>(k, order, cfg.minObs);
        std::vector<size_t> largeTrain, smallTrain;
        for (size_t r = 0; r < nTrain; ++r) {
            if (!trainRecords[r].hadSequence) continue;
            if (isLargeRecord(trainRecords[r])) largeTrain.push_back(r);
            else smallTrain.push_back(r);
        }

        long builtGenomeLen = 0;
        {
            std::string seq;
            for (size_t r : largeTrain) {
                materializeRecordSeq(trainRecords[r], seq);
                std::string hdr = trainRecords[r].header;
                bool had = true;
                std::unique_ptr<ChromosomeOneDigit> chrom(ChromListMaker::makeChromOneDigit(hdr, seq, had));
                builtGenomeLen += chrom->getEffectiveSize();
                const auto *segs = chrom->getSegment();
                const char *segBases = chrom->getBase()->c_str();
                const int nSeg = static_cast<int>(segs->size());

                #pragma omp parallel num_threads(threads)
                {
                    std::vector<std::vector<long>> tlBg;
                    long tlLen = 0;
                    #pragma omp for schedule(dynamic, 1)
                    for (int s = 0; s < nSeg; ++s) {
                        int st = segs->at(s)->at(0);
                        int en = segs->at(s)->at(1);
                        kmerView->wholesaleIncrementAtomic(segBases, st, en - k + 1);
                        kmerView->countThreadLocal(segBases, st, en, tlBg, tlLen);
                    }
                    #pragma omp critical
                    {
                        kmerView->mergeThreadLocal(tlBg, tlLen);
                    }
                }
            }
        }
        if (!smallTrain.empty()) {
            #pragma omp parallel num_threads(threads) reduction(+:builtGenomeLen)
            {
                std::string seq;
                std::vector<std::vector<long>> tlBg;
                long tlLen = 0;
                #pragma omp for schedule(dynamic, 1)
                for (size_t idx = 0; idx < smallTrain.size(); ++idx) {
                    const size_t r = smallTrain[idx];
                    materializeRecordSeq(trainRecords[r], seq);
                    std::string hdr = trainRecords[r].header;
                    bool had = true;
                    std::unique_ptr<ChromosomeOneDigit> chrom(ChromListMaker::makeChromOneDigit(hdr, seq, had));
                    builtGenomeLen += chrom->getEffectiveSize();
                    const auto *segs = chrom->getSegment();
                    const char *segBases = chrom->getBase()->c_str();
                    for (size_t s = 0; s < segs->size(); ++s) {
                        int st = segs->at(s)->at(0);
                        int en = segs->at(s)->at(1);
                        kmerView->wholesaleIncrementAtomic(segBases, st, en - k + 1);
                        kmerView->countThreadLocal(segBases, st, en, tlBg, tlLen);
                    }
                }
                #pragma omp critical
                {
                    kmerView->mergeThreadLocal(tlBg, tlLen);
                }
            }
        }

        kmerView->checkOverflow();
        if (hasCap) {
            findHighKmersParallel(kmerView.get(), k, cfg.capPct, threads, cfg.verbose, highKmers);
        }
        kmerView->generateProbapilities();
        kmerView->processTableParallel(threads);
        int maxVal = kmerView->getMaxValue();
        if (cfg.verbose) {
            cout << "Enrichment view is ready." << endl;
        }

        /* Stage 2: Percentage p */
        if (cfg.verbose) {
            cout << endl << endl << "Stage 2: Calculating the percentage ..." << endl;
        }
        int64_t effSizeI64 = 0;
        int64_t countLeI64 = 0;
        const int thrInt   = static_cast<int>(t);

        omp_set_num_threads(threads);
        {
            std::string seq;
            for (size_t r : largeTrain) {
                materializeRecordSeq(trainRecords[r], seq);
                std::string hdr = trainRecords[r].header;
                bool had = true;
                std::unique_ptr<ChromosomeOneDigit> chrom(ChromListMaker::makeChromOneDigit(hdr, seq, had));
                if (!Scorer::hasScorableSegment(chrom.get())) continue;
                Scorer scorer(chrom.get(), kmerView.get());
                effSizeI64 += static_cast<int64_t>(chrom->getEffectiveSize());
                countLeI64 += static_cast<int64_t>(scorer.countLessOrEqual(thrInt));
            }
        }
        if (!smallTrain.empty()) {
            #pragma omp parallel num_threads(threads) reduction(+:effSizeI64, countLeI64)
            {
                std::string seq;
                #pragma omp for schedule(dynamic, 1)
                for (size_t idx = 0; idx < smallTrain.size(); ++idx) {
                    const size_t r = smallTrain[idx];
                    materializeRecordSeq(trainRecords[r], seq);
                    std::string hdr = trainRecords[r].header;
                    bool had = true;
                    std::unique_ptr<ChromosomeOneDigit> chrom(ChromListMaker::makeChromOneDigit(hdr, seq, had));
                    if (!Scorer::hasScorableSegment(chrom.get())) continue;
                    Scorer scorer(chrom.get(), kmerView.get());
                    effSizeI64 += static_cast<int64_t>(chrom->getEffectiveSize());
                    countLeI64 += static_cast<int64_t>(scorer.countLessOrEqual(thrInt));
                }
            }
        }
        if (effSizeI64 == 0) {
            throw InvalidStateException("The size of the genome cannot be zero.");
        }
        double p = 100.00 * static_cast<double>(countLeI64) / static_cast<double>(effSizeI64);
        if (cfg.verbose) cout << "The percentage is " << p << endl;
        if (p < 52.5) {
            p = 52.5;
            if (cfg.verbose) cout << "The percentage is increased to " << p << endl;
        }

        /* Stage 3: Parallel HMM Training (exact integer transition counts < 2^53) */
        if (cfg.verbose) {
            cout << endl << endl << "Stage 3: Training ..." << endl;
        }
        const bool   isOne      = (std::fabs(t - 1.0) < std::numeric_limits<double>::epsilon());
        const double hmmBase    = isOne ? 1.5 : t;
        const int    safeMax    = (maxVal < 1) ? 1 : maxVal;
        const int    stateCount = 2 * static_cast<int>(std::ceil(std::log(safeMax) / std::log(hmmBase)) + 1);
        const double tDetector  = t + 0.1;

        hmm = std::make_unique<HMM>(hmmBase, stateCount);

        if (cfg.cndDir.empty()) {
            {
                std::string seq;
                for (size_t r : largeTrain) {
                    materializeRecordSeq(trainRecords[r], seq);
                    std::string hdr = trainRecords[r].header;
                    bool had = true;
                    std::unique_ptr<ChromosomeOneDigit> chrom(ChromListMaker::makeChromOneDigit(hdr, seq, had));
                    if (!Scorer::hasScorableSegment(chrom.get())) continue;
                    Scorer scorer(chrom.get(), kmerView.get());
                    std::vector<int> *scoreList = scorer.getScores();
                    ChromDetectorMaxima detector(sWidth, 10, 0, tDetector, p, sWidth, scoreList, chrom->getSegment());
                    scorer.takeLog(t);
                    scoreList = scorer.getScores();
                    hmm->train(scoreList, chrom->getSegment(), detector.getRegionList());
                }
            }
            if (!smallTrain.empty()) {
                #pragma omp parallel num_threads(threads)
                {
                    HMM tlHmm(hmmBase, stateCount);
                    std::string seq;
                    #pragma omp for schedule(dynamic, 1)
                    for (size_t idx = 0; idx < smallTrain.size(); ++idx) {
                        const size_t r = smallTrain[idx];
                        materializeRecordSeq(trainRecords[r], seq);
                        std::string hdr = trainRecords[r].header;
                        bool had = true;
                        std::unique_ptr<ChromosomeOneDigit> chrom(ChromListMaker::makeChromOneDigit(hdr, seq, had));
                        if (!Scorer::hasScorableSegment(chrom.get())) continue;
                        Scorer scorer(chrom.get(), kmerView.get());
                        std::vector<int> *scoreList = scorer.getScores();
                        ChromDetectorMaxima detector(sWidth, 10, 0, tDetector, p, sWidth, scoreList, chrom->getSegment());
                        scorer.takeLog(t);
                        scoreList = scorer.getScores();
                        tlHmm.train(scoreList, chrom->getSegment(), detector.getRegionList());
                    }
                    #pragma omp critical
                    {
                        hmm->mergeCountsFrom(tlHmm);
                    }
                }
            }
        } else {
            /* Rare -cnd candidate dump mode: preserve sequential candidate file order */
            std::string seq;
            std::vector<bool> printedByFile(trainFiles.size(), false);
            for (size_t r = 0; r < nTrain; ++r) {
                if (!trainRecords[r].hadSequence) continue;
                materializeRecordSeq(trainRecords[r], seq);
                std::string hdr = trainRecords[r].header;
                bool had = true;
                std::unique_ptr<ChromosomeOneDigit> chrom(ChromListMaker::makeChromOneDigit(hdr, seq, had));
                if (!Scorer::hasScorableSegment(chrom.get())) continue;
                Scorer scorer(chrom.get(), kmerView.get());
                std::vector<int> *scoreList = scorer.getScores();
                ChromDetectorMaxima detector(sWidth, 10, 0, tDetector, p, sWidth, scoreList, chrom.get());
                const int fIdx = trainRecords[r].fileIdx;
                std::string cndFile = cfg.cndDir + Util::fileSeparator + trainFiles[fIdx]->nickName + ".cnd";
                detector.printIndex(cndFile, printedByFile[fIdx]);
                printedByFile[fIdx] = true;
                scorer.takeLog(t);
                scoreList = scorer.getScores();
                hmm->train(scoreList, chrom->getSegment(), detector.getRegionList());
            }
        }
        hmm->normalize();

        if (!cfg.tblFile.empty()) {
            kmerView->printTable(cfg.tblFile);
        }
        if (!cfg.hmoFile.empty()) {
            hmm->print(cfg.hmoFile);
        }
    }

    /* ---- Stage 4: Parallel Scanning & Output ---- */
    if (cfg.verbose) {
        cout << endl << endl << "Stage 4: Scanning ..." << endl;
    }

    const size_t nScan = scanRecords.size();
    const bool writeMsk = !cfg.mskDir.empty();
    const bool writeRpt = !cfg.rptDir.empty();
    uint64_t newlyMaskedTotal = 0;

    if (inPlaceStore != nullptr && !writeMsk && !writeRpt) {
        /* Pure zero-file in-memory RcSeqStore path! */
        const bool fewScan = (static_cast<int>(nScan) < threads * 2);
        #pragma omp parallel num_threads(threads) reduction(+:newlyMaskedTotal) if(!fewScan)
        {
            std::string seq;
            #pragma omp for schedule(dynamic, 1)
            for (size_t r = 0; r < nScan; ++r) {
                const SeqSourceRecord &rec = scanRecords[r];
                if (!rec.hadSequence) continue;

                std::vector<ILocation *> skRegs;
                if (!sketchRegions.empty() && r < sketchRegions.size()) {
                    for (const auto &iv : sketchRegions[r]) {
                        skRegs.push_back(new Location(iv.first, iv.second - 1));
                    }
                }

                materializeRecordSeq(rec, seq);
                std::string hdr = rec.header;
                bool had = true;
                std::unique_ptr<ChromosomeOneDigit> chrom(ChromListMaker::makeChromOneDigit(hdr, seq, had));

                const std::vector<ILocation *> *finalRegs = &skRegs;
                std::unique_ptr<Scanner> scannerFwd;

                if (hmm && Scorer::hasScorableSegment(chrom.get())) {
                    if (fewScan && threads >= 3) {
                        /* Parallelize forward, RC, and R strands simultaneously for large chromosomes */
                        std::string seqRC = seq, seqR = seq;
                        std::string hdrRC = hdr, hdrR = hdr;
                        bool hadRC = true, hadR = true;
                        std::unique_ptr<ChromosomeOneDigit> chromRC(ChromListMaker::makeChromOneDigit(hdrRC, seqRC, hadRC));
                        std::unique_ptr<ChromosomeOneDigit> chromR(ChromListMaker::makeChromOneDigit(hdrR, seqR, hadR));
                        chromRC->makeRC();
                        chromR->makeR();

                        std::unique_ptr<Scanner> scRC, scR;
                        std::vector<ILocation *> capRegs;

                        #pragma omp parallel sections num_threads(std::min(threads, 4))
                        {
                            #pragma omp section
                            {
                                scannerFwd = std::make_unique<Scanner>(hmm.get(), k, chrom.get(), kmerView.get());
                                scannerFwd->releaseScores();
                                if (hasCap) {
                                    Scanner::findCapRegions(chrom.get(), k, highKmers, &capRegs);
                                }
                            }
                            #pragma omp section
                            {
                                scRC = std::make_unique<Scanner>(hmm.get(), k, chromRC.get(), kmerView.get());
                                scRC->releaseScores();
                                scRC->makeForwardCoordinates();
                            }
                            #pragma omp section
                            {
                                scR = std::make_unique<Scanner>(hmm.get(), k, chromR.get(), kmerView.get());
                                scR->releaseScores();
                                scR->makeForwardCoordinates();
                            }
                        }
                        scannerFwd->mergeWithOtherRegions(scRC->getRegionList());
                        scannerFwd->mergeWithOtherRegions(scR->getRegionList());
                        if (cfg.minCopy > 0) {
                            std::vector<long> dummyBins(Scanner::COPY_BINS, 0);
                            scannerFwd->dropLowCopyRegions(cfg.minCopy, kmerView->getValues(), dummyBins);
                        }
                        if (hasCap) {
                            scannerFwd->mergeWithOtherRegions(&capRegs);
                            Util::deleteInVector(&capRegs);
                        }
                    } else {
                        scannerFwd = std::make_unique<Scanner>(hmm.get(), k, chrom.get(), kmerView.get());
                        scannerFwd->releaseScores();
                        std::vector<ILocation *> capRegs;
                        if (hasCap) {
                            Scanner::findCapRegions(chrom.get(), k, highKmers, &capRegs);
                        }
                        chrom->makeRC();
                        {
                            Scanner scRC(hmm.get(), k, chrom.get(), kmerView.get());
                            scRC.makeForwardCoordinates();
                            scannerFwd->mergeWithOtherRegions(scRC.getRegionList());
                        }
                        chrom->makeRC();
                        chrom->makeR();
                        {
                            Scanner scR(hmm.get(), k, chrom.get(), kmerView.get());
                            scR.makeForwardCoordinates();
                            scannerFwd->mergeWithOtherRegions(scR.getRegionList());
                        }
                        if (cfg.minCopy > 0) {
                            chrom->makeR();
                            std::vector<long> dummyBins(Scanner::COPY_BINS, 0);
                            scannerFwd->dropLowCopyRegions(cfg.minCopy, kmerView->getValues(), dummyBins);
                            chrom->makeR();
                        }
                        if (hasCap) {
                            scannerFwd->mergeWithOtherRegions(&capRegs);
                            Util::deleteInVector(&capRegs);
                        }
                    }
                    if (!skRegs.empty()) {
                        scannerFwd->mergeWithOtherRegions(&skRegs);
                    }
                    finalRegs = scannerFwd->getRegionList();
                }

                /* OR repeat intervals [start, end] (inclusive!) into store->softmask_1bit */
                const uint64_t cOff = inPlaceStore->contigs[rec.memContigId].base_offset;
                for (const ILocation *loc : *finalRegs) {
                    const uint64_t gStart = cOff + static_cast<uint64_t>(loc->getStart());
                    const uint64_t gEnd   = cOff + static_cast<uint64_t>(loc->getEnd()) + 1ULL;
                    for (uint64_t pos = gStart; pos < gEnd; ++pos) {
                        const uint64_t w = pos >> 6;
                        const uint64_t b = 1ULL << (pos & 63);
                        uint64_t prev = __atomic_fetch_or(&inPlaceStore->softmask_1bit[w], b, __ATOMIC_RELAXED);
                        if ((prev & b) == 0ULL) {
                            newlyMaskedTotal++;
                        }
                    }
                }
                Util::deleteInVector(&skRegs);
            }
        }
        if (newlyMaskedOut) {
            *newlyMaskedOut = newlyMaskedTotal;
        }
        return;
    }

    /* File-output path (CLI dropin/Red): process per input file in parallel across records, write in exact order */
    size_t cursor = 0;
    for (size_t fIdx = 0; fIdx < allScanFiles.size(); ++fIdx) {
        size_t fStart = cursor;
        while (cursor < nScan && static_cast<size_t>(scanRecords[cursor].fileIdx) == fIdx) {
            ++cursor;
        }
        const size_t fCount = cursor - fStart;
        const std::string &nick = allScanFiles[fIdx]->nickName;
        if (cfg.verbose) {
            cout << "Scanning: " << allScanFiles[fIdx]->path << endl;
        }

        const std::string mskPath = writeMsk ? (cfg.mskDir + Util::fileSeparator + nick + ".msk") : "";
        const std::string rptPath = writeRpt ? (cfg.rptDir + Util::fileSeparator + nick + ".rpt") : "";

        std::ofstream mskOut, rptOut;
        if (writeMsk && fCount > 0) {
            mskOut.open(mskPath.c_str(), ios::out | ios::binary);
            Util::checkStream(mskOut, mskPath, "open");
        }
        if (writeRpt && fCount > 0) {
            rptOut.open(rptPath.c_str(), ios::out | ios::binary);
            Util::checkStream(rptOut, rptPath, "open");
        }

        /* Process contiguous spans: large chromosomes one-by-one (all threads on segments, low RSS!),
         * and runs of small scaffolds in parallel waves of max(threads*2, 32). */
        const size_t waveSize = std::max<size_t>(static_cast<size_t>(threads) * 2, 32);
        size_t posInFile = 0;
        while (posInFile < fCount) {
            const bool curLarge = isLargeRecord(scanRecords[fStart + posInFile]);
            size_t wLen = 1;
            if (!curLarge) {
                while (wLen < waveSize && (posInFile + wLen) < fCount &&
                       !isLargeRecord(scanRecords[fStart + posInFile + wLen])) {
                    ++wLen;
                }
            }
            const size_t w0 = posInFile;
            posInFile += wLen;

            std::vector<std::string> mskChunks(writeMsk ? wLen : 0);
            std::vector<std::string> rptChunks(writeRpt ? wLen : 0);

            omp_set_num_threads(threads);
            #pragma omp parallel num_threads(threads) if(!curLarge)
            {
                std::string seq;
                #pragma omp for schedule(dynamic, 1)
                for (size_t wi = 0; wi < wLen; ++wi) {
                    const size_t r = fStart + w0 + wi;
                    const SeqSourceRecord &rec = scanRecords[r];

                    std::vector<ILocation *> skRegs;
                    if (!sketchRegions.empty() && fIdx < trainFiles.size() && r < sketchRegions.size()) {
                        for (const auto &iv : sketchRegions[r]) {
                            skRegs.push_back(new Location(iv.first, iv.second - 1));
                        }
                    }

                    if (!rec.hadSequence) {
                        if (writeMsk) {
                            mskChunks[wi] = rec.header + "\n";
                        }
                        Util::deleteInVector(&skRegs);
                        continue;
                    }

                    materializeRecordSeq(rec, seq);
                    std::string hdr = rec.header;
                    bool had = true;
                    std::unique_ptr<ChromosomeOneDigit> chrom(ChromListMaker::makeChromOneDigit(hdr, seq, had));
                    std::unique_ptr<Chromosome> oChrom;
                    if (writeMsk) {
                        oChrom.reset(ChromListMaker::makeChrom(hdr, seq, had));
                    }

                    if (!hmm || !Scorer::hasScorableSegment(chrom.get())) {
                        if (writeRpt) {
                            formatRptRecordToString(chrom->getHeader(), skRegs, cfg.frmt, rptChunks[wi]);
                        }
                        if (writeMsk) {
                            formatMaskedRecordToString(oChrom->getHeader(), *oChrom->getBase(), skRegs, mskChunks[wi]);
                        }
                        Util::deleteInVector(&skRegs);
                        continue;
                    }

                    std::unique_ptr<Scanner> scannerFwd;
                    {
                        scannerFwd = std::make_unique<Scanner>(hmm.get(), k, chrom.get(), kmerView.get());
                        scannerFwd->releaseScores();
                        std::vector<ILocation *> capRegs;
                        if (hasCap) {
                            Scanner::findCapRegions(chrom.get(), k, highKmers, &capRegs);
                        }
                        chrom->makeRC();
                        {
                            Scanner scRC(hmm.get(), k, chrom.get(), kmerView.get());
                            scRC.makeForwardCoordinates();
                            scannerFwd->mergeWithOtherRegions(scRC.getRegionList());
                        }
                        chrom->makeRC();
                        chrom->makeR();
                        {
                            Scanner scR(hmm.get(), k, chrom.get(), kmerView.get());
                            scR.makeForwardCoordinates();
                            scannerFwd->mergeWithOtherRegions(scR.getRegionList());
                        }
                        if (cfg.minCopy > 0) {
                            chrom->makeR();
                            std::vector<long> dummyBins(Scanner::COPY_BINS, 0);
                            scannerFwd->dropLowCopyRegions(cfg.minCopy, kmerView->getValues(), dummyBins);
                            chrom->makeR();
                        }
                        if (hasCap) {
                            scannerFwd->mergeWithOtherRegions(&capRegs);
                            Util::deleteInVector(&capRegs);
                        }
                    }

                    if (!skRegs.empty()) {
                        scannerFwd->mergeWithOtherRegions(&skRegs);
                    }
                    Util::deleteInVector(&skRegs);

                    if (!cfg.scoDir.empty()) {
                        std::string seqFwd = seq;
                        std::string hdrFwd = hdr;
                        bool hadFwd = true;
                        std::unique_ptr<ChromosomeOneDigit> chFwd(ChromListMaker::makeChromOneDigit(hdrFwd, seqFwd, hadFwd));
                        Scorer scOut(chFwd.get(), kmerView.get());
                        std::string scoFile = cfg.scoDir + Util::fileSeparator + nick + ".scr";
                        #pragma omp critical(rc_red_sco_write)
                        {
                            scOut.printScores(scoFile, (w0 + wi) > 0);
                        }
                    }

                    if (writeRpt) {
                        formatRptRecordToString(chrom->getHeader(), *scannerFwd->getRegionList(), cfg.frmt, rptChunks[wi]);
                    }
                    if (writeMsk) {
                        formatMaskedRecordToString(oChrom->getHeader(), *oChrom->getBase(),
                                                   *scannerFwd->getRegionList(), mskChunks[wi]);
                    }
                }
            }

            if (writeMsk) {
                for (size_t wi = 0; wi < wLen; ++wi) {
                    if (!mskChunks[wi].empty()) {
                        mskOut.write(mskChunks[wi].data(), static_cast<std::streamsize>(mskChunks[wi].size()));
                    }
                }
                Util::checkStream(mskOut, mskPath, "write to");
            }
            if (writeRpt) {
                for (size_t wi = 0; wi < wLen; ++wi) {
                    if (!rptChunks[wi].empty()) {
                        rptOut.write(rptChunks[wi].data(), static_cast<std::streamsize>(rptChunks[wi].size()));
                    }
                }
                Util::checkStream(rptOut, rptPath, "write to");
            }
        }

        if (writeMsk && fCount > 0) {
            mskOut.flush();
            Util::checkStream(mskOut, mskPath, "write to");
            mskOut.close();
            Util::checkStream(mskOut, mskPath, "close");
        }
        if (writeRpt && fCount > 0) {
            rptOut.flush();
            Util::checkStream(rptOut, rptPath, "write to");
            rptOut.close();
            Util::checkStream(rptOut, rptPath, "close");
        }
    }
}

} // namespace

int run_red_cli_params(std::map<std::string, std::string> *param, int requested_threads) {
    int threads = requested_threads;
    if (threads <= 0) {
        const char *envT = std::getenv("RABBIT_RED_THREADS");
        if (envT && envT[0]) {
            threads = std::atoi(envT);
        } else {
            threads = omp_get_max_threads();
        }
    }
    if (threads < 1) threads = 1;

    const std::string genomeDir = param->at("-gnm");
    Util::checkFile(genomeDir);

    std::vector<std::string> trainPaths;
    Util::readChromList(genomeDir, &trainPaths, "fa");

    std::vector<std::unique_ptr<MappedFile>> ownedFiles;
    std::vector<MappedFile *> trainFiles;
    std::vector<MappedFile *> allScanFiles;
    std::vector<SeqSourceRecord> trainRecords;
    std::vector<SeqSourceRecord> scanRecords;

    for (size_t i = 0; i < trainPaths.size(); ++i) {
        auto mf = openMappedFile(trainPaths[i]);
        indexMappedFasta(static_cast<int>(i), *mf, trainRecords);
        trainFiles.push_back(mf.get());
        allScanFiles.push_back(mf.get());
        ownedFiles.push_back(std::move(mf));
    }
    scanRecords = trainRecords;

    if (param->count("-dir") > 0) {
        Util::checkFile(param->at("-dir"));
        std::vector<std::string> extraPaths;
        Util::readChromList(param->at("-dir"), &extraPaths, "fa");
        for (size_t j = 0; j < extraPaths.size(); ++j) {
            int fIdx = static_cast<int>(ownedFiles.size());
            auto mf = openMappedFile(extraPaths[j]);
            indexMappedFasta(fIdx, *mf, scanRecords);
            allScanFiles.push_back(mf.get());
            ownedFiles.push_back(std::move(mf));
        }
    }

    CoreRedRunConfig cfg;
    cfg.threads    = threads;
    cfg.verbose    = true;
    cfg.wordLen    = param->count("-len") ? std::atoi(param->at("-len").c_str()) : 0;
    cfg.bgOrder    = param->count("-ord") ? std::atoi(param->at("-ord").c_str()) : -1;
    cfg.gaussianHw = param->count("-gau") ? std::atoi(param->at("-gau").c_str()) : 0;
    cfg.threshold  = param->count("-thr") ? std::atof(param->at("-thr").c_str()) : 2.0;
    cfg.minObs     = param->count("-min") ? std::atoi(param->at("-min").c_str()) : 3;
    cfg.minCopy    = param->count("-mincopy") ? std::atoi(param->at("-mincopy").c_str()) : 0;
    cfg.capPct     = param->count("-cap") ? std::atof(param->at("-cap").c_str()) : 0.0;
    cfg.useSketch  = (param->count("-sketch") > 0 && param->at("-sketch") == "1");
    cfg.frmt       = param->count("-frm") ? std::atoi(param->at("-frm").c_str()) : Scanner::FRMT_POS;
    if (param->count("-msk")) cfg.mskDir  = param->at("-msk");
    if (param->count("-rpt")) cfg.rptDir  = param->at("-rpt");
    if (param->count("-cnd")) cfg.cndDir  = param->at("-cnd");
    if (param->count("-sco")) cfg.scoDir  = param->at("-sco");
    if (param->count("-tbl")) cfg.tblFile = param->at("-tbl");
    if (param->count("-hmo")) cfg.hmoFile = param->at("-hmo");

    if (!cfg.mskDir.empty()) Util::checkFile(cfg.mskDir);
    if (!cfg.rptDir.empty()) Util::checkFile(cfg.rptDir);
    if (!cfg.cndDir.empty()) Util::checkFile(cfg.cndDir);
    if (!cfg.scoDir.empty()) Util::checkFile(cfg.scoDir);

    executeCoreRed(trainFiles, allScanFiles, trainRecords, scanRecords, cfg, nullptr, nullptr);
    return EXIT_SUCCESS;
}

} // namespace rc_red

/* ---- Public C API (`include/rc_core/rc_red_api.h`) ---- */

extern "C" {

int rc_red_mask_mem(RcSeqStore *store, const RcRedOptions *opts, uint64_t *newly_masked_bases_out) {
    if (!store) return -1;
    if (newly_masked_bases_out) *newly_masked_bases_out = 0;
    if (store->num_contigs == 0 || store->total_bases == 0) return 0;

    RcRedOptions localOpts;
    if (opts) {
        localOpts = *opts;
    } else {
        rc_red_options_init_default(&localOpts);
    }

    try {
        std::vector<rc_red::SeqSourceRecord> records(store->num_contigs);
        for (uint32_t c = 0; c < store->num_contigs; ++c) {
            auto &r        = records[c];
            r.fileIdx      = 0;
            r.recIdxInFile = static_cast<int>(c);
            r.header       = std::string(">") + (store->name_arena + store->contigs[c].name_offset);
            r.hadSequence  = (store->contigs[c].length > 0);
            r.memStore     = store;
            r.memContigId  = c;
        }

        rc_red::CoreRedRunConfig cfg;
        cfg.wordLen    = localOpts.word_len;
        cfg.bgOrder    = localOpts.bg_order;
        cfg.gaussianHw = localOpts.gaussian_hw;
        cfg.threshold  = localOpts.threshold;
        cfg.minObs     = localOpts.min_obs;
        cfg.minCopy    = localOpts.min_copy;
        cfg.capPct     = localOpts.cap_pct;
        cfg.useSketch  = (localOpts.use_sketch != 0);
        cfg.threads    = (localOpts.threads > 0) ? localOpts.threads : omp_get_max_threads();
        cfg.verbose    = false;

        std::vector<rc_red::MappedFile *> dummyFiles;
        rc_red::executeCoreRed(dummyFiles, dummyFiles, records, records, cfg, store, newly_masked_bases_out);
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "[librc_red] rc_red_mask_mem failed: " << e.what() << std::endl;
        return -2;
    }
}

int rc_seqstore_load_fasta(const char *fasta_path, int threads, RcSeqStore *out_store) {
    if (!fasta_path || !out_store) return -1;
    std::memset(out_store, 0, sizeof(*out_store));
    if (threads <= 0) threads = omp_get_max_threads();

    try {
        auto mf = rc_red::openMappedFile(fasta_path);
        std::vector<rc_red::SeqSourceRecord> recs;
        rc_red::indexMappedFasta(0, *mf, recs);

        const uint32_t nContigs = static_cast<uint32_t>(recs.size());
        out_store->num_contigs  = nContigs;
        out_store->owns_buffers = 1;
        if (nContigs == 0) return 0;

        out_store->contigs = static_cast<RcContigMeta *>(
            rc_aligned_calloc(nContigs, sizeof(RcContigMeta), RC_MEM_DDR_DEFAULT));

        /* Measure contig lengths and name arena size in parallel */
        std::vector<uint64_t> lengths(nContigs, 0);
        std::vector<std::string> names(nContigs);
        #pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
        for (uint32_t c = 0; c < nContigs; ++c) {
            /* Contig name up to first whitespace after '>' */
            const std::string &hdr = recs[c].header;
            size_t s = (!hdr.empty() && hdr[0] == '>') ? 1 : 0;
            size_t e = s;
            while (e < hdr.size() && hdr[e] != ' ' && hdr[e] != '\t' && hdr[e] != '\r') ++e;
            names[c] = hdr.substr(s, e - s);

            uint64_t bp = 0;
            const char *p   = recs[c].mmapBodyPtr;
            const char *end = p + recs[c].mmapBodyLen;
            while (p < end) {
                const char *nl = static_cast<const char *>(memchr(p, '\n', static_cast<size_t>(end - p)));
                const char *le = nl ? nl : end;
                size_t l = static_cast<size_t>(le - p);
                if (l > 0 && p[l - 1] == '\r') --l;
                bp += l;
                p = nl ? (nl + 1) : end;
            }
            lengths[c] = bp;
        }

        size_t arenaBytes = 0;
        uint64_t totalBases = 0;
        for (uint32_t c = 0; c < nContigs; ++c) {
            out_store->contigs[c].name_offset = static_cast<uint32_t>(arenaBytes);
            out_store->contigs[c].name_len    = static_cast<uint32_t>(names[c].size());
            out_store->contigs[c].base_offset = totalBases;
            out_store->contigs[c].length      = lengths[c];
            arenaBytes += names[c].size() + 1;
            totalBases += lengths[c];
        }
        out_store->total_bases      = totalBases;
        out_store->name_arena_bytes = arenaBytes;
        out_store->name_arena       = static_cast<char *>(rc_aligned_alloc(arenaBytes, RC_MEM_DDR_DEFAULT));
        for (uint32_t c = 0; c < nContigs; ++c) {
            std::memcpy(out_store->name_arena + out_store->contigs[c].name_offset,
                        names[c].c_str(), names[c].size() + 1);
        }

        const size_t dnaBytes  = static_cast<size_t>((totalBases + 3ULL) / 4ULL) + RC_SENTINEL_PAD_BYTES;
        const size_t maskWords = static_cast<size_t>((totalBases + 63ULL) / 64ULL) + 8u;
        out_store->dna_2bit      = static_cast<uint8_t *>(rc_aligned_calloc(dnaBytes, 1, RC_MEM_HBM_HOT));
        out_store->softmask_1bit = static_cast<uint64_t *>(rc_aligned_calloc(maskWords, sizeof(uint64_t), RC_MEM_HBM_HOT));
        out_store->ambig_1bit    = static_cast<uint64_t *>(rc_aligned_calloc(maskWords, sizeof(uint64_t), RC_MEM_HBM_HOT));

        /* Pack bases in parallel across contigs (mutex-free per-byte/per-word writes where aligned, atomic at edges) */
        std::vector<std::vector<RcIupacException>> perContigExc(nContigs);
        #pragma omp parallel for num_threads(threads) schedule(dynamic, 1)
        for (uint32_t c = 0; c < nContigs; ++c) {
            const uint64_t baseOff = out_store->contigs[c].base_offset;
            uint64_t pos = baseOff;
            const char *p   = recs[c].mmapBodyPtr;
            const char *end = p + recs[c].mmapBodyLen;
            while (p < end) {
                const char *nl = static_cast<const char *>(memchr(p, '\n', static_cast<size_t>(end - p)));
                const char *le = nl ? nl : end;
                size_t l = static_cast<size_t>(le - p);
                if (l > 0 && p[l - 1] == '\r') --l;
                for (size_t i = 0; i < l; ++i, ++pos) {
                    unsigned char ch = static_cast<unsigned char>(p[i]);
                    bool isLower = (ch >= 'a' && ch <= 'z');
                    unsigned char up = isLower ? static_cast<unsigned char>(ch - 'a' + 'A') : ch;
                    uint8_t code = 0;
                    bool isAmb = false;
                    switch (up) {
                        case 'A': code = 0; break;
                        case 'C': code = 1; break;
                        case 'G': code = 2; break;
                        case 'T': code = 3; break;
                        default:
                            isAmb = true;
                            if (up != 'N') {
                                perContigExc[c].push_back({pos, up});
                            }
                            break;
                    }
                    if (code != 0) {
                        __atomic_fetch_or(&out_store->dna_2bit[pos >> 2],
                                          static_cast<uint8_t>(code << ((pos & 3) * 2)),
                                          __ATOMIC_RELAXED);
                    }
                    if (isLower) {
                        __atomic_fetch_or(&out_store->softmask_1bit[pos >> 6],
                                          1ULL << (pos & 63), __ATOMIC_RELAXED);
                    }
                    if (isAmb) {
                        __atomic_fetch_or(&out_store->ambig_1bit[pos >> 6],
                                          1ULL << (pos & 63), __ATOMIC_RELAXED);
                    }
                }
                p = nl ? (nl + 1) : end;
            }
        }

        size_t totalExc = 0;
        for (uint32_t c = 0; c < nContigs; ++c) totalExc += perContigExc[c].size();
        if (totalExc > 0) {
            out_store->iupac_exc = static_cast<RcIupacException *>(
                rc_aligned_alloc(totalExc * sizeof(RcIupacException), RC_MEM_DDR_DEFAULT));
            out_store->num_iupac_exc = totalExc;
            out_store->cap_iupac_exc = totalExc;
            size_t off = 0;
            for (uint32_t c = 0; c < nContigs; ++c) {
                if (!perContigExc[c].empty()) {
                    std::memcpy(out_store->iupac_exc + off, perContigExc[c].data(),
                                perContigExc[c].size() * sizeof(RcIupacException));
                    off += perContigExc[c].size();
                }
            }
        }
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "[librc_red] rc_seqstore_load_fasta failed: " << e.what() << std::endl;
        rc_seqstore_destroy(out_store);
        return -2;
    }
}

int rc_seqstore_write_fasta(const RcSeqStore *store, const char *fasta_path, int line_width) {
    if (!store || !fasta_path) return -1;
    if (line_width <= 0) line_width = 60;
    FILE *fp = std::fopen(fasta_path, "wb");
    if (!fp) return -1;

    std::string seq;
    for (uint32_t c = 0; c < store->num_contigs; ++c) {
        rc_red::SeqSourceRecord rec;
        rec.hadSequence = (store->contigs[c].length > 0);
        rec.memStore    = store;
        rec.memContigId = c;
        rc_red::materializeRecordSeq(rec, seq);

        const char *name = store->name_arena + store->contigs[c].name_offset;
        std::fprintf(fp, ">%s\n", name);
        const size_t n = seq.size();
        for (size_t i = 0; i < n; i += static_cast<size_t>(line_width)) {
            const size_t chunk = std::min<size_t>(static_cast<size_t>(line_width), n - i);
            if (std::fwrite(seq.data() + i, 1, chunk, fp) != chunk || std::fputc('\n', fp) == EOF) {
                std::fclose(fp);
                return -2;
            }
        }
    }
    if (std::fclose(fp) != 0) return -2;
    return 0;
}

void rc_seqstore_destroy(RcSeqStore *store) {
    if (!store) return;
    if (store->owns_buffers) {
        rc_aligned_free(store->contigs);
        rc_aligned_free(store->name_arena);
        rc_aligned_free(store->dna_2bit);
        rc_aligned_free(store->softmask_1bit);
        rc_aligned_free(store->ambig_1bit);
        rc_aligned_free(store->iupac_exc);
    }
    std::memset(store, 0, sizeof(*store));
}

} // extern "C"
