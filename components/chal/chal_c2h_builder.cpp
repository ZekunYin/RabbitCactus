#include "chal_format.h"

#include <cctype>
#include <cerrno>
#include <deque>
#include <fcntl.h>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <sys/mman.h>
#include <sys/stat.h>
#include <unistd.h>
#include <unordered_set>

namespace chal {

namespace {

struct MmapFile {
    const char *data = nullptr;
    size_t size = 0;
    int fd = -1;

    explicit MmapFile(const std::string &path) {
        fd = ::open(path.c_str(), O_RDONLY);
        if (fd < 0) {
            throw chal_exception("Error opening " + path + ": " + std::strerror(errno));
        }
        struct stat st{};
        if (::fstat(fd, &st) != 0) {
            int e = errno;
            ::close(fd);
            throw chal_exception("fstat failed on " + path + ": " + std::strerror(e));
        }
        size = static_cast<size_t>(st.st_size);
        if (size > 0) {
            void *p = ::mmap(nullptr, size, PROT_READ, MAP_PRIVATE, fd, 0);
            if (p == MAP_FAILED) {
                int e = errno;
                ::close(fd);
                throw chal_exception("mmap failed on " + path + ": " + std::strerror(e));
            }
#ifdef POSIX_MADV_SEQUENTIAL
            ::posix_madvise(p, size, POSIX_MADV_SEQUENTIAL);
#endif
            data = static_cast<const char *>(p);
        }
    }

    ~MmapFile() {
        if (data != nullptr && size > 0) {
            ::munmap(const_cast<char *>(data), size);
        }
        if (fd >= 0) {
            ::close(fd);
        }
    }

    MmapFile(const MmapFile &) = delete;
    MmapFile &operator=(const MmapFile &) = delete;
};

struct RawBotSeg {
    int64_t name;
    hal_index_t start;
    hal_size_t length;
};

struct RawTopSeg {
    hal_index_t start;
    hal_size_t length;
    int64_t parentName;
    uint8_t hasParent;
    uint8_t reversed;
};

struct C2hSeqBlock {
    std::string event;
    std::string seqName;
    bool isBottom = false;
    hal_size_t totalLength = 0;
    std::vector<RawBotSeg> botSegs;
    std::vector<RawTopSeg> topSegs;
    const char *faBodyStart = nullptr;
    const char *faBodyEnd = nullptr;
};

inline void skipWs(const char *&p, const char *end) {
    while (p < end && static_cast<unsigned char>(*p) <= ' ') {
        ++p;
    }
}

inline int64_t parseInt64Fast(const char *&p, const char *end) {
    skipWs(p, end);
    if (p >= end) {
        throw chal_exception("Unexpected EOF parsing integer in .c2h");
    }
    bool neg = false;
    if (*p == '-') {
        neg = true;
        ++p;
    } else if (*p == '+') {
        ++p;
    }
    if (p >= end || (*p < '0' || *p > '9')) {
        throw chal_exception("Expected digit in .c2h integer");
    }
    uint64_t val = 0;
    while (p < end && *p >= '0' && *p <= '9') {
        val = val * 10ULL + static_cast<uint64_t>(*p - '0');
        ++p;
    }
    return neg ? -static_cast<int64_t>(val) : static_cast<int64_t>(val);
}

inline std::string parseTokenStripQuotes(const char *&p, const char *end) {
    skipWs(p, end);
    const char *s = p;
    while (p < end && static_cast<unsigned char>(*p) > ' ') {
        ++p;
    }
    size_t len = static_cast<size_t>(p - s);
    if (len > 0 && s[0] == '\'') {
        ++s;
        --len;
        if (len > 0 && s[len - 1] == '\'') {
            --len;
        }
    }
    return std::string(s, len);
}

std::vector<C2hSeqBlock> parseC2hFast(const char *data, size_t size) {
    std::vector<C2hSeqBlock> blocks;
    const char *p = data;
    const char *end = data + size;
    bool curIsBottom = false;

    while (true) {
        skipWs(p, end);
        if (p >= end) {
            break;
        }
        char rec = *p++;
        if (rec == 's' && (p == end || static_cast<unsigned char>(*p) <= ' ')) {
            C2hSeqBlock blk;
            blk.event = parseTokenStripQuotes(p, end);
            blk.seqName = parseTokenStripQuotes(p, end);
            int64_t bFlag = parseInt64Fast(p, end);
            blk.isBottom = (bFlag != 0);
            curIsBottom = blk.isBottom;
            blocks.push_back(std::move(blk));
        } else if (rec == 'a' && (p == end || static_cast<unsigned char>(*p) <= ' ')) {
            if (blocks.empty()) {
                throw chal_exception("Invalid .c2h: 'a' record before any 's' record");
            }
            C2hSeqBlock &blk = blocks.back();
            if (curIsBottom) {
                RawBotSeg bs;
                bs.name = parseInt64Fast(p, end);
                bs.start = parseInt64Fast(p, end);
                bs.length = static_cast<hal_size_t>(parseInt64Fast(p, end));
                blk.totalLength += bs.length;
                blk.botSegs.push_back(bs);
            } else {
                RawTopSeg ts;
                ts.start = parseInt64Fast(p, end);
                ts.length = static_cast<hal_size_t>(parseInt64Fast(p, end));
                blk.totalLength += ts.length;
                skipWs(p, end);
                if (p < end && (*p >= '0' && *p <= '9')) {
                    ts.parentName = parseInt64Fast(p, end);
                    int64_t orient = parseInt64Fast(p, end);
                    ts.hasParent = 1;
                    ts.reversed = (orient == 0) ? 1 : 0;
                } else {
                    // Exact match to cactusHalTopSegment.h lines 53-57:
                    // insertion without parent sets _reversed = true!
                    ts.parentName = -1;
                    ts.hasParent = 0;
                    ts.reversed = 1;
                }
                blk.topSegs.push_back(ts);
            }
        } else {
            throw chal_exception(std::string("Expected 's' or 'a' token in .c2h, got '") + rec + "'");
        }
    }
    return blocks;
}

inline void skipFaWsAndComments(const char *&p, const char *end) {
    while (p < end) {
        unsigned char c = static_cast<unsigned char>(*p);
        if (c <= ' ') {
            ++p;
        } else if (c == ';') {
            while (p < end && *p != '\n') {
                ++p;
            }
        } else {
            break;
        }
    }
}

void bookmarkFastaBlocks(const char *faData, size_t faSize, std::vector<C2hSeqBlock> &blocks) {
    const char *p = faData;
    const char *end = faData + faSize;

    for (C2hSeqBlock &blk : blocks) {
        bool matched = false;
        while (p < end) {
            skipFaWsAndComments(p, end);
            if (p >= end || *p != '>') {
                throw chal_exception("Error skipping to sequence " + blk.seqName + " in FASTA: expected '>'");
            }
            ++p; // '>'
            skipWs(p, end);
            const char *hdrStart = p;
            while (p < end && static_cast<unsigned char>(*p) > ' ') {
                ++p;
            }
            size_t hdrLen = static_cast<size_t>(p - hdrStart);
            bool nameEq = (hdrLen == blk.seqName.size()) &&
                          (std::memcmp(hdrStart, blk.seqName.data(), hdrLen) == 0);
            // Skip remaining characters on header line? Wait: FastaReader::bookmarkNextSequence
            // only reads `>> header` (whitespace token), and then getSequence calls skip()!
            //Wait: what if FASTA header has a comment after whitespace on the '>' line?
            // Let's check fastaReader.cpp:78 (`_faFile >> buffer`) and 109 (`do get(buf) while peek() != '>'`)!
            // In Cactus `.hal.fa`, headers are strictly `><seqName>\n` with no description tokens,
            // and FastaReader::getSequence reads whitespace-delimited tokens until '>' or EOF.
            skipFaWsAndComments(p, end);
            const char *bodyStart = p;
            {
                const void *gt = (p < end) ? std::memchr(p, '>', static_cast<size_t>(end - p)) : nullptr;
                p = gt ? static_cast<const char *>(gt) : end;
            }
            const char *bodyEnd = p;
            if (nameEq) {
                blk.faBodyStart = bodyStart;
                blk.faBodyEnd = bodyEnd;
                matched = true;
                break;
            }
        }
        if (!matched) {
            throw chal_exception("Error scanning sequence " + blk.seqName + " for genome " + blk.event + " from FASTA");
        }
    }
}

// Fast open-addressing int64 -> hal_index_t hash table fallback when bottom segment names are sparse
class FlatNameMap {
  public:
    void init(size_t count) {
        size_t cap = 16;
        while (cap < count * 2) {
            cap <<= 1;
        }
        _mask = cap - 1;
        _keys.assign(cap, kEmptyKey);
        _vals.assign(cap, NULL_INDEX);
    }

    inline void insert(int64_t key, hal_index_t val) {
        size_t slot = hash(static_cast<uint64_t>(key)) & _mask;
        while (_keys[slot] != kEmptyKey && _keys[slot] != key) {
            slot = (slot + 1) & _mask;
        }
        _keys[slot] = key;
        _vals[slot] = val;
    }

    inline hal_index_t find(int64_t key) const {
        size_t slot = hash(static_cast<uint64_t>(key)) & _mask;
        while (_keys[slot] != kEmptyKey) {
            if (_keys[slot] == key) {
                return _vals[slot];
            }
            slot = (slot + 1) & _mask;
        }
        return NULL_INDEX;
    }

  private:
    static constexpr int64_t kEmptyKey = std::numeric_limits<int64_t>::min();
    size_t _mask = 0;
    std::vector<int64_t> _keys;
    std::vector<hal_index_t> _vals;

    static inline size_t hash(uint64_t x) {
        x ^= x >> 33;
        x *= 0xff51afd7ed558ccdULL;
        x ^= x >> 33;
        x *= 0xc4ceb9fe1a85ec53ULL;
        x ^= x >> 33;
        return static_cast<size_t>(x);
    }
};

} // namespace

// ============================================================================
// appendCactusSubtree (100% exact parallel replacement for CactusHalConverter)
// ============================================================================
void appendCactusSubtree(ChalAlignment &aln,
                         const std::string &c2hPath,
                         const std::string &faPath,
                         const std::string &newickPath,
                         const std::vector<std::string> &outgroups,
                         int numThreads) {
    // 1. Read Newick tree string (matching CactusHalConverter::convertGenomes lines 71-78)
    std::ifstream treeFile(newickPath);
    if (!treeFile) {
        throw chal_exception("unable to open tree file: " + newickPath);
    }
    std::string treeString;
    treeFile >> treeString;
    if (treeString.empty() || treeString.back() != ';') {
        throw chal_exception("invalid or empty tree parsed from: " + newickPath);
    }
    std::unique_ptr<NewickNode> subRoot = parseNewick(treeString);
    std::unordered_set<std::string> ogSet(outgroups.begin(), outgroups.end());

    // 2. mmap and parse .c2h + bookmark .fa in a single fast pass
    static const bool kChalTiming = (std::getenv("RC_CHAL_TIMING") != nullptr);
    auto chalNow = []() { return omp_get_wtime(); };
    double tPh0 = chalNow();
    MmapFile c2hMap(c2hPath);
    MmapFile faMap(faPath);
    std::vector<C2hSeqBlock> blocks = parseC2hFast(c2hMap.data, c2hMap.size);
    double tPh1 = chalNow();
    bookmarkFastaBlocks(faMap.data, faMap.size, blocks);
    double tPh2 = chalNow();

    // Group C2hSeqBlock indices by genome (event) name
    std::unordered_map<std::string, std::vector<size_t>> eventBlockIdxs;
    for (size_t i = 0; i < blocks.size(); ++i) {
        eventBlockIdxs[blocks[i].event].push_back(i);
    }

    // 3. BFS over Newick subtree to add/open genomes in exact CactusHalConverter order
    struct ReadGenomeEntry {
        int32_t genomeIdx;
        bool existing;
    };
    std::vector<ReadGenomeEntry> readGenomes;
    std::deque<const NewickNode *> bfQueue;
    bfQueue.push_back(subRoot.get());
    std::string rootName;

    while (!bfQueue.empty()) {
        const NewickNode *node = bfQueue.front();
        bfQueue.pop_front();
        bool existingGenome = false;
        int32_t gIdx = -1;

        if (aln.genomes.empty()) {
            rootName = node->label;
            gIdx = aln.addRootGenome(node->label);
        } else {
            gIdx = aln.getGenomeIdx(node->label);
            if (gIdx < 0) {
                if (node->label == subRoot->label) {
                    throw chal_exception("Fatal tree error. Cannot import root " + subRoot->label +
                                         " because it does not exist in nonEmpty hal tree.");
                }
                gIdx = aln.addLeafGenome(node->label, subRoot->label, node->branchLength);
            } else {
                if (node->children.empty() || !rootName.empty()) {
                    throw chal_exception("Fatal Tree error. converter does not support adding more than one non-leaf: " +
                                         node->label);
                }
                rootName = node->label;
                existingGenome = true;
            }
        }
        readGenomes.push_back({gIdx, existingGenome});

        for (const auto &child : node->children) {
            if (ogSet.find(child->label) == ogSet.end()) {
                bfQueue.push_back(child.get());
            }
        }
    }

    int32_t rootGIdx = aln.getGenomeIdx(rootName);
    if (rootGIdx < 0) {
        throw chal_exception("Subtree root genome not found: " + rootName);
    }

    // 4. Set/update dimensions and pack DNA for all new genomes
    for (const ReadGenomeEntry &rg : readGenomes) {
        ChalGenome &g = aln.genomes[static_cast<size_t>(rg.genomeIdx)];
        auto it = eventBlockIdxs.find(g.name);
        if (it == eventBlockIdxs.end()) {
            continue;
        }
        const std::vector<size_t> &blkList = it->second;

        if (!rg.existing) {
            g.sequences.clear();
            g.sequences.reserve(blkList.size());
            hal_index_t curStart = 0;
            hal_index_t curTop = 0;
            hal_index_t curBot = 0;
            for (size_t bIdx : blkList) {
                const C2hSeqBlock &blk = blocks[bIdx];
                ChalSequence seq;
                seq.name = blk.seqName;
                seq.startPos = curStart;
                seq.length = blk.totalLength;
                seq.topSegStart = curTop;
                seq.numTopSegs = blk.topSegs.size();
                seq.botSegStart = curBot;
                seq.numBotSegs = blk.botSegs.size();
                curStart += static_cast<hal_index_t>(seq.length);
                curTop += static_cast<hal_index_t>(seq.numTopSegs);
                curBot += static_cast<hal_index_t>(seq.numBotSegs);
                g.sequences.push_back(std::move(seq));
            }
            g.totalSequenceLength = static_cast<hal_size_t>(curStart);
            g.rebuildSequenceIndex();
            g.allocateTopSegments(static_cast<hal_size_t>(curTop));
            g.allocateBottomSegments(static_cast<hal_size_t>(curBot),
                                     static_cast<uint32_t>(g.childGenomeIdxs.size()));

            // Pack DNA for new genome
            const size_t packedBytes = (g.totalSequenceLength + 1) / 2;
            g.dnaPacked.assign(packedBytes, 0);
            g.dnaLoaded = true;
            g.dnaDirty = true;

            // Extract clean bases per sequence and pack in parallel across sequences (v8-W3b).
            // Interior whole bytes are written concurrently; the <= 2 odd-boundary nibbles per sequence (which may
            // share a byte with a neighbouring sequence) are packed serially afterwards -> byte-identical dnaPacked.
            const size_t nSeqBlk = blkList.size();
            std::vector<char> seqFirstCast(nSeqBlk, 0);
            std::vector<char> edgeFirst(nSeqBlk, 0), edgeLast(nSeqBlk, 0);
            std::vector<uint8_t> hasFirst(nSeqBlk, 0), hasLast(nSeqBlk, 0);
            std::vector<std::string> errMsgs(nSeqBlk);
            const int packThreads = std::max(1, std::min(numThreads, static_cast<int>(nSeqBlk)));
#pragma omp parallel num_threads(packThreads) if (packThreads > 1)
            {
                std::string cleanBuf;
#pragma omp for schedule(dynamic, 1)
                for (size_t sIdx = 0; sIdx < nSeqBlk; ++sIdx) {
                    const C2hSeqBlock &blk = blocks[blkList[sIdx]];
                    const ChalSequence &seq = g.sequences[sIdx];
                    if (seq.length == 0) {
                        continue;
                    }
                    cleanBuf.clear();
                    cleanBuf.reserve(seq.length);
                    const char *fp = blk.faBodyStart;
                    const char *fend = blk.faBodyEnd;
                    while (fp < fend) {
                        if (static_cast<unsigned char>(*fp) > ' ') {
                            if (*fp == ';') {
                                while (fp < fend && *fp != '\n') {
                                    ++fp;
                                }
                                continue;
                            }
                            cleanBuf.push_back(*fp);
                        }
                        ++fp;
                    }
                    if (cleanBuf.size() != seq.length) {
                        errMsgs[sIdx] = "setString: input FASTA string of length " + std::to_string(cleanBuf.size()) +
                                        " differs from expected length " + std::to_string(seq.length) +
                                        " in sequence " + seq.name + " of genome " + g.name;
                        continue;
                    }
                    const size_t s0 = static_cast<size_t>(seq.startPos);
                    const size_t s1 = s0 + static_cast<size_t>(seq.length);
                    size_t lo = s0;
                    size_t hi = s1;
                    if (lo & 1u) {
                        edgeFirst[sIdx] = cleanBuf[0];
                        hasFirst[sIdx] = 1;
                        ++lo;
                    }
                    if ((hi & 1u) && hi > lo) {
                        edgeLast[sIdx] = cleanBuf[seq.length - 1];
                        hasLast[sIdx] = 1;
                        --hi;
                    }
                    char interiorCast = 0;
                    if (hi > lo) {
                        interiorCast = sanitizeAndPackDna(cleanBuf.data() + (lo - s0), hi - lo, g.dnaPacked.data(), lo);
                    }
                    /* First cast char in sequence order: leading edge base, interior, trailing edge base */
                    char fc = 0;
                    if (hasFirst[sIdx]) {
                        uint8_t tmp = 0;
                        fc = sanitizeAndPackDna(&edgeFirst[sIdx], 1, &tmp, 1);
                    }
                    if (fc == 0) fc = interiorCast;
                    if (fc == 0 && hasLast[sIdx]) {
                        uint8_t tmp = 0;
                        fc = sanitizeAndPackDna(&edgeLast[sIdx], 1, &tmp, 0);
                    }
                    seqFirstCast[sIdx] = fc;
                }
            }
            for (size_t sIdx = 0; sIdx < nSeqBlk; ++sIdx) {
                if (!errMsgs[sIdx].empty()) {
                    throw chal_exception(errMsgs[sIdx]);
                }
            }
            bool castWarned = false;
            for (size_t sIdx = 0; sIdx < nSeqBlk; ++sIdx) {
                const ChalSequence &seq = g.sequences[sIdx];
                if (seq.length == 0) {
                    continue;
                }
                const size_t s0 = static_cast<size_t>(seq.startPos);
                const size_t s1 = s0 + static_cast<size_t>(seq.length);
                if (hasFirst[sIdx]) {
                    (void)sanitizeAndPackDna(&edgeFirst[sIdx], 1, g.dnaPacked.data(), s0);
                }
                if (hasLast[sIdx]) {
                    (void)sanitizeAndPackDna(&edgeLast[sIdx], 1, g.dnaPacked.data(), s1 - 1);
                }
                char badChar = seqFirstCast[sIdx];
                if (badChar != 0 && !castWarned) {
                    char repl = (badChar >= 'a' && badChar <= 'z') ? 'n' : 'N';
                    std::cerr << "cactus2hal warning: converting " << badChar << " to " << repl << " in sequence "
                              << seq.name << " in genome " << g.name << std::endl;
                    castWarned = true;
                }
            }
        } else {
            // Existing internal genome: load its existing TopSegments so parse info can be linked
            aln.loadGenomeTop(rg.genomeIdx, numThreads);

            // Map updated bottom segment counts by sequence name (matching CactusHalConverter lines 195-213
            // + Hdf5Genome::updateBottomDimensions lines 238-278)
            std::unordered_map<std::string, hal_size_t> botCounts;
            botCounts.reserve(blkList.size() * 2 + 1);
            for (size_t bIdx : blkList) {
                const C2hSeqBlock &blk = blocks[bIdx];
                if (blk.botSegs.size() > 0 || g.getSequence(blk.seqName) != nullptr) {
                    if (g.getSequence(blk.seqName) == nullptr) {
                        throw chal_exception("Cannot update sequence " + blk.seqName +
                                             " because it is not present in genome " + g.name);
                    }
                    botCounts[blk.seqName] = blk.botSegs.size();
                }
            }

            hal_index_t botCursor = 0;
            for (size_t neIdx : g.nonEmptySeqIdxs) {
                ChalSequence &seq = g.sequences[neIdx];
                seq.botSegStart = botCursor;
                auto bit = botCounts.find(seq.name);
                if (bit != botCounts.end()) {
                    seq.numBotSegs = bit->second;
                }
                botCursor += static_cast<hal_index_t>(seq.numBotSegs);
            }
            g.allocateBottomSegments(static_cast<hal_size_t>(botCursor),
                                     static_cast<uint32_t>(g.childGenomeIdxs.size()));
        }
    }

    // 5. Populate BottomSegments of subtree root & build fast Name -> bottomArrayIdx lookup
    double tPh3 = chalNow();
    ChalGenome &rootGenome = aln.genomes[static_cast<size_t>(rootGIdx)];
    const uint32_t numRootChildren = rootGenome.botNumChildren;

    int64_t minBotName = std::numeric_limits<int64_t>::max();
    int64_t maxBotName = std::numeric_limits<int64_t>::min();
    size_t totalScannedBot = 0;

    if (auto it = eventBlockIdxs.find(rootName); it != eventBlockIdxs.end()) {
        for (size_t bIdx : it->second) {
            const C2hSeqBlock &blk = blocks[bIdx];
            if (!blk.isBottom) {
                continue;
            }
            const ChalSequence *seq = rootGenome.getSequence(blk.seqName);
            if (seq == nullptr) {
                continue;
            }
            for (const RawBotSeg &bs : blk.botSegs) {
                minBotName = std::min(minBotName, bs.name);
                maxBotName = std::max(maxBotName, bs.name);
                ++totalScannedBot;
            }
        }
    }

    bool useDenseNameMap = false;
    std::vector<hal_index_t> denseNameMap;
    FlatNameMap sparseNameMap;

    if (totalScannedBot > 0 && maxBotName >= minBotName) {
        uint64_t span = static_cast<uint64_t>(maxBotName) - static_cast<uint64_t>(minBotName);
        if (span <= 4ULL * totalScannedBot + 65536ULL) {
            useDenseNameMap = true;
            denseNameMap.assign(static_cast<size_t>(span) + 1, NULL_INDEX);
        }
    }
    if (!useDenseNameMap && totalScannedBot > 0) {
        sparseNameMap.init(totalScannedBot);
    }

    if (auto it = eventBlockIdxs.find(rootName); it != eventBlockIdxs.end()) {
        for (size_t bIdx : it->second) {
            const C2hSeqBlock &blk = blocks[bIdx];
            if (!blk.isBottom) {
                continue;
            }
            const ChalSequence *seq = rootGenome.getSequence(blk.seqName);
            if (seq == nullptr) {
                continue;
            }
            hal_index_t arrIdx = seq->botSegStart;
            for (const RawBotSeg &bs : blk.botSegs) {
                hal_index_t gStart = seq->startPos + bs.start;
                rootGenome.botStart[static_cast<size_t>(arrIdx)] = gStart;
                rootGenome.botStart[static_cast<size_t>(arrIdx) + 1] = gStart + static_cast<hal_index_t>(bs.length);
                rootGenome.botTopParse[static_cast<size_t>(arrIdx)] = NULL_INDEX;
                if (useDenseNameMap) {
                    size_t off = static_cast<size_t>(static_cast<uint64_t>(bs.name) - static_cast<uint64_t>(minBotName));
                    if (denseNameMap[off] == NULL_INDEX) {
                        denseNameMap[off] = arrIdx;
                    }
                } else {
                    sparseNameMap.insert(bs.name, arrIdx);
                }
                ++arrIdx;
            }
        }
    }

    auto lookupParentBotIdx = [&](int64_t name) -> hal_index_t {
        if (useDenseNameMap) {
            if (name < minBotName || name > maxBotName) {
                return NULL_INDEX;
            }
            return denseNameMap[static_cast<size_t>(static_cast<uint64_t>(name) - static_cast<uint64_t>(minBotName))];
        }
        return (totalScannedBot > 0) ? sparseNameMap.find(name) : NULL_INDEX;
    };

    // 6. Populate TopSegments of each active child genome in parallel across children!
    double tPh4 = chalNow();
    const size_t nChildren = rootGenome.childGenomeIdxs.size();
    int childThreads = std::max(1, std::min(numThreads, static_cast<int>(nChildren)));
    bool childFailed = false;
    std::string childErrMsg;

#pragma omp parallel for num_threads(childThreads) schedule(dynamic, 1) if (childThreads > 1)
    for (size_t cSlot = 0; cSlot < nChildren; ++cSlot) {
        int32_t cGIdx = rootGenome.childGenomeIdxs[cSlot];
        ChalGenome &childG = aln.genomes[static_cast<size_t>(cGIdx)];
        if (ogSet.find(childG.name) != ogSet.end()) {
            continue;
        }
        auto bit = eventBlockIdxs.find(childG.name);
        if (bit == eventBlockIdxs.end()) {
            continue;
        }

        // Flat array tracking last paralog TopSegment index per parent BottomSegment (replaces std::map _dupCache)
        std::vector<hal_index_t> lastDupForParent(rootGenome.numBotSegs, NULL_INDEX);

        for (size_t bIdx : bit->second) {
            const C2hSeqBlock &blk = blocks[bIdx];
            if (blk.isBottom) {
                continue;
            }
            const ChalSequence *seq = childG.getSequence(blk.seqName);
            if (seq == nullptr) {
                continue;
            }
            hal_index_t tArr = seq->topSegStart;
            for (const RawTopSeg &ts : blk.topSegs) {
                hal_index_t gStart = seq->startPos + ts.start;
                childG.topStart[static_cast<size_t>(tArr)] = gStart;
                childG.topStart[static_cast<size_t>(tArr) + 1] = gStart + static_cast<hal_index_t>(ts.length);
                childG.topParentRev[static_cast<size_t>(tArr)] = ts.reversed;
                childG.topParent[static_cast<size_t>(tArr)] = NULL_INDEX;
                childG.topBottomParse[static_cast<size_t>(tArr)] = NULL_INDEX;
                childG.topNextParalogy[static_cast<size_t>(tArr)] = NULL_INDEX;

                if (ts.hasParent) {
                    hal_index_t pBotIdx = lookupParentBotIdx(ts.parentName);
                    if (pBotIdx == NULL_INDEX) {
#pragma omp critical
                        {
                            childFailed = true;
                            childErrMsg = "Fatal error adding a top segment with parent " +
                                          std::to_string(ts.parentName) + ": no bottom segment scanned.";
                        }
                        break;
                    }
                    childG.topParent[static_cast<size_t>(tArr)] = pBotIdx;

                    size_t botChildOff = static_cast<size_t>(pBotIdx) * numRootChildren + cSlot;
                    hal_index_t curChildIdx = rootGenome.botChildIdx[botChildOff];
                    if (curChildIdx == NULL_INDEX) {
                        rootGenome.botChildIdx[botChildOff] = tArr;
                        rootGenome.botChildRev[botChildOff] = ts.reversed;
                        lastDupForParent[static_cast<size_t>(pBotIdx)] = tArr;
                    } else {
                        // Circular paralogy list in exact increasing arrayIndex order
                        hal_index_t prevIdx = lastDupForParent[static_cast<size_t>(pBotIdx)];
                        childG.topNextParalogy[static_cast<size_t>(prevIdx)] = tArr;
                        childG.topNextParalogy[static_cast<size_t>(tArr)] = curChildIdx;
                        lastDupForParent[static_cast<size_t>(pBotIdx)] = tArr;
                    }
                }
                ++tArr;
            }
            if (childFailed) {
                break;
            }
        }

        if (!childFailed && childG.numBotSegs > 0) {
            aln.loadGenomeBot(cGIdx, 1);
            updateGenomeParseInfo(childG, 1);
        }
    }

    if (childFailed) {
        throw chal_exception(childErrMsg);
    }

    // 7. Update parse info on subtree root (if it has both TopSegments and BottomSegments)
    double tPh5 = chalNow();
    if (rootGenome.numTopSegs > 0 && rootGenome.numBotSegs > 0) {
        updateGenomeParseInfo(rootGenome, numThreads);
    }
    if (kChalTiming) {
        double tPh6 = chalNow();
        std::fprintf(stderr,
                     "[M::rc_chal_append] {\"root\":\"%s\",\"c2h_bytes\":%zu,\"fa_bytes\":%zu,\"parse_c2h_s\":%.3f,"
                     "\"bookmark_fa_s\":%.3f,\"pack_dna_s\":%.3f,\"bottom_s\":%.3f,\"top_children_s\":%.3f,\"root_parse_s\":%.3f}\n",
                     rootName.c_str(), c2hMap.size, faMap.size, tPh1 - tPh0, tPh2 - tPh1, tPh3 - tPh2, tPh4 - tPh3,
                     tPh5 - tPh4, tPh6 - tPh5);
    }
}

// ============================================================================
// appendHalSubtree (100% exact replacement for hal/modify/halAppendSubtree.cpp)
// ============================================================================
namespace {

void copyFullGenomeArrays(const ChalGenome &src, ChalGenome &dst) {
    dst.totalSequenceLength = src.totalSequenceLength;
    dst.sequences = src.sequences;
    dst.rebuildSequenceIndex();
    dst.metaData = src.metaData;

    dst.dnaPacked = src.dnaPacked;
    dst.dnaLoaded = true;
    dst.dnaDirty = true;

    dst.numTopSegs = src.numTopSegs;
    dst.topStart = src.topStart;
    dst.topBottomParse = src.topBottomParse;
    dst.topNextParalogy = src.topNextParalogy;
    dst.topParent = src.topParent;
    dst.topParentRev = src.topParentRev;
    dst.topLoaded = true;
    dst.topDirty = true;

    dst.numBotSegs = src.numBotSegs;
    dst.botNumChildren = src.botNumChildren;
    dst.botStart = src.botStart;
    dst.botTopParse = src.botTopParse;
    dst.botChildIdx = src.botChildIdx;
    dst.botChildRev = src.botChildRev;
    dst.botLoaded = true;
    dst.botDirty = true;
}

void copyTopFromSrc(const ChalGenome &src, ChalGenome &dst) {
    // Update sequence top dimensions
    std::unordered_map<std::string, std::pair<hal_index_t, hal_size_t>> topMap;
    for (const ChalSequence &s : src.sequences) {
        topMap[s.name] = {s.topSegStart, s.numTopSegs};
    }
    for (ChalSequence &d : dst.sequences) {
        auto it = topMap.find(d.name);
        if (it != topMap.end()) {
            d.topSegStart = it->second.first;
            d.numTopSegs = it->second.second;
        }
    }
    dst.numTopSegs = src.numTopSegs;
    dst.topStart = src.topStart;
    dst.topBottomParse = src.topBottomParse;
    dst.topNextParalogy = src.topNextParalogy;
    dst.topParent = src.topParent;
    dst.topParentRev = src.topParentRev;
    dst.topLoaded = true;
    dst.topDirty = true;
}

void copyBottomFromSrc(const ChalAlignment &srcAln, const ChalGenome &src,
                       const ChalAlignment &dstAln, ChalGenome &dst) {
    // Update sequence bottom dimensions
    std::unordered_map<std::string, std::pair<hal_index_t, hal_size_t>> botMap;
    for (const ChalSequence &s : src.sequences) {
        botMap[s.name] = {s.botSegStart, s.numBotSegs};
    }
    for (ChalSequence &d : dst.sequences) {
        auto it = botMap.find(d.name);
        if (it != botMap.end()) {
            d.botSegStart = it->second.first;
            d.numBotSegs = it->second.second;
        }
    }

    uint32_t dstChildren = static_cast<uint32_t>(dst.childGenomeIdxs.size());
    dst.allocateBottomSegments(src.numBotSegs, dstChildren);
    if (src.numBotSegs == 0) {
        return;
    }
    dst.botStart = src.botStart;
    dst.botTopParse = src.botTopParse;

    // Map child slots by child genome name (matching HAL Genome::copyBottomSegments!)
    for (uint32_t sc = 0; sc < src.botNumChildren; ++sc) {
        const std::string &cName = srcAln.genomes[static_cast<size_t>(src.childGenomeIdxs[sc])].name;
        int32_t dstCIdx = dstAln.getGenomeIdx(cName);
        if (dstCIdx < 0) {
            continue;
        }
        int32_t dc = dst.getChildSlot(dstCIdx);
        if (dc < 0) {
            continue;
        }
        for (hal_size_t b = 0; b < src.numBotSegs; ++b) {
            dst.setBotChild(static_cast<hal_index_t>(b), static_cast<uint32_t>(dc),
                            src.botChildIndex(static_cast<hal_index_t>(b), sc),
                            src.botChildReversed(static_cast<hal_index_t>(b), sc));
        }
    }
}

void addSubtreeRec(ChalAlignment &mainAln, ChalAlignment &appendAln, const std::string &currNode, int numThreads) {
    int32_t appCurrIdx = appendAln.getGenomeIdx(currNode);
    if (appCurrIdx < 0) {
        throw chal_exception("Node " + currNode + " not found in append alignment");
    }
    const std::vector<int32_t> appChildren = appendAln.genomes[static_cast<size_t>(appCurrIdx)].childGenomeIdxs;
    for (int32_t appChildIdx : appChildren) {
        const ChalGenome &appChild = appendAln.genomes[static_cast<size_t>(appChildIdx)];
        if (mainAln.getGenomeIdx(appChild.name) >= 0) {
            continue;
        }
        appendAln.loadGenomeDna(appChildIdx, numThreads);
        appendAln.loadGenomeTop(appChildIdx, numThreads);
        appendAln.loadGenomeBot(appChildIdx, numThreads);

        int32_t mainChildIdx = mainAln.addLeafGenome(appChild.name, currNode, appChild.branchLength);
        copyFullGenomeArrays(appendAln.genomes[static_cast<size_t>(appChildIdx)],
                             mainAln.genomes[static_cast<size_t>(mainChildIdx)]);
        addSubtreeRec(mainAln, appendAln, appChild.name, numThreads);
    }

    int32_t mainCurrIdx = mainAln.getGenomeIdx(currNode);
    mainAln.loadGenomeTop(mainCurrIdx, numThreads);
    appendAln.loadGenomeBot(appCurrIdx, numThreads);

    ChalGenome &outG = mainAln.genomes[static_cast<size_t>(mainCurrIdx)];
    const ChalGenome &inG = appendAln.genomes[static_cast<size_t>(appCurrIdx)];
    copyBottomFromSrc(appendAln, inG, mainAln, outG);
    if (outG.parentGenomeIdx >= 0 && !outG.childGenomeIdxs.empty()) {
        updateGenomeParseInfo(outG, numThreads);
    }
}

} // namespace

void appendHalSubtree(ChalAlignment &mainAln,
                      ChalAlignment &appendAln,
                      ChalAlignment *bridgeAln,
                      const std::string &parentName,
                      const std::string &rootName,
                      double branchLength,
                      bool merge,
                      bool noMarkAncestors,
                      int numThreads) {
    ChalAlignment *bridge = merge ? &appendAln : bridgeAln;
    if (!merge) {
        if (bridge == nullptr) {
            throw chal_exception("need a bridge alignment if not merging nodes");
        }
        int32_t appRootIdx = appendAln.getGenomeIdx(rootName);
        if (appRootIdx < 0) {
            throw chal_exception("Root node " + rootName + " not found in append alignment");
        }
        appendAln.loadGenomeDna(appRootIdx, numThreads);
        appendAln.loadGenomeTop(appRootIdx, numThreads);
        appendAln.loadGenomeBot(appRootIdx, numThreads);
        int32_t mainRootIdx = mainAln.addLeafGenome(rootName, parentName, branchLength);
        copyFullGenomeArrays(appendAln.genomes[static_cast<size_t>(appRootIdx)],
                             mainAln.genomes[static_cast<size_t>(mainRootIdx)]);
    } else {
        if (parentName != rootName) {
            throw chal_exception("parent name must be equal to root name if --merge option is given");
        }
    }

    addSubtreeRec(mainAln, appendAln, rootName, numThreads);

    int32_t mainParentIdx = mainAln.getGenomeIdx(parentName);
    int32_t bridgeParentIdx = bridge->getGenomeIdx(parentName);
    if (mainParentIdx < 0 || bridgeParentIdx < 0) {
        throw chal_exception("Parent genome " + parentName + " not found during bridge stitch");
    }

    mainAln.loadGenomeTop(mainParentIdx, numThreads);
    bridge->loadGenomeBot(bridgeParentIdx, numThreads);

    ChalGenome &mainParent = mainAln.genomes[static_cast<size_t>(mainParentIdx)];
    const ChalGenome &bridgeParent = bridge->genomes[static_cast<size_t>(bridgeParentIdx)];
    copyBottomFromSrc(*bridge, bridgeParent, mainAln, mainParent);
    if (mainParent.parentGenomeIdx >= 0 && !mainParent.childGenomeIdxs.empty()) {
        updateGenomeParseInfo(mainParent, numThreads);
    }

    for (int32_t bcIdx : bridgeParent.childGenomeIdxs) {
        const std::string &cName = bridge->genomes[static_cast<size_t>(bcIdx)].name;
        int32_t mcIdx = mainAln.getGenomeIdx(cName);
        if (mcIdx < 0) {
            throw chal_exception("Child genome " + cName + " missing in main alignment");
        }
        bridge->loadGenomeTop(bcIdx, numThreads);
        mainAln.loadGenomeBot(mcIdx, numThreads);
        ChalGenome &mc = mainAln.genomes[static_cast<size_t>(mcIdx)];
        copyTopFromSrc(bridge->genomes[static_cast<size_t>(bcIdx)], mc);
        if (mc.parentGenomeIdx >= 0 && !mc.childGenomeIdxs.empty()) {
            updateGenomeParseInfo(mc, numThreads);
        }
    }

    if (!noMarkAncestors) {
        int32_t cur = mainAln.getGenomeIdx(rootName);
        while (cur >= 0) {
            int32_t p = mainAln.genomes[static_cast<size_t>(cur)].parentGenomeIdx;
            if (p < 0) {
                break;
            }
            mainAln.genomes[static_cast<size_t>(p)].metaData["needsUpdate"] = "true";
            cur = p;
        }
    }
}

} // namespace chal
