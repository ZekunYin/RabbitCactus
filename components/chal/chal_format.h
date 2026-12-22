#pragma once

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace chal {

using hal_index_t = int64_t;
using hal_size_t = uint64_t;
using hal_offset_t = uint64_t;

static constexpr hal_index_t NULL_INDEX = -1;
static constexpr char CHAL_MAGIC[8] = {'C', 'H', 'A', 'L', '0', '0', '0', '1'};
static constexpr uint32_t CHAL_VERSION = 1;
static constexpr char CHAL_MANIFEST_TOC_MAGIC[8] = {'C', 'H', 'M', 'F', 'T', '0', '0', '1'};
static constexpr uint32_t CHAL_MANIFEST_TOC_VERSION = 1;
static constexpr const char *HAL_COMPAT_VERSION = "2.2";

// ZSTD parallel block size (4 MiB uncompressed per independent block)
static constexpr size_t CHAL_ZSTD_BLOCK_SIZE = 4ULL * 1024ULL * 1024ULL;

class chal_exception : public std::runtime_error {
  public:
    explicit chal_exception(const std::string &msg) : std::runtime_error(msg) {}
};

// Exact 4-bit HAL DNA nibble tables (matching halCommon.cpp bit-for-bit)
extern const uint8_t kDnaPackMap[256];
extern const char kDnaUnpackMap[16];
extern const uint8_t kRevCompAscii[256];

inline char dnaUnpackBase(const uint8_t *packed, hal_index_t index) {
    uint8_t b = packed[static_cast<size_t>(index) >> 1];
    uint8_t code = (index & 1) ? (b & 0x0F) : (b >> 4);
    return kDnaUnpackMap[code];
}

inline void dnaPackBase(uint8_t *packed, hal_index_t index, char c) {
    uint8_t code = kDnaPackMap[static_cast<uint8_t>(c)];
    size_t byteIdx = static_cast<size_t>(index) >> 1;
    if (index & 1) {
        packed[byteIdx] = static_cast<uint8_t>((packed[byteIdx] & 0xF0) | code);
    } else {
        packed[byteIdx] = static_cast<uint8_t>((packed[byteIdx] & 0x0F) | (code << 4));
    }
}

// Cast IUPAC ambiguity codes identically to CactusHalConverter::setGenomeSequenceStrings
// Returns first offending char if any cast occurred (0 otherwise), for optional warning.
char sanitizeAndPackDna(const char *src, size_t len, uint8_t *dstPacked, size_t dstStartBase);

// Bulk unpack [start, start + length) from 4-bit packed DNA into ASCII buffer out[0..length-1]
void unpackDnaSlice(const uint8_t *packed, hal_index_t start, hal_size_t length, char *out);

// Bulk unpack and reverse-complement [start, start + length) into out[0..length-1]
// i.e., out[0] = revcomp(base at start + length - 1), ..., out[length - 1] = revcomp(base at start)
void unpackDnaSliceRevComp(const uint8_t *packed, hal_index_t start, hal_size_t length, char *out);

// Unpack entire genome DNA in parallel via OpenMP
void unpackFullGenomeDna(const uint8_t *packed, hal_size_t totalLen, std::vector<char> &outAscii, int numThreads);

struct BlobLoc {
    uint64_t offset = 0;
    uint64_t compSize = 0;
    uint64_t rawSize = 0;
};

struct ChalSequence {
    std::string name;
    hal_index_t startPos = 0;
    hal_size_t length = 0;
    hal_index_t topSegStart = 0;
    hal_size_t numTopSegs = 0;
    hal_index_t botSegStart = 0;
    hal_size_t numBotSegs = 0;
    int32_t genomeIdx = -1;
    hal_index_t seqIdxInGenome = 0;
};

struct ChalGenome {
    std::string name;
    int32_t genomeIdx = -1;
    int32_t parentGenomeIdx = -1;
    double branchLength = std::numeric_limits<double>::infinity();
    std::vector<int32_t> childGenomeIdxs;

    hal_size_t totalSequenceLength = 0;
    std::vector<ChalSequence> sequences;
    std::unordered_map<std::string, size_t> seqNameMap;
    // Sorted end positions (startPos + length) of non-zero-length sequences + index into sequences[]
    std::vector<hal_index_t> nonEmptySeqEnds;
    std::vector<size_t> nonEmptySeqIdxs;

    std::map<std::string, std::string> metaData;

    // On-disk payload locations (optional per-aspect shard paths when opened from --shardSubtrees directory)
    BlobLoc dnaBlob;
    BlobLoc topBlob;
    BlobLoc botBlob;
    std::string dnaShardPath;
    std::string topShardPath;
    std::string botShardPath;

    // Loaded flags & dirty flags (for fast incremental append without rewriting untouched genomes)
    bool dnaLoaded = false;
    bool topLoaded = false;
    bool botLoaded = false;
    bool needsParseCrossLink = false;
    bool dnaDirty = false;
    bool topDirty = false;
    bool botDirty = false;

    // Packed 4-bit DNA: size = (totalSequenceLength + 1) / 2
    std::vector<uint8_t> dnaPacked;
    // Optional cached unpacked ASCII DNA for ultra-fast MAF/FASTA export
    std::vector<char> dnaAscii;

    // TopSegments SoA (numTop = sum of seq.numTopSegs)
    // topStart has size numTop + 1 (topStart[numTop] = totalSequenceLength) when numTop > 0 (or empty if 0)
    hal_size_t numTopSegs = 0;
    std::vector<hal_index_t> topStart;
    std::vector<hal_index_t> topBottomParse;
    std::vector<hal_index_t> topNextParalogy;
    std::vector<hal_index_t> topParent;
    std::vector<uint8_t> topParentRev;

    // BottomSegments SoA (numBot = sum of seq.numBotSegs, numChildren = botNumChildren)
    // botStart has size numBot + 1 (botStart[numBot] = totalSequenceLength) when numBot > 0 (or empty if 0)
    hal_size_t numBotSegs = 0;
    uint32_t botNumChildren = 0;
    std::vector<hal_index_t> botStart;
    std::vector<hal_index_t> botTopParse;
    std::vector<hal_index_t> botChildIdx; // size = numBot * botNumChildren
    std::vector<uint8_t> botChildRev;     // size = numBot * botNumChildren

    void rebuildSequenceIndex() {
        seqNameMap.clear();
        seqNameMap.reserve(sequences.size() * 2 + 1);
        nonEmptySeqEnds.clear();
        nonEmptySeqIdxs.clear();
        nonEmptySeqEnds.reserve(sequences.size());
        nonEmptySeqIdxs.reserve(sequences.size());
        for (size_t i = 0; i < sequences.size(); ++i) {
            sequences[i].genomeIdx = genomeIdx;
            sequences[i].seqIdxInGenome = static_cast<hal_index_t>(i);
            seqNameMap[sequences[i].name] = i;
            if (sequences[i].length > 0) {
                nonEmptySeqEnds.push_back(sequences[i].startPos + static_cast<hal_index_t>(sequences[i].length));
                nonEmptySeqIdxs.push_back(i);
            }
        }
    }

    const ChalSequence *getSequence(const std::string &seqName) const {
        auto it = seqNameMap.find(seqName);
        return (it == seqNameMap.end()) ? nullptr : &sequences[it->second];
    }

    ChalSequence *getSequenceMutable(const std::string &seqName) {
        auto it = seqNameMap.find(seqName);
        return (it == seqNameMap.end()) ? nullptr : &sequences[it->second];
    }

    const ChalSequence *getSequenceBySite(hal_index_t pos) const {
        auto it = std::upper_bound(nonEmptySeqEnds.begin(), nonEmptySeqEnds.end(), pos);
        if (it == nonEmptySeqEnds.end()) {
            return nullptr;
        }
        size_t idx = nonEmptySeqIdxs[static_cast<size_t>(it - nonEmptySeqEnds.begin())];
        const ChalSequence &seq = sequences[idx];
        if (pos < seq.startPos || pos >= seq.startPos + static_cast<hal_index_t>(seq.length)) {
            return nullptr;
        }
        return &seq;
    }

    inline hal_size_t topLength(hal_index_t t) const {
        return static_cast<hal_size_t>(topStart[static_cast<size_t>(t) + 1] - topStart[static_cast<size_t>(t)]);
    }

    inline hal_size_t botLength(hal_index_t b) const {
        return static_cast<hal_size_t>(botStart[static_cast<size_t>(b) + 1] - botStart[static_cast<size_t>(b)]);
    }

    inline hal_index_t findTopSegAtSite(hal_index_t pos) const {
        // Binary search in topStart[0..numTopSegs]
        auto it = std::upper_bound(topStart.begin(), topStart.begin() + static_cast<ptrdiff_t>(numTopSegs), pos);
        assert(it != topStart.begin());
        hal_index_t idx = static_cast<hal_index_t>((it - topStart.begin()) - 1);
        return idx;
    }

    inline hal_index_t findBotSegAtSite(hal_index_t pos) const {
        auto it = std::upper_bound(botStart.begin(), botStart.begin() + static_cast<ptrdiff_t>(numBotSegs), pos);
        assert(it != botStart.begin());
        hal_index_t idx = static_cast<hal_index_t>((it - botStart.begin()) - 1);
        return idx;
    }

    inline hal_index_t botChildIndex(hal_index_t b, uint32_t c) const {
        return botChildIdx[static_cast<size_t>(b) * botNumChildren + c];
    }

    inline bool botChildReversed(hal_index_t b, uint32_t c) const {
        return botChildRev[static_cast<size_t>(b) * botNumChildren + c] != 0;
    }

    inline void setBotChild(hal_index_t b, uint32_t c, hal_index_t val, bool rev) {
        size_t off = static_cast<size_t>(b) * botNumChildren + c;
        botChildIdx[off] = val;
        botChildRev[off] = rev ? 1 : 0;
    }

    int32_t getChildSlot(int32_t childGenomeId) const {
        for (size_t i = 0; i < childGenomeIdxs.size(); ++i) {
            if (childGenomeIdxs[i] == childGenomeId) {
                return static_cast<int32_t>(i);
            }
        }
        return -1;
    }

    void allocateTopSegments(hal_size_t n) {
        numTopSegs = n;
        if (n > 0) {
            topStart.assign(n + 1, 0);
            topStart[n] = static_cast<hal_index_t>(totalSequenceLength);
            topBottomParse.assign(n, NULL_INDEX);
            topNextParalogy.assign(n, NULL_INDEX);
            topParent.assign(n, NULL_INDEX);
            topParentRev.assign(n, 0);
        } else {
            topStart.clear();
            topBottomParse.clear();
            topNextParalogy.clear();
            topParent.clear();
            topParentRev.clear();
        }
        topLoaded = true;
        topDirty = true;
    }

    void allocateBottomSegments(hal_size_t n, uint32_t numChildren) {
        numBotSegs = n;
        botNumChildren = numChildren;
        if (n > 0) {
            botStart.assign(n + 1, 0);
            botStart[n] = static_cast<hal_index_t>(totalSequenceLength);
            botTopParse.assign(n, NULL_INDEX);
            botChildIdx.assign(n * numChildren, NULL_INDEX);
            botChildRev.assign(n * numChildren, 0);
        } else {
            botStart.clear();
            botTopParse.clear();
            botChildIdx.clear();
            botChildRev.clear();
        }
        botLoaded = true;
        botDirty = true;
    }
};

// Parsed Newick AST node
struct NewickNode {
    std::string label;
    double branchLength = std::numeric_limits<double>::infinity();
    std::vector<std::unique_ptr<NewickNode>> children;
};

std::unique_ptr<NewickNode> parseNewick(const std::string &newickStr);

struct ShardFdPool;

struct ChalAlignment {
    std::string filePath;
    bool isSharded = false;
    int32_t rootGenomeIdx = -1;
    std::vector<ChalGenome> genomes;
    std::unordered_map<std::string, int32_t> genomeNameMap;
    std::map<std::string, std::string> metaData;
    uint64_t existingTocOffset = 0; // used when appending in-place
    std::shared_ptr<ShardFdPool> fdPool; // Phase 2.2: bounded LRU open-fd pool (<512 fds) for sharded B10K reads

    int32_t getGenomeIdx(const std::string &name) const {
        auto it = genomeNameMap.find(name);
        return (it == genomeNameMap.end()) ? -1 : it->second;
    }

    const ChalGenome *openGenome(const std::string &name) const {
        int32_t idx = getGenomeIdx(name);
        return idx < 0 ? nullptr : &genomes[static_cast<size_t>(idx)];
    }

    ChalGenome *openGenomeMutable(const std::string &name) {
        int32_t idx = getGenomeIdx(name);
        return idx < 0 ? nullptr : &genomes[static_cast<size_t>(idx)];
    }

    int32_t addRootGenome(const std::string &name, double branchLength = std::numeric_limits<double>::infinity());
    int32_t addLeafGenome(const std::string &name, const std::string &parentName, double branchLength);

    std::string getNewickTree() const;
    std::vector<int32_t> getLeafGenomesBelow(int32_t rootIdx) const;
    int32_t getLowestCommonAncestor(const std::vector<int32_t> &inputGenomes) const;
    std::vector<uint8_t> getSpanningTreeMask(const std::vector<int32_t> &inputGenomes) const;

    // Lazy array loaders (thread-safe when called prior to parallel traversal)
    void loadGenomeDna(int32_t gIdx, int numThreads = 1);
    void loadGenomeTop(int32_t gIdx, int numThreads = 1);
    void loadGenomeBot(int32_t gIdx, int numThreads = 1);
    void loadAllArrays(int numThreads = 1);

    // Save: if updateInPlace is true and file already exists as CHAL0001, appends only dirty blobs at existingTocOffset!
    void save(const std::string &outPath, bool updateInPlace, int numThreads = 1, int zstdLevel = 3);
    static ChalAlignment open(const std::string &inPath, bool loadAll = false, int numThreads = 1);

    // P1 Distributed Zero-Re-Parse Monolithic CHAL Assembly (100% bit-identical to sequential append + save!)
    void buildCompressedTopAndBotBlobs(int32_t gIdx,
                                       int numThreads,
                                       int zstdLevel,
                                       std::vector<uint8_t> &outTopComp,
                                       uint64_t &outTopRawSize,
                                       std::vector<uint8_t> &outBotComp,
                                       uint64_t &outBotRawSize);
    static void copyBlobRangeToFd(const std::string &srcPath,
                                  const BlobLoc &srcLoc,
                                  int dstFd,
                                  uint64_t dstOffset);
    static void writeBufferToFd(int dstFd, const uint8_t *data, size_t len, uint64_t dstOffset);
    void writeMonolithicTocAndHeader(const std::string &outPath,
                                     uint64_t tocOffset,
                                     int numThreads = 1,
                                     int zstdLevel = 3);

    // Phase 2.1: Unified compressed binary TOC (`manifest.toc.zst`) for 10,000-shard B10K archives
    // Eliminates 10,000,000 Lustre open() calls by letting Rank 0 read ONCE and MPI_Bcast raw bytes!
    static void buildShardedManifestToc(const std::string &manifestJsonPath, int numThreads = 1, int zstdLevel = 3);
    static bool resolveManifestTocPath(const std::string &inPath, std::string &outTocPath, std::string &outBaseDir);
    static ChalAlignment openFromManifestTocBytes(const std::string &baseDir,
                                                  const uint8_t *bytes,
                                                  size_t len,
                                                  bool loadAll = false,
                                                  int numThreads = 1);

    // Phase 2.2 diagnostics: total shard open() syscalls & peak simultaneous open fds in bounded LRU pool
    size_t shardFdTotalOpens() const;
    size_t shardFdPeakOpen() const;
};

// Cross-link topBottomParse and botTopParse on genome g in parallel (exact match to HAL updateParseInfo/fixParseInfo)
void updateGenomeParseInfo(ChalGenome &g, int numThreads = 1);

// File magic detection & fallback exec
enum class AlignmentFileFormat {
    MISSING,
    EMPTY,
    CHAL,
    HDF5_HAL,
    UNKNOWN
};

AlignmentFileFormat detectAlignmentFormat(const std::string &path);

// Execs fallback stock HAL binary (searching REAL_HAL_BIN_DIR first, then PATH skipping self directory)
[[noreturn]] void execStockHalTool(const char *toolName, int argc, char **argv);

// Default thread count helper (reads --threads, RABBIT_CHAL_THREADS, CACTUS_CHAL_THREADS, OMP_NUM_THREADS)
int resolveThreadCount(int requestedThreads = 0);

// Strip obsolete '""' convention used by HAL CLParser
inline std::string cleanHalOptString(const std::string &s) {
    if (s == "\"\"") {
        return "";
    }
    return s;
}

std::vector<std::string> splitChar(const std::string &s, char delim);

// Subtree importers (chal_c2h_builder.cpp)
void appendCactusSubtree(ChalAlignment &aln,
                         const std::string &c2hPath,
                         const std::string &faPath,
                         const std::string &newickPath,
                         const std::vector<std::string> &outgroups,
                         int numThreads = 1);

void appendHalSubtree(ChalAlignment &mainAln,
                      ChalAlignment &appendAln,
                      ChalAlignment *bridgeAln, // nullptr if merge == true
                      const std::string &parentName,
                      const std::string &rootName,
                      double branchLength,
                      bool merge,
                      bool noMarkAncestors,
                      int numThreads = 1);

} // namespace chal
