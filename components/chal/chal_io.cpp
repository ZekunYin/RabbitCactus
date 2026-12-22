#include "chal_format.h"

#include <cctype>
#include <cerrno>
#include <climits>
#include <deque>
#include <fcntl.h>
#include <fstream>
#include <list>
#include <mutex>
#include <omp.h>
#include <sys/stat.h>
#include <unistd.h>
#include <zstd.h>

namespace chal {

// Exact 4-bit HAL DNA nibble tables (matching halCommon.cpp)
const uint8_t kDnaPackMap[256] = {
    4, 4, 4, 4, 4,  4, 4, 4, 4, 4, 4,  4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,  4, 4,
    4, 4, 4, 4, 4,  4, 4, 4, 4, 4, 4,  4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 8, 4, 9, 4, 4, 4, 10, 4, 4,
    4, 4, 4, 4, 12, 4, 4, 4, 4, 4, 11, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 0, 4, 1, 4, 4, 4, 2, 4, 4, 4, 4, 4,  4, 4,
    4, 4, 4, 4, 4,  3, 4, 4, 4, 4, 4,  4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,  4, 4,
    4, 4, 4, 4, 4,  4, 4, 4, 4, 4, 4,  4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,  4, 4,
    4, 4, 4, 4, 4,  4, 4, 4, 4, 4, 4,  4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4,  4, 4,
    4, 4, 4, 4, 4,  4, 4, 4, 4, 4, 4,  4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4, 4};

const char kDnaUnpackMap[16] = {'a', 'c', 'g', 't', 'n', '\x00', '\x00', '\x00',
                                'A', 'C', 'G', 'T', 'N', '\x00', '\x00', '\x00'};

namespace {

struct DnaLookupInit {
    uint16_t unpackPair[256];
    char revComp[256];
    uint8_t iupacSanitize[256];
    uint8_t isIupacCast[256];

    DnaLookupInit() {
        for (int b = 0; b < 256; ++b) {
            char c0 = kDnaUnpackMap[(b >> 4) & 0x0F];
            char c1 = kDnaUnpackMap[b & 0x0F];
            // Little-endian: low byte at offset 0 (even index), high byte at offset 1 (odd index)
            unpackPair[b] = static_cast<uint16_t>(static_cast<uint8_t>(c0)) |
                            (static_cast<uint16_t>(static_cast<uint8_t>(c1)) << 8);
        }
        for (int c = 0; c < 256; ++c) {
            char rc = static_cast<char>(c);
            switch (rc) {
            case 'A': rc = 'T'; break;
            case 'a': rc = 't'; break;
            case 'C': rc = 'G'; break;
            case 'c': rc = 'g'; break;
            case 'G': rc = 'C'; break;
            case 'g': rc = 'c'; break;
            case 'T': rc = 'A'; break;
            case 't': rc = 'a'; break;
            default: break;
            }
            revComp[c] = rc;
            iupacSanitize[c] = kDnaPackMap[c];
            isIupacCast[c] = 0;
        }
        const char *lowerIupac = "kmryuswbdhv";
        for (const char *p = lowerIupac; *p; ++p) {
            uint8_t u = static_cast<uint8_t>(*p);
            iupacSanitize[u] = kDnaPackMap[static_cast<uint8_t>('n')];
            isIupacCast[u] = 1;
        }
        const char *upperIupac = "KMRYUSWBDHV";
        for (const char *p = upperIupac; *p; ++p) {
            uint8_t u = static_cast<uint8_t>(*p);
            iupacSanitize[u] = kDnaPackMap[static_cast<uint8_t>('N')];
            isIupacCast[u] = 1;
        }
    }
};

const DnaLookupInit gTables;

} // namespace

const uint16_t (&getDnaPairTable())[256] {
    return gTables.unpackPair;
}

const uint8_t kRevCompAscii[256] = {
    0,   1,   2,   3,   4,   5,   6,   7,   8,   9,   10,  11,  12,  13,  14,  15,  16,  17,  18,  19,  20,  21,  22,  23,
    24,  25,  26,  27,  28,  29,  30,  31,  32,  33,  34,  35,  36,  37,  38,  39,  40,  41,  42,  43,  44,  45,  46,  47,
    48,  49,  50,  51,  52,  53,  54,  55,  56,  57,  58,  59,  60,  61,  62,  63,  64,  'T', 66,  'G', 68,  69,  70,  'C',
    72,  73,  74,  75,  76,  77,  78,  79,  80,  81,  82,  83,  'A', 85,  86,  87,  88,  89,  90,  91,  92,  93,  94,  95,
    96,  't', 98,  'g', 100, 101, 102, 'c', 104, 105, 106, 107, 108, 109, 110, 111, 112, 113, 114, 115, 'a', 117, 118, 119,
    120, 121, 122, 123, 124, 125, 126, 127, 128, 129, 130, 131, 132, 133, 134, 135, 136, 137, 138, 139, 140, 141, 142, 143,
    144, 145, 146, 147, 148, 149, 150, 151, 152, 153, 154, 155, 156, 157, 158, 159, 160, 161, 162, 163, 164, 165, 166, 167,
    168, 169, 170, 171, 172, 173, 174, 175, 176, 177, 178, 179, 180, 181, 182, 183, 184, 185, 186, 187, 188, 189, 190, 191,
    192, 193, 194, 195, 196, 197, 198, 199, 200, 201, 202, 203, 204, 205, 206, 207, 208, 209, 210, 211, 212, 213, 214, 215,
    216, 217, 218, 219, 220, 221, 222, 223, 224, 225, 226, 227, 228, 229, 230, 231, 232, 233, 234, 235, 236, 237, 238, 239,
    240, 241, 242, 243, 244, 245, 246, 247, 248, 249, 250, 251, 252, 253, 254, 255};

char sanitizeAndPackDna(const char *src, size_t len, uint8_t *dstPacked, size_t dstStartBase) {
    char firstCast = 0;
    size_t i = 0;
    size_t dstIdx = dstStartBase;

    // Handle leading odd offset
    if ((dstIdx & 1) && i < len) {
        uint8_t ch = static_cast<uint8_t>(src[i]);
        if (!firstCast && gTables.isIupacCast[ch]) {
            firstCast = static_cast<char>(ch);
        }
        uint8_t code = gTables.iupacSanitize[ch];
        dstPacked[dstIdx >> 1] = static_cast<uint8_t>((dstPacked[dstIdx >> 1] & 0xF0) | code);
        ++i;
        ++dstIdx;
    }

    // Pack pairs of bases directly into bytes
    uint8_t *outByte = dstPacked + (dstIdx >> 1);
    while (i + 1 < len) {
        uint8_t ch0 = static_cast<uint8_t>(src[i]);
        uint8_t ch1 = static_cast<uint8_t>(src[i + 1]);
        if (__builtin_expect((gTables.isIupacCast[ch0] | gTables.isIupacCast[ch1]) != 0, 0)) {
            if (!firstCast) {
                firstCast = gTables.isIupacCast[ch0] ? static_cast<char>(ch0) : static_cast<char>(ch1);
            }
        }
        *outByte++ = static_cast<uint8_t>((gTables.iupacSanitize[ch0] << 4) | gTables.iupacSanitize[ch1]);
        i += 2;
        dstIdx += 2;
    }

    // Trailing odd base
    if (i < len) {
        uint8_t ch = static_cast<uint8_t>(src[i]);
        if (!firstCast && gTables.isIupacCast[ch]) {
            firstCast = static_cast<char>(ch);
        }
        uint8_t code = gTables.iupacSanitize[ch];
        dstPacked[dstIdx >> 1] = static_cast<uint8_t>((dstPacked[dstIdx >> 1] & 0x0F) | (code << 4));
    }
    return firstCast;
}

void unpackDnaSlice(const uint8_t *packed, hal_index_t start, hal_size_t length, char *out) {
    if (length == 0) {
        return;
    }
    const uint16_t *pairTab = gTables.unpackPair;
    size_t pos = static_cast<size_t>(start);
    size_t rem = static_cast<size_t>(length);
    if (pos & 1) {
        *out++ = dnaUnpackBase(packed, static_cast<hal_index_t>(pos));
        ++pos;
        --rem;
    }
    const uint8_t *src = packed + (pos >> 1);
    while (rem >= 2) {
        uint16_t two = pairTab[*src++];
        std::memcpy(out, &two, 2);
        out += 2;
        pos += 2;
        rem -= 2;
    }
    if (rem == 1) {
        *out = kDnaUnpackMap[(*src >> 4) & 0x0F];
    }
}

void unpackDnaSliceRevComp(const uint8_t *packed, hal_index_t start, hal_size_t length, char *out) {
    if (length == 0) {
        return;
    }
    // Unpack forward then reverse-complement in-place or backwards directly
    hal_index_t cur = start + static_cast<hal_index_t>(length) - 1;
    size_t rem = static_cast<size_t>(length);
    // Step 1 base if cur is even (so cur becomes odd, meaning [cur-1, cur] share one byte!)
    if ((cur & 1) == 0) {
        *out++ = static_cast<char>(kRevCompAscii[static_cast<uint8_t>(dnaUnpackBase(packed, cur))]);
        --cur;
        --rem;
    }
    while (rem >= 2) {
        uint8_t b = packed[static_cast<size_t>(cur) >> 1];
        // cur is odd (low nibble), cur-1 is even (high nibble)
        char c_hi = kDnaUnpackMap[b & 0x0F];
        char c_lo = kDnaUnpackMap[(b >> 4) & 0x0F];
        out[0] = static_cast<char>(kRevCompAscii[static_cast<uint8_t>(c_hi)]);
        out[1] = static_cast<char>(kRevCompAscii[static_cast<uint8_t>(c_lo)]);
        out += 2;
        cur -= 2;
        rem -= 2;
    }
    if (rem == 1) {
        *out = static_cast<char>(kRevCompAscii[static_cast<uint8_t>(dnaUnpackBase(packed, cur))]);
    }
}

void unpackFullGenomeDna(const uint8_t *packed, hal_size_t totalLen, std::vector<char> &outAscii, int numThreads) {
    outAscii.resize(totalLen);
    if (totalLen == 0) {
        return;
    }
    const size_t chunkBases = 1ULL << 20; // 1 MiB aligned to even boundary
    const size_t nChunks = (totalLen + chunkBases - 1) / chunkBases;
    int threads = std::max(1, std::min(numThreads, static_cast<int>(nChunks)));
#pragma omp parallel for num_threads(threads) schedule(static) if (threads > 1)
    for (size_t c = 0; c < nChunks; ++c) {
        size_t s = c * chunkBases;
        size_t l = std::min(chunkBases, static_cast<size_t>(totalLen) - s);
        unpackDnaSlice(packed, static_cast<hal_index_t>(s), l, outAscii.data() + s);
    }
}

// ============================================================================
// Newick Parser & Formatter (100% compatible with sonLib stTree Newick I/O)
// ============================================================================
namespace {

class NewickParser {
  public:
    explicit NewickParser(const std::string &s) : _s(s), _pos(0) {}

    std::unique_ptr<NewickNode> parseTree() {
        skipWs();
        auto root = parseSubtree();
        skipWs();
        if (_pos >= _s.size() || _s[_pos] != ';') {
            throw chal_exception("Invalid Newick string: missing terminating ';'");
        }
        return root;
    }

  private:
    const std::string &_s;
    size_t _pos;

    void skipWs() {
        while (_pos < _s.size() && std::isspace(static_cast<unsigned char>(_s[_pos]))) {
            ++_pos;
        }
    }

    std::string parseLabel() {
        skipWs();
        if (_pos < _s.size() && (_s[_pos] == '\'' || _s[_pos] == '"')) {
            char quote = _s[_pos++];
            std::string out;
            while (_pos < _s.size() && _s[_pos] != quote) {
                out.push_back(_s[_pos++]);
            }
            if (_pos < _s.size() && _s[_pos] == quote) {
                ++_pos;
            }
            return out;
        }
        size_t start = _pos;
        while (_pos < _s.size()) {
            char c = _s[_pos];
            if (c == '(' || c == ')' || c == ',' || c == ':' || c == ';' ||
                std::isspace(static_cast<unsigned char>(c))) {
                break;
            }
            ++_pos;
        }
        return _s.substr(start, _pos - start);
    }

    std::unique_ptr<NewickNode> parseSubtree() {
        auto node = std::make_unique<NewickNode>();
        skipWs();
        if (_pos < _s.size() && _s[_pos] == '(') {
            ++_pos; // '('
            while (true) {
                node->children.push_back(parseSubtree());
                skipWs();
                if (_pos < _s.size() && _s[_pos] == ',') {
                    ++_pos;
                    continue;
                }
                break;
            }
            skipWs();
            if (_pos >= _s.size() || _s[_pos] != ')') {
                throw chal_exception("Invalid Newick string: expected ')'");
            }
            ++_pos; // ')'
        }
        node->label = parseLabel();
        skipWs();
        if (_pos < _s.size() && _s[_pos] == ':') {
            ++_pos;
            skipWs();
            const char *startPtr = _s.c_str() + _pos;
            char *endPtr = nullptr;
            double val = std::strtod(startPtr, &endPtr);
            if (endPtr == startPtr) {
                throw chal_exception("Invalid branch length in Newick string");
            }
            node->branchLength = val;
            _pos = static_cast<size_t>(endPtr - _s.c_str());
        }
        return node;
    }
};

void formatNewickRec(const ChalAlignment &aln, int32_t gIdx, bool isRoot, std::string &out) {
    const ChalGenome &g = aln.genomes[static_cast<size_t>(gIdx)];
    if (!g.childGenomeIdxs.empty()) {
        out.push_back('(');
        for (size_t i = 0; i < g.childGenomeIdxs.size(); ++i) {
            if (i > 0) {
                out.push_back(',');
            }
            formatNewickRec(aln, g.childGenomeIdxs[i], false, out);
        }
        out.push_back(')');
    }
    out.append(g.name);
    if (!isRoot && std::isfinite(g.branchLength)) {
        char buf[64];
        int n = std::snprintf(buf, sizeof(buf), ":%g", g.branchLength);
        if (n > 0) {
            out.append(buf, static_cast<size_t>(n));
        }
    }
}

} // namespace

std::unique_ptr<NewickNode> parseNewick(const std::string &newickStr) {
    NewickParser p(newickStr);
    return p.parseTree();
}

// ============================================================================
// ChalAlignment Tree Operations
// ============================================================================
int32_t ChalAlignment::addRootGenome(const std::string &name, double branchLength) {
    if (name.empty()) {
        throw chal_exception("Genome name can't be empty");
    }
    if (genomeNameMap.count(name)) {
        throw chal_exception("node " + name + " already exists");
    }
    int32_t newIdx = static_cast<int32_t>(genomes.size());
    ChalGenome g;
    g.name = name;
    g.genomeIdx = newIdx;
    g.parentGenomeIdx = -1;
    g.branchLength = std::numeric_limits<double>::infinity();
    if (rootGenomeIdx >= 0) {
        g.childGenomeIdxs.push_back(rootGenomeIdx);
        genomes[static_cast<size_t>(rootGenomeIdx)].parentGenomeIdx = newIdx;
        genomes[static_cast<size_t>(rootGenomeIdx)].branchLength = branchLength;
    }
    genomes.push_back(std::move(g));
    genomeNameMap[name] = newIdx;
    rootGenomeIdx = newIdx;
    return newIdx;
}

int32_t ChalAlignment::addLeafGenome(const std::string &name, const std::string &parentName, double branchLength) {
    if (name.empty() || parentName.empty()) {
        throw chal_exception("Genome name can't be empty");
    }
    if (genomeNameMap.count(name)) {
        throw chal_exception("node " + name + " already exists");
    }
    int32_t pIdx = getGenomeIdx(parentName);
    if (pIdx < 0) {
        throw chal_exception("parent " + parentName + " not found in tree");
    }
    int32_t newIdx = static_cast<int32_t>(genomes.size());
    ChalGenome g;
    g.name = name;
    g.genomeIdx = newIdx;
    g.parentGenomeIdx = pIdx;
    g.branchLength = branchLength;
    genomes.push_back(std::move(g));
    genomeNameMap[name] = newIdx;
    genomes[static_cast<size_t>(pIdx)].childGenomeIdxs.push_back(newIdx);
    return newIdx;
}

std::string ChalAlignment::getNewickTree() const {
    if (rootGenomeIdx < 0 || genomes.empty()) {
        return "";
    }
    std::string out;
    formatNewickRec(*this, rootGenomeIdx, true, out);
    out.push_back(';');
    return out;
}

std::vector<int32_t> ChalAlignment::getLeafGenomesBelow(int32_t rootIdx) const {
    // Match Hdf5Alignment::getLeafNamesBelow exact BFS queue order (push_front / pop_back)
    std::vector<int32_t> leaves;
    if (rootIdx < 0) {
        return leaves;
    }
    std::deque<int32_t> bfQueue;
    bfQueue.push_front(rootIdx);
    while (!bfQueue.empty()) {
        int32_t current = bfQueue.back();
        const auto &children = genomes[static_cast<size_t>(current)].childGenomeIdxs;
        if (children.empty() && current != rootIdx) {
            leaves.push_back(current);
        }
        for (int32_t c : children) {
            bfQueue.push_front(c);
        }
        bfQueue.pop_back();
    }
    return leaves;
}

namespace {

size_t lcaScoreRec(const ChalAlignment &aln, int32_t gIdx, const std::vector<uint8_t> &inMask,
                   std::vector<size_t> &scores) {
    size_t score = inMask[static_cast<size_t>(gIdx)] ? 1 : 0;
    for (int32_t c : aln.genomes[static_cast<size_t>(gIdx)].childGenomeIdxs) {
        score += lcaScoreRec(aln, c, inMask, scores);
    }
    scores[static_cast<size_t>(gIdx)] = score;
    return score;
}

bool spanningMaskRec(const ChalAlignment &aln, int32_t gIdx, std::vector<uint8_t> &outMask, bool below) {
    bool above = false;
    if (outMask[static_cast<size_t>(gIdx)]) {
        below = true;
        above = true;
    }
    for (int32_t c : aln.genomes[static_cast<size_t>(gIdx)].childGenomeIdxs) {
        bool childAbove = spanningMaskRec(aln, c, outMask, below);
        above = above || childAbove;
    }
    if (above && below) {
        outMask[static_cast<size_t>(gIdx)] = 1;
    }
    return above;
}

} // namespace

int32_t ChalAlignment::getLowestCommonAncestor(const std::vector<int32_t> &inputGenomes) const {
    if (inputGenomes.empty() || rootGenomeIdx < 0) {
        return -1;
    }
    std::vector<uint8_t> inMask(genomes.size(), 0);
    for (int32_t g : inputGenomes) {
        if (g >= 0) {
            inMask[static_cast<size_t>(g)] = 1;
        }
    }
    std::vector<size_t> scores(genomes.size(), 0);
    lcaScoreRec(*this, rootGenomeIdx, inMask, scores);
    int32_t lca = rootGenomeIdx;
    bool found = false;
    while (!found) {
        found = true;
        size_t s = scores[static_cast<size_t>(lca)];
        for (int32_t c : genomes[static_cast<size_t>(lca)].childGenomeIdxs) {
            if (scores[static_cast<size_t>(c)] == s) {
                lca = c;
                found = false;
                break;
            }
        }
    }
    return lca;
}

std::vector<uint8_t> ChalAlignment::getSpanningTreeMask(const std::vector<int32_t> &inputGenomes) const {
    std::vector<uint8_t> mask(genomes.size(), 0);
    int32_t lca = getLowestCommonAncestor(inputGenomes);
    if (lca < 0) {
        return mask;
    }
    for (int32_t g : inputGenomes) {
        if (g >= 0) {
            mask[static_cast<size_t>(g)] = 1;
        }
    }
    mask[static_cast<size_t>(lca)] = 1;
    spanningMaskRec(*this, lca, mask, false);
    return mask;
}

// ============================================================================
// Parallel Parse-Edge Cross-Linker (updateParseInfo / updateRootParseInfo / fixParseInfo)
// ============================================================================
void updateGenomeParseInfo(ChalGenome &g, int numThreads) {
    if (g.numTopSegs == 0) {
        if (g.numBotSegs > 0) {
            std::fill(g.botTopParse.begin(), g.botTopParse.end(), NULL_INDEX);
            g.botDirty = true;
        }
        return;
    }
    if (g.numBotSegs == 0) {
        std::fill(g.topBottomParse.begin(), g.topBottomParse.end(), NULL_INDEX);
        g.topDirty = true;
        return;
    }

    const hal_size_t nTop = g.numTopSegs;
    const hal_size_t nBot = g.numBotSegs;
    const hal_index_t *tStarts = g.topStart.data();
    const hal_index_t *bStarts = g.botStart.data();
    hal_index_t *tBotParse = g.topBottomParse.data();
    hal_index_t *bTopParse = g.botTopParse.data();

    int threads = std::max(1, numThreads);
    const size_t minGrain = 16384;

    // 1. Set topBottomParse[t]: find b with bStarts[b] <= tStarts[t] < bStarts[b+1]
    int tThreads = (nTop >= minGrain * 2) ? threads : 1;
#pragma omp parallel num_threads(tThreads) if (tThreads > 1)
    {
        int tid = omp_get_thread_num();
        int nt = omp_get_num_threads();
        hal_size_t tBegin = (nTop * static_cast<hal_size_t>(tid)) / static_cast<hal_size_t>(nt);
        hal_size_t tEnd = (nTop * static_cast<hal_size_t>(tid + 1)) / static_cast<hal_size_t>(nt);
        if (tBegin < tEnd) {
            auto it = std::upper_bound(bStarts, bStarts + nBot, tStarts[tBegin]);
            hal_size_t b = (it == bStarts) ? 0 : static_cast<hal_size_t>((it - bStarts) - 1);
            for (hal_size_t t = tBegin; t < tEnd; ++t) {
                hal_index_t ts = tStarts[t];
                while (b + 1 < nBot && bStarts[b + 1] <= ts) {
                    ++b;
                }
                if (ts >= bStarts[b] && ts < bStarts[b + 1]) {
                    tBotParse[t] = static_cast<hal_index_t>(b);
                } else {
                    tBotParse[t] = NULL_INDEX;
                }
            }
        }
    }

    // 2. Set botTopParse[b]: find t with tStarts[t] <= bStarts[b] < tStarts[t+1]
    int bThreads = (nBot >= minGrain * 2) ? threads : 1;
#pragma omp parallel num_threads(bThreads) if (bThreads > 1)
    {
        int tid = omp_get_thread_num();
        int nt = omp_get_num_threads();
        hal_size_t bBegin = (nBot * static_cast<hal_size_t>(tid)) / static_cast<hal_size_t>(nt);
        hal_size_t bEnd = (nBot * static_cast<hal_size_t>(tid + 1)) / static_cast<hal_size_t>(nt);
        if (bBegin < bEnd) {
            auto it = std::upper_bound(tStarts, tStarts + nTop, bStarts[bBegin]);
            hal_size_t t = (it == tStarts) ? 0 : static_cast<hal_size_t>((it - tStarts) - 1);
            for (hal_size_t b = bBegin; b < bEnd; ++b) {
                hal_index_t bs = bStarts[b];
                while (t + 1 < nTop && tStarts[t + 1] <= bs) {
                    ++t;
                }
                if (bs >= tStarts[t] && bs < tStarts[t + 1]) {
                    bTopParse[b] = static_cast<hal_index_t>(t);
                } else {
                    bTopParse[b] = NULL_INDEX;
                }
            }
        }
    }

    g.topDirty = true;
    g.botDirty = true;
}

// ============================================================================
// Binary Serialization Helpers & Parallel ZSTD Chunk Codec
// ============================================================================
namespace {

struct FileHeader {
    char magic[8];
    uint32_t version;
    uint32_t flags;
    uint64_t tocOffset;
    uint64_t tocRawSize;
    uint64_t tocCompSize;
    uint64_t numGenomes;
    uint64_t reserved[2];
};
static_assert(sizeof(FileHeader) == 64, "FileHeader must be 64 bytes");

class ByteWriter {
  public:
    std::vector<uint8_t> buf;

    void writeBytes(const void *p, size_t n) {
        if (n == 0) {
            return;
        }
        size_t off = buf.size();
        buf.resize(off + n);
        std::memcpy(buf.data() + off, p, n);
    }

    template <typename T>
    void writePod(const T &v) {
        writeBytes(&v, sizeof(T));
    }

    void writeStr(const std::string &s) {
        uint32_t len = static_cast<uint32_t>(s.size());
        writePod(len);
        writeBytes(s.data(), len);
    }

    void writeMap(const std::map<std::string, std::string> &m) {
        uint32_t n = static_cast<uint32_t>(m.size());
        writePod(n);
        for (const auto &kv : m) {
            writeStr(kv.first);
            writeStr(kv.second);
        }
    }
};

class ByteReader {
  public:
    const uint8_t *ptr;
    size_t size;
    size_t pos = 0;

    ByteReader(const uint8_t *p, size_t s) : ptr(p), size(s) {}

    void readBytes(void *dst, size_t n) {
        if (pos + n > size) {
            throw chal_exception("Corrupt .chal buffer: unexpected EOF");
        }
        if (n > 0) {
            std::memcpy(dst, ptr + pos, n);
            pos += n;
        }
    }

    template <typename T>
    T readPod() {
        T v;
        readBytes(&v, sizeof(T));
        return v;
    }

    std::string readStr() {
        uint32_t len = readPod<uint32_t>();
        if (pos + len > size) {
            throw chal_exception("Corrupt .chal string: unexpected EOF");
        }
        std::string s(reinterpret_cast<const char *>(ptr + pos), len);
        pos += len;
        return s;
    }

    std::map<std::string, std::string> readMap() {
        uint32_t n = readPod<uint32_t>();
        std::map<std::string, std::string> m;
        for (uint32_t i = 0; i < n; ++i) {
            std::string k = readStr();
            std::string v = readStr();
            m.emplace(std::move(k), std::move(v));
        }
        return m;
    }
};

void preadFull(int fd, void *dst, size_t n, uint64_t off) {
    uint8_t *p = static_cast<uint8_t *>(dst);
    size_t done = 0;
    while (done < n) {
        ssize_t r = ::pread(fd, p + done, n - done, static_cast<off_t>(off + done));
        if (r < 0) {
            if (errno == EINTR) {
                continue;
            }
            throw chal_exception(std::string("pread failed: ") + std::strerror(errno));
        }
        if (r == 0) {
            throw chal_exception("Unexpected EOF in pread on .chal file");
        }
        done += static_cast<size_t>(r);
    }
}

void pwriteFull(int fd, const void *src, size_t n, uint64_t off) {
    const uint8_t *p = static_cast<const uint8_t *>(src);
    size_t done = 0;
    while (done < n) {
        ssize_t w = ::pwrite(fd, p + done, n - done, static_cast<off_t>(off + done));
        if (w < 0) {
            if (errno == EINTR) {
                continue;
            }
            throw chal_exception(std::string("pwrite failed: ") + std::strerror(errno));
        }
        done += static_cast<size_t>(w);
    }
}

// Parallel multi-block ZSTD stream format inside a blob:
//   uint64_t totalRawSize
//   uint32_t blockSize (CHAL_ZSTD_BLOCK_SIZE)
//   uint32_t numBlocks
//   uint64_t compBlockSizes[numBlocks]
//   uint8_t  compData[...]
std::vector<uint8_t> compressParallelZstd(const uint8_t *raw, size_t rawSize, int numThreads, int zstdLevel) {
    const uint32_t blockSize = static_cast<uint32_t>(CHAL_ZSTD_BLOCK_SIZE);
    const uint32_t numBlocks = (rawSize == 0)
                                   ? 0
                                   : static_cast<uint32_t>((rawSize + CHAL_ZSTD_BLOCK_SIZE - 1) / CHAL_ZSTD_BLOCK_SIZE);

    std::vector<std::vector<uint8_t>> compBlocks(numBlocks);
    std::vector<uint64_t> compSizes(numBlocks, 0);
    bool failed = false;
    std::string errMsg;

    int threads = std::max(1, std::min(numThreads, static_cast<int>(numBlocks)));
#pragma omp parallel for num_threads(threads) schedule(dynamic, 1) if (threads > 1)
    for (uint32_t b = 0; b < numBlocks; ++b) {
        size_t s = static_cast<size_t>(b) * CHAL_ZSTD_BLOCK_SIZE;
        size_t l = std::min(CHAL_ZSTD_BLOCK_SIZE, rawSize - s);
        size_t bound = ZSTD_compressBound(l);
        std::vector<uint8_t> dst(bound);
        size_t cSz = ZSTD_compress(dst.data(), bound, raw + s, l, zstdLevel);
        if (ZSTD_isError(cSz)) {
#pragma omp critical
            {
                failed = true;
                errMsg = ZSTD_getErrorName(cSz);
            }
            continue;
        }
        dst.resize(cSz);
        compSizes[b] = cSz;
        compBlocks[b] = std::move(dst);
    }
    if (failed) {
        throw chal_exception("ZSTD_compress failed: " + errMsg);
    }

    size_t headerSz = sizeof(uint64_t) + sizeof(uint32_t) * 2 + sizeof(uint64_t) * numBlocks;
    size_t totalCompPayload = 0;
    for (uint64_t sz : compSizes) {
        totalCompPayload += static_cast<size_t>(sz);
    }
    std::vector<uint8_t> out(headerSz + totalCompPayload);
    uint8_t *p = out.data();
    uint64_t raw64 = rawSize;
    std::memcpy(p, &raw64, 8);
    p += 8;
    std::memcpy(p, &blockSize, 4);
    p += 4;
    std::memcpy(p, &numBlocks, 4);
    p += 4;
    if (numBlocks > 0) {
        std::memcpy(p, compSizes.data(), sizeof(uint64_t) * numBlocks);
        p += sizeof(uint64_t) * numBlocks;
    }
    for (uint32_t b = 0; b < numBlocks; ++b) {
        if (compSizes[b] > 0) {
            std::memcpy(p, compBlocks[b].data(), static_cast<size_t>(compSizes[b]));
            p += compSizes[b];
        }
    }
    return out;
}

void decompressParallelZstd(const uint8_t *comp, size_t compSize, uint8_t *rawOut, size_t expectedRawSize, int numThreads) {
    if (compSize < 16) {
        throw chal_exception("Corrupt ZSTD blob header");
    }
    uint64_t raw64 = 0;
    uint32_t blockSize = 0;
    uint32_t numBlocks = 0;
    std::memcpy(&raw64, comp, 8);
    std::memcpy(&blockSize, comp + 8, 4);
    std::memcpy(&numBlocks, comp + 12, 4);
    if (raw64 != expectedRawSize) {
        throw chal_exception("ZSTD blob uncompressed size mismatch");
    }
    size_t headerSz = 16 + sizeof(uint64_t) * static_cast<size_t>(numBlocks);
    if (compSize < headerSz) {
        throw chal_exception("Corrupt ZSTD blob block table");
    }
    std::vector<uint64_t> compSizes(numBlocks);
    std::vector<size_t> compOffsets(numBlocks);
    if (numBlocks > 0) {
        std::memcpy(compSizes.data(), comp + 16, sizeof(uint64_t) * numBlocks);
    }
    size_t curOff = headerSz;
    for (uint32_t b = 0; b < numBlocks; ++b) {
        compOffsets[b] = curOff;
        curOff += static_cast<size_t>(compSizes[b]);
    }
    if (curOff > compSize) {
        throw chal_exception("Corrupt ZSTD blob truncated payload");
    }
    if (numBlocks == 0) {
        return;
    }

    bool failed = false;
    std::string errMsg;
    int threads = std::max(1, std::min(numThreads, static_cast<int>(numBlocks)));
#pragma omp parallel for num_threads(threads) schedule(static) if (threads > 1)
    for (uint32_t b = 0; b < numBlocks; ++b) {
        size_t s = static_cast<size_t>(b) * static_cast<size_t>(blockSize);
        size_t l = std::min(static_cast<size_t>(blockSize), expectedRawSize - s);
        size_t dSz = ZSTD_decompress(rawOut + s, l, comp + compOffsets[b], static_cast<size_t>(compSizes[b]));
        if (ZSTD_isError(dSz) || dSz != l) {
#pragma omp critical
            {
                failed = true;
                errMsg = ZSTD_isError(dSz) ? ZSTD_getErrorName(dSz) : "decompressed block length mismatch";
            }
        }
    }
    if (failed) {
        throw chal_exception("ZSTD_decompress failed: " + errMsg);
    }
}

BlobLoc writeCompressedBlob(int fd, uint64_t &cursor, const uint8_t *raw, size_t rawSize, int numThreads, int zstdLevel) {
    BlobLoc loc;
    if (rawSize == 0) {
        return loc;
    }
    std::vector<uint8_t> comp = compressParallelZstd(raw, rawSize, numThreads, zstdLevel);
    loc.offset = cursor;
    loc.compSize = comp.size();
    loc.rawSize = rawSize;
    pwriteFull(fd, comp.data(), comp.size(), cursor);
    cursor += comp.size();
    return loc;
}

void readCompressedBlob(int fd, const BlobLoc &loc, std::vector<uint8_t> &rawOut, int numThreads) {
    rawOut.resize(loc.rawSize);
    if (loc.rawSize == 0) {
        return;
    }
    std::vector<uint8_t> comp(loc.compSize);
    preadFull(fd, comp.data(), loc.compSize, loc.offset);
    decompressParallelZstd(comp.data(), comp.size(), rawOut.data(), loc.rawSize, numThreads);
}

std::vector<uint8_t> serializeTopSoA(const ChalGenome &g) {
    if (g.numTopSegs == 0) {
        return {};
    }
    const size_t n = g.numTopSegs;
    const size_t totalBytes = (n + 1) * sizeof(hal_index_t) + n * sizeof(hal_index_t) * 3 + n * sizeof(uint8_t);
    std::vector<uint8_t> raw(totalBytes);
    uint8_t *p = raw.data();
    std::memcpy(p, g.topStart.data(), (n + 1) * sizeof(hal_index_t));
    p += (n + 1) * sizeof(hal_index_t);
    std::memcpy(p, g.topBottomParse.data(), n * sizeof(hal_index_t));
    p += n * sizeof(hal_index_t);
    std::memcpy(p, g.topNextParalogy.data(), n * sizeof(hal_index_t));
    p += n * sizeof(hal_index_t);
    std::memcpy(p, g.topParent.data(), n * sizeof(hal_index_t));
    p += n * sizeof(hal_index_t);
    std::memcpy(p, g.topParentRev.data(), n * sizeof(uint8_t));
    return raw;
}

void deserializeTopSoA(ChalGenome &g, const std::vector<uint8_t> &raw) {
    const size_t n = g.numTopSegs;
    if (n == 0) {
        g.topStart.clear();
        g.topBottomParse.clear();
        g.topNextParalogy.clear();
        g.topParent.clear();
        g.topParentRev.clear();
        return;
    }
    const size_t expected = (n + 1) * sizeof(hal_index_t) + n * sizeof(hal_index_t) * 3 + n * sizeof(uint8_t);
    if (raw.size() != expected) {
        throw chal_exception("Corrupt TOP_BLOB size in .chal for genome " + g.name);
    }
    const uint8_t *p = raw.data();
    g.topStart.resize(n + 1);
    std::memcpy(g.topStart.data(), p, (n + 1) * sizeof(hal_index_t));
    p += (n + 1) * sizeof(hal_index_t);
    g.topBottomParse.resize(n);
    std::memcpy(g.topBottomParse.data(), p, n * sizeof(hal_index_t));
    p += n * sizeof(hal_index_t);
    g.topNextParalogy.resize(n);
    std::memcpy(g.topNextParalogy.data(), p, n * sizeof(hal_index_t));
    p += n * sizeof(hal_index_t);
    g.topParent.resize(n);
    std::memcpy(g.topParent.data(), p, n * sizeof(hal_index_t));
    p += n * sizeof(hal_index_t);
    g.topParentRev.resize(n);
    std::memcpy(g.topParentRev.data(), p, n * sizeof(uint8_t));
}

std::vector<uint8_t> serializeBotSoA(const ChalGenome &g) {
    if (g.numBotSegs == 0) {
        return {};
    }
    const size_t n = g.numBotSegs;
    const size_t c = g.botNumChildren;
    const size_t totalBytes =
        (n + 1) * sizeof(hal_index_t) + n * sizeof(hal_index_t) + (n * c) * sizeof(hal_index_t) + (n * c) * sizeof(uint8_t);
    std::vector<uint8_t> raw(totalBytes);
    uint8_t *p = raw.data();
    std::memcpy(p, g.botStart.data(), (n + 1) * sizeof(hal_index_t));
    p += (n + 1) * sizeof(hal_index_t);
    std::memcpy(p, g.botTopParse.data(), n * sizeof(hal_index_t));
    p += n * sizeof(hal_index_t);
    if (n * c > 0) {
        std::memcpy(p, g.botChildIdx.data(), (n * c) * sizeof(hal_index_t));
        p += (n * c) * sizeof(hal_index_t);
        std::memcpy(p, g.botChildRev.data(), (n * c) * sizeof(uint8_t));
    }
    return raw;
}

void deserializeBotSoA(ChalGenome &g, const std::vector<uint8_t> &raw) {
    const size_t n = g.numBotSegs;
    const size_t c = g.botNumChildren;
    if (n == 0) {
        g.botStart.clear();
        g.botTopParse.clear();
        g.botChildIdx.clear();
        g.botChildRev.clear();
        return;
    }
    const size_t expected =
        (n + 1) * sizeof(hal_index_t) + n * sizeof(hal_index_t) + (n * c) * sizeof(hal_index_t) + (n * c) * sizeof(uint8_t);
    if (raw.size() != expected) {
        throw chal_exception("Corrupt BOT_BLOB size in .chal for genome " + g.name);
    }
    const uint8_t *p = raw.data();
    g.botStart.resize(n + 1);
    std::memcpy(g.botStart.data(), p, (n + 1) * sizeof(hal_index_t));
    p += (n + 1) * sizeof(hal_index_t);
    g.botTopParse.resize(n);
    std::memcpy(g.botTopParse.data(), p, n * sizeof(hal_index_t));
    p += n * sizeof(hal_index_t);
    g.botChildIdx.resize(n * c);
    g.botChildRev.resize(n * c);
    if (n * c > 0) {
        std::memcpy(g.botChildIdx.data(), p, (n * c) * sizeof(hal_index_t));
        p += (n * c) * sizeof(hal_index_t);
        std::memcpy(g.botChildRev.data(), p, (n * c) * sizeof(uint8_t));
    }
}

} // namespace

// ============================================================================
// Phase 2.2: Bounded LRU Read-Only Shard FD Pool (< 512 open fds at B10K!)
// ============================================================================
struct ShardFdPool {
    struct Entry {
        int fd = -1;
        size_t inUse = 0;
        std::list<std::string>::iterator lruIt;
    };
    struct Lease {
        ShardFdPool *pool = nullptr;
        std::string path;
        int fd = -1;
        bool temporary = false;
        Lease() = default;
        Lease(ShardFdPool *p, std::string k, int f, bool tmp) : pool(p), path(std::move(k)), fd(f), temporary(tmp) {}
        ~Lease() { release(); }
        Lease(const Lease &) = delete;
        Lease &operator=(const Lease &) = delete;
        Lease(Lease &&o) noexcept : pool(o.pool), path(std::move(o.path)), fd(o.fd), temporary(o.temporary) {
            o.pool = nullptr;
            o.fd = -1;
        }
        void release() {
            if (fd < 0) return;
            if (temporary || !pool) {
                ::close(fd);
            } else {
                pool->releasePath(path);
            }
            fd = -1;
            pool = nullptr;
        }
    };

    size_t maxOpenFds = 256;
    size_t totalOpens = 0;
    size_t curOpen = 0;
    size_t peakOpen = 0;
    std::mutex mtx;
    std::list<std::string> lru;
    std::unordered_map<std::string, Entry> map;

    explicit ShardFdPool(size_t cap = 256) {
        size_t eff = cap;
        if (const char *env = std::getenv("RC_MAF_MAX_OPEN_FDS"); env && env[0] != '\0') {
            long v = std::atol(env);
            if (v > 0) eff = static_cast<size_t>(v);
        }
        maxOpenFds = std::clamp<size_t>(eff, 16u, 511u);
    }

    ~ShardFdPool() {
        std::lock_guard<std::mutex> lk(mtx);
        for (auto &kv : map) {
            if (kv.second.fd >= 0) ::close(kv.second.fd);
        }
        map.clear();
        lru.clear();
    }

    void evictLocked(size_t targetSize) {
        auto it = lru.rbegin();
        while (map.size() > targetSize && it != lru.rend()) {
            auto mit = map.find(*it);
            if (mit != map.end() && mit->second.inUse == 0) {
                ::close(mit->second.fd);
                if (curOpen > 0) --curOpen;
                auto fwd = std::next(it).base();
                lru.erase(fwd);
                map.erase(mit);
                it = lru.rbegin();
            } else {
                ++it;
            }
        }
    }

    Lease acquire(const std::string &path) {
        {
            std::lock_guard<std::mutex> lk(mtx);
            auto it = map.find(path);
            if (it != map.end()) {
                ++it->second.inUse;
                lru.splice(lru.begin(), lru, it->second.lruIt);
                return Lease(this, path, it->second.fd, false);
            }
        }
        int fd = ::open(path.c_str(), O_RDONLY);
        if (fd < 0) {
            throw chal_exception("Unable to open " + path + ": " + std::strerror(errno));
        }
        std::lock_guard<std::mutex> lk(mtx);
        ++totalOpens;
        auto it = map.find(path);
        if (it != map.end()) {
            ::close(fd);
            ++it->second.inUse;
            lru.splice(lru.begin(), lru, it->second.lruIt);
            return Lease(this, path, it->second.fd, false);
        }
        if (map.size() >= maxOpenFds) {
            evictLocked(maxOpenFds - 1u);
        }
        if (map.size() >= maxOpenFds) {
            /* All slots currently pinned by active threads: use uncached temporary fd to avoid deadlock! */
            return Lease(nullptr, "", fd, true);
        }
        lru.push_front(path);
        map[path] = Entry{fd, 1u, lru.begin()};
        ++curOpen;
        if (curOpen > peakOpen) peakOpen = curOpen;
        return Lease(this, path, fd, false);
    }

    void releasePath(const std::string &path) {
        std::lock_guard<std::mutex> lk(mtx);
        auto it = map.find(path);
        if (it != map.end() && it->second.inUse > 0) {
            --it->second.inUse;
        }
    }
};

size_t ChalAlignment::shardFdTotalOpens() const {
    if (!fdPool) return 0u;
    std::lock_guard<std::mutex> lk(fdPool->mtx);
    return fdPool->totalOpens;
}

size_t ChalAlignment::shardFdPeakOpen() const {
    if (!fdPool) return 0u;
    std::lock_guard<std::mutex> lk(fdPool->mtx);
    return fdPool->peakOpen;
}

// ============================================================================
// ChalAlignment Lazy Loaders & Save/Open
// ============================================================================
void ChalAlignment::loadGenomeDna(int32_t gIdx, int numThreads) {
    ChalGenome &g = genomes[static_cast<size_t>(gIdx)];
    if (g.dnaLoaded) {
        return;
    }
    if (g.dnaBlob.rawSize == 0) {
        g.dnaPacked.clear();
        g.dnaLoaded = true;
        return;
    }
    const std::string &srcPath = g.dnaShardPath.empty() ? filePath : g.dnaShardPath;
    if (fdPool) {
        auto lease = fdPool->acquire(srcPath);
        readCompressedBlob(lease.fd, g.dnaBlob, g.dnaPacked, numThreads);
    } else {
        int fd = ::open(srcPath.c_str(), O_RDONLY);
        if (fd < 0) {
            throw chal_exception("Unable to open " + srcPath + ": " + std::strerror(errno));
        }
        try {
            readCompressedBlob(fd, g.dnaBlob, g.dnaPacked, numThreads);
        } catch (...) {
            ::close(fd);
            throw;
        }
        ::close(fd);
    }
    g.dnaLoaded = true;
}

void ChalAlignment::loadGenomeTop(int32_t gIdx, int numThreads) {
    ChalGenome &g = genomes[static_cast<size_t>(gIdx)];
    if (g.topLoaded) {
        if (g.needsParseCrossLink && g.botLoaded) {
            updateGenomeParseInfo(g, numThreads);
            g.topDirty = false;
            g.botDirty = false;
            g.needsParseCrossLink = false;
        }
        return;
    }
    if (g.numTopSegs == 0 || g.topBlob.rawSize == 0) {
        g.topLoaded = true;
        g.needsParseCrossLink = false;
        return;
    }
    const std::string &srcPath = g.topShardPath.empty() ? filePath : g.topShardPath;
    std::vector<uint8_t> raw;
    if (fdPool) {
        auto lease = fdPool->acquire(srcPath);
        readCompressedBlob(lease.fd, g.topBlob, raw, numThreads);
    } else {
        int fd = ::open(srcPath.c_str(), O_RDONLY);
        if (fd < 0) {
            throw chal_exception("Unable to open " + srcPath + ": " + std::strerror(errno));
        }
        try {
            readCompressedBlob(fd, g.topBlob, raw, numThreads);
        } catch (...) {
            ::close(fd);
            throw;
        }
        ::close(fd);
    }
    deserializeTopSoA(g, raw);
    g.topLoaded = true;
    if (g.needsParseCrossLink && g.botLoaded) {
        updateGenomeParseInfo(g, numThreads);
        g.topDirty = false;
        g.botDirty = false;
        g.needsParseCrossLink = false;
    }
}

void ChalAlignment::loadGenomeBot(int32_t gIdx, int numThreads) {
    ChalGenome &g = genomes[static_cast<size_t>(gIdx)];
    if (g.botLoaded) {
        if (g.needsParseCrossLink && g.topLoaded) {
            updateGenomeParseInfo(g, numThreads);
            g.topDirty = false;
            g.botDirty = false;
            g.needsParseCrossLink = false;
        }
        return;
    }
    if (g.numBotSegs == 0 || g.botBlob.rawSize == 0) {
        g.botLoaded = true;
        g.needsParseCrossLink = false;
        return;
    }
    const std::string &srcPath = g.botShardPath.empty() ? filePath : g.botShardPath;
    std::vector<uint8_t> raw;
    if (fdPool) {
        auto lease = fdPool->acquire(srcPath);
        readCompressedBlob(lease.fd, g.botBlob, raw, numThreads);
    } else {
        int fd = ::open(srcPath.c_str(), O_RDONLY);
        if (fd < 0) {
            throw chal_exception("Unable to open " + srcPath + ": " + std::strerror(errno));
        }
        try {
            readCompressedBlob(fd, g.botBlob, raw, numThreads);
        } catch (...) {
            ::close(fd);
            throw;
        }
        ::close(fd);
    }
    deserializeBotSoA(g, raw);
    g.botLoaded = true;
    if (g.needsParseCrossLink && g.topLoaded) {
        updateGenomeParseInfo(g, numThreads);
        g.topDirty = false;
        g.botDirty = false;
        g.needsParseCrossLink = false;
    }
}

void ChalAlignment::loadAllArrays(int numThreads) {
    if (filePath.empty() && !isSharded) {
        return;
    }
    if (isSharded) {
        for (size_t i = 0; i < genomes.size(); ++i) {
            int32_t gIdx = static_cast<int32_t>(i);
            loadGenomeDna(gIdx, numThreads);
            loadGenomeTop(gIdx, numThreads);
            loadGenomeBot(gIdx, numThreads);
        }
        return;
    }
    int fd = ::open(filePath.c_str(), O_RDONLY);
    if (fd < 0) {
        throw chal_exception("Unable to open " + filePath + ": " + std::strerror(errno));
    }
    try {
        for (size_t i = 0; i < genomes.size(); ++i) {
            ChalGenome &g = genomes[i];
            if (!g.dnaLoaded) {
                if (g.dnaBlob.rawSize > 0) {
                    readCompressedBlob(fd, g.dnaBlob, g.dnaPacked, numThreads);
                }
                g.dnaLoaded = true;
            }
            if (!g.topLoaded) {
                if (g.numTopSegs > 0 && g.topBlob.rawSize > 0) {
                    std::vector<uint8_t> raw;
                    readCompressedBlob(fd, g.topBlob, raw, numThreads);
                    deserializeTopSoA(g, raw);
                }
                g.topLoaded = true;
            }
            if (!g.botLoaded) {
                if (g.numBotSegs > 0 && g.botBlob.rawSize > 0) {
                    std::vector<uint8_t> raw;
                    readCompressedBlob(fd, g.botBlob, raw, numThreads);
                    deserializeBotSoA(g, raw);
                }
                g.botLoaded = true;
            }
        }
    } catch (...) {
        ::close(fd);
        throw;
    }
    ::close(fd);
}

void ChalAlignment::save(const std::string &outPath, bool updateInPlace, int numThreads, int zstdLevel) {
    struct stat outSt{};
    const bool outIsRegularFile = (::stat(outPath.c_str(), &outSt) == 0 && S_ISREG(outSt.st_mode));
    bool canAppendInPlace = updateInPlace && !isSharded && outIsRegularFile && (outPath == filePath) &&
                            (existingTocOffset >= sizeof(FileHeader)) &&
                            (detectAlignmentFormat(outPath) == AlignmentFileFormat::CHAL);

    if (!canAppendInPlace && (!filePath.empty() || isSharded)) {
        // Writing to a new file: ensure any unloaded blobs from source file/shards are loaded first
        loadAllArrays(numThreads);
    }

    int fd = -1;
    uint64_t cursor = sizeof(FileHeader);
    if (canAppendInPlace) {
        fd = ::open(outPath.c_str(), O_RDWR);
        if (fd < 0) {
            throw chal_exception("Unable to open " + outPath + " for update: " + std::strerror(errno));
        }
        cursor = existingTocOffset;
    } else {
        fd = ::open(outPath.c_str(), O_RDWR | O_CREAT | O_TRUNC, 0664);
        if (fd < 0) {
            throw chal_exception("Unable to create " + outPath + ": " + std::strerror(errno));
        }
        cursor = sizeof(FileHeader);
    }

    try {
        if (!canAppendInPlace) {
            /* v8-W3c: batched cross-genome parallel compression. Every blob is still split into identical
             * CHAL_ZSTD_BLOCK_SIZE blocks compressed independently at `zstdLevel`, and serialized in the exact
             * compressParallelZstd() layout and the exact (genome, dna/top/bot) write order -> byte-identical file. */
            struct BlobJob {
                ChalGenome *g = nullptr;
                int aspect = 0; /* 0 = dna, 1 = top, 2 = bot */
                const uint8_t *raw = nullptr;
                size_t rawSize = 0;
                std::vector<uint8_t> owned;
                uint32_t blockBegin = 0;
                uint32_t numBlocks = 0;
            };
            const size_t kBatchRawBytes = 6ULL << 30;
            size_t gi = 0;
            while (gi < genomes.size()) {
                std::vector<BlobJob> jobs;
                size_t batchRaw = 0;
                size_t gEnd = gi;
                while (gEnd < genomes.size() && (jobs.empty() || batchRaw < kBatchRawBytes)) {
                    ChalGenome &g = genomes[gEnd];
                    for (int aspect = 0; aspect < 3; ++aspect) {
                        BlobJob j;
                        j.g = &g;
                        j.aspect = aspect;
                        jobs.push_back(std::move(j));
                    }
                    batchRaw += g.dnaPacked.size() + g.topStart.size() * 40 + g.botStart.size() * (16 + 9 * g.botNumChildren);
                    ++gEnd;
                }
                /* Serialize top/bot SoA concurrently */
#pragma omp parallel for num_threads(std::max(1, numThreads)) schedule(dynamic, 1)
                for (size_t k = 0; k < jobs.size(); ++k) {
                    BlobJob &j = jobs[k];
                    if (j.aspect == 0) {
                        j.raw = j.g->dnaPacked.data();
                        j.rawSize = j.g->dnaPacked.size();
                    } else {
                        j.owned = (j.aspect == 1) ? serializeTopSoA(*j.g) : serializeBotSoA(*j.g);
                        j.raw = j.owned.data();
                        j.rawSize = j.owned.size();
                    }
                }
                uint32_t totalBlocks = 0;
                for (BlobJob &j : jobs) {
                    j.blockBegin = totalBlocks;
                    j.numBlocks = (j.rawSize == 0) ? 0u
                                                   : static_cast<uint32_t>((j.rawSize + CHAL_ZSTD_BLOCK_SIZE - 1) / CHAL_ZSTD_BLOCK_SIZE);
                    totalBlocks += j.numBlocks;
                }
                std::vector<std::vector<uint8_t>> blockOut(totalBlocks);
                std::vector<uint32_t> blockJob(totalBlocks);
                for (uint32_t k = 0; k < jobs.size(); ++k) {
                    for (uint32_t b = 0; b < jobs[k].numBlocks; ++b) blockJob[jobs[k].blockBegin + b] = k;
                }
                bool zfail = false;
                std::string zerr;
#pragma omp parallel for num_threads(std::max(1, numThreads)) schedule(dynamic, 1)
                for (uint32_t bi = 0; bi < totalBlocks; ++bi) {
                    const BlobJob &j = jobs[blockJob[bi]];
                    size_t s = static_cast<size_t>(bi - j.blockBegin) * CHAL_ZSTD_BLOCK_SIZE;
                    size_t l = std::min(CHAL_ZSTD_BLOCK_SIZE, j.rawSize - s);
                    size_t bound = ZSTD_compressBound(l);
                    std::vector<uint8_t> dst(bound);
                    size_t cSz = ZSTD_compress(dst.data(), bound, j.raw + s, l, zstdLevel);
                    if (ZSTD_isError(cSz)) {
#pragma omp critical
                        {
                            zfail = true;
                            zerr = ZSTD_getErrorName(cSz);
                        }
                        continue;
                    }
                    dst.resize(cSz);
                    blockOut[bi] = std::move(dst);
                }
                if (zfail) {
                    throw chal_exception("ZSTD_compress failed: " + zerr);
                }
                for (BlobJob &j : jobs) {
                    BlobLoc loc;
                    if (j.rawSize > 0) {
                        size_t headerSz = sizeof(uint64_t) + sizeof(uint32_t) * 2 + sizeof(uint64_t) * j.numBlocks;
                        size_t payload = 0;
                        for (uint32_t b = 0; b < j.numBlocks; ++b) payload += blockOut[j.blockBegin + b].size();
                        std::vector<uint8_t> out(headerSz + payload);
                        uint8_t *p = out.data();
                        uint64_t raw64 = j.rawSize;
                        uint32_t bsz = static_cast<uint32_t>(CHAL_ZSTD_BLOCK_SIZE);
                        std::memcpy(p, &raw64, 8); p += 8;
                        std::memcpy(p, &bsz, 4); p += 4;
                        std::memcpy(p, &j.numBlocks, 4); p += 4;
                        for (uint32_t b = 0; b < j.numBlocks; ++b) {
                            uint64_t cs = blockOut[j.blockBegin + b].size();
                            std::memcpy(p, &cs, 8); p += 8;
                        }
                        for (uint32_t b = 0; b < j.numBlocks; ++b) {
                            auto &bo = blockOut[j.blockBegin + b];
                            if (!bo.empty()) { std::memcpy(p, bo.data(), bo.size()); p += bo.size(); }
                            std::vector<uint8_t>().swap(bo);
                        }
                        loc.offset = cursor;
                        loc.compSize = out.size();
                        loc.rawSize = j.rawSize;
                        pwriteFull(fd, out.data(), out.size(), cursor);
                        cursor += out.size();
                    }
                    if (j.aspect == 0) { j.g->dnaBlob = loc; j.g->dnaDirty = false; }
                    else if (j.aspect == 1) { j.g->topBlob = loc; j.g->topDirty = false; }
                    else { j.g->botBlob = loc; j.g->botDirty = false; }
                }
                gi = gEnd;
            }
        } else {
            for (ChalGenome &g : genomes) {
                if (g.dnaDirty) {
                    g.dnaBlob = writeCompressedBlob(fd, cursor, g.dnaPacked.data(), g.dnaPacked.size(), numThreads, zstdLevel);
                    g.dnaDirty = false;
                }
                if (g.topDirty) {
                    std::vector<uint8_t> rawTop = serializeTopSoA(g);
                    g.topBlob = writeCompressedBlob(fd, cursor, rawTop.data(), rawTop.size(), numThreads, zstdLevel);
                    g.topDirty = false;
                }
                if (g.botDirty) {
                    std::vector<uint8_t> rawBot = serializeBotSoA(g);
                    g.botBlob = writeCompressedBlob(fd, cursor, rawBot.data(), rawBot.size(), numThreads, zstdLevel);
                    g.botDirty = false;
                }
            }
        }

        // Build TOC buffer
        ByteWriter tw;
        tw.writePod<int32_t>(rootGenomeIdx);
        tw.writeMap(metaData);
        tw.writePod<uint32_t>(static_cast<uint32_t>(genomes.size()));
        for (const ChalGenome &g : genomes) {
            tw.writeStr(g.name);
            tw.writePod<int32_t>(g.genomeIdx);
            tw.writePod<int32_t>(g.parentGenomeIdx);
            tw.writePod<double>(g.branchLength);
            tw.writePod<uint32_t>(static_cast<uint32_t>(g.childGenomeIdxs.size()));
            for (int32_t c : g.childGenomeIdxs) {
                tw.writePod<int32_t>(c);
            }
            tw.writePod<uint64_t>(g.totalSequenceLength);
            tw.writePod<uint64_t>(g.numTopSegs);
            tw.writePod<uint64_t>(g.numBotSegs);
            tw.writePod<uint32_t>(g.botNumChildren);
            tw.writeMap(g.metaData);
            tw.writePod<BlobLoc>(g.dnaBlob);
            tw.writePod<BlobLoc>(g.topBlob);
            tw.writePod<BlobLoc>(g.botBlob);

            tw.writePod<uint32_t>(static_cast<uint32_t>(g.sequences.size()));
            for (const ChalSequence &seq : g.sequences) {
                tw.writeStr(seq.name);
                tw.writePod<hal_index_t>(seq.startPos);
                tw.writePod<hal_size_t>(seq.length);
                tw.writePod<hal_index_t>(seq.topSegStart);
                tw.writePod<hal_size_t>(seq.numTopSegs);
                tw.writePod<hal_index_t>(seq.botSegStart);
                tw.writePod<hal_size_t>(seq.numBotSegs);
            }
        }

        uint64_t tocOffset = cursor;
        std::vector<uint8_t> tocComp = compressParallelZstd(tw.buf.data(), tw.buf.size(), numThreads, zstdLevel);
        pwriteFull(fd, tocComp.data(), tocComp.size(), tocOffset);
        uint64_t finalEnd = tocOffset + tocComp.size();
        if (::ftruncate(fd, static_cast<off_t>(finalEnd)) != 0) {
            throw chal_exception(std::string("ftruncate failed: ") + std::strerror(errno));
        }

        FileHeader hdr{};
        std::memcpy(hdr.magic, CHAL_MAGIC, 8);
        hdr.version = CHAL_VERSION;
        hdr.flags = 1;
        hdr.tocOffset = tocOffset;
        hdr.tocRawSize = tw.buf.size();
        hdr.tocCompSize = tocComp.size();
        hdr.numGenomes = genomes.size();
        pwriteFull(fd, &hdr, sizeof(hdr), 0);

        filePath = outPath;
        isSharded = false;
        for (ChalGenome &g : genomes) {
            g.dnaShardPath.clear();
            g.topShardPath.clear();
            g.botShardPath.clear();
        }
        existingTocOffset = tocOffset;
    } catch (...) {
        ::close(fd);
        throw;
    }

    if (::close(fd) != 0) {
        throw chal_exception("Failed closing " + outPath + ": " + std::strerror(errno));
    }
}

void ChalAlignment::buildCompressedTopAndBotBlobs(int32_t gIdx,
                                                  int numThreads,
                                                  int zstdLevel,
                                                  std::vector<uint8_t> &outTopComp,
                                                  uint64_t &outTopRawSize,
                                                  std::vector<uint8_t> &outBotComp,
                                                  uint64_t &outBotRawSize) {
    outTopComp.clear();
    outBotComp.clear();
    outTopRawSize = 0;
    outBotRawSize = 0;

    loadGenomeTop(gIdx, numThreads);
    loadGenomeBot(gIdx, numThreads);
    ChalGenome &g = genomes[static_cast<size_t>(gIdx)];
    if (g.needsParseCrossLink && g.topLoaded && g.botLoaded) {
        updateGenomeParseInfo(g, numThreads);
        g.needsParseCrossLink = false;
    }

    if (g.numTopSegs > 0) {
        std::vector<uint8_t> rawTop = serializeTopSoA(g);
        outTopRawSize = rawTop.size();
        if (!rawTop.empty()) {
            outTopComp = compressParallelZstd(rawTop.data(), rawTop.size(), numThreads, zstdLevel);
        }
    }
    if (g.numBotSegs > 0) {
        std::vector<uint8_t> rawBot = serializeBotSoA(g);
        outBotRawSize = rawBot.size();
        if (!rawBot.empty()) {
            outBotComp = compressParallelZstd(rawBot.data(), rawBot.size(), numThreads, zstdLevel);
        }
    }

    /* Release uncompressed segment arrays immediately to keep peak RAM bounded. */
    std::vector<hal_index_t>().swap(g.topStart);
    std::vector<hal_index_t>().swap(g.topParent);
    std::vector<hal_index_t>().swap(g.topBottomParse);
    std::vector<hal_index_t>().swap(g.topNextParalogy);
    std::vector<uint8_t>().swap(g.topParentRev);
    g.topLoaded = false;

    std::vector<hal_index_t>().swap(g.botStart);
    std::vector<hal_index_t>().swap(g.botTopParse);
    std::vector<hal_index_t>().swap(g.botChildIdx);
    std::vector<uint8_t>().swap(g.botChildRev);
    g.botLoaded = false;
}

void ChalAlignment::copyBlobRangeToFd(const std::string &srcPath,
                                      const BlobLoc &srcLoc,
                                      int dstFd,
                                      uint64_t dstOffset) {
    if (srcLoc.rawSize == 0 || srcLoc.compSize == 0) return;
    int sfd = ::open(srcPath.c_str(), O_RDONLY);
    if (sfd < 0) {
        throw chal_exception("Unable to open shard blob source " + srcPath + ": " + std::strerror(errno));
    }
    try {
        constexpr size_t kChunk = 8ULL << 20;
        std::vector<uint8_t> buf(std::min<size_t>(kChunk, static_cast<size_t>(srcLoc.compSize)));
        uint64_t done = 0;
        while (done < srcLoc.compSize) {
            size_t n = static_cast<size_t>(std::min<uint64_t>(buf.size(), srcLoc.compSize - done));
            preadFull(sfd, buf.data(), n, srcLoc.offset + done);
            pwriteFull(dstFd, buf.data(), n, dstOffset + done);
            done += n;
        }
    } catch (...) {
        ::close(sfd);
        throw;
    }
    ::close(sfd);
}

void ChalAlignment::writeBufferToFd(int dstFd, const uint8_t *data, size_t len, uint64_t dstOffset) {
    if (len == 0) return;
    pwriteFull(dstFd, data, len, dstOffset);
}

void ChalAlignment::writeMonolithicTocAndHeader(const std::string &outPath,
                                                uint64_t tocOffset,
                                                int numThreads,
                                                int zstdLevel) {
    int fd = ::open(outPath.c_str(), O_RDWR);
    if (fd < 0) {
        throw chal_exception("Unable to open " + outPath + " for TOC finalize: " + std::strerror(errno));
    }
    try {
        ByteWriter tw;
        tw.writePod<int32_t>(rootGenomeIdx);
        tw.writeMap(metaData);
        tw.writePod<uint32_t>(static_cast<uint32_t>(genomes.size()));
        for (const ChalGenome &g : genomes) {
            tw.writeStr(g.name);
            tw.writePod<int32_t>(g.genomeIdx);
            tw.writePod<int32_t>(g.parentGenomeIdx);
            tw.writePod<double>(g.branchLength);
            tw.writePod<uint32_t>(static_cast<uint32_t>(g.childGenomeIdxs.size()));
            for (int32_t c : g.childGenomeIdxs) {
                tw.writePod<int32_t>(c);
            }
            tw.writePod<uint64_t>(g.totalSequenceLength);
            tw.writePod<uint64_t>(g.numTopSegs);
            tw.writePod<uint64_t>(g.numBotSegs);
            tw.writePod<uint32_t>(g.botNumChildren);
            tw.writeMap(g.metaData);
            tw.writePod<BlobLoc>(g.dnaBlob);
            tw.writePod<BlobLoc>(g.topBlob);
            tw.writePod<BlobLoc>(g.botBlob);

            tw.writePod<uint32_t>(static_cast<uint32_t>(g.sequences.size()));
            for (const ChalSequence &seq : g.sequences) {
                tw.writeStr(seq.name);
                tw.writePod<hal_index_t>(seq.startPos);
                tw.writePod<hal_size_t>(seq.length);
                tw.writePod<hal_index_t>(seq.topSegStart);
                tw.writePod<hal_size_t>(seq.numTopSegs);
                tw.writePod<hal_index_t>(seq.botSegStart);
                tw.writePod<hal_size_t>(seq.numBotSegs);
            }
        }

        std::vector<uint8_t> tocComp = compressParallelZstd(tw.buf.data(), tw.buf.size(), numThreads, zstdLevel);
        pwriteFull(fd, tocComp.data(), tocComp.size(), tocOffset);
        uint64_t finalEnd = tocOffset + tocComp.size();
        if (::ftruncate(fd, static_cast<off_t>(finalEnd)) != 0) {
            throw chal_exception(std::string("ftruncate failed: ") + std::strerror(errno));
        }

        FileHeader hdr{};
        std::memcpy(hdr.magic, CHAL_MAGIC, 8);
        hdr.version = CHAL_VERSION;
        hdr.flags = 1;
        hdr.tocOffset = tocOffset;
        hdr.tocRawSize = tw.buf.size();
        hdr.tocCompSize = tocComp.size();
        hdr.numGenomes = genomes.size();
        pwriteFull(fd, &hdr, sizeof(hdr), 0);

        filePath = outPath;
        isSharded = false;
        existingTocOffset = tocOffset;
    } catch (...) {
        ::close(fd);
        throw;
    }
    if (::close(fd) != 0) {
        throw chal_exception("Failed closing " + outPath + ": " + std::strerror(errno));
    }
}

namespace {

std::string dirnameOfPath(const std::string &p) {
    size_t slash = p.find_last_of('/');
    return (slash == std::string::npos) ? "." : p.substr(0, slash);
}

bool resolveShardedManifestPath(const std::string &inPath, std::string &outManifestPath) {
    struct stat st{};
    if (::stat(inPath.c_str(), &st) != 0) {
        return false;
    }
    std::string cand = inPath;
    if (S_ISDIR(st.st_mode)) {
        while (cand.size() > 1 && cand.back() == '/') cand.pop_back();
        cand += "/manifest.json";
        if (::stat(cand.c_str(), &st) != 0 || !S_ISREG(st.st_mode)) {
            return false;
        }
    } else if (!S_ISREG(st.st_mode) || st.st_size <= 0) {
        return false;
    }

    int fd = ::open(cand.c_str(), O_RDONLY);
    if (fd < 0) return false;
    char head[1024];
    ssize_t n = ::read(fd, head, sizeof(head) - 1);
    ::close(fd);
    if (n <= 0) return false;
    head[n] = '\0';
    size_t i = 0;
    while (i < static_cast<size_t>(n) && std::isspace(static_cast<unsigned char>(head[i]))) ++i;
    if (i >= static_cast<size_t>(n) || head[i] != '{') return false;
    std::string_view sv(head + i, static_cast<size_t>(n) - i);
    if (sv.find("\"shards\"") == std::string_view::npos) return false;
    outManifestPath = cand;
    return true;
}

std::pair<std::vector<std::string>, std::vector<std::string>> parseManifestShardFilesWithRel(const std::string &manifestPath) {
    std::ifstream ifs(manifestPath);
    if (!ifs) {
        throw chal_exception("Unable to open sharded CHAL manifest: " + manifestPath);
    }
    std::string json((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    size_t shPos = json.find("\"shards\"");
    if (shPos == std::string::npos) {
        throw chal_exception("Invalid sharded CHAL manifest (missing \"shards\"): " + manifestPath);
    }
    size_t arrBeg = json.find('[', shPos);
    size_t arrEnd = (arrBeg == std::string::npos) ? std::string::npos : json.find(']', arrBeg);
    if (arrBeg == std::string::npos || arrEnd == std::string::npos || arrEnd <= arrBeg) {
        throw chal_exception("Invalid sharded CHAL manifest (malformed shards array): " + manifestPath);
    }

    const std::string baseDir = dirnameOfPath(manifestPath);
    std::vector<std::string> relPaths;
    std::vector<std::string> fullPaths;
    size_t cur = arrBeg + 1;
    while (cur < arrEnd) {
        size_t fKey = json.find("\"file\"", cur);
        if (fKey == std::string::npos || fKey >= arrEnd) break;
        size_t colon = json.find(':', fKey + 6);
        if (colon == std::string::npos || colon >= arrEnd) break;
        size_t q1 = json.find('"', colon + 1);
        if (q1 == std::string::npos || q1 >= arrEnd) break;
        size_t q2 = json.find('"', q1 + 1);
        if (q2 == std::string::npos || q2 >= arrEnd) break;
        std::string rel = json.substr(q1 + 1, q2 - (q1 + 1));
        if (!rel.empty()) {
            relPaths.push_back(rel);
            if (rel[0] == '/') fullPaths.push_back(rel);
            else fullPaths.push_back(baseDir + "/" + rel);
        }
        cur = q2 + 1;
    }
    if (fullPaths.empty()) {
        throw chal_exception("Sharded CHAL manifest contains 0 shard files: " + manifestPath);
    }
    return {std::move(relPaths), std::move(fullPaths)};
}

struct ManifestTocFileHeader {
    char magic[8];
    uint32_t version;
    uint32_t flags;
    uint64_t rawSize;
    uint64_t compSize;
};

static bool checkManifestTocMagic(const std::string &path) {
    struct stat st{};
    if (::stat(path.c_str(), &st) != 0 || !S_ISREG(st.st_mode) || st.st_size < static_cast<off_t>(sizeof(ManifestTocFileHeader))) {
        return false;
    }
    int fd = ::open(path.c_str(), O_RDONLY);
    if (fd < 0) return false;
    char magic[8] = {0};
    ssize_t n = ::read(fd, magic, 8);
    ::close(fd);
    return (n == 8 && std::memcmp(magic, CHAL_MANIFEST_TOC_MAGIC, 8) == 0);
}

ChalAlignment openSingleChalToc(const std::string &inPath, int numThreads) {
    int fd = ::open(inPath.c_str(), O_RDONLY);
    if (fd < 0) {
        throw chal_exception("Unable to open " + inPath + ": " + std::strerror(errno));
    }

    ChalAlignment aln;
    aln.filePath = inPath;
    try {
        FileHeader hdr{};
        preadFull(fd, &hdr, sizeof(hdr), 0);
        if (std::memcmp(hdr.magic, CHAL_MAGIC, 8) != 0) {
            throw chal_exception(inPath + " is not a valid CHAL archive");
        }
        if (hdr.version != CHAL_VERSION) {
            throw chal_exception("Unsupported CHAL version in " + inPath);
        }
        aln.existingTocOffset = hdr.tocOffset;

        std::vector<uint8_t> tocComp(hdr.tocCompSize);
        preadFull(fd, tocComp.data(), hdr.tocCompSize, hdr.tocOffset);
        std::vector<uint8_t> tocRaw(hdr.tocRawSize);
        decompressParallelZstd(tocComp.data(), tocComp.size(), tocRaw.data(), hdr.tocRawSize, numThreads);

        ByteReader tr(tocRaw.data(), tocRaw.size());
        aln.rootGenomeIdx = tr.readPod<int32_t>();
        aln.metaData = tr.readMap();
        uint32_t nGen = tr.readPod<uint32_t>();
        aln.genomes.resize(nGen);
        aln.genomeNameMap.reserve(nGen * 2 + 1);

        for (uint32_t i = 0; i < nGen; ++i) {
            ChalGenome &g = aln.genomes[i];
            g.name = tr.readStr();
            g.genomeIdx = tr.readPod<int32_t>();
            g.parentGenomeIdx = tr.readPod<int32_t>();
            g.branchLength = tr.readPod<double>();
            uint32_t nChild = tr.readPod<uint32_t>();
            g.childGenomeIdxs.resize(nChild);
            for (uint32_t c = 0; c < nChild; ++c) {
                g.childGenomeIdxs[c] = tr.readPod<int32_t>();
            }
            g.totalSequenceLength = tr.readPod<uint64_t>();
            g.numTopSegs = tr.readPod<uint64_t>();
            g.numBotSegs = tr.readPod<uint64_t>();
            g.botNumChildren = tr.readPod<uint32_t>();
            g.metaData = tr.readMap();
            g.dnaBlob = tr.readPod<BlobLoc>();
            g.topBlob = tr.readPod<BlobLoc>();
            g.botBlob = tr.readPod<BlobLoc>();

            uint32_t nSeq = tr.readPod<uint32_t>();
            g.sequences.resize(nSeq);
            for (uint32_t s = 0; s < nSeq; ++s) {
                ChalSequence &seq = g.sequences[s];
                seq.name = tr.readStr();
                seq.startPos = tr.readPod<hal_index_t>();
                seq.length = tr.readPod<hal_size_t>();
                seq.topSegStart = tr.readPod<hal_index_t>();
                seq.numTopSegs = tr.readPod<hal_size_t>();
                seq.botSegStart = tr.readPod<hal_index_t>();
                seq.numBotSegs = tr.readPod<hal_size_t>();
            }
            g.rebuildSequenceIndex();
            aln.genomeNameMap[g.name] = static_cast<int32_t>(i);
        }
    } catch (...) {
        ::close(fd);
        throw;
    }
    ::close(fd);
    return aln;
}

ChalAlignment stitchShardedChalTocs(const std::string &inPath,
                                    const std::vector<std::string> &shardFullPaths,
                                    const std::vector<std::string> &shardRelPaths,
                                    int numThreads,
                                    std::vector<int32_t> *outDnaShardIdx = nullptr,
                                    std::vector<int32_t> *outTopShardIdx = nullptr,
                                    std::vector<int32_t> *outBotShardIdx = nullptr) {
    const size_t nShards = shardFullPaths.size();
    std::vector<ChalAlignment> subs(nShards);
    std::string parErr;
#pragma omp parallel for num_threads(std::max(1, numThreads)) schedule(dynamic, 16) if (nShards >= 8 && numThreads > 1)
    for (size_t si = 0; si < nShards; ++si) {
        try {
            subs[si] = openSingleChalToc(shardFullPaths[si], 1);
        } catch (const std::exception &e) {
#pragma omp critical
            {
                if (parErr.empty()) parErr = e.what();
            }
        }
    }
    if (!parErr.empty()) throw chal_exception(parErr);

    ChalAlignment aln;
    aln.filePath = inPath;
    aln.isSharded = true;
    aln.existingTocOffset = 0;
    aln.fdPool = std::make_shared<ShardFdPool>();
    aln.genomes.reserve(nShards * 2 + 1);
    aln.genomeNameMap.reserve(nShards * 4 + 1);
    if (outDnaShardIdx) outDnaShardIdx->reserve(nShards * 2 + 1);
    if (outTopShardIdx) outTopShardIdx->reserve(nShards * 2 + 1);
    if (outBotShardIdx) outBotShardIdx->reserve(nShards * 2 + 1);
    (void)shardRelPaths;

    for (size_t si = 0; si < nShards; ++si) {
        const std::string &shardPath = shardFullPaths[si];
        ChalAlignment &sub = subs[si];
        if (sub.rootGenomeIdx < 0 || sub.genomes.empty()) {
            throw chal_exception("Empty shard CHAL archive: " + shardPath);
        }
        for (const auto &kv : sub.metaData) {
            if (!aln.metaData.count(kv.first)) {
                aln.metaData.emplace(kv.first, kv.second);
            }
        }

        const ChalGenome &subRoot = sub.genomes[static_cast<size_t>(sub.rootGenomeIdx)];
        int32_t mainRootIdx = -1;
        if (aln.genomes.empty()) {
            mainRootIdx = aln.addRootGenome(subRoot.name);
            if (outDnaShardIdx) outDnaShardIdx->push_back(static_cast<int32_t>(si));
            if (outTopShardIdx) outTopShardIdx->push_back(-1);
            if (outBotShardIdx) outBotShardIdx->push_back(static_cast<int32_t>(si));
            ChalGenome &rg = aln.genomes[static_cast<size_t>(mainRootIdx)];
            rg.totalSequenceLength = subRoot.totalSequenceLength;
            rg.sequences = subRoot.sequences;
            rg.rebuildSequenceIndex();
            rg.metaData = subRoot.metaData;
            rg.numTopSegs = subRoot.numTopSegs;
            rg.numBotSegs = subRoot.numBotSegs;
            rg.botNumChildren = subRoot.botNumChildren;
            rg.dnaBlob = subRoot.dnaBlob;
            rg.dnaShardPath = shardPath;
            rg.botBlob = subRoot.botBlob;
            rg.botShardPath = shardPath;
            rg.needsParseCrossLink = false;
        } else {
            mainRootIdx = aln.getGenomeIdx(subRoot.name);
            if (mainRootIdx < 0) {
                throw chal_exception("Sharded CHAL stitch error: internal ancestor '" + subRoot.name +
                                     "' in " + shardPath + " was not introduced by any parent shard");
            }
            ChalGenome &rg = aln.genomes[static_cast<size_t>(mainRootIdx)];
            if (rg.totalSequenceLength != subRoot.totalSequenceLength) {
                throw chal_exception("Sharded CHAL sequence length mismatch on ancestor " + subRoot.name);
            }
            std::unordered_map<std::string, hal_size_t> botCounts;
            botCounts.reserve(subRoot.sequences.size() * 2 + 1);
            for (const ChalSequence &s : subRoot.sequences) {
                botCounts[s.name] = s.numBotSegs;
            }
            hal_index_t botCursor = 0;
            for (size_t neIdx : rg.nonEmptySeqIdxs) {
                ChalSequence &seq = rg.sequences[neIdx];
                seq.botSegStart = botCursor;
                auto bit = botCounts.find(seq.name);
                if (bit != botCounts.end()) {
                    seq.numBotSegs = bit->second;
                }
                botCursor += static_cast<hal_index_t>(seq.numBotSegs);
            }
            rg.numBotSegs = subRoot.numBotSegs;
            rg.botNumChildren = subRoot.botNumChildren;
            rg.botBlob = subRoot.botBlob;
            rg.botShardPath = shardPath;
            rg.needsParseCrossLink = (rg.numTopSegs > 0 && rg.numBotSegs > 0);
            if (outBotShardIdx) (*outBotShardIdx)[static_cast<size_t>(mainRootIdx)] = static_cast<int32_t>(si);
        }

        for (int32_t scIdx : subRoot.childGenomeIdxs) {
            const ChalGenome &sc = sub.genomes[static_cast<size_t>(scIdx)];
            int32_t cIdx = aln.addLeafGenome(sc.name, subRoot.name, sc.branchLength);
            if (outDnaShardIdx) outDnaShardIdx->push_back(static_cast<int32_t>(si));
            if (outTopShardIdx) outTopShardIdx->push_back(static_cast<int32_t>(si));
            if (outBotShardIdx) outBotShardIdx->push_back(-1);
            ChalGenome &cg = aln.genomes[static_cast<size_t>(cIdx)];
            cg.totalSequenceLength = sc.totalSequenceLength;
            cg.sequences = sc.sequences;
            cg.rebuildSequenceIndex();
            cg.metaData = sc.metaData;
            cg.numTopSegs = sc.numTopSegs;
            cg.numBotSegs = 0;
            cg.botNumChildren = 0;
            cg.dnaBlob = sc.dnaBlob;
            cg.dnaShardPath = shardPath;
            cg.topBlob = sc.topBlob;
            cg.topShardPath = shardPath;
            cg.needsParseCrossLink = false;
        }
        sub.genomes.clear();
    }
    return aln;
}

ChalAlignment openShardedChalManifest(const std::string &inPath,
                                      const std::string &manifestPath,
                                      bool loadAll,
                                      int numThreads) {
    auto [relFiles, fullFiles] = parseManifestShardFilesWithRel(manifestPath);
    ChalAlignment aln = stitchShardedChalTocs(inPath, fullFiles, relFiles, numThreads);
    if (loadAll) {
        aln.loadAllArrays(numThreads);
    }
    return aln;
}

} // namespace

bool ChalAlignment::resolveManifestTocPath(const std::string &inPath,
                                           std::string &outTocPath,
                                           std::string &outBaseDir) {
    if (const char *ign = std::getenv("RC_CHAL_IGNORE_MANIFEST_TOC"); ign && ign[0] == '1') {
        return false;
    }
    struct stat st{};
    if (::stat(inPath.c_str(), &st) != 0) return false;

    if (S_ISDIR(st.st_mode)) {
        std::string dir = inPath;
        while (dir.size() > 1 && dir.back() == '/') dir.pop_back();
        std::string cand = dir + "/manifest.toc.zst";
        if (checkManifestTocMagic(cand)) {
            outTocPath = std::move(cand);
            outBaseDir = std::move(dir);
            return true;
        }
        return false;
    }
    if (S_ISREG(st.st_mode)) {
        if (checkManifestTocMagic(inPath)) {
            outTocPath = inPath;
            outBaseDir = dirnameOfPath(inPath);
            return true;
        }
        std::string mfPath;
        if (resolveShardedManifestPath(inPath, mfPath)) {
            std::string dir = dirnameOfPath(mfPath);
            std::string cand = dir + "/manifest.toc.zst";
            if (checkManifestTocMagic(cand)) {
                outTocPath = std::move(cand);
                outBaseDir = std::move(dir);
                return true;
            }
        }
    }
    return false;
}

void ChalAlignment::buildShardedManifestToc(const std::string &manifestJsonPath, int numThreads, int zstdLevel) {
    auto [relFiles, fullFiles] = parseManifestShardFilesWithRel(manifestJsonPath);
    std::vector<int32_t> dnaShardIdx, topShardIdx, botShardIdx;
    ChalAlignment aln = stitchShardedChalTocs(manifestJsonPath, fullFiles, relFiles, numThreads,
                                              &dnaShardIdx, &topShardIdx, &botShardIdx);

    ByteWriter tw;
    tw.writePod<int32_t>(aln.rootGenomeIdx);
    tw.writeMap(aln.metaData);
    tw.writePod<uint32_t>(static_cast<uint32_t>(relFiles.size()));
    for (const std::string &rel : relFiles) {
        tw.writeStr(rel);
    }
    tw.writePod<uint32_t>(static_cast<uint32_t>(aln.genomes.size()));
    for (size_t i = 0; i < aln.genomes.size(); ++i) {
        const ChalGenome &g = aln.genomes[i];
        tw.writeStr(g.name);
        tw.writePod<int32_t>(g.genomeIdx);
        tw.writePod<int32_t>(g.parentGenomeIdx);
        tw.writePod<double>(g.branchLength);
        tw.writePod<uint32_t>(static_cast<uint32_t>(g.childGenomeIdxs.size()));
        for (int32_t c : g.childGenomeIdxs) {
            tw.writePod<int32_t>(c);
        }
        tw.writePod<uint64_t>(g.totalSequenceLength);
        tw.writePod<uint64_t>(g.numTopSegs);
        tw.writePod<uint64_t>(g.numBotSegs);
        tw.writePod<uint32_t>(g.botNumChildren);
        tw.writeMap(g.metaData);
        tw.writePod<BlobLoc>(g.dnaBlob);
        tw.writePod<int32_t>(dnaShardIdx[i]);
        tw.writePod<BlobLoc>(g.topBlob);
        tw.writePod<int32_t>(topShardIdx[i]);
        tw.writePod<BlobLoc>(g.botBlob);
        tw.writePod<int32_t>(botShardIdx[i]);
        tw.writePod<uint8_t>(g.needsParseCrossLink ? 1u : 0u);

        tw.writePod<uint32_t>(static_cast<uint32_t>(g.sequences.size()));
        for (const ChalSequence &seq : g.sequences) {
            tw.writeStr(seq.name);
            tw.writePod<hal_index_t>(seq.startPos);
            tw.writePod<hal_size_t>(seq.length);
            tw.writePod<hal_index_t>(seq.topSegStart);
            tw.writePod<hal_size_t>(seq.numTopSegs);
            tw.writePod<hal_index_t>(seq.botSegStart);
            tw.writePod<hal_size_t>(seq.numBotSegs);
        }
    }

    std::vector<uint8_t> comp = compressParallelZstd(tw.buf.data(), tw.buf.size(), numThreads, zstdLevel);
    ManifestTocFileHeader hdr{};
    std::memcpy(hdr.magic, CHAL_MANIFEST_TOC_MAGIC, 8);
    hdr.version  = CHAL_MANIFEST_TOC_VERSION;
    hdr.flags    = 0u;
    hdr.rawSize  = tw.buf.size();
    hdr.compSize = comp.size();

    const std::string baseDir = dirnameOfPath(manifestJsonPath);
    const std::string dstPath = baseDir + "/manifest.toc.zst";
    const std::string tmpPath = dstPath + ".tmp." + std::to_string(static_cast<unsigned long>(::getpid()));

    int fd = ::open(tmpPath.c_str(), O_CREAT | O_TRUNC | O_WRONLY, 0644);
    if (fd < 0) {
        throw chal_exception("Unable to create " + tmpPath + ": " + std::strerror(errno));
    }
    try {
        pwriteFull(fd, &hdr, sizeof(hdr), 0);
        if (!comp.empty()) {
            pwriteFull(fd, comp.data(), comp.size(), sizeof(hdr));
        }
    } catch (...) {
        ::close(fd);
        ::unlink(tmpPath.c_str());
        throw;
    }
    if (::close(fd) != 0) {
        ::unlink(tmpPath.c_str());
        throw chal_exception("Failed closing " + tmpPath + ": " + std::strerror(errno));
    }
    if (::rename(tmpPath.c_str(), dstPath.c_str()) != 0) {
        ::unlink(tmpPath.c_str());
        throw chal_exception("Failed renaming " + tmpPath + " -> " + dstPath + ": " + std::strerror(errno));
    }
}

ChalAlignment ChalAlignment::openFromManifestTocBytes(const std::string &baseDir,
                                                      const uint8_t *bytes,
                                                      size_t len,
                                                      bool loadAll,
                                                      int numThreads) {
    if (!bytes || len < sizeof(ManifestTocFileHeader)) {
        throw chal_exception("Truncated manifest.toc.zst header");
    }
    ManifestTocFileHeader hdr{};
    std::memcpy(&hdr, bytes, sizeof(hdr));
    if (std::memcmp(hdr.magic, CHAL_MANIFEST_TOC_MAGIC, 8) != 0) {
        throw chal_exception("Invalid manifest.toc.zst magic");
    }
    if (hdr.version != CHAL_MANIFEST_TOC_VERSION) {
        throw chal_exception("Unsupported manifest.toc.zst version");
    }
    if (sizeof(hdr) + hdr.compSize > len) {
        throw chal_exception("Truncated manifest.toc.zst compressed payload");
    }

    std::vector<uint8_t> raw(hdr.rawSize);
    if (hdr.rawSize > 0) {
        decompressParallelZstd(bytes + sizeof(hdr), static_cast<size_t>(hdr.compSize),
                               raw.data(), static_cast<size_t>(hdr.rawSize), numThreads);
    }

    ByteReader tr(raw.data(), raw.size());
    ChalAlignment aln;
    aln.filePath = baseDir;
    aln.isSharded = true;
    aln.existingTocOffset = 0;
    aln.fdPool = std::make_shared<ShardFdPool>();
    aln.rootGenomeIdx = tr.readPod<int32_t>();
    aln.metaData = tr.readMap();

    const uint32_t nShards = tr.readPod<uint32_t>();
    std::vector<std::string> fullShardPaths(nShards);
    for (uint32_t s = 0; s < nShards; ++s) {
        std::string rel = tr.readStr();
        if (!rel.empty() && rel[0] == '/') fullShardPaths[s] = std::move(rel);
        else fullShardPaths[s] = baseDir + "/" + rel;
    }

    const uint32_t nGen = tr.readPod<uint32_t>();
    aln.genomes.resize(nGen);
    aln.genomeNameMap.reserve(nGen * 2 + 1);
    for (uint32_t i = 0; i < nGen; ++i) {
        ChalGenome &g = aln.genomes[i];
        g.name = tr.readStr();
        g.genomeIdx = tr.readPod<int32_t>();
        g.parentGenomeIdx = tr.readPod<int32_t>();
        g.branchLength = tr.readPod<double>();
        const uint32_t nChild = tr.readPod<uint32_t>();
        g.childGenomeIdxs.resize(nChild);
        for (uint32_t c = 0; c < nChild; ++c) {
            g.childGenomeIdxs[c] = tr.readPod<int32_t>();
        }
        g.totalSequenceLength = tr.readPod<uint64_t>();
        g.numTopSegs = tr.readPod<uint64_t>();
        g.numBotSegs = tr.readPod<uint64_t>();
        g.botNumChildren = tr.readPod<uint32_t>();
        g.metaData = tr.readMap();
        g.dnaBlob = tr.readPod<BlobLoc>();
        const int32_t dnaSi = tr.readPod<int32_t>();
        if (dnaSi >= 0 && static_cast<uint32_t>(dnaSi) < nShards) g.dnaShardPath = fullShardPaths[static_cast<size_t>(dnaSi)];
        g.topBlob = tr.readPod<BlobLoc>();
        const int32_t topSi = tr.readPod<int32_t>();
        if (topSi >= 0 && static_cast<uint32_t>(topSi) < nShards) g.topShardPath = fullShardPaths[static_cast<size_t>(topSi)];
        g.botBlob = tr.readPod<BlobLoc>();
        const int32_t botSi = tr.readPod<int32_t>();
        if (botSi >= 0 && static_cast<uint32_t>(botSi) < nShards) g.botShardPath = fullShardPaths[static_cast<size_t>(botSi)];
        g.needsParseCrossLink = (tr.readPod<uint8_t>() != 0u);

        const uint32_t nSeq = tr.readPod<uint32_t>();
        g.sequences.resize(nSeq);
        for (uint32_t s = 0; s < nSeq; ++s) {
            ChalSequence &seq = g.sequences[s];
            seq.name = tr.readStr();
            seq.startPos = tr.readPod<hal_index_t>();
            seq.length = tr.readPod<hal_size_t>();
            seq.topSegStart = tr.readPod<hal_index_t>();
            seq.numTopSegs = tr.readPod<hal_size_t>();
            seq.botSegStart = tr.readPod<hal_index_t>();
            seq.numBotSegs = tr.readPod<hal_size_t>();
        }
        aln.genomeNameMap[g.name] = static_cast<int32_t>(i);
    }

#pragma omp parallel for num_threads(std::max(1, numThreads)) schedule(dynamic, 16) if (nGen >= 32 && numThreads > 1)
    for (uint32_t i = 0; i < nGen; ++i) {
        aln.genomes[i].rebuildSequenceIndex();
    }

    if (loadAll) {
        aln.loadAllArrays(numThreads);
    }
    return aln;
}

ChalAlignment ChalAlignment::open(const std::string &inPath, bool loadAll, int numThreads) {
    std::string tocPath, baseDir;
    if (resolveManifestTocPath(inPath, tocPath, baseDir)) {
        int fd = ::open(tocPath.c_str(), O_RDONLY);
        if (fd >= 0) {
            struct stat st{};
            if (::fstat(fd, &st) == 0 && st.st_size >= static_cast<off_t>(sizeof(ManifestTocFileHeader))) {
                std::vector<uint8_t> bytes(static_cast<size_t>(st.st_size));
                try {
                    preadFull(fd, bytes.data(), bytes.size(), 0);
                } catch (...) {
                    ::close(fd);
                    throw;
                }
                ::close(fd);
                return openFromManifestTocBytes(baseDir, bytes.data(), bytes.size(), loadAll, numThreads);
            }
            ::close(fd);
        }
    }
    std::string manifestPath;
    if (resolveShardedManifestPath(inPath, manifestPath)) {
        return openShardedChalManifest(inPath, manifestPath, loadAll, numThreads);
    }
    ChalAlignment aln = openSingleChalToc(inPath, numThreads);
    if (loadAll) {
        aln.loadAllArrays(numThreads);
    }
    return aln;
}

// ============================================================================
// Format Detection, Stock HAL Fallback, & Utilities
// ============================================================================
AlignmentFileFormat detectAlignmentFormat(const std::string &path) {
    struct stat st{};
    if (::stat(path.c_str(), &st) != 0) {
        return AlignmentFileFormat::MISSING;
    }
    std::string tocPath, baseDir;
    if (ChalAlignment::resolveManifestTocPath(path, tocPath, baseDir)) {
        return AlignmentFileFormat::CHAL;
    }
    std::string mf;
    if (resolveShardedManifestPath(path, mf)) {
        return AlignmentFileFormat::CHAL;
    }
    if (S_ISDIR(st.st_mode)) {
        return AlignmentFileFormat::UNKNOWN;
    }
    if (st.st_size == 0) {
        return AlignmentFileFormat::EMPTY;
    }
    int fd = ::open(path.c_str(), O_RDONLY);
    if (fd < 0) {
        return AlignmentFileFormat::UNKNOWN;
    }
    char magic[8] = {0};
    ssize_t n = ::read(fd, magic, 8);
    ::close(fd);
    if (n >= 8 && std::memcmp(magic, CHAL_MAGIC, 8) == 0) {
        return AlignmentFileFormat::CHAL;
    }
    static constexpr char kHdf5Magic[5] = {'\x89', 'H', 'D', 'F', '\r'};
    if (n >= 5 && std::memcmp(magic, kHdf5Magic, 5) == 0) {
        return AlignmentFileFormat::HDF5_HAL;
    }
    return AlignmentFileFormat::UNKNOWN;
}

namespace {

std::string realpathStr(const std::string &p) {
    char resolved[PATH_MAX];
    if (::realpath(p.c_str(), resolved) != nullptr) {
        return std::string(resolved);
    }
    return p;
}

std::string dirnameStr(const std::string &p) {
    size_t slash = p.find_last_of('/');
    return (slash == std::string::npos) ? "." : p.substr(0, slash);
}

} // namespace

[[noreturn]] void execStockHalTool(const char *toolName, int argc, char **argv) {
    // Identify self binary & self directory so we don't exec ourselves in an infinite loop
    std::string selfExe = realpathStr("/proc/self/exe");
    std::string selfLinkDir;
    if (argc > 0 && argv[0] != nullptr) {
        std::string a0(argv[0]);
        if (a0.find('/') != std::string::npos) {
            char absDir[PATH_MAX];
            std::string d = dirnameStr(a0);
            if (::realpath(d.c_str(), absDir) != nullptr) {
                selfLinkDir = absDir;
            }
        }
    }

    auto tryCandidate = [&](const std::string &cand) {
        if (::access(cand.c_str(), X_OK) != 0) {
            return;
        }
        if (realpathStr(cand) == selfExe) {
            return;
        }
        std::vector<char *> newArgv(static_cast<size_t>(argc) + 1, nullptr);
        newArgv[0] = const_cast<char *>(cand.c_str());
        for (int i = 1; i < argc; ++i) {
            newArgv[static_cast<size_t>(i)] = argv[i];
        }
        ::execv(cand.c_str(), newArgv.data());
    };

    if (const char *envDir = std::getenv("REAL_HAL_BIN_DIR")) {
        if (*envDir != '\0') {
            tryCandidate(std::string(envDir) + "/" + toolName);
        }
    }
    if (const char *pathEnv = std::getenv("PATH")) {
        for (const std::string &dir : splitChar(pathEnv, ':')) {
            if (dir.empty()) {
                continue;
            }
            char absDir[PATH_MAX];
            if (!selfLinkDir.empty() && ::realpath(dir.c_str(), absDir) != nullptr && selfLinkDir == absDir) {
                continue;
            }
            tryCandidate(dir + "/" + toolName);
        }
    }

    std::fprintf(stderr, "rabbit-cactus %s error: input is an HDF5 .hal file, and no fallback stock '%s' binary was found on PATH or REAL_HAL_BIN_DIR.\n",
                 toolName, toolName);
    std::exit(1);
}

int resolveThreadCount(int requestedThreads) {
    if (requestedThreads > 0) {
        return requestedThreads;
    }
    for (const char *var : {"RABBIT_CHAL_THREADS", "CACTUS_CHAL_THREADS", "OMP_NUM_THREADS"}) {
        if (const char *v = std::getenv(var)) {
            int n = std::atoi(v);
            if (n > 0) {
                return n;
            }
        }
    }
    int maxP = omp_get_max_threads();
    return std::max(1, std::min(maxP, 32));
}

std::vector<std::string> splitChar(const std::string &s, char delim) {
    std::vector<std::string> out;
    size_t start = 0;
    while (start <= s.size()) {
        size_t pos = s.find(delim, start);
        if (pos == std::string::npos) {
            if (start < s.size()) {
                out.push_back(s.substr(start));
            }
            break;
        }
        out.push_back(s.substr(start, pos - start));
        start = pos + 1;
    }
    return out;
}

} // namespace chal
