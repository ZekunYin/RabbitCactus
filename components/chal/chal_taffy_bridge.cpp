#include "chal_taffy_bridge.h"

#include <algorithm>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <mutex>
#include <unordered_map>

#include "../../deps/libdeflate/libdeflate.h"

extern "C" {
#include "taffy/inc/taf.h"
#include "taffy/inc/block_reader.h"
#include "sonLib.h"
#include "bioioC.h"
void rc_taffy_warmup_abpoa_params(void);
}

namespace {

/* ---- Global handle table for CLI `taffy norm -a <file.chal>` ---- */
struct OpenChalEntry {
    std::unique_ptr<chal::ChalAlignment> aln;
};

static std::mutex g_chalMutex;
static std::vector<OpenChalEntry> g_openChals;

static const chal::ChalAlignment *getChalByHandle(int handle) {
    if (handle < 0 || static_cast<size_t>(handle) >= g_openChals.size()) {
        return nullptr;
    }
    return g_openChals[static_cast<size_t>(handle)].aln.get();
}

/* Extract DNA substring [start, start + length) from ChalAlignment in O(1) */
static char *extractChalFragment(const chal::ChalAlignment &aln,
                                 const char *sequenceName,
                                 int64_t start,
                                 int64_t length,
                                 stSet *halSpeciesOrNull) {
    if (length <= 0) {
        return stString_copy("");
    }
    std::string full(sequenceName);
    const chal::ChalGenome *foundGenome = nullptr;
    std::string chromName;

    if (halSpeciesOrNull != nullptr) {
        char *sp = extract_genome_name(sequenceName, halSpeciesOrNull, nullptr);
        if (!sp) return nullptr;
        auto itG = aln.genomeNameMap.find(sp);
        if (itG != aln.genomeNameMap.end()) {
            foundGenome = &aln.genomes[itG->second];
            size_t spLen = std::strlen(sp);
            if (full.size() > spLen + 1 && full[spLen] == '.') {
                chromName = full.substr(spLen + 1);
            }
        }
        std::free(sp);
    } else {
        /* Greedy longest genome-prefix match before '.' (matches extract_genome_name semantics without stSet) */
        size_t pos = 0;
        while ((pos = full.find('.', pos)) != std::string::npos) {
            std::string cand = full.substr(0, pos);
            auto itG = aln.genomeNameMap.find(cand);
            if (itG != aln.genomeNameMap.end()) {
                foundGenome = &aln.genomes[itG->second];
                chromName   = full.substr(pos + 1);
            }
            ++pos;
        }
    }

    if (!foundGenome || chromName.empty()) {
        return nullptr;
    }
    const chal::ChalSequence *seq = foundGenome->getSequence(chromName);
    if (!seq || start < 0 || static_cast<uint64_t>(start + length) > seq->length) {
        return nullptr;
    }

    char *out = static_cast<char *>(st_malloc(static_cast<size_t>(length) + 1u));
    const chal::hal_index_t globalStart = seq->startPos + start;
    if (!foundGenome->dnaAscii.empty()) {
        std::memcpy(out, foundGenome->dnaAscii.data() + globalStart, static_cast<size_t>(length));
    } else {
        if (!foundGenome->dnaLoaded) {
            static std::mutex s_lazyDnaLocks[64];
            int32_t gIdx = foundGenome->genomeIdx;
            std::lock_guard<std::mutex> lk(s_lazyDnaLocks[static_cast<uint32_t>(gIdx) & 63u]);
            if (!foundGenome->dnaLoaded) {
                const_cast<chal::ChalAlignment &>(aln).loadGenomeDna(gIdx, 1);
            }
        }
        chal::unpackDnaSlice(foundGenome->dnaPacked.data(), globalStart, static_cast<chal::hal_size_t>(length), out);
    }
    out[length] = '\0';
    return out;
}

static void addGapStringsFromChal(const chal::ChalAlignment &aln,
                                  Alignment *alignment,
                                  int64_t maximumGapStringLength) {
    for (Alignment_Row *row = alignment->row; row != nullptr; row = row->n_row) {
        if (row->l_row != nullptr && alignment_row_is_predecessor(row->l_row, row)) {
            const int64_t gapLen = row->start - (row->l_row->start + row->l_row->length);
            if ((maximumGapStringLength < 0 || gapLen <= maximumGapStringLength) && row->left_gap_sequence == nullptr) {
                const int64_t i = row->l_row->start + row->l_row->length;
                char *seqInterval = nullptr;
                if (gapLen == 0) {
                    seqInterval = stString_copy("");
                } else if (row->strand) {
                    seqInterval = extractChalFragment(aln, row->sequence_name, i, gapLen, nullptr);
                } else {
                    char *s = extractChalFragment(aln, row->sequence_name,
                                                  row->sequence_length - i - gapLen, gapLen, nullptr);
                    if (s != nullptr) {
                        seqInterval = stString_reverseComplementString(s);
                        std::free(s);
                    }
                }
                if (seqInterval != nullptr) {
                    row->left_gap_sequence = seqInterval;
                }
            }
        }
    }
}

/* Reentrant lookahead block reader matching taf_norm.c get_next_block_and_remove_gap_columns */
struct NormLookaheadReader {
    BlockReader *reader = nullptr;
    Alignment   *window[3] = {nullptr, nullptr, nullptr};
    int64_t      idx = 0;

    Alignment *nextBlockStripAllGapCols() {
        while (idx < 3) {
            window[idx] = block_reader_next(reader, idx == 0 ? nullptr : window[idx - 1]);
            if (window[idx] == nullptr) {
                break;
            }
            ++idx;
        }
        if (idx == 0) {
            return nullptr;
        }
        Alignment *blk = window[0];
        window[0] = window[1];
        window[1] = window[2];
        window[2] = nullptr;
        --idx;
        alignment_remove_all_gap_columns(blk);
        return blk;
    }
};

/* Exact port of greedy_prune_by_gap from taf_norm.c */
static bool greedyPruneByGap(Alignment *alignment, int64_t maximumGapLength) {
    stHash *rowToSample = stHash_construct2(nullptr, std::free);
    stHash *sampleToCnt = stHash_construct3(stHash_stringKey, stHash_stringEqualKey, nullptr, std::free);
    for (Alignment_Row *row = alignment->row; row != nullptr; row = row->n_row) {
        char *dot = std::strchr(row->sequence_name, '.');
        char *sampleName = dot ? stString_getSubString(row->sequence_name, 0, dot - row->sequence_name)
                               : stString_copy(row->sequence_name);
        stHash_insert(rowToSample, row, sampleName);
        int64_t *cnt = static_cast<int64_t *>(stHash_search(sampleToCnt, sampleName));
        if (!cnt) {
            cnt = static_cast<int64_t *>(st_calloc(1, sizeof(int64_t)));
            stHash_insert(sampleToCnt, sampleName, cnt);
        }
        (*cnt)++;
    }

    bool canPrune = true;
    stList *toPrune = stList_construct();
    stSet *passingOnce = stSet_construct3(stHash_stringKey, stHash_stringEqualKey, nullptr);
    for (Alignment_Row *row = alignment->row; row != nullptr && canPrune; row = row->n_row) {
        int64_t gap = 0;
        if (row->l_row != nullptr && alignment_row_is_predecessor(row->l_row, row)) {
            gap = row->start - (row->l_row->start + row->l_row->length);
        }
        char *sampleName = static_cast<char *>(stHash_search(rowToSample, row));
        if (gap > maximumGapLength) {
            int64_t *cnt = static_cast<int64_t *>(stHash_search(sampleToCnt, sampleName));
            if (cnt != nullptr && *cnt > 1 && row != alignment->row) {
                stList_append(toPrune, row);
            } else {
                canPrune = false;
            }
        } else {
            stSet_insert(passingOnce, sampleName);
        }
    }

    int64_t nPrune = stList_length(toPrune);
    for (int64_t i = 0; canPrune && i < nPrune; ++i) {
        Alignment_Row *r = static_cast<Alignment_Row *>(stList_get(toPrune, i));
        char *sampleName = static_cast<char *>(stHash_search(rowToSample, r));
        if (stSet_search(passingOnce, sampleName) == nullptr) {
            canPrune = false;
        }
    }

    bool pruned = false;
    if (canPrune && nPrune > 0) {
        Alignment_Row **pp = &alignment->row;
        int64_t pIdx = 0;
        Alignment_Row *target = static_cast<Alignment_Row *>(stList_get(toPrune, pIdx));
        while (*pp) {
            if (*pp == target) {
                Alignment_Row *del = *pp;
                *pp = del->n_row;
                alignment_row_destruct(del);
                --alignment->row_number;
                pruned = true;
                if (++pIdx >= nPrune) break;
                target = static_cast<Alignment_Row *>(stList_get(toPrune, pIdx));
            } else {
                pp = &((*pp)->n_row);
            }
        }
    }

    stHash_destruct(rowToSample);
    stHash_destruct(sampleToCnt);
    stList_destruct(toPrune);
    stSet_destruct(passingOnce);
    return pruned;
}

static stList *buildSortPrefixList(const std::vector<std::string> &genomeOrder) {
    if (genomeOrder.empty()) {
        return nullptr;
    }
    stList *list = stList_construct3(0, reinterpret_cast<void (*)(void *)>(sequence_prefix_destruct));
    for (size_t i = 0; i < genomeOrder.size(); ++i) {
        Sequence_Prefix *sp = sequence_prefix_construct(stString_copy(genomeOrder[i].c_str()), static_cast<int64_t>(i));
        stList_append(list, sp);
    }
    stList_sort(list, reinterpret_cast<int (*)(const void *, const void *)>(sequence_prefix_cmp_fn));
    return list;
}

static void emitSortedMafBlock(Alignment *blk, stList *sortPrefixes, LW *outLw) {
    if (sortPrefixes != nullptr) {
        alignment_sort_the_rows(nullptr, blk, sortPrefixes, 1 /*ignore_first_row*/, 1);
    }
    maf_write_block(blk, outLw);
}

/* ---- C hooks required by taffy/taf_norm.c CLI ---- */
static void addFastaToHash(void *fastas, const char *fastaHeader, const char *sequence, int64_t length) {
    (void)length;
    if (stHash_search(static_cast<stHash *>(fastas), const_cast<char *>(fastaHeader)) != nullptr) {
        st_errAbort(const_cast<char *>("Found duplicate sequence header: %s\n"), fastaHeader);
    }
    stHash_insert(static_cast<stHash *>(fastas), stString_copy(fastaHeader), stString_copy(sequence));
}

} // namespace

extern "C" {

stHash *load_sequences_from_fasta_files(char **seq_file_names, int64_t seq_file_number) {
    stHash *fastas = stHash_construct3(stHash_stringKey, stHash_stringEqualKey, std::free, std::free);
    for (int64_t i = 0; i < seq_file_number; ++i) {
        FILE *fh = std::fopen(seq_file_names[i], "r");
        if (!fh) {
            st_errAbort(const_cast<char *>("Unable to open FASTA file: %s\n"), seq_file_names[i]);
        }
        fastaReadToFunction(fh, fastas, addFastaToHash);
        std::fclose(fh);
    }
    return fastas;
}

stSet *load_sequences_from_hal_file(char *hal_file, int *hal_handle) {
    if (chal::detectAlignmentFormat(hal_file) != chal::AlignmentFileFormat::CHAL) {
        st_errAbort(const_cast<char *>("taffy in RabbitCactus expects a CHAL0001 archive (got non-CHAL file: %s).\n"),
                    hal_file);
    }
    auto ptr = std::make_unique<chal::ChalAlignment>(chal::ChalAlignment::open(hal_file, /*loadAll=*/false, /*numThreads=*/4));
    stSet *speciesSet = stSet_construct3(stHash_stringKey, stHash_stringEqualKey, std::free);
    for (const chal::ChalGenome &g : ptr->genomes) {
        stSet_insert(speciesSet, stString_copy(g.name.c_str()));
    }
    std::lock_guard<std::mutex> lk(g_chalMutex);
    *hal_handle = static_cast<int>(g_openChals.size());
    g_openChals.push_back({std::move(ptr)});
    return speciesSet;
}

void alignment_add_gap_strings(Alignment *p_alignment,
                               Alignment *alignment,
                               stHash *fastas,
                               int hal_handle,
                               stSet *hal_species,
                               int64_t maximum_gap_string_length) {
    (void)p_alignment;
    const chal::ChalAlignment *chalAln = (!fastas && hal_handle >= 0) ? getChalByHandle(hal_handle) : nullptr;
    for (Alignment_Row *row = alignment->row; row != nullptr; row = row->n_row) {
        if (row->l_row != nullptr && alignment_row_is_predecessor(row->l_row, row)) {
            int64_t gapLen = row->start - (row->l_row->start + row->l_row->length);
            if ((maximum_gap_string_length < 0 || gapLen <= maximum_gap_string_length) &&
                row->left_gap_sequence == nullptr) {
                int64_t i = row->l_row->start + row->l_row->length;
                char *seqInterval = nullptr;
                if (gapLen == 0) {
                    seqInterval = stString_copy("");
                } else if (fastas != nullptr) {
                    const char *seq = static_cast<const char *>(stHash_search(fastas, row->sequence_name));
                    if (seq != nullptr) {
                        if (row->strand) {
                            seqInterval = stString_getSubString(seq, i, gapLen);
                        } else {
                            char *s = stString_getSubString(seq, row->sequence_length - i - gapLen, gapLen);
                            seqInterval = stString_reverseComplementString(s);
                            std::free(s);
                        }
                    }
                } else if (chalAln != nullptr) {
                    if (row->strand) {
                        seqInterval = extractChalFragment(*chalAln, row->sequence_name, i, gapLen, hal_species);
                    } else {
                        char *s = extractChalFragment(*chalAln, row->sequence_name,
                                                      row->sequence_length - i - gapLen, gapLen, hal_species);
                        if (s != nullptr) {
                            seqInterval = stString_reverseComplementString(s);
                            std::free(s);
                        }
                    }
                }
                if (seqInterval != nullptr) {
                    row->left_gap_sequence = seqInterval;
                }
            }
        }
    }
}

} // extern "C"

namespace chal {

void normalizeAndSortMafChunkInMemory(const ChalAlignment &alnWithLoadedDna,
                                      const char *rawMafData,
                                      size_t rawMafLen,
                                      const std::vector<std::string> &genomeSortOrder,
                                      const MafNormOptions &opts,
                                      std::vector<char> &outNormMaf) {
    outNormMaf.clear();
    if (!rawMafData || rawMafLen == 0) {
        return;
    }

    rc_taffy_warmup_abpoa_params();

    FILE *inMemFh = fmemopen(const_cast<char *>(rawMafData), rawMafLen, "r");
    if (!inMemFh) {
        throw chal_exception("fmemopen failed in normalizeAndSortMafChunkInMemory");
    }

    char  *outMemPtr = nullptr;
    size_t outMemLen = 0;
    FILE *outMemFh = open_memstream(&outMemPtr, &outMemLen);
    if (!outMemFh) {
        std::fclose(inMemFh);
        throw chal_exception("open_memstream failed in normalizeAndSortMafChunkInMemory");
    }

    LI *li = LI_construct(inMemFh);
    LW *lw = LW_construct(outMemFh, /*use_compression=*/false);
    BlockReader *reader = block_reader_open(li);
    if (!reader) {
        LW_destruct(lw, false);
        LI_destruct(li);
        std::fclose(inMemFh);
        std::fclose(outMemFh);
        std::free(outMemPtr);
        return;
    }

    bool rle = block_reader_run_length_encoded(reader);
    Tag *tag = block_reader_take_header(reader);
    if (rle) {
        tag = tag_remove(tag, const_cast<char *>("run_length_encode_bases"));
    }
    if (opts.emitHeader) {
        maf_write_header(tag, lw);
    } else {
        LW_putc(lw, '\n');
    }
    tag_destruct(tag);

    stList *sortPrefixes = buildSortPrefixList(genomeSortOrder);

    NormLookaheadReader normReader{reader, {nullptr, nullptr, nullptr}, 0};
    Alignment *alignment   = nullptr;
    Alignment *p_alignment = nullptr;
    Alignment *pp_alignment = nullptr;

    while ((alignment = normReader.nextBlockStripAllGapCols()) != nullptr) {
        alignment_sort_the_rows(p_alignment, alignment, nullptr, 1, 0);
        if (p_alignment != nullptr) {
            bool merged = false;
            int64_t commonRows = alignment_number_of_common_rows(p_alignment, alignment);
            int64_t totalRows  = alignment->row_number + p_alignment->row_number - commonRows;
            if (commonRows >= opts.minSharedRows &&
                commonRows >= totalRows * opts.fractionSharedRows &&
                (alignment_length(p_alignment) <= opts.maxBlockLengthToMerge ||
                 alignment_length(alignment) <= opts.maxBlockLengthToMerge)) {
                int64_t maxGap = alignment_max_gap_length(p_alignment);
                if (opts.filterGapCausingDupes) {
                    while (maxGap > opts.maxGapLength && greedyPruneByGap(alignment, opts.maxGapLength)) {
                        alignment_remove_all_gap_columns(alignment);
                        alignment_link_adjacent(p_alignment, alignment, 0);
                        maxGap = alignment_max_gap_length(p_alignment);
                    }
                }
                if (maxGap <= opts.maxGapLength) {
                    addGapStringsFromChal(alnWithLoadedDna, alignment, -1);
                    p_alignment = alignment_merge_adjacent(p_alignment, alignment);
                    alignment_sort_the_rows(pp_alignment, p_alignment, nullptr, 1, 1);
                    merged = true;
                }
            }
            if (!merged) {
                alignment_link_adjacent(p_alignment, alignment, 1);
                emitSortedMafBlock(p_alignment, sortPrefixes, lw);
                if (pp_alignment != nullptr) {
                    alignment_destruct(pp_alignment, 1);
                }
                pp_alignment = p_alignment;
                p_alignment  = alignment;
            }
        } else {
            p_alignment = alignment;
        }
    }

    if (p_alignment != nullptr) {
        emitSortedMafBlock(p_alignment, sortPrefixes, lw);
        alignment_destruct(p_alignment, 1);
        if (pp_alignment != nullptr) {
            alignment_destruct(pp_alignment, 1);
        }
    }

    if (sortPrefixes != nullptr) {
        stList_destruct(sortPrefixes);
    }
    block_reader_destruct(reader);
    LI_destruct(li);
    LW_destruct(lw, /*clean_up_file_handle=*/false);
    std::fclose(inMemFh);
    std::fflush(outMemFh);
    std::fclose(outMemFh);

    if (outMemPtr != nullptr && outMemLen > 0) {
        outNormMaf.assign(outMemPtr, outMemPtr + outMemLen);
    }
    std::free(outMemPtr);
}

void compressBgzfBlocks(const char *src, size_t srcLen, int compressionLevel, std::vector<uint8_t> &dstBgzf) {
    dstBgzf.clear();
    if (!src || srcLen == 0) {
        return;
    }
    constexpr size_t BGZF_UNCOMP_BLOCK = 65024u;
    libdeflate_compressor *comp = libdeflate_alloc_compressor(compressionLevel > 0 ? compressionLevel : 6);
    if (!comp) {
        throw chal_exception("libdeflate_alloc_compressor failed");
    }

    dstBgzf.reserve(srcLen / 3 + 128u);
    uint8_t blockBuf[65536];

    size_t offset = 0;
    while (offset < srcLen) {
        const size_t chunkLen = std::min<size_t>(BGZF_UNCOMP_BLOCK, srcLen - offset);
        const char  *chunkPtr = src + offset;

        /* 18-byte RFC1952 + BGZF extra subfield header */
        static const uint8_t kBgzfHdrPrefix[16] = {
            0x1f, 0x8b, 0x08, 0x04,
            0x00, 0x00, 0x00, 0x00,
            0x00, 0xff,
            0x06, 0x00,
            'B',  'C',  0x02, 0x00
        };
        std::memcpy(blockBuf, kBgzfHdrPrefix, 16);

        size_t cSize = libdeflate_deflate_compress(comp, chunkPtr, chunkLen,
                                                   blockBuf + 18, sizeof(blockBuf) - 26);
        if (cSize == 0 || (18u + cSize + 8u) > 65536u) {
            /* Fallback: split in half if incompressible 65024B block overflowed 65536B */
            const size_t half = chunkLen / 2;
            cSize = libdeflate_deflate_compress(comp, chunkPtr, half,
                                                blockBuf + 18, sizeof(blockBuf) - 26);
            if (cSize == 0) {
                libdeflate_free_compressor(comp);
                throw chal_exception("BGZF block compression failed");
            }
            const uint16_t bsize = static_cast<uint16_t>((18u + cSize + 8u) - 1u);
            blockBuf[16] = static_cast<uint8_t>(bsize & 0xFFu);
            blockBuf[17] = static_cast<uint8_t>((bsize >> 8) & 0xFFu);
            const uint32_t crc   = libdeflate_crc32(0, chunkPtr, half);
            const uint32_t isize = static_cast<uint32_t>(half);
            std::memcpy(blockBuf + 18 + cSize, &crc, 4);
            std::memcpy(blockBuf + 18 + cSize + 4, &isize, 4);
            dstBgzf.insert(dstBgzf.end(), blockBuf, blockBuf + 18 + cSize + 8);
            offset += half;
            continue;
        }

        const uint16_t bsize = static_cast<uint16_t>((18u + cSize + 8u) - 1u);
        blockBuf[16] = static_cast<uint8_t>(bsize & 0xFFu);
        blockBuf[17] = static_cast<uint8_t>((bsize >> 8) & 0xFFu);

        const uint32_t crc   = libdeflate_crc32(0, chunkPtr, chunkLen);
        const uint32_t isize = static_cast<uint32_t>(chunkLen);
        std::memcpy(blockBuf + 18 + cSize, &crc, 4);
        std::memcpy(blockBuf + 18 + cSize + 4, &isize, 4);

        dstBgzf.insert(dstBgzf.end(), blockBuf, blockBuf + 18 + cSize + 8);
        offset += chunkLen;
    }

    libdeflate_free_compressor(comp);
}

void appendBgzfEofBlock(std::vector<uint8_t> &dstBgzf) {
    static const uint8_t kBgzfEof[28] = {
        0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00,
        0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
        0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x00, 0x00, 0x00, 0x00
    };
    dstBgzf.insert(dstBgzf.end(), kBgzfEof, kBgzfEof + sizeof(kBgzfEof));
}

} // namespace chal
