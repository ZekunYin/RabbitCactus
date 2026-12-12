#ifndef RC_ENGINE_PREPROCESS_H_
#define RC_ENGINE_PREPROCESS_H_

#include "rc_xml_config.h"

#include <cstdint>
#include <functional>
#include <string>
#include <unordered_map>

namespace rc_engine {

struct PreprocessedGenomeInfo {
    std::string eventName;
    std::string fastaPath;       /* Path to sanitized + preprocessed id=<event>|*.fa */
    uint64_t    totalBases = 0;
    uint64_t    fileBytes  = 0;
    uint32_t    numContigs = 0;
};

/*
 * Sanitize headers (`id=<event>|` + uniqueness check) and optionally run in-memory
 * deterministic multi-threaded `librc_red` (`rc_red_mask_mem`) across all input leaf genomes
 * with zero intermediate `.msk`/`.rpt`/`.bed` files and zero Python overhead.
 */
std::unordered_map<std::string, PreprocessedGenomeInfo> preprocessInputGenomes(
    const std::unordered_map<std::string, std::string> &inputSeqMap,
    const CactusConfig &config,
    bool skipPreprocessor,
    const std::string &outDir,
    int totalThreads,
    bool allowForkParallel = true,
    const std::function<void(const std::string &eventName)> &onGenomeDone = nullptr);

/* Read a finished genome's `<outDir>/<event>.fa` + `.meta` (removing `.meta`) into PreprocessedGenomeInfo. */
PreprocessedGenomeInfo collectPreprocessedGenome(const std::string &eventName, const std::string &outDir);

/*
 * Apply `<blast><unmask>` (`action="unmask"` or `"remask"`) if enabled in `config`.
 * Returns `inFastaPath` unchanged when `action == "none"` or no contigs qualify.
 */
std::string maybeUnmaskIngroupFasta(const std::string &eventName,
                                    const std::string &inFastaPath,
                                    const CactusConfig &config,
                                    const std::string &outDir,
                                    int threads);

} // namespace rc_engine

#endif /* RC_ENGINE_PREPROCESS_H_ */
