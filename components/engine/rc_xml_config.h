#ifndef RC_ENGINE_XML_CONFIG_H_
#define RC_ENGINE_XML_CONFIG_H_

#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace rc_engine {

struct XmlNode {
    std::string tag;
    std::vector<std::pair<std::string, std::string>> attribs;
    std::vector<std::unique_ptr<XmlNode>> children;

    bool hasAttr(const std::string &k) const;
    std::string getAttr(const std::string &k, const std::string &defVal = "") const;
    int64_t getAttrInt(const std::string &k, int64_t defVal = 0) const;
    double getAttrDouble(const std::string &k, double defVal = 0.0) const;
    bool getAttrBool(const std::string &k, bool defVal = false) const;
    void setAttr(const std::string &k, const std::string &v);

    XmlNode *findChild(const std::string &childTag);
    const XmlNode *findChild(const std::string &childTag) const;
    std::vector<XmlNode *> findChildren(const std::string &childTag);
    std::vector<const XmlNode *> findChildren(const std::string &childTag) const;

    std::unique_ptr<XmlNode> clone() const;
};

std::unique_ptr<XmlNode> parseXmlString(const std::string &xmlText);
std::unique_ptr<XmlNode> parseXmlFile(const std::string &filePath);
std::string serializeXml(const XmlNode &root);

struct CactusConfig {
    std::unique_ptr<XmlNode> root;

    /* Parsed frequently-used fields */
    bool   useDefaultDivergence = false;
    bool   upweightAncestorDistances = true;
    double divOne = 0.05, divTwo = 0.10, divThree = 0.15, divFour = 0.20, divFive = 0.25;

    /* Preprocessor */
    bool        cutHeadersActive = true;
    std::string cutBefore;
    std::string cutAfter = " \t";
    bool        checkUniqueHeadersActive = true;
    bool        checkAssemblyHub = true;
    bool        redActive = true;
    bool        redUnmask = false;
    std::string redOpts = "-cap 99.8 -sketch 1";

    /* Blast / Alignment */
    int64_t     chunkSize = 90000000;
    int64_t     overlapSize = 10000;
    std::string mapper = "lastz";
    std::string leftAlign = "canonical";
    int64_t     chainContigGroupSize = 10000000;
    int64_t     chainSplitMinSize = 1000000000;
    int64_t     chainMaxGapLength = 1000000;
    int64_t     chainGapOpen = 5000;
    int64_t     chainGapExtend = 1;
    float       chainTrimFraction = 1.0f;
    float       pafTrimIdentity = 0.35f;
    int64_t     minPrimaryChainScore = 10000;
    bool        trimIngroups = true;
    bool        trimOutgroups = true;
    int64_t     trimMinSize = 100;
    int64_t     trimFlanking = 100;
    int64_t     trimOutgroupFlanking = 2000;
    bool        outputSecondaryAlignments = false;
    bool        pickIngroupPrimarySeparately = true;
    bool        multifurcationPairSecondaries = true;
    bool        includeRootAsOutgroup = true;

    /* Unmask */
    std::string unmaskAction = "none";
    double      unmaskThreshold = 0.20;
    int64_t     unmaskThresholdBp = 100;
    int64_t     unmaskMinLength = 20000;

    /* Outgroup / Decomposition */
    std::string outgroupStrategy = "greedyPreference";
    std::optional<int> outgroupThreshold = 0;
    double      outgroupAncestorQualityFrac = 0.75;
    int         maxNumOutgroups = 3;
    int         extraChromOutgroups = -1;
    double      outgroupCladeDiscount = 0.3;
    double      outgroupOverlapPenalty = 2.0;
    std::string defaultInternalNodePrefix = "Anc";
    double      defaultBranchLen = 1.0;

    /* Load from custom XML file (or embedded default when configPath is empty) */
    static CactusConfig load(const std::string &configPath = "");

    /* Refresh struct fields from `root` DOM after CLI overrides */
    void refreshFromDom();

    /* Select `"one".."five"` or `"default"` divergence bucket (exact match to get_divergence_class) */
    std::string getDivergenceClass(double distance) const;

    /* Return space-split lastz arguments for a pairwise evolutionary distance */
    std::vector<std::string> getLastzArgsForDistance(double distance) const;

    /* Return multifurcation_pair_secondaries(numChildren) */
    bool useMultifurcationPairSecondaries(size_t numChildren) const;

    /* Serialize ancestor-specific XML config for `cactus_consolidated` */
    std::string buildAncestorConfigXml(int numChildren,
                                       double ingroupMaxPairDivergence,
                                       uint64_t maxGenomeBytesInSubproblem) const;
};

} // namespace rc_engine

#endif /* RC_ENGINE_XML_CONFIG_H_ */
