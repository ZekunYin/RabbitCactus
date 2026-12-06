#include "rc_xml_config.h"
#include "rc_default_config.h"

#include <algorithm>
#include <cctype>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace rc_engine {

bool XmlNode::hasAttr(const std::string &k) const {
    for (const auto &kv : attribs) {
        if (kv.first == k) return true;
    }
    return false;
}

std::string XmlNode::getAttr(const std::string &k, const std::string &defVal) const {
    for (const auto &kv : attribs) {
        if (kv.first == k) return kv.second;
    }
    return defVal;
}

int64_t XmlNode::getAttrInt(const std::string &k, int64_t defVal) const {
    for (const auto &kv : attribs) {
        if (kv.first == k && !kv.second.empty()) {
            return std::stoll(kv.second);
        }
    }
    return defVal;
}

double XmlNode::getAttrDouble(const std::string &k, double defVal) const {
    for (const auto &kv : attribs) {
        if (kv.first == k && !kv.second.empty()) {
            return std::stod(kv.second);
        }
    }
    return defVal;
}

bool XmlNode::getAttrBool(const std::string &k, bool defVal) const {
    for (const auto &kv : attribs) {
        if (kv.first == k) {
            const std::string &v = kv.second;
            if (v == "1" || v == "true" || v == "True" || v == "TRUE") return true;
            if (v == "0" || v == "false" || v == "False" || v == "FALSE") return false;
            return !v.empty();
        }
    }
    return defVal;
}

void XmlNode::setAttr(const std::string &k, const std::string &v) {
    for (auto &kv : attribs) {
        if (kv.first == k) {
            kv.second = v;
            return;
        }
    }
    attribs.emplace_back(k, v);
}

XmlNode *XmlNode::findChild(const std::string &childTag) {
    for (auto &c : children) {
        if (c->tag == childTag) return c.get();
    }
    return nullptr;
}

const XmlNode *XmlNode::findChild(const std::string &childTag) const {
    for (const auto &c : children) {
        if (c->tag == childTag) return c.get();
    }
    return nullptr;
}

std::vector<XmlNode *> XmlNode::findChildren(const std::string &childTag) {
    std::vector<XmlNode *> out;
    for (auto &c : children) {
        if (c->tag == childTag) out.push_back(c.get());
    }
    return out;
}

std::vector<const XmlNode *> XmlNode::findChildren(const std::string &childTag) const {
    std::vector<const XmlNode *> out;
    for (const auto &c : children) {
        if (c->tag == childTag) out.push_back(c.get());
    }
    return out;
}

std::unique_ptr<XmlNode> XmlNode::clone() const {
    auto cp = std::make_unique<XmlNode>();
    cp->tag     = tag;
    cp->attribs = attribs;
    cp->children.reserve(children.size());
    for (const auto &c : children) {
        cp->children.push_back(c->clone());
    }
    return cp;
}

namespace {

static std::string unescapeXml(const std::string &s) {
    std::string out;
    out.reserve(s.size());
    for (size_t i = 0; i < s.size(); ++i) {
        if (s[i] == '&') {
            size_t semi = s.find(';', i + 1);
            if (semi != std::string::npos) {
                std::string ent = s.substr(i + 1, semi - (i + 1));
                if (ent == "amp") { out.push_back('&'); i = semi; continue; }
                if (ent == "lt")  { out.push_back('<'); i = semi; continue; }
                if (ent == "gt")  { out.push_back('>'); i = semi; continue; }
                if (ent == "quot"){ out.push_back('"'); i = semi; continue; }
                if (ent == "apos"){ out.push_back('\''); i = semi; continue; }
                if (!ent.empty() && ent[0] == '#') {
                    int code = (ent.size() > 1 && (ent[1] == 'x' || ent[1] == 'X'))
                        ? std::stoi(ent.substr(2), nullptr, 16)
                        : std::stoi(ent.substr(1), nullptr, 10);
                    out.push_back(static_cast<char>(code));
                    i = semi;
                    continue;
                }
            }
        }
        out.push_back(s[i]);
    }
    return out;
}

static std::string escapeXmlAttr(const std::string &s) {
    std::string out;
    out.reserve(s.size() + 8);
    for (unsigned char c : s) {
        switch (c) {
            case '&':  out += "&amp;"; break;
            case '<':  out += "&lt;"; break;
            case '>':  out += "&gt;"; break;
            case '"':  out += "&quot;"; break;
            case '\t': out += "&#9;"; break;
            default:   out.push_back(static_cast<char>(c)); break;
        }
    }
    return out;
}

class XmlParser {
public:
    explicit XmlParser(const std::string &s) : s_(s), n_(s.size()) {}

    std::unique_ptr<XmlNode> parseRoot() {
        skipIgnorable();
        if (pos_ >= n_ || s_[pos_] != '<') {
            throw std::runtime_error("Invalid XML: expected '<' at root");
        }
        return parseElement();
    }

private:
    const std::string &s_;
    size_t n_;
    size_t pos_ = 0;

    static bool isNameChar(char c) {
        return std::isalnum(static_cast<unsigned char>(c)) || c == '_' || c == '-' || c == ':' || c == '.';
    }

    void skipWs() {
        while (pos_ < n_ && std::isspace(static_cast<unsigned char>(s_[pos_]))) ++pos_;
    }

    void skipIgnorable() {
        for (;;) {
            skipWs();
            if (pos_ + 4 <= n_ && s_.compare(pos_, 4, "<!--") == 0) {
                size_t end = s_.find("-->", pos_ + 4);
                if (end == std::string::npos) throw std::runtime_error("Unterminated XML comment");
                pos_ = end + 3;
                continue;
            }
            if (pos_ + 2 <= n_ && s_.compare(pos_, 2, "<?") == 0) {
                size_t end = s_.find("?>", pos_ + 2);
                if (end == std::string::npos) throw std::runtime_error("Unterminated XML PI");
                pos_ = end + 2;
                continue;
            }
            break;
        }
    }

    std::string parseName() {
        size_t start = pos_;
        while (pos_ < n_ && isNameChar(s_[pos_])) ++pos_;
        if (pos_ == start) throw std::runtime_error("Expected XML identifier at offset " + std::to_string(pos_));
        return s_.substr(start, pos_ - start);
    }

    std::unique_ptr<XmlNode> parseElement() {
        if (s_[pos_] != '<') throw std::runtime_error("Expected '<'");
        ++pos_;
        auto node = std::make_unique<XmlNode>();
        node->tag = parseName();

        for (;;) {
            skipWs();
            if (pos_ >= n_) throw std::runtime_error("Unexpected EOF in XML tag <" + node->tag + ">");
            if (s_[pos_] == '>') {
                ++pos_;
                break;
            }
            if (pos_ + 2 <= n_ && s_[pos_] == '/' && s_[pos_ + 1] == '>') {
                pos_ += 2;
                return node;
            }
            std::string attrName = parseName();
            skipWs();
            if (pos_ >= n_ || s_[pos_] != '=') {
                throw std::runtime_error("Expected '=' after attribute " + attrName);
            }
            ++pos_;
            skipWs();
            if (pos_ >= n_ || (s_[pos_] != '"' && s_[pos_] != '\'')) {
                throw std::runtime_error("Expected quote for attribute " + attrName);
            }
            char q = s_[pos_++];
            size_t vStart = pos_;
            while (pos_ < n_ && s_[pos_] != q) ++pos_;
            if (pos_ >= n_) throw std::runtime_error("Unterminated attribute value for " + attrName);
            node->attribs.emplace_back(std::move(attrName), unescapeXml(s_.substr(vStart, pos_ - vStart)));
            ++pos_;
        }

        /* Parse child elements until closing </tag> */
        for (;;) {
            skipIgnorable();
            if (pos_ >= n_) throw std::runtime_error("Unexpected EOF before </" + node->tag + ">");
            if (s_[pos_] != '<') {
                /* Skip text content */
                while (pos_ < n_ && s_[pos_] != '<') ++pos_;
                continue;
            }
            if (pos_ + 2 <= n_ && s_[pos_ + 1] == '/') {
                pos_ += 2;
                std::string closeTag = parseName();
                skipWs();
                if (pos_ >= n_ || s_[pos_] != '>') throw std::runtime_error("Expected '>' on closing tag");
                ++pos_;
                if (closeTag != node->tag) {
                    throw std::runtime_error("Mismatched XML closing tag </" + closeTag + "> for <" + node->tag + ">");
                }
                break;
            }
            node->children.push_back(parseElement());
        }
        return node;
    }
};

static void serializeNodeRec(const XmlNode &node, int indent, std::ostringstream &oss) {
    for (int i = 0; i < indent; ++i) oss << "  ";
    oss << "<" << node.tag;
    for (const auto &kv : node.attribs) {
        oss << " " << kv.first << "=\"" << escapeXmlAttr(kv.second) << "\"";
    }
    if (node.children.empty()) {
        oss << "/>\n";
        return;
    }
    oss << ">\n";
    for (const auto &c : node.children) {
        serializeNodeRec(*c, indent + 1, oss);
    }
    for (int i = 0; i < indent; ++i) oss << "  ";
    oss << "</" << node.tag << ">\n";
}

static void substitutePredefinedRecursive(XmlNode &node, const std::unordered_map<std::string, std::string> &defs) {
    for (auto &kv : node.attribs) {
        auto it = defs.find(kv.second);
        if (it != defs.end()) {
            kv.second = it->second;
        }
    }
    for (auto &c : node.children) {
        substitutePredefinedRecursive(*c, defs);
    }
}

static std::vector<std::string> splitWhitespaceTokens(const std::string &s) {
    std::vector<std::string> out;
    std::istringstream iss(s);
    std::string tok;
    while (iss >> tok) out.push_back(tok);
    return out;
}

} // namespace

std::unique_ptr<XmlNode> parseXmlString(const std::string &xmlText) {
    XmlParser p(xmlText);
    return p.parseRoot();
}

std::unique_ptr<XmlNode> parseXmlFile(const std::string &filePath) {
    std::ifstream ifs(filePath);
    if (!ifs) {
        throw std::runtime_error("Unable to open Cactus config XML file: " + filePath);
    }
    std::string content((std::istreambuf_iterator<char>(ifs)), std::istreambuf_iterator<char>());
    return parseXmlString(content);
}

std::string serializeXml(const XmlNode &root) {
    std::ostringstream oss;
    serializeNodeRec(root, 0, oss);
    return oss.str();
}

CactusConfig CactusConfig::load(const std::string &configPath) {
    CactusConfig cfg;
    cfg.root = configPath.empty() ? parseXmlString(kDefaultCactusProgressiveConfigXml) : parseXmlFile(configPath);

    /* Substitute <constants><defines> literals across entire DOM (matches substituteAllPredefinedConstantsWithLiterals) */
    if (const XmlNode *consts = cfg.root->findChild("constants")) {
        if (const XmlNode *defsNode = consts->findChild("defines")) {
            std::unordered_map<std::string, std::string> defs;
            for (const auto &kv : defsNode->attribs) {
                defs[kv.first] = kv.second;
            }
            substitutePredefinedRecursive(*cfg.root, defs);
        }
    }
    cfg.refreshFromDom();
    return cfg;
}

void CactusConfig::refreshFromDom() {
    if (const XmlNode *consts = root->findChild("constants")) {
        if (const XmlNode *divs = consts->findChild("divergences")) {
            useDefaultDivergence      = divs->getAttrBool("useDefault", false);
            upweightAncestorDistances = divs->getAttrBool("upweightAncestorDistances", true);
            divOne   = divs->getAttrDouble("one", 0.05);
            divTwo   = divs->getAttrDouble("two", 0.10);
            divThree = divs->getAttrDouble("three", 0.15);
            divFour  = divs->getAttrDouble("four", 0.20);
            divFive  = divs->getAttrDouble("five", 0.25);
        }
    }

    cutHeadersActive         = false;
    checkUniqueHeadersActive = false;
    redActive                = false;
    for (const XmlNode *pp : root->findChildren("preprocessor")) {
        std::string job = pp->getAttr("preprocessJob");
        bool active     = pp->getAttrBool("active", false);
        if (job == "cutHeaders") {
            cutHeadersActive = active;
            cutBefore        = pp->getAttr("cutBefore", "");
            cutAfter         = pp->getAttr("cutAfter", " \t");
        } else if (job == "checkUniqueHeaders") {
            checkUniqueHeadersActive = active;
            checkAssemblyHub         = pp->getAttrBool("checkAssemblyHub", true);
        } else if (job == "red") {
            redActive = active;
            redUnmask = pp->getAttrBool("unmask", false);
            redOpts   = pp->getAttr("redOpts", "-cap 99.8 -sketch 1");
        }
    }

    if (const XmlNode *b = root->findChild("blast")) {
        chunkSize                         = b->getAttrInt("chunkSize", 90000000);
        overlapSize                       = b->getAttrInt("overlapSize", 10000);
        mapper                            = b->getAttr("mapper", "lastz");
        leftAlign                         = b->getAttr("leftAlign", "none");
        chainContigGroupSize              = b->getAttrInt("chainContigGroupSize", 10000000);
        chainSplitMinSize                 = b->getAttrInt("chainSplitMinSize", 1000000000);
        chainMaxGapLength                 = b->getAttrInt("chainMaxGapLength", 1000000);
        chainGapOpen                      = b->getAttrInt("chainGapOpen", 5000);
        chainGapExtend                    = b->getAttrInt("chainGapExtend", 1);
        chainTrimFraction                 = static_cast<float>(b->getAttrDouble("chainTrimFraction", 1.0));
        pafTrimIdentity                   = static_cast<float>(b->getAttrDouble("pafTrimIdentity", 0.35));
        minPrimaryChainScore              = b->getAttrInt("minPrimaryChainScore", 10000);
        trimIngroups                      = b->getAttrBool("trimIngroups", true);
        trimOutgroups                     = b->getAttrBool("trimOutgroups", true);
        trimMinSize                       = b->getAttrInt("trimMinSize", 100);
        trimFlanking                      = b->getAttrInt("trimFlanking", 100);
        trimOutgroupFlanking              = b->getAttrInt("trimOutgroupFlanking", 2000);
        outputSecondaryAlignments         = b->getAttrBool("outputSecondaryAlignments", false);
        pickIngroupPrimarySeparately      = b->getAttrBool("pickIngroupPrimaryAlignmentsSeparatelyToOutgroups", true);
        multifurcationPairSecondaries     = b->getAttrBool("multifurcationPairSecondaries", true);
        includeRootAsOutgroup             = b->getAttrBool("includeRootAsOutgroup", true);

        if (const XmlNode *um = b->findChild("unmask")) {
            unmaskAction      = um->getAttr("action", "none");
            unmaskThreshold   = um->getAttrDouble("threshold", 0.20);
            unmaskThresholdBp = um->getAttrInt("threshold_bp", 100);
            unmaskMinLength   = um->getAttrInt("min_length", 20000);
        }
    }

    if (const XmlNode *mc = root->findChild("multi_cactus")) {
        if (const XmlNode *og = mc->findChild("outgroup")) {
            outgroupStrategy            = og->getAttr("strategy", "greedyPreference");
            if (og->hasAttr("threshold") && !og->getAttr("threshold").empty() && og->getAttr("threshold") != "None") {
                outgroupThreshold = static_cast<int>(og->getAttrInt("threshold", 0));
            } else {
                outgroupThreshold = std::nullopt;
            }
            outgroupAncestorQualityFrac = og->getAttrDouble("ancestor_quality_fraction", 0.75);
            maxNumOutgroups             = static_cast<int>(og->getAttrInt("max_num_outgroups", 3));
            extraChromOutgroups         = static_cast<int>(og->getAttrInt("extra_chrom_outgroups", -1));
            outgroupCladeDiscount       = og->getAttrDouble("clade_discount", 0.0);
            outgroupOverlapPenalty      = og->getAttrDouble("overlap_penalty", 0.0);
        }
        if (const XmlNode *dec = mc->findChild("decomposition")) {
            defaultInternalNodePrefix = dec->getAttr("default_internal_node_prefix", "Anc");
            defaultBranchLen          = dec->getAttrDouble("default_branch_len", 1.0);
        }
    }
}

std::string CactusConfig::getDivergenceClass(double distance) const {
    if (useDefaultDivergence) return "default";
    if (distance <= divOne)   return "one";
    if (distance <= divTwo)   return "two";
    if (distance <= divThree) return "three";
    if (distance <= divFour)  return "four";
    if (distance <= divFive)  return "five";
    return "default";
}

std::vector<std::string> CactusConfig::getLastzArgsForDistance(double distance) const {
    const XmlNode *b = root->findChild("blast");
    if (!b) return {};
    const XmlNode *lz = b->findChild("lastzArguments");
    if (!lz) return {};
    std::string cls = getDivergenceClass(distance);
    return splitWhitespaceTokens(lz->getAttr(cls, lz->getAttr("default")));
}

bool CactusConfig::useMultifurcationPairSecondaries(size_t numChildren) const {
    return numChildren > 2 && multifurcationPairSecondaries && pickIngroupPrimarySeparately;
}

std::string CactusConfig::buildAncestorConfigXml(int numChildren,
                                                 double ingroupMaxPairDivergence,
                                                 uint64_t maxGenomeBytesInSubproblem) const {
    auto copy = root->clone();

    /* 1. Resolve BAR baseAligner vs deepAligner (matches bar_base_aligner in cactus_workflow.py) */
    if (XmlNode *bar = copy->findChild("bar")) {
        std::string baseAligner = bar->getAttr("baseAligner", "pecan");
        std::string deepAligner = bar->getAttr("deepAligner", "");
        double deepDiv          = bar->getAttrDouble("deepAlignerDivergence", 0.0);
        if (!deepAligner.empty() && deepAligner != baseAligner && deepDiv > 0.0 &&
            ingroupMaxPairDivergence >= deepDiv) {
            baseAligner = deepAligner;
            bar->setAttr("baseAligner", baseAligner);
        }
        /* Resolve partialOrderAlignmentWindowBigGenome if abpoa + huge genome */
        if (XmlNode *poa = bar->findChild("poa")) {
            int64_t bigWin    = poa->getAttrInt("partialOrderAlignmentWindowBigGenome", 0);
            int64_t bigThresh = poa->getAttrInt("partialOrderAlignmentWindowBigGenomeThreshold", 15000000000LL);
            if (baseAligner == "abpoa" && bigWin > 0 && bigThresh > 0 &&
                static_cast<int64_t>(maxGenomeBytesInSubproblem) >= bigThresh) {
                poa->setAttr("partialOrderAlignmentWindow", std::to_string(bigWin));
            }
        }
    }

    /* 2. Multifurcation secondaryAlignmentFilter="sharedSpecies" when empty */
    if (useMultifurcationPairSecondaries(static_cast<size_t>(numChildren))) {
        if (XmlNode *caf = copy->findChild("caf")) {
            if (caf->getAttr("secondaryAlignmentFilter").empty()) {
                caf->setAttr("secondaryAlignmentFilter", "sharedSpecies");
            }
        }
    }

    return serializeXml(*copy);
}

} // namespace rc_engine
