#pragma once

#include "chal_format.h"

#include <cstdlib>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace chal {

class ChalCliParser {
  public:
    explicit ChalCliParser(const std::string &toolDesc = "") : _desc(toolDesc) {
        // Standard HAL CLParser options accepted silently for 100% drop-in CLI compatibility
        addFlag("help", "display help");
        addFlag("hdf5InMemory", "load all data in memory");
        addFlag("inMemory", "obsolete alias for --hdf5InMemory");
        addFlag("udcVerbose", "UDC verbose");
        addOption("hdf5Chunk", "1000");
        addOption("chunk", "1000");
        addOption("hdf5Compression", "2");
        addOption("deflate", "2");
        addOption("hdf5Codec", "deflate");
        addOption("hdf5CacheMDC", "113");
        addOption("cacheMDC", "113");
        addOption("hdf5CacheRDC", "521");
        addOption("cacheRDC", "521");
        addOption("hdf5CacheBytes", "1048576");
        addOption("cacheBytes", "1048576");
        addOption("hdf5CacheW0", "0.75");
        addOption("cacheW0", "0.75");
        addOption("mmapFileSize", "64");
        addOption("format", "chal");
        addOption("udcCacheDir", "");
        // rabbit-cactus parallel extensions
        addOption("threads", "0");
        addOption("zstdLevel", "3");
    }

    void addArgument(const std::string &name, const std::string &help = "") {
        _argNames.push_back(name);
        _argHelps.push_back(help);
        _argVals.emplace_back();
    }

    void addOption(const std::string &name, const std::string &defaultVal) {
        _opts[name] = {defaultVal, false, false};
    }

    void addFlag(const std::string &name, const std::string & /*help*/ = "") {
        _opts[name] = {"0", true, false};
    }

    void parse(int argc, char **argv) {
        _progName = (argc > 0 && argv[0]) ? argv[0] : "chal-tool";
        size_t posIdx = 0;
        for (int i = 1; i < argc; ++i) {
            std::string tok = argv[i];
            if (tok == "-h" || tok == "--help") {
                printUsage(std::cout);
                std::exit(0);
            }
            if (tok == "-t") {
                if (i + 1 >= argc) {
                    throw chal_exception("Option -t requires a value");
                }
                _opts["threads"].val = argv[++i];
                _opts["threads"].specified = true;
                continue;
            }
            if (tok.size() > 2 && tok[0] == '-' && tok[1] == '-') {
                std::string key = tok.substr(2);
                std::string eqVal;
                bool hasEq = false;
                size_t eqPos = key.find('=');
                if (eqPos != std::string::npos) {
                    eqVal = key.substr(eqPos + 1);
                    key = key.substr(0, eqPos);
                    hasEq = true;
                }
                auto it = _opts.find(key);
                if (it == _opts.end()) {
                    throw chal_exception("Unrecognized option: --" + key);
                }
                if (it->second.isFlag) {
                    it->second.val = hasEq ? eqVal : "1";
                    it->second.specified = true;
                } else {
                    if (hasEq) {
                        it->second.val = eqVal;
                    } else {
                        if (i + 1 >= argc) {
                            throw chal_exception("Option --" + key + " requires an argument");
                        }
                        it->second.val = argv[++i];
                    }
                    it->second.specified = true;
                }
            } else {
                if (posIdx >= _argNames.size()) {
                    throw chal_exception("Too many positional arguments: unexpected '" + tok + "'");
                }
                _argVals[posIdx++] = tok;
            }
        }
        if (posIdx < _argNames.size()) {
            throw chal_exception("Missing required positional argument: <" + _argNames[posIdx] + ">");
        }
    }

    const std::string &getArg(size_t idx) const {
        return _argVals.at(idx);
    }

    std::string getStr(const std::string &name) const {
        auto it = _opts.find(name);
        if (it == _opts.end()) {
            throw chal_exception("Unknown option " + name);
        }
        return cleanHalOptString(it->second.val);
    }

    int64_t getInt64(const std::string &name) const {
        std::string v = getStr(name);
        if (v.empty()) {
            return 0;
        }
        char *end = nullptr;
        long long x = std::strtoll(v.c_str(), &end, 10);
        if (end == v.c_str() || *end != '\0') {
            throw chal_exception("Invalid integer for --" + name + ": " + v);
        }
        return static_cast<int64_t>(x);
    }

    uint64_t getUInt64(const std::string &name) const {
        std::string v = getStr(name);
        if (v.empty()) {
            return 0;
        }
        char *end = nullptr;
        unsigned long long x = std::strtoull(v.c_str(), &end, 10);
        if (end == v.c_str() || *end != '\0') {
            throw chal_exception("Invalid unsigned integer for --" + name + ": " + v);
        }
        return static_cast<uint64_t>(x);
    }

    double getDouble(const std::string &name) const {
        std::string v = getStr(name);
        if (v.empty()) {
            return 0.0;
        }
        char *end = nullptr;
        double x = std::strtod(v.c_str(), &end);
        if (end == v.c_str() || *end != '\0') {
            throw chal_exception("Invalid float for --" + name + ": " + v);
        }
        return x;
    }

    bool getFlag(const std::string &name) const {
        auto it = _opts.find(name);
        if (it == _opts.end()) {
            throw chal_exception("Unknown flag " + name);
        }
        return it->second.val == "1" || it->second.val == "true";
    }

    bool isSpecified(const std::string &name) const {
        auto it = _opts.find(name);
        return it != _opts.end() && it->second.specified;
    }

    void printUsage(std::ostream &os) const {
        os << "Usage: " << _progName;
        for (const auto &a : _argNames) {
            os << " <" << a << ">";
        }
        os << " [options]\n";
        if (!_desc.empty()) {
            os << _desc << "\n";
        }
    }

  private:
    struct OptEntry {
        std::string val;
        bool isFlag;
        bool specified;
    };

    std::string _progName;
    std::string _desc;
    std::vector<std::string> _argNames;
    std::vector<std::string> _argHelps;
    std::vector<std::string> _argVals;
    std::map<std::string, OptEntry> _opts;
};

} // namespace chal
