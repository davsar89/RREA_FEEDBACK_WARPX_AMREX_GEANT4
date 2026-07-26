#ifndef RREA_CHECKPOINT_JSON_H
#define RREA_CHECKPOINT_JSON_H

// The checkpoint sidecar JSON scanners, extracted header-inline from the
// coupling's anonymous namespace so the native smoke can pin them -- they
// are the SOLE parsers behind every fail-closed restart identity gate
// (executable/rank-state/manifest digests, the required-metadata field
// list, and the expected-literal comparisons in ReadMetadata).
//
// They are deliberately substring SCANNERS, not JSON parsers: no nesting,
// no object boundaries, silent empty-string returns on malformed input.
// Their exact behavior -- including the divergences from real JSON -- is
// characterization-locked in RreaCheckpointJsonSmoke.cpp; do not change
// it without updating those locks deliberately, because every change here
// changes what a restart accepts.

#include <cctype>
#include <cstddef>
#include <string>

namespace rrea::warpx {

inline std::string json_escape(std::string const& value)
{
    std::string out;
    out.reserve(value.size());
    for (char c : value) {
        if (c == '\\' || c == '"') {
            out.push_back('\\');
        }
        out.push_back(c);
    }
    return out;
}

inline bool json_has_key(std::string const& text, std::string const& key)
{
    std::string const quoted_key = "\"" + key + "\"";
    std::size_t pos = 0;
    while ((pos = text.find(quoted_key, pos)) != std::string::npos) {
        pos += quoted_key.size();
        while (pos < text.size()
               && std::isspace(static_cast<unsigned char>(text[pos])) != 0) {
            ++pos;
        }
        if (pos < text.size() && text[pos] == ':') {
            return true;
        }
    }
    return false;
}

inline std::string json_string_value(
    std::string const& text, std::string const& key)
{
    std::string const quoted_key = "\"" + key + "\"";
    std::size_t pos = text.find(quoted_key);
    if (pos == std::string::npos) {
        return {};
    }
    pos = text.find(':', pos + quoted_key.size());
    if (pos == std::string::npos) {
        return {};
    }
    pos = text.find('"', pos);
    if (pos == std::string::npos) {
        return {};
    }
    ++pos;
    std::string value;
    bool escaped = false;
    for (; pos < text.size(); ++pos) {
        char const c = text[pos];
        if (escaped) {
            value.push_back(c);
            escaped = false;
        } else if (c == '\\') {
            escaped = true;
        } else if (c == '"') {
            break;
        } else {
            value.push_back(c);
        }
    }
    return value;
}

}  // namespace rrea::warpx

#endif
