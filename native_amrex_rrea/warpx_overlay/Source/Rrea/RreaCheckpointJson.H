#ifndef RREA_CHECKPOINT_JSON_H
#define RREA_CHECKPOINT_JSON_H

// Shared bounded scanners for the flat checkpoint-sidecar JSON written by the
// engine. They are deliberately not general JSON parsers: no nesting or object
// traversal is supported, and malformed or missing scalar values return an
// empty result that the checkpoint reader rejects. The native smoke pins the
// accepted flat syntax.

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
