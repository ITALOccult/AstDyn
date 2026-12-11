#include "UnifiedJsonConfig.hpp"

#include <sstream>

namespace ioc::gaia::unified {

namespace {

bool is_blank(char c) {
    return c == ' ' || c == '\t' || c == '\n' || c == '\r';
}

std::string without_blanks_outside_quotes(const std::string& json) {
    std::string cleaned;
    bool is_in_quotes = false;
    for (char c : json) {
        if (c == '"') is_in_quotes = !is_in_quotes;
        if (c == '"' || is_in_quotes || !is_blank(c)) cleaned += c;
    }
    return cleaned;
}

std::string between_braces(const std::string& text) {
    std::size_t start = text.find('{');
    std::size_t end = text.find_last_of('}');
    if (start == std::string::npos || end == std::string::npos) return text;
    return text.substr(start + 1, end - start - 1);
}

std::string unquoted(const std::string& text) {
    bool is_quoted = !text.empty() && text.front() == '"' &&
                     text.back() == '"';
    return is_quoted ? text.substr(1, text.length() - 2) : text;
}

}  // namespace

std::map<std::string, std::string> flat_json_fields(const std::string& json) {
    std::map<std::string, std::string> fields;
    std::stringstream pairs(
        between_braces(without_blanks_outside_quotes(json)));
    std::string pair;
    while (std::getline(pairs, pair, ',')) {
        std::size_t colon = pair.find(':');
        if (colon == std::string::npos) continue;
        fields[unquoted(pair.substr(0, colon))] =
            unquoted(pair.substr(colon + 1));
    }
    return fields;
}

}  // namespace ioc::gaia::unified
