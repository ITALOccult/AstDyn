#include "IauJsonText.hpp"

#include <regex>

namespace ioc::gaia::iau_parsing {

namespace {

/// Splits the text of a JSON array into its top-level objects, keeping
/// braces that are inside strings.
class JsonObjectScanner {
public:
    void feed(char c) {
        const bool is_escape_text = is_escaped_ || c == '\\';
        current_ += c;
        is_escaped_ = is_escape_text && !is_escaped_;
        if (is_escape_text) return;
        if (c == '"') in_string_ = !in_string_;
        if (!in_string_) follow_brace(c);
    }

    /// The objects completed so far.
    const std::vector<std::string>& objects() const { return objects_; }

private:
    std::vector<std::string> objects_;
    std::string current_;
    int brace_count_ = 0;
    bool in_string_ = false;
    bool is_escaped_ = false;

    void follow_brace(char c) {
        if (c == '{') ++brace_count_;
        if (c != '}') return;
        --brace_count_;
        if (brace_count_ != 0) return;
        objects_.push_back(std::move(current_));
        current_.clear();
    }
};

}  // namespace

std::vector<std::string> json_objects(const std::string& array_text) {
    JsonObjectScanner scanner;
    for (const char c : array_text) scanner.feed(c);
    return scanner.objects();
}

std::optional<std::string> json_array_text(std::istream& file) {
    std::string content;
    for (std::string line; std::getline(file, line);) content += line + "\n";
    const size_t array_start = content.find('[');
    const size_t array_end = content.find_last_of(']');
    if (array_start == std::string::npos || array_end == std::string::npos)
        return std::nullopt;
    return content.substr(array_start + 1, array_end - array_start - 1);
}

Fields json_fields(const std::string& json_star) {
    Fields fields;
    const std::regex field_regex("\"([^\"]+)\":\\s*\"([^\"]*)\"");
    std::smatch match;
    auto start = json_star.cbegin();
    while (std::regex_search(start, json_star.cend(), match, field_regex)) {
        fields[match[1].str()] = match[2].str();
        start = match.suffix().first;
    }
    return fields;
}

}  // namespace ioc::gaia::iau_parsing
