#include "PackedDesignation.hpp"

#include <algorithm>
#include <cctype>
#include <cstring>

#include "ObservationReaderConstants.hpp"
#include "astdyn/utils/StringUtils.hpp"

namespace astdyn::observations::packed {

using namespace reader;

namespace {

bool is_digit(char c) { return std::isdigit(static_cast<unsigned char>(c)); }

bool is_alphanumeric(const std::string& text) {
    return std::all_of(text.begin(), text.end(), [](unsigned char c) {
        return std::isalnum(c);
    });
}

/// 0-9, then A-Z from 10, then a-z from 36.
int base62_digit(char c) {
    if (is_digit(c)) return c - '0';
    if (c >= 'A' && c <= 'Z') return DECIMAL_DIGITS + (c - 'A');
    return DECIMAL_DIGITS + LETTERS + (c - 'a');
}

int base62_value(const std::string& text) {
    int value = 0;
    for (const char c : text) value = value * BASE_62 + base62_digit(c);
    return value;
}

/// "2007" of "K07Tf8A"; empty when the text has no packed year.
std::string packed_year(const std::string& text) {
    const std::string digits = text.substr(1, 2);
    if (!utils::is_numeric(digits)) return {};
    for (const auto& century : io::mpc80::PACKED_CENTURIES)
        if (century.letter == text[0])
            return std::to_string(century.first_year + std::stoi(digits));
    return {};
}

/// "2040 P-L" of "PLS2040"; empty when not a survey designation.
std::string survey_designation(const std::string& text) {
    for (const auto& survey : SURVEY_CODES)
        if (text.rfind(survey.packed, 0) == 0)
            return text.substr(SURVEY_CODE_LENGTH) + " " + survey.name;
    return {};
}

/// Half month and order, as minor planets ("TA418") or comets ("P1-B").
std::string half_month_and_order(const std::string& text) {
    const int order = base62_digit(text[PACKED_ORDER_TENS]) * DECIMAL_DIGITS +
                      base62_digit(text[PACKED_ORDER_UNITS]);
    const std::string half_month(1, text[PACKED_HALF_MONTH]);
    const char last = text[PACKED_LAST];
    if (std::isupper(static_cast<unsigned char>(last)))
        return half_month + last + (order > 0 ? std::to_string(order) : "");
    const std::string comet = half_month + std::to_string(order);
    if (last == WHOLE_COMET) return comet;
    return comet + "-" + utils::to_upper(std::string(1, last));
}

}  // namespace

int minor_planet_number(const std::string& text) {
    if (text.size() != PACKED_NUMBER_LENGTH) return 0;
    const std::string tail = text.substr(1);
    if (text[0] == TILDE_NUMBER_MARK)
        return is_alphanumeric(tail) ? FIRST_TILDE_NUMBER + base62_value(tail)
                                     : 0;
    if (!is_alphanumeric(text) || !utils::is_numeric(tail)) return 0;
    return base62_digit(text[0]) * NUMBERS_PER_LETTER + std::stoi(tail);
}

std::string numbered_comet(const std::string& text) {
    if (text.size() != PACKED_NUMBER_LENGTH) return {};
    const std::string number = text.substr(0, COMET_TYPE_COLUMN);
    const char type = text[COMET_TYPE_COLUMN];
    if (!utils::is_numeric(number) || !std::strchr(COMET_TYPES, type))
        return {};
    return std::to_string(std::stoi(number)) + type;
}

std::string provisional(const std::string& text) {
    if (text.size() != PACKED_PROVISIONAL_LENGTH || !is_alphanumeric(text))
        return text;
    const std::string survey = survey_designation(text);
    if (!survey.empty()) return survey;
    const std::string year = packed_year(text);
    if (year.empty() || !is_digit(text[PACKED_ORDER_UNITS])) return text;
    return year + " " + half_month_and_order(text);
}

}  // namespace astdyn::observations::packed
