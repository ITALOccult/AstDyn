#include "GaiaTapCsv.hpp"
#include "astdyn/core/MemberPointer.hpp"

#include <array>
#include <optional>
#include <sstream>
#include <stdexcept>
#include <type_traits>
#include <variant>

namespace ioc::gaia::tap {

namespace {

using StarField = std::variant<astdyn::MemberPointer<GaiaStar, int64_t>,
                               astdyn::MemberPointer<GaiaStar, double>,
                               astdyn::MemberPointer<GaiaStar, int>>;

/// Column order of BASIC_COLUMNS followed by ERROR_MODEL_COLUMNS.
const auto CSV_COLUMNS = std::to_array<StarField>({
    &GaiaStar::source_id,
    &GaiaStar::ra,
    &GaiaStar::dec,
    &GaiaStar::parallax,
    &GaiaStar::parallax_error,
    &GaiaStar::pmra,
    &GaiaStar::pmdec,
    &GaiaStar::pmra_error,
    &GaiaStar::pmdec_error,
    &GaiaStar::phot_g_mean_mag,
    &GaiaStar::phot_bp_mean_mag,
    &GaiaStar::phot_rp_mean_mag,
    &GaiaStar::astrometric_excess_noise,
    &GaiaStar::astrometric_chi2_al,
    &GaiaStar::visibility_periods_used,
    &GaiaStar::ra_error,
    &GaiaStar::dec_error,
    &GaiaStar::astrometric_params_solved,
    &GaiaStar::ra_dec_corr,
    &GaiaStar::ra_parallax_corr,
    &GaiaStar::ra_pmra_corr,
    &GaiaStar::ra_pmdec_corr,
    &GaiaStar::dec_parallax_corr,
    &GaiaStar::dec_pmra_corr,
    &GaiaStar::dec_pmdec_corr,
    &GaiaStar::parallax_pmra_corr,
    &GaiaStar::parallax_pmdec_corr,
    &GaiaStar::pmra_pmdec_corr,
});

/// std::sto* semantics: leading blanks and a numeric prefix are accepted.
template <class Number>
std::optional<Number> number_prefix(const std::string& field) {
    try {
        if constexpr (std::is_same_v<Number, double>) {
            return std::stod(field);
        } else if constexpr (std::is_same_v<Number, int>) {
            return std::stoi(field);
        } else {
            return static_cast<Number>(std::stoll(field));
        }
    } catch (const std::logic_error&) {
        // invalid_argument or out_of_range: Gaia leaves the field empty
        return std::nullopt;
    }
}

/// Stores the field in the star's member, unless it is not a number.
struct FieldWriter {
    GaiaStar& star;
    const std::string& field;

    template <class Number>
    void operator()(Number GaiaStar::*member) const {
        if (auto value = number_prefix<Number>(field)) star.*member = *value;
    }
};

GaiaStar star_from_line(const std::string& line) {
    GaiaStar star;
    std::istringstream fields(line);
    std::string field;
    for (const StarField& column : CSV_COLUMNS) {
        if (!std::getline(fields, field, ',')) break;
        std::visit(FieldWriter{star, field}, column);
    }
    return star;
}

bool is_data_line(const std::string& line) {
    return !line.empty() && line[0] != '#';
}

}  // namespace

bool is_complete_csv(const std::string& csv_text) {
    return csv_text.ends_with('\n') && !csv_text.starts_with('<');
}

std::vector<GaiaStar> stars_from_csv(const std::string& csv_text) {
    std::vector<GaiaStar> stars;
    std::istringstream lines(csv_text);
    std::string line;
    if (!std::getline(lines, line)) return stars;
    while (std::getline(lines, line)) {
        if (!is_data_line(line)) continue;
        if (const auto star = checked(star_from_line(line)))
            stars.push_back(*star);
    }
    return stars;
}

}  // namespace ioc::gaia::tap
