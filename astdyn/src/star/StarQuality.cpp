#include "astdyn/star/StarQuality.hpp"

#include "astdyn/star/StarAnalysisConstants.hpp"

#include <algorithm>
#include <cmath>
#include <sstream>

namespace astdyn::star {
namespace {

std::string number_text(double value) {
    std::ostringstream text;
    text << value;
    return text.str();
}

/// The verdict is the worst level any reason gives.
void raise(QualityReport& report, QualityVerdict level, std::string reason) {
    report.verdict = std::max(report.verdict, level);
    report.reasons.push_back(std::move(reason));
}

void judge_ruwe(const catalog::Star& star, QualityReport& report) {
    const std::string ruwe = "RUWE " + number_text(star.ruwe);
    if (star.ruwe >= RUWE_UNRELIABLE)
        raise(report, QualityVerdict::unreliable,
              ruwe + " >= " + number_text(RUWE_UNRELIABLE));
    else if (star.ruwe >= RUWE_CAUTION)
        raise(report, QualityVerdict::caution,
              ruwe + " >= " + number_text(RUWE_CAUTION));
}

bool is_position_only(const catalog::Star& star) {
    const int code = star.astrometric_params_solved;
    return code == POSITION_ONLY_SOLUTION_CODE ||
           code == POSITION_ONLY_PARAMETERS;
}

void judge_solution(const catalog::Star& star, QualityReport& report) {
    if (is_position_only(star))
        raise(report, QualityVerdict::unreliable,
              "position-only solution (2 parameters): no proper motion");
    if (star.astrometric_excess_noise >= EXCESS_NOISE_CAUTION_MAS)
        raise(report, QualityVerdict::caution,
              "astrometric excess noise " +
                  number_text(star.astrometric_excess_noise) + " mas >= " +
                  number_text(EXCESS_NOISE_CAUTION_MAS));
}

void judge_multiplicity(const catalog::StarMultiplicity& flags,
                        QualityReport& report) {
    if (flags.duplicated_source.value_or(false))
        raise(report, QualityVerdict::caution, "duplicated_source");
    if (flags.non_single_star.value_or(0) > 0)
        raise(report, QualityVerdict::caution,
              "non_single_star " + std::to_string(*flags.non_single_star));
}

bool has_quality_data(const catalog::Star& star) {
    return star.ruwe > 0.0 || star.astrometric_params_solved > 0;
}

}  // namespace

QualityReport star_quality(const catalog::Star& star) {
    QualityReport report;
    judge_ruwe(star, report);
    judge_solution(star, report);
    judge_multiplicity(star.details.multiplicity, report);
    if (!has_quality_data(star))
        raise(report, QualityVerdict::caution, "no RUWE nor solution type");
    return report;
}

std::string name_of(QualityVerdict verdict) {
    switch (verdict) {
        case QualityVerdict::caution:
            return "caution";
        case QualityVerdict::unreliable:
            return "unreliable";
        case QualityVerdict::good:
            break;
    }
    return "good";
}

double gaia_error_inflation_factor(double g_mag) {
    const double g = std::clamp(g_mag, INFLATION_BRIGHT_LIMIT_MAG,
                                INFLATION_FAINT_LIMIT_MAG);
    const double peak_offset = (g - INFLATION_PEAK_MAG) /
                               INFLATION_PEAK_WIDTH_MAG;
    return INFLATION_PEAK * std::exp(-peak_offset * peak_offset) +
           INFLATION_P0 + INFLATION_P1 * g + INFLATION_P2 * g * g;
}

bool is_error_inflated(const catalog::Star& star,
                       const StarAnalysisOptions& options) {
    if (options.gaia_error_inflation) return true;
    return options.inflate_unreliable &&
           star_quality(star).verdict == QualityVerdict::unreliable;
}

}  // namespace astdyn::star
