#include "astdyn/shape/PhaseReliability.hpp"

#include "ShapeConstants.hpp"
#include "astdyn/core/Constants.hpp"
#include "astdyn/shape/MeshGeometry.hpp"
#include "astdyn/time/TimeScale.hpp"

#include <cmath>

namespace astdyn::shape {

namespace {

/// JD of a YYYY-MM-DD date; nullopt for anything else.
std::optional<double> jd_of_date(const std::string& date) {
    const bool is_date = date.size() == DATE_LENGTH &&
                         date[DATE_FIRST_DASH] == '-' &&
                         date[DATE_SECOND_DASH] == '-';
    if (!is_date) return std::nullopt;
    const auto field = [&](std::size_t start, std::size_t length) {
        return std::atoi(date.substr(start, length).c_str());
    };
    return time::mjd_to_jd(time::calendar_to_mjd(
        field(0, DATE_FIRST_DASH), field(DATE_MONTH_START, DATE_FIELD_LENGTH),
        field(DATE_DAY_START, DATE_FIELD_LENGTH)));
}

/// Side of the closed @p contour that starts at its point @p i.
Eigen::Vector2d side_of(const std::vector<PlanePoint>& contour, std::size_t i) {
    return contour[(i + 1) % contour.size()] - contour[i];
}

double perimeter_of(const std::vector<PlanePoint>& contour) {
    double perimeter = 0.0;
    for (std::size_t i = 0; i < contour.size(); ++i)
        perimeter += side_of(contour, i).norm();
    return perimeter;
}

/// CONTOUR_POINTS points equally spaced along a closed contour.
std::vector<PlanePoint> resampled(const std::vector<PlanePoint>& contour) {
    const double perimeter = perimeter_of(contour);
    std::vector<PlanePoint> points;
    double walked = 0.0;
    for (std::size_t i = 0; i < contour.size(); ++i) {
        const double length = side_of(contour, i).norm();
        for (double next = perimeter * points.size() / CONTOUR_POINTS;
             next < walked + length && points.size() < CONTOUR_POINTS;
             next = perimeter * points.size() / CONTOUR_POINTS)
            points.push_back(contour[i] +
                             side_of(contour, i) * (next - walked) / length);
        walked += length;
    }
    return points;
}

std::vector<PlanePoint> circle(double diameter_km) {
    std::vector<PlanePoint> points;
    for (int i = 0; i < CONTOUR_POINTS; ++i) {
        const double angle_rad = constants::TWO_PI * i / CONTOUR_POINTS;
        points.push_back(HALF * diameter_km *
                         PlanePoint(std::cos(angle_rad), std::sin(angle_rad)));
    }
    return points;
}

/// Mean change of the silhouette turned by +/- @p angle_deg.
double change_km(const SizedBody& body, const Viewpoint& viewpoint,
                 const std::vector<PlanePoint>& nominal, double angle_deg) {
    const auto departure = [&](double extra_deg) {
        return contour_departure_km(
            nominal, resampled(outline(projected(body, viewpoint, extra_deg))));
    };
    return HALF * (departure(angle_deg) + departure(-angle_deg));
}

/// A rotation and the change of the silhouette it makes.
struct TurnedChange {
    double angle_deg = 0.0;
    double change_km = 0.0;
};

/// First rotation at which the change reaches that of the circle.
std::optional<double> phase_threshold_deg(const SizedBody& body,
                                          const Viewpoint& viewpoint) {
    const auto nominal = outline(projected(body, viewpoint));
    const double circle_km = contour_departure_km(
        nominal, circle(mean_projected_diameter(body.mesh_km)));
    TurnedChange before;
    for (const double angle : PHASE_STEPS_DEG) {
        const double change = change_km(body, viewpoint, nominal, angle);
        if (change >= circle_km)
            return before.angle_deg + (angle - before.angle_deg) *
                                          (circle_km - before.change_km) /
                                          (change - before.change_km);
        before = {angle, change};
    }
    return std::nullopt;
}

}  // namespace

bool PhaseReliability::is_reliable() const {
    const double safe_deg = threshold_deg.value_or(PHASE_STEPS_DEG.back());
    return error_deg < RELIABLE_PHASE_FRACTION * safe_deg;
}

PhaseReliability phase_reliability(const ModelInfo& info,
                                   const SizedBody& body,
                                   const Viewpoint& viewpoint) {
    const auto version_jd = jd_of_date(info.version);
    PhaseReliability phase;
    phase.is_from_version = version_jd.has_value();
    phase.reference_jd = version_jd.value_or(body.spin.reference_jd);
    const double turns_per_day = HOURS_PER_DAY / body.spin.period_h;
    phase.error_deg = FULL_TURN_DEG * turns_per_day *
                      std::abs(viewpoint.body_jd - phase.reference_jd) *
                      info.period_unit_h / body.spin.period_h;
    phase.threshold_deg = phase_threshold_deg(body, viewpoint);
    return phase;
}

}  // namespace astdyn::shape
