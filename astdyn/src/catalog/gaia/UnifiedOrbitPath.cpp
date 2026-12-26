#include <astdyn/catalog/gaia/unified_gaia_catalog.h>

#include "UnifiedCatalogConstants.hpp"
#include "UnifiedPathGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace ioc::gaia {

namespace {

using unified::POINT_WINDOW_DAYS;

/// Chebyshev series of @p coeffs, not empty, at @p u in [-1, 1].
double series_at(double u, const std::vector<double>& coeffs) {
    double t_prev = 1.0;
    double t_curr = u;
    double result = coeffs[0] * t_prev;
    if (coeffs.size() > 1) result += coeffs[1] * t_curr;
    for (std::size_t k = 2; k < coeffs.size(); ++k) {
        double t_next = 2.0 * u * t_curr - t_prev;
        result += coeffs[k] * t_next;
        t_prev = t_curr;
        t_curr = t_next;
    }
    return result;
}

/// Chebyshev series at t, with t clamped to the polynomial's interval.
double chebyshev_value(double t, const ChebyshevPolynomial& poly,
                       const std::vector<double>& coeffs) {
    if (coeffs.empty()) return 0.0;
    if (std::abs(poly.t_end - poly.t_start) < POINT_WINDOW_DAYS)
        return coeffs[0];
    const double u =
        2.0 * (t - poly.t_start) / (poly.t_end - poly.t_start) - 1.0;
    return series_at(std::clamp(u, -1.0, 1.0), coeffs);
}

CelestialPoint position_at(double t, const ChebyshevPolynomial& poly) {
    return {chebyshev_value(t, poly, poly.coeffs_ra),
            chebyshev_value(t, poly, poly.coeffs_dec)};
}

bool covers(const ChebyshevPolynomial& poly, double t) {
    return t >= poly.t_start && t <= poly.t_end;
}

/// The first polynomial covering t, in polys sorted by start time.
const ChebyshevPolynomial* covering_sorted(
    const std::vector<ChebyshevPolynomial>& polys, double t) {
    for (const auto& poly : polys) {
        if (covers(poly, t)) return &poly;
        if (poly.t_start > t) break;
    }
    return nullptr;
}

/// The first polynomial covering t, scanning them all.
const ChebyshevPolynomial* covering_any(
    const std::vector<ChebyshevPolynomial>& polys, double t) {
    for (const auto& poly : polys) {
        if (covers(poly, t)) return &poly;
    }
    return nullptr;
}

double sampling_step(const OrbitQueryParams& params) {
    if (params.step_size > 0) return params.step_size;
    double step =
        (params.t_end - params.t_start) / unified::DEFAULT_ORBIT_STEPS;
    return step > 0 ? step : 1.0;
}

bool is_new_point(const std::vector<CelestialPoint>& path,
                  const CelestialPoint& point) {
    return path.empty() ||
           std::abs(path.back().ra - point.ra) > unified::DUPLICATE_END_DEG ||
           std::abs(path.back().dec - point.dec) > unified::DUPLICATE_END_DEG;
}

/// The window end is added when the regular samples missed it.
void append_end_point(std::vector<CelestialPoint>& path,
                      const std::vector<ChebyshevPolynomial>& polys,
                      const OrbitQueryParams& params) {
    if (std::abs(params.t_end - params.t_start) <= POINT_WINDOW_DAYS) return;
    const auto* poly = covering_any(polys, params.t_end);
    if (!poly) return;
    CelestialPoint end = position_at(params.t_end, *poly);
    if (is_new_point(path, end)) path.push_back(end);
}

}  // namespace

std::vector<CelestialPoint> sampleOrbitPath(const OrbitQueryParams& params) {
    std::vector<CelestialPoint> path;
    const double step = sampling_step(params);
    std::vector<ChebyshevPolynomial> polys = params.polynomials;
    std::sort(polys.begin(), polys.end(),
              [](const ChebyshevPolynomial& a, const ChebyshevPolynomial& b) {
                  return a.t_start < b.t_start;
              });
    for (double t = params.t_start; t <= params.t_end; t += step) {
        if (const auto* poly = covering_sorted(polys, t))
            path.push_back(position_at(t, *poly));
    }
    append_end_point(path, polys, params);
    return path;
}

double distanceToPath(double ra_deg, double dec_deg,
                      const std::vector<CelestialPoint>& path) {
    if (path.empty()) return std::numeric_limits<double>::max();
    if (path.size() == 1)
        return angularDistance({ra_deg, dec_deg},
                               {path.front().ra, path.front().dec});
    return unified::distance_to_polyline_deg({ra_deg, dec_deg}, path);
}

}  // namespace ioc::gaia
