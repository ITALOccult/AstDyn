/**
 * @file test_shape_models.cpp
 * @brief DAMIT shapes: readers, silhouettes against closed formulas, bands,
 *        local archive and its failures.
 */

#include <gtest/gtest.h>

#include <astdyn/core/Constants.hpp>
#include <astdyn/io/NetworkPolicy.hpp>
#include <astdyn/io/OccultationJSONIO.hpp>
#include <astdyn/io/OccultationXMLIO.hpp>
#include <astdyn/pipeline/ShapeBands.hpp>
#include <astdyn/shape/DamitFiles.hpp>
#include <astdyn/shape/DamitTables.hpp>
#include <astdyn/shape/MeshGeometry.hpp>

#include <cmath>
#include <filesystem>
#include <fstream>
#include <functional>
#include <map>
#include <nlohmann/json.hpp>
#include <sstream>

#include "unique_temp_folder.hpp"

using namespace astdyn;
using namespace astdyn::shape;
using Eigen::Vector2d;
using Eigen::Vector3d;

namespace {

constexpr double kPi = constants::PI;

/// Closed latitude-longitude mesh of the surface @p at(theta, phi).
Mesh surface(int rings, int sectors,
             const std::function<Vector3d(double, double)>& at) {
    Mesh mesh;
    mesh.vertices.push_back(at(0.0, 0.0));
    for (int i = 1; i < rings; ++i)
        for (int j = 0; j < sectors; ++j)
            mesh.vertices.push_back(
                at(kPi * i / rings, 2.0 * kPi * j / sectors));
    mesh.vertices.push_back(at(kPi, 0.0));
    const int last = static_cast<int>(mesh.vertices.size()) - 1;
    const auto index = [&](int i, int j) {
        return 1 + (i - 1) * sectors + j % sectors;
    };
    for (int j = 0; j < sectors; ++j) {
        mesh.faces.push_back({0, index(1, j), index(1, j + 1)});
        mesh.faces.push_back(
            {last, index(rings - 1, j + 1), index(rings - 1, j)});
        for (int i = 1; i + 1 < rings; ++i) {
            mesh.faces.push_back(
                {index(i, j), index(i + 1, j), index(i + 1, j + 1)});
            mesh.faces.push_back(
                {index(i, j), index(i + 1, j + 1), index(i, j + 1)});
        }
    }
    return mesh;
}

/// @p rings fewer than the default make a coarse mesh, for the slow tests.
Mesh ellipsoid(double a, double b, double c, int rings = 120) {
    return surface(rings, 2 * rings, [=](double theta, double phi) {
        return Vector3d(a * std::sin(theta) * std::cos(phi),
                        b * std::sin(theta) * std::sin(phi),
                        c * std::cos(theta));
    });
}

/// Two boxes [-3,-1] and [1,3] joined by a thin bar: a concave body.
Mesh dumbbell() {
    Mesh mesh;
    const auto add_box = [&](Vector3d low, Vector3d high) {
        const int first = static_cast<int>(mesh.vertices.size());
        for (int k = 0; k < 8; ++k)
            mesh.vertices.emplace_back(k & 1 ? high.x() : low.x(),
                                       k & 2 ? high.y() : low.y(),
                                       k & 4 ? high.z() : low.z());
        for (const Face& f : std::initializer_list<Face>{
                 {0, 2, 1}, {1, 2, 3}, {4, 5, 6}, {5, 7, 6}, {0, 1, 4},
                 {1, 5, 4}, {2, 6, 3}, {3, 6, 7}, {0, 4, 2}, {2, 4, 6},
                 {1, 3, 5}, {3, 7, 5}})
            mesh.faces.push_back({first + f[0], first + f[1], first + f[2]});
    };
    add_box({-3, -1, -1}, {-1, 1, 1});
    add_box({1, -1, -1}, {3, 1, 1});
    add_box({-1, -0.1, -0.1}, {1, 0.1, 0.1});
    return mesh;
}

/// Pole on the ecliptic pole, no rotation at the reference epoch.
SpinState slow_spin(double period_h = 10.0) {
    return {0.0, 90.0, period_h, 2460000.5, 0.0, 0.0};
}

/// An ICRS direction from ecliptic J2000 coordinates.
astrometry::SkyDirection ecliptic_direction(double lon_deg, double lat_deg) {
    const double l = lon_deg * kPi / 180.0, b = lat_deg * kPi / 180.0;
    const double e = constants::OBLIQUITY_ECLIPJ2000;
    const Vector3d v(std::cos(b) * std::cos(l), std::cos(b) * std::sin(l),
                     std::sin(b));
    const Vector3d q(v.x(), std::cos(e) * v.y() - std::sin(e) * v.z(),
                     std::sin(e) * v.y() + std::cos(e) * v.z());
    return {astrometry::RightAscension::from_rad(std::atan2(q.y(), q.x())),
            astrometry::Declination::from_rad(std::asin(q.z()))};
}

double area(const std::vector<PlanePoint>& p) {
    double sum = 0.0;
    for (std::size_t i = 0; i < p.size(); ++i) {
        const auto& q = p[(i + 1) % p.size()];
        sum += p[i].x() * q.y() - q.x() * p[i].y();
    }
    return sum / 2.0;
}

/// Shadow moving east at 10 km/s through the centre of the Earth.
astrometry::OccultationParameters eastward_event() {
    astrometry::OccultationParameters params;
    params.dxi_dt = physics::Velocity::from_ms(10000.0);
    params.deta_dt = physics::Velocity::from_ms(0.0);
    params.t_ca = time::EpochTDB::from_mjd(61000.0);
    params.geocentric_distance = physics::Distance::from_au(2.0);
    params.substar_lat = astrometry::Angle::from_deg(0.0);
    return params;
}

ShapeModel model_of(Mesh mesh, bool is_calibrated) {
    ShapeModel model;
    model.info.id = "7";
    model.info.is_calibrated = is_calibrated;
    model.info.period_unit_h = 1e-6;
    model.info.version = "2020-01-01";
    model.spin = slow_spin();
    model.mesh = std::move(mesh);
    return model;
}

void write(const std::filesystem::path& path, const std::string& text) {
    std::filesystem::create_directories(path.parent_path());
    std::ofstream(path, std::ios::binary) << text;
}

const std::string kTetraObj =
    "v 1 1 1\nv 1 -1 -1\nv -1 1 -1\nv -1 -1 1\n"
    "f 1 2 3\nf 1 4 2\nf 1 3 4\nf 2 4 3\n";
const std::string kTetraTxt =
    "4 4\n1 1 1\n1 -1 -1\n-1 1 -1\n-1 -1 1\n"
    "3\n1 2 3\n3\n1 4 2\n3\n1 3 4\n3\n2 4 3\n";

/// A DAMIT site on disk: asteroid 1 with a normal model, 2 whose shape.obj
/// is missing (shape.txt linked by its page), 3 a tumbler, 4 with a
/// truncated mesh.
std::string fake_site(const std::filesystem::path& root) {
    write(root / "exports/table/asteroids",
          "\"id\",\"number\",\"name\"\n101,1,\"A\"\n102,2,\"B\"\n103,3,\"C\"\n"
          "104,4,\"D\"\n");
    write(root / "exports/table/asteroid_models",
          "\"id\",\"asteroid_id\",\"period\",\"yorp\",\"calibrated_size\","
          "\"equiv_diameter\",\"equiv_diameter_err\",\"quality_flag\","
          "\"version\"\n"
          "11,101,5.342,0.00000001,1,120,5,3,\"2019-02-03\"\n"
          "12,102,8.1,,,,,,\n14,104,9.25,,,,,,\n");
    write(root / "exports/table/references",
          "\"id\",\"author_short\",\"year\",\"title\",\"journal\",\"page\"\n"
          "5,\"Rossi & Bianchi\",2018,\"A title\non two lines\",\"A&A "
          "600\",\"A1\"\n");
    write(root / "exports/table/asteroid_models_references",
          "\"id\",\"asteroid_model_id\",\"reference_id\"\n1,11,5\n");
    const auto files = root / "generated_files/open/AsteroidModel";
    for (const char* id : {"11", "12", "14"})
        write(files / id / "spin.txt", "30 40 5.342\n2450000 10\n0.1\n");
    write(files / "11/shape.obj", kTetraObj);
    write(files / "14/shape.obj", "v 1 1 1\nv 1 -1 -1\nf 1 2 3\n");
    write(root / "asteroid_models/view/12",
          "<a href=\"/projects/damit/stored_files/open/99/shape.txt\">");
    write(root / "stored_files/open/99/shape.txt", kTetraTxt);
    return "file://" + root.string();
}

struct OfflineGuard {
    OfflineGuard() { io::set_offline_mode(astdyn::core::Switch::On); }
    ~OfflineGuard() { io::set_offline_mode(astdyn::core::Switch::Off); }
};

}  // namespace

TEST(ShapeFiles, ObjAndTxtGiveTheSameMesh) {
    std::istringstream obj(kTetraObj), txt(kTetraTxt);
    const Mesh a = read_shape_obj(obj, "obj"), b = read_shape_txt(txt, "txt");
    ASSERT_EQ(a.vertices.size(), 4u);
    EXPECT_EQ(a.faces, b.faces);
    for (int i = 0; i < 4; ++i) EXPECT_EQ(a.vertices[i], b.vertices[i]);
    EXPECT_NEAR(std::abs(signed_volume(a)), 8.0 / 3.0, 1e-12);
}

TEST(ShapeFiles, MalformedFilesAreRefused) {
    for (const char* text :
         {"", "v 1 2\n", "v 1 1 1\nf 1 2 3\n", "<html>error 500</html>",
          "v 0 0 0\nv 1 0 0\nv 0 1 0\nv 1 1 0\nf 1 2 3\nf 2 3 4\nf 1 3 4\n"
          "f 1 2 4\n",
          "v 1 1 1\nv 1 -1 -1\nv -1 1 -1\nv -1 -1 1\nf 1 2 x\n"}) {
        std::istringstream input(text);
        EXPECT_THROW((void)read_shape_obj(input, "bad"), std::runtime_error)
            << text;
    }
    std::istringstream cut(kTetraTxt.substr(0, kTetraTxt.size() - 4));
    EXPECT_THROW((void)read_shape_txt(cut, "cut"), std::runtime_error);
    std::istringstream spin("30 40\n");
    EXPECT_THROW((void)read_spin(spin, "spin"), std::runtime_error);
    std::istringstream zero("30 40 0\n2450000 0\n");
    EXPECT_THROW((void)read_spin(zero, "spin"), std::runtime_error);
}

TEST(ShapeGeometry, VolumeCentreAndMeanDiameterOfAnEllipsoid) {
    Mesh mesh = ellipsoid(3.0, 2.0, 1.0);
    EXPECT_NEAR(signed_volume(mesh), 4.0 / 3.0 * kPi * 6.0, 0.02);
    for (auto& v : mesh.vertices) v += Vector3d(5.0, -1.0, 2.0);
    EXPECT_NEAR((uniform_density_centre(mesh) - Vector3d(5, -1, 2)).norm(),
                0.0, 1e-9);
    // Cauchy: mean projected area = surface / 4; surface = 48.8821 for 3,2,1.
    EXPECT_NEAR(mean_projected_diameter(mesh), std::sqrt(48.8821 / kPi), 2e-3);
}

TEST(Silhouette, SphereIsACircleFromEverywhere) {
    const SizedBody body{slow_spin(), ellipsoid(50.0, 50.0, 50.0)};
    for (const double lat : {-70.0, 0.0, 35.0}) {
        const auto mesh =
            projected(body, {ecliptic_direction(123.0, lat), 2460123.4});
        for (const auto& p : outline(mesh)) EXPECT_NEAR(p.norm(), 50.0, 0.02);
        for (const double q : {-45.0, 0.0, 20.0})
            EXPECT_NEAR(chord_km(mesh, Vector2d(0.6, 0.8), q),
                        2.0 * std::sqrt(2500.0 - q * q), 0.06);
    }
}

/// Support function of a projected ellipsoid: h(n) = |diag(a,b,c) R^T n|.
TEST(Silhouette, TriaxialEllipsoidMatchesTheFormula) {
    const double a = 60.0, b = 40.0, c = 25.0;
    const SizedBody body{slow_spin(), ellipsoid(a, b, c)};
    const double lon = 70.0, lat = 20.0;
    // A quarter of a turn after the epoch: longitude of the long axis 90.
    const double jd = 2460000.5 + 2.5 / 24.0;
    const auto mesh = projected(body, {ecliptic_direction(lon, lat), jd});
    const double l = (lon - 90.0) * kPi / 180.0, p = lat * kPi / 180.0;
    // Star direction in the body frame, and the silhouette area formula.
    const Vector3d s(std::cos(p) * std::cos(l), std::cos(p) * std::sin(l),
                     std::sin(p));
    const double expected_area =
        kPi * std::sqrt(std::pow(b * c * s.x(), 2) + std::pow(a * c * s.y(), 2) +
                        std::pow(a * b * s.z(), 2));
    EXPECT_NEAR(area(outline(mesh)) / expected_area, 1.0, 1e-3);
    // Shortest and longest half widths: roots of the projected conic.
    double low = 1e9, high = 0.0;
    for (int i = 0; i < 1800; ++i) {
        const double t = kPi * i / 1800.0;
        const auto limbs = limb_points(mesh, Vector2d(std::cos(t), std::sin(t)));
        const double half =
            0.5 * (limbs.left_km - limbs.right_km)
                      .dot(left_of(Vector2d(std::cos(t), std::sin(t))));
        low = std::min(low, half);
        high = std::max(high, half);
    }
    const Vector3d u = s.unitOrthogonal(), v = s.cross(u);
    const Eigen::DiagonalMatrix<double, 3> axes2(a * a, b * b, c * c);
    Eigen::Matrix2d q;
    q << u.dot(axes2 * u), u.dot(axes2 * v), v.dot(axes2 * u), v.dot(axes2 * v);
    const Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eigen(q);
    EXPECT_NEAR(low, std::sqrt(eigen.eigenvalues()(0)), 0.02);
    EXPECT_NEAR(high, std::sqrt(eigen.eigenvalues()(1)), 0.02);
}

/// Sense of the rotation and handedness of the plane, on a body whose only
/// long axis starts at ecliptic longitude 0 and turns eastwards.
TEST(Silhouette, RotationIsAnticlockwiseSeenFromThePole) {
    const SizedBody body{slow_spin(), ellipsoid(50.0, 10.0, 10.0)};
    const auto star = ecliptic_direction(0.0, 90.0);  // seen from its pole
    const auto direction = [&](double jd) {
        const auto points = projected(body, {star, jd}).points_km;
        const auto far = *std::max_element(
            points.begin(), points.end(),
            [](const auto& x, const auto& y) { return x.norm() < y.norm(); });
        return std::atan2(far.y(), far.x());
    };
    const double turned = direction(2460000.5 + 1.0 / 24.0) -
                          direction(2460000.5);  // 36 degrees in one hour
    // From the star, looking down on the pole, east is to the left of the
    // sky but (xi, eta) are right-handed seen from the star: anticlockwise.
    EXPECT_NEAR(std::remainder(turned, kPi), 36.0 * kPi / 180.0, 0.02);
}

TEST(Silhouette, ConcaveBodyKeepsItsGap) {
    const SizedBody body{slow_spin(), dumbbell()};
    // Seen from ecliptic longitude 270: x to the right, z up.
    const auto mesh = projected(body, {ecliptic_direction(270.0, 0.0),
                                       2460000.5});
    EXPECT_NEAR(area(outline(mesh)), 4.0 + 4.0 + 2.0 * 0.2, 1e-6);
    const auto points = outline(mesh);
    // Along the axis of the body, above the bar: two boxes, no bar.
    const auto far = *std::max_element(
        points.begin(), points.end(),
        [](const auto& x, const auto& y) { return x.norm() < y.norm(); });
    const Vector2d diagonal = far.normalized();
    const double tilt = std::atan2(1.0, 3.0);
    for (const double sign : {-1.0, 1.0}) {
        const Vector2d axis = Eigen::Rotation2Dd(sign * tilt) * diagonal;
        const auto limbs = limb_points(mesh, axis);
        if ((limbs.left_km - limbs.right_km).dot(left_of(axis)) > 2.01)
            continue;  // the other corner of the box
        EXPECT_NEAR(chord_km(mesh, axis, 0.5), 4.0, 1e-9);
        EXPECT_NEAR(chord_km(mesh, axis, 0.0), 6.0, 1e-9);
        return;
    }
    FAIL() << "axis of the body not found";
}

TEST(ShapeShadow, SphereBandAndDurationsAreThoseOfTheCircle) {
    const SizedBody body{slow_spin(), ellipsoid(50.0, 50.0, 50.0)};
    const auto params = eastward_event();
    const ShapeEvent event{body, params, ecliptic_direction(10.0, 5.0)};
    // Ground under the centre: 6378.137 km * 7.292115e-5 rad/s eastwards.
    const double speed = 10.0 - 6378.137 * 7.292115e-5;
    EXPECT_NEAR(ground_velocity_km_s(params, 0.0).x(), speed, 1e-9);
    EXPECT_NEAR(earth_crossing_s(params), 2.0 * 6378.137 / 10.0, 1e-6);
    const BandEdges edges = edges_at(event, 0.0);
    EXPECT_NEAR(edges.left_km, 50.0, 0.02);
    EXPECT_NEAR(edges.right_km, -50.0, 0.02);
    EXPECT_NEAR(central_duration_s(event), 100.0 / speed, 0.01);
    EXPECT_NEAR(longest_duration(event).duration_s, 100.0 / speed, 0.01);
    const auto profile = duration_profile(event, 21);
    EXPECT_NEAR(profile[15].duration_s,
                2.0 * std::sqrt(2500.0 - 25.0 * 25.0) / speed, 0.02);
}

TEST(ShapeShadow, LightTimeAndRotationAlongTheTrack) {
    const SizedBody body{slow_spin(1.0), ellipsoid(50.0, 20.0, 20.0)};
    const auto params = eastward_event();
    const ShapeEvent event{body, params, ecliptic_direction(10.0, 5.0)};
    const double light_days = 2.0 * constants::AU / constants::C_LIGHT / 86400.0;
    EXPECT_NEAR(viewpoint_at(event, 0.0).body_jd,
                time::to_utc(params.t_ca).jd() - light_days, 1e-8);
    // Half a turn later the silhouette of an ellipsoid is the same.
    EXPECT_NEAR(edges_at(event, 1800.0).width_km(),
                edges_at(event, 0.0).width_km(), 0.7);
    const auto track = edges_along_track(event);
    double low = 1e9, high = 0.0;
    for (const auto& e : track) {
        low = std::min(low, e.width_km());
        high = std::max(high, e.width_km());
    }
    EXPECT_GT(high - low, 1.0);  // the band is not of constant width
}

TEST(PhaseReliability, ErrorGrowsFromTheVersionAndHasAThreshold) {
    const ShapeModel model = model_of(ellipsoid(50.0, 25.0, 25.0, 30), true);
    const SizedBody body = calibrated_body(model);
    // Seen in the plane of its equator, broadside.
    const Viewpoint side{ecliptic_direction(90.0, 0.0), 2460000.5};
    const auto phase = phase_reliability(model.info, body, side);
    EXPECT_TRUE(phase.is_from_version);
    const double days = 2460000.5 - 2458849.5;  // since 2020-01-01
    EXPECT_NEAR(phase.error_deg, 360.0 * 24.0 / 10.0 * days * 1e-6 / 10.0,
                1e-9);
    ASSERT_TRUE(phase.threshold_deg.has_value());
    EXPECT_GT(*phase.threshold_deg, 20.0);
    EXPECT_TRUE(phase.is_reliable());
    // From the pole a rotation of the pattern is as bad as a circle sooner.
    const auto pole = phase_reliability(model.info, body,
                                        {ecliptic_direction(0.0, 90.0),
                                         2460000.5});
    ASSERT_TRUE(pole.threshold_deg.has_value());
    EXPECT_LT(*pole.threshold_deg, *phase.threshold_deg);
    // A body of revolution around its spin axis never changes.
    const ShapeModel round = model_of(ellipsoid(50.0, 50.0, 25.0, 30), true);
    auto free = phase_reliability(round.info, calibrated_body(round), side);
    EXPECT_FALSE(free.threshold_deg.has_value());
    EXPECT_TRUE(free.is_reliable());
    free.error_deg = 46.0;  // more than half of the rotations tried
    EXPECT_FALSE(free.is_reliable());
}

TEST(DamitArchive, DownloadsOnlyWhatIsAskedAndKeepsIt) {
    const auto root = std::filesystem::path(astdyn::testing::unique_temp_folder("damit"));
    const std::string cache = (root / "cache").string();
    const DamitArchive archive(cache, fake_site(root / "site"));
    const auto one = archive.shapes_of("1");
    ASSERT_EQ(one.models.size(), 1u) << (one.notes.empty() ? "" : one.notes[0]);
    const auto& info = one.models[0].info;
    EXPECT_TRUE(info.is_calibrated);
    EXPECT_DOUBLE_EQ(info.size.diameter_km, 120.0);
    EXPECT_NEAR(info.period_unit_h, 0.001, 1e-15);
    EXPECT_EQ(info.version, "2019-02-03");
    EXPECT_DOUBLE_EQ(one.models[0].spin.yorp_rad_day2, 1e-8);
    ASSERT_EQ(info.references.size(), 1u);
    EXPECT_EQ(info.references[0], "Rossi & Bianchi (2018), A&A 600, A1");
    EXPECT_FALSE(std::filesystem::exists(cache + "/models/12"));
    // From now on the site is not needed.
    std::filesystem::remove_all(root / "site");
    const OfflineGuard offline;
    EXPECT_EQ(archive.shapes_of("1").models.size(), 1u);
    const auto two = archive.shapes_of("2");
    EXPECT_TRUE(two.models.empty());
    ASSERT_EQ(two.notes.size(), 1u);
    EXPECT_NE(two.notes[0].find("off-line"), std::string::npos);
}

TEST(DamitArchive, SaysWhyAShapeIsMissing) {
    const auto root = std::filesystem::path(astdyn::testing::unique_temp_folder("damit2"));
    const DamitArchive archive((root / "cache").string(),
                               fake_site(root / "site"));
    const auto two = archive.shapes_of("2");  // shape.obj missing: shape.txt
    ASSERT_EQ(two.models.size(), 1u);
    EXPECT_EQ(two.models[0].mesh.faces.size(), 4u);
    EXPECT_FALSE(two.models[0].info.is_calibrated);
    const auto notes_of = [&](const char* number) {
        const auto shapes = archive.shapes_of(number);
        EXPECT_TRUE(shapes.models.empty());
        return shapes.notes.empty() ? "" : shapes.notes[0];
    };
    EXPECT_NE(notes_of("3").find("tumbling"), std::string::npos);
    EXPECT_NE(notes_of("4").find("not usable"), std::string::npos);
    EXPECT_EQ(notes_of("5"), "no model in DAMIT");
    EXPECT_FALSE(std::filesystem::exists(root / "cache/models/14/shape.obj"));
}

TEST(ShapeBands, ReportPathsAndJson) {
    pipeline::Candidate candidate;
    candidate.asteroid_id = "1";
    candidate.params = eastward_event();
    const auto star = ecliptic_direction(10.0, 5.0);
    candidate.star.ra = star.ra;
    candidate.star.dec = star.dec;
    AsteroidShapes shapes;
    shapes.models = {model_of(ellipsoid(60.0, 40.0, 25.0, 30), true),
                     model_of(ellipsoid(0.6, 0.4, 0.25, 30), false)};
    shapes.models[1].info.id = "8";
    const auto bands = pipeline::shape_bands(candidate, shapes, 200.0);
    ASSERT_EQ(bands.paths.size(), 2u);
    ASSERT_EQ(bands.report.models.size(), 2u);
    const auto& own_size = bands.report.models[0];
    const auto& given_size = bands.report.models[1];
    EXPECT_NEAR(given_size.diameter_km, 200.0, 1e-6);
    // Same shape: the two bands are in the ratio of the diameters.
    EXPECT_NEAR(given_size.shadow.edges.width_km() /
                    own_size.shadow.edges.width_km(),
                given_size.diameter_km / own_size.diameter_km, 1e-6);
    EXPECT_FALSE(bands.paths[0].shadow_north.empty());
    EXPECT_NE(bands.paths[0].description.find("CC BY 4.0"), std::string::npos);

    astrometry::OccultationEvent event;
    const std::string xml_before = io::OccultationXMLIO::write_string({event});
    const std::string json_before =
        io::OccultationJSONIO::write_string({event});
    EXPECT_EQ(json_before.find("\"shape\""), std::string::npos);
    event.shape_report = bands.report;
    EXPECT_EQ(io::OccultationXMLIO::write_string({event}), xml_before);
    const auto root =
        nlohmann::json::parse(io::OccultationJSONIO::write_string({event}));
    const auto& shape = root["events"][0]["shape"];
    EXPECT_EQ(shape["primary_band"], "silhouette");
    EXPECT_EQ(shape["models"][0]["role"], "primary");
    EXPECT_EQ(shape["models"][1]["role"], "indicative");
    EXPECT_EQ(shape["license"], "CC BY 4.0");
    EXPECT_EQ(shape["models"][0]["shadow"]["duration_profile"].size(), 21u);
}

/// A sphere must give the lines of the circular path, sides included. The
/// furthest vertex of the 40-ring mesh is up to 2.25 degrees from the point of
/// tangency: 0.08 km across the motion, 3.9 km along it.
TEST(ShapeBands, SphereDrawsTheLinesOfTheCircle) {
    pipeline::Candidate candidate;
    candidate.params = eastward_event();
    candidate.params.eta_ca = physics::Distance::from_km(1500.0);
    candidate.params.impact_parameter = physics::Distance::from_km(1500.0);
    candidate.params.cross_track_uncertainty = physics::Distance::from_km(40.0);
    const auto star = ecliptic_direction(10.0, 5.0);
    candidate.star.ra = star.ra;
    candidate.star.dec = star.dec;
    AsteroidShapes shapes;
    shapes.models = {model_of(ellipsoid(100.0, 100.0, 100.0, 40), true)};
    const auto path = pipeline::shape_bands(candidate, shapes, 200.0).paths[0];
    const auto circle = astrometry::OccultationMapper::compute_path(
        candidate.params, {.star = star,
                           .asteroid_diameter = physics::Distance::from_km(200.0),
                           .tca_utc = time::to_utc(candidate.params.t_ca)});
    const auto expect_same = [](const auto& a, const auto& b) {
        ASSERT_EQ(a.size(), b.size());
        ASSERT_FALSE(a.empty());
        const auto& p = a[a.size() / 2];
        const auto& q = b[b.size() / 2];
        EXPECT_NEAR(p.lat.to_deg(), q.lat.to_deg(), 2e-3);
        EXPECT_NEAR(p.lon.to_deg(), q.lon.to_deg(), 0.04);
    };
    expect_same(path.shadow_north, circle.shadow_north);
    expect_same(path.shadow_south, circle.shadow_south);
    expect_same(path.sigma1_north, circle.sigma1_north);
    expect_same(path.sigma1_south, circle.sigma1_south);
}
