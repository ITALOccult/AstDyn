/**
 * @file test_offline_inputs.cpp
 * @brief Local inputs for off-line use (OccultWatcher Cloud): star CSV,
 *        asteroid data CSV, the fixed star list catalogue, MAG from .eq1 and
 *        the off-line switch.
 */

#include <gtest/gtest.h>
#include <astdyn/catalog/GaiaDR3Catalog.hpp>
#include <astdyn/catalog/StarCsvReader.hpp>
#include <astdyn/io/AsteroidInfoReader.hpp>
#include <astdyn/io/CovarianceIO.hpp>
#include <astdyn/io/HorizonsClient.hpp>
#include <astdyn/io/NetworkPolicy.hpp>
#include <astdyn/io/PathUtils.hpp>
#include <astdyn/AstDynEngineTypes.hpp>
#include <astdyn/pipeline/Session.hpp>

#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <vector>

using namespace astdyn;
using astdyn::astrometry::Angle;
using astdyn::astrometry::Declination;
using astdyn::astrometry::RightAscension;

namespace {

// Header exactly as proposed for OWC (gaia_source names), with Windows line ends.
const char* const kStarHeader =
    "source_id,ra,dec,parallax,pmra,pmdec,ra_error,dec_error,parallax_error,pmra_error,"
    "pmdec_error,astrometric_params_solved,ra_dec_corr,ra_parallax_corr,ra_pmra_corr,"
    "ra_pmdec_corr,dec_parallax_corr,dec_pmra_corr,dec_pmdec_corr,parallax_pmra_corr,"
    "parallax_pmdec_corr,pmra_pmdec_corr,phot_g_mean_mag,phot_bp_mean_mag,phot_rp_mean_mag,"
    "ruwe,astrometric_excess_noise\r\n";

const char* const kStarRow =
    "4117364233389858816,268.40330,-21.78915,0.512,-1.25,-3.50,0.021,0.017,0.025,0.027,"
    "0.019,31,0.11,-0.12,0.13,-0.14,0.15,-0.16,0.17,-0.18,0.19,-0.20,12.345,12.900,11.650,"
    "1.03,0.0\r\n";

std::vector<catalog::Star> one_star() {
    std::istringstream input(std::string(kStarHeader) + kStarRow);
    return catalog::read_gaia_star_csv(input, "stars.csv");
}

/// Restores the global switch whatever the test does.
struct OfflineGuard {
    OfflineGuard() { io::set_offline_mode(astdyn::core::Switch::On); }
    ~OfflineGuard() { io::set_offline_mode(astdyn::core::Switch::Off); }
};

} // namespace

TEST(StarCsvReader, ReadsEveryGaiaColumn) {
    const auto stars = one_star();
    ASSERT_EQ(stars.size(), 1u);
    const auto& s = stars.front();
    EXPECT_EQ(s.source_id, 4117364233389858816LL);
    EXPECT_NEAR(s.ra.to_deg(), 268.40330, 1e-12);
    EXPECT_NEAR(s.dec.to_deg(), -21.78915, 1e-12);
    EXPECT_NEAR(s.parallax.to_mas(), 0.512, 1e-12);
    EXPECT_NEAR(s.pm_ra_cosdec.to_mas_yr(), -1.25, 1e-12);
    EXPECT_NEAR(s.pm_dec.to_mas_yr(), -3.50, 1e-12);
    EXPECT_DOUBLE_EQ(s.ra_error_mas, 0.021);
    EXPECT_DOUBLE_EQ(s.pmdec_error_mas_yr, 0.019);
    EXPECT_EQ(s.astrometric_params_solved, 31);
    EXPECT_DOUBLE_EQ(s.ra_dec_corr, 0.11);
    EXPECT_DOUBLE_EQ(s.pmra_pmdec_corr, -0.20);
    EXPECT_DOUBLE_EQ(s.g_mag, 12.345);
    EXPECT_DOUBLE_EQ(s.bp_mag, 12.900);
    EXPECT_DOUBLE_EQ(s.rp_mag, 11.650);
    EXPECT_NEAR(s.bp_rp, 1.25, 1e-12);
    EXPECT_DOUBLE_EQ(s.ruwe, 1.03);
}

TEST(StarCsvReader, AnyColumnOrderAndEmptyValues) {
    std::istringstream input("# comment\ndec,ra,source_id,phot_bp_mean_mag,parallax\n"
                             "10.5,20.25,42,,null\n");
    const auto stars = catalog::read_gaia_star_csv(input, "s.csv");
    ASSERT_EQ(stars.size(), 1u);
    EXPECT_EQ(stars[0].source_id, 42);
    EXPECT_NEAR(stars[0].ra.to_deg(), 20.25, 1e-12);
    EXPECT_DOUBLE_EQ(stars[0].bp_mag, 99.0);       // missing, not zero
    EXPECT_DOUBLE_EQ(stars[0].parallax.to_mas(), 0.0);
}

TEST(StarCsvReader, RejectsMissingColumnsAndBadValues) {
    std::istringstream no_dec("source_id,ra\n1,2\n");
    EXPECT_THROW((void)catalog::read_gaia_star_csv(no_dec, "s.csv"), std::runtime_error);
    std::istringstream bad_ra("source_id,ra,dec\n1,abc,2\n");
    EXPECT_THROW((void)catalog::read_gaia_star_csv(bad_ra, "s.csv"), std::runtime_error);
    std::istringstream out_of_range("source_id,ra,dec\n1,10,95\n");
    EXPECT_THROW((void)catalog::read_gaia_star_csv(out_of_range, "s.csv"), std::runtime_error);
    std::istringstream empty("source_id,ra,dec\n");
    EXPECT_THROW((void)catalog::read_gaia_star_csv(empty, "s.csv"), std::runtime_error);
}

TEST(AsteroidInfoReader, ReadsRowsAndIgnoresUnknownColumns) {
    std::istringstream input("number,name,diameter,diameter_error,albedo\r\n"
                             "4337,Arecibo,24.03,0.21,0.05\r\n"
                             "820987,,,,\r\n");
    const auto info = io::read_asteroid_info_csv(input, "a.csv");
    ASSERT_EQ(info.size(), 2u);
    EXPECT_EQ(info.at("4337").name, "Arecibo");
    EXPECT_DOUBLE_EQ(*info.at("4337").diameter_km, 24.03);
    EXPECT_DOUBLE_EQ(*info.at("4337").diameter_error_km, 0.21);
    EXPECT_TRUE(info.at("820987").name.empty());
    EXPECT_FALSE(info.at("820987").diameter_km.has_value());
}

TEST(AsteroidInfoReader, AcceptsAUtf8ByteOrderMark) {
    // Excel and the .NET StreamWriter start a UTF-8 file with a BOM.
    std::istringstream input("\xEF\xBB\xBFnumber,name,diameter,diameter_error\r\n"
                             "9091,Ishidatakaki,4.3,0.4\r\n");
    const auto info = io::read_asteroid_info_csv(input, "bom.csv");
    ASSERT_EQ(info.size(), 1u);
    EXPECT_DOUBLE_EQ(*info.at("9091").diameter_km, 4.3);
}

TEST(AsteroidInfoReader, RejectsRepeatsAndNegativeDiameters) {
    std::istringstream repeated("number,diameter\n1,10\n1,11\n");
    EXPECT_THROW((void)io::read_asteroid_info_csv(repeated, "a.csv"), std::runtime_error);
    std::istringstream negative("number,diameter\n1,-10\n");
    EXPECT_THROW((void)io::read_asteroid_info_csv(negative, "a.csv"), std::runtime_error);
}

TEST(StarListCatalog, AnswersFromTheListWithoutNetwork) {
    OfflineGuard offline;
    catalog::GaiaDR3Catalog::initialize_from_stars(one_star());
    auto& cat = catalog::GaiaDR3Catalog::instance();
    EXPECT_TRUE(cat.is_star_list());

    catalog::ConeQuery near;
    near.ra = RightAscension(Angle::from_deg(268.40));
    near.dec = Declination(Angle::from_deg(-21.79));
    near.radius = Angle::from_deg(0.01);
    near.max_magnitude = 15.0;
    EXPECT_EQ(cat.query_cone(near).size(), 1u);

    catalog::ConeQuery far = near;
    far.dec = Declination(Angle::from_deg(-20.0));
    EXPECT_TRUE(cat.query_cone(far).empty());

    const auto errors = cat.fetch_astrometric_errors(4117364233389858816LL);
    ASSERT_TRUE(errors.has_value());
    EXPECT_DOUBLE_EQ(errors->dec_parallax_corr, 0.15);
    const auto photometry = cat.fetch_photometry(4117364233389858816LL);
    ASSERT_TRUE(photometry.has_value());
    EXPECT_DOUBLE_EQ(photometry->bp_mag, 12.900);
    EXPECT_FALSE(cat.fetch_photometry(1).has_value());   // not in the list: no archive query
    catalog::GaiaDR3Catalog::shutdown();
}

TEST(NetworkPolicy, OfflineModeRefusesHorizons) {
    OfflineGuard offline;
    io::HorizonsClient horizons;
    EXPECT_THROW((void)horizons.query_physical_properties("4337"), io::OfflineModeError);
}

TEST(CovarianceIO, MagRecordGivesHAndG) {
    const auto path = std::filesystem::temp_directory_path() / "astdyn_mag_test.eq1";
    {
        std::ofstream out(path);
        out << "format  = 'OEF2.0'\nEND_OF_HEADER\n4337\n"
               " EQU   2.4422006007606352E+00  -0.127068240804894   0.160903058776970"
               "   -0.000117172683929   -0.021044979438539  34.3772845966664\n"
               " MJD     61200.000000000 TDT\n MAG  11.950  0.240\n";
    }
    const auto orbit = io::CovarianceIO::read_eq1(path.string());
    EXPECT_TRUE(orbit.has_magnitude);
    EXPECT_DOUBLE_EQ(orbit.h_mag, 11.95);
    EXPECT_DOUBLE_EQ(orbit.g_slope, 0.24);
    std::filesystem::remove(path);
}

TEST(PathUtils, ExpandsOnlyALeadingTilde) {
    const char* home = std::getenv("HOME");
    if (home == nullptr) GTEST_SKIP() << "HOME is not set";
    const std::string home_dir(home);
    EXPECT_EQ(io::expand_home("~/.ioccultcalc/de440s.bsp"), home_dir + "/.ioccultcalc/de440s.bsp");
    EXPECT_EQ(io::expand_home("~"), home_dir);
    EXPECT_EQ(io::expand_home("/data/~/x.bsp"), "/data/~/x.bsp");
    EXPECT_EQ(io::expand_home("~other/x.bsp"), "~other/x.bsp");
    EXPECT_EQ(io::expand_home("de440s.bsp"), "de440s.bsp");
}

namespace {
// POSIX setenv is not in the Windows C runtime.
void set_env(const char* name, const char* value) {
#ifdef _WIN32
    _putenv_s(name, value);
#else
    setenv(name, value, 1);
#endif
}

void unset_env(const char* name) {
#ifdef _WIN32
    _putenv_s(name, "");
#else
    unsetenv(name);
#endif
}
}  // namespace

namespace {
/// Sets environment variables for one test and puts the old values back.
class EnvironmentOverride {
public:
    void set(const char* name, const std::string& value) {
        const char* old = std::getenv(name);
        saved_.push_back({name, old != nullptr, old ? old : ""});
        set_env(name, value.c_str());
    }
    ~EnvironmentOverride() {
        for (auto it = saved_.rbegin(); it != saved_.rend(); ++it)
            it->had_value ? set_env(it->name, it->value.c_str())
                          : unset_env(it->name);
    }

private:
    struct Saved {
        const char* name;
        bool had_value;
        std::string value;
    };
    std::vector<Saved> saved_;
};
}  // namespace

TEST(PathUtils, WithoutHomeTheWindowsProfileIsTheHomeDirectory) {
    // A Windows program started outside MSYS has USERPROFILE and no HOME: the
    // data installed by ioccultcalc_setup.py must still be found there.
    const auto profile = std::filesystem::temp_directory_path() /
                         ("astdyn_userprofile_" + std::to_string(std::rand()));
    const auto ephemerides = profile / ".ioccultcalc" / "ephemerides";
    std::filesystem::create_directories(ephemerides);
    { std::ofstream touch(ephemerides / "de441.bsp"); }
    const std::string home_dir = profile.string();
    {
        EnvironmentOverride environment;
        environment.set("HOME", "");
        environment.set("USERPROFILE", home_dir);
        environment.set("ASTDYN_EPHEMERIS_PATH", "");
        EXPECT_EQ(io::home_directory(), home_dir);
        EXPECT_EQ(io::expand_home("~/x.bsp"), home_dir + "/x.bsp");
        const std::string expected =
            home_dir + "/.ioccultcalc/ephemerides/de441.bsp";
        EXPECT_EQ(pipeline::default_planetary_ephemeris_path(), expected);
        EXPECT_EQ(resolve_default_ephemeris_path(), expected);
    }
    std::filesystem::remove_all(profile);
}

TEST(OfflinePhotometry, LocalCatalogStarWithoutColoursStaysOffline) {
    // The local SQLite extract has G only: off line, a star without BP/RP must
    // not send the export to the Gaia archive (which would end the run with 3).
    const auto home = std::filesystem::temp_directory_path() / "astdyn_offline_photometry";
    std::filesystem::create_directories(home / ".ioccultcalc");
    const char* old_home = std::getenv("HOME");
    const std::string saved_home = old_home ? old_home : "";
    set_env("HOME", home.string().c_str());
    const auto db = home / "gaia_dr3_empty.db";
    { std::ofstream touch(db); }
    const std::string config = std::string(R"({"catalog_type":"sqlite_dr3","sqlite_file_path":")") +
                               db.string() + R"("})";
    catalog::GaiaDR3Catalog::initialize(config);
    io::set_offline_mode(astdyn::core::Switch::On);
    std::optional<catalog::StarPhotometry> photometry;
    EXPECT_NO_THROW(photometry = catalog::GaiaDR3Catalog::instance().fetch_photometry(3363101199707149440LL));
    EXPECT_FALSE(photometry.has_value());
    io::set_offline_mode(astdyn::core::Switch::Off);
    catalog::GaiaDR3Catalog::shutdown();
    if (old_home) set_env("HOME", saved_home.c_str());
    std::filesystem::remove_all(home);
}
