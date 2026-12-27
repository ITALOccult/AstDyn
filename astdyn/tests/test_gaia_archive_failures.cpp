// A Gaia archive that does not answer, or answers in part, must neither stop
// a search nor pass for a star without data: one more try, no question star
// by star, a warning on the event, nothing false in the cache.
#include <gtest/gtest.h>

#ifndef _WIN32
#include <arpa/inet.h>
#include <netinet/in.h>
#include <sys/socket.h>
#include <unistd.h>

#include <atomic>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <string>
#include <thread>
#include <vector>

#include "../src/catalog/gaia/GaiaTapSession.hpp"
#include "astdyn/catalog/GaiaDR3Catalog.hpp"
#include "astdyn/io/OccultationXMLIO.hpp"
#include "astdyn/io/OccultationJSONIO.hpp"
#include "astdyn/pipeline/Export.hpp"

using namespace astdyn;

namespace {

constexpr int64_t FIRST = 959996353971991168LL;
constexpr int64_t SECOND = 3451172111153051264LL;
const std::string HEADER = "source_id,ra,dec\n";

std::string row(int64_t source_id) {
    return std::to_string(source_id) +
           ",94.75,43.2,2.5,0.02,1.5,-3.5,0.03,0.04,12.5,12.9,11.8,0.1,200,18,"
           "0.015,0.016,31,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1\n";
}

struct Reply {
    std::string status;
    std::string body;
};

Reply good(const std::string& rows) { return {"200 OK", HEADER + rows}; }
const Reply ERROR_500{"500 Internal Server Error", "<html>down</html>\n"};

/// A local archive that gives the prepared replies in order, then the last
/// one for ever, and counts the questions. No reply at all: it stays silent.
class FakeArchive {
public:
    explicit FakeArchive(std::vector<Reply> replies)
        : replies_(std::move(replies)),
          socket_(::socket(AF_INET, SOCK_STREAM, 0)) {
        sockaddr_in address{};
        address.sin_family = AF_INET;
        address.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
        ::bind(socket_, reinterpret_cast<sockaddr*>(&address),
               sizeof(address));
        ::listen(socket_, 16);
        socklen_t length = sizeof(address);
        ::getsockname(socket_, reinterpret_cast<sockaddr*>(&address),
                      &length);
        port_ = ntohs(address.sin_port);
        thread_ = std::thread([this] { serve(); });
    }

    ~FakeArchive() {
        is_stopping_ = true;
        const int knock = ::socket(AF_INET, SOCK_STREAM, 0);
        sockaddr_in address{};
        address.sin_family = AF_INET;
        address.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
        address.sin_port = htons(static_cast<uint16_t>(port_));
        ::connect(knock, reinterpret_cast<sockaddr*>(&address),
                  sizeof(address));
        thread_.join();
        ::close(knock);
        for (const int client : silent_clients_) ::close(client);
        ::close(socket_);
    }

    std::string url() const {
        return "http://127.0.0.1:" + std::to_string(port_) + "/tap/sync";
    }
    int questions() const { return questions_; }

private:
    void serve() {
        while (true) {
            const int client = ::accept(socket_, nullptr, nullptr);
            if (is_stopping_) {
                ::close(client);
                return;
            }
            const std::size_t index = static_cast<std::size_t>(questions_++);
            if (replies_.empty()) {
                silent_clients_.push_back(client);
                continue;
            }
            read_request(client);
            answer(client, replies_[std::min(index, replies_.size() - 1)]);
        }
    }

    /// Up to the end of the form, which closes the ADQL's "IN (...)".
    static void read_request(int client) {
        std::string request;
        char buffer[4096];
        while (request.find("%29") == std::string::npos) {
            const auto size = ::recv(client, buffer, sizeof(buffer), 0);
            if (size <= 0) return;
            request.append(buffer, static_cast<std::size_t>(size));
        }
    }

    static void answer(int client, const Reply& reply) {
        const std::string text = "HTTP/1.1 " + reply.status +
                                 "\r\nContent-Length: " +
                                 std::to_string(reply.body.size()) +
                                 "\r\nConnection: close\r\n\r\n" + reply.body;
        ::send(client, text.data(), text.size(), 0);
        ::close(client);
    }

    std::vector<Reply> replies_;
    int socket_;
    int port_ = 0;
    std::atomic<int> questions_{0};
    std::atomic<bool> is_stopping_{false};
    std::vector<int> silent_clients_;
    std::thread thread_;
};

/// An empty home folder, so an empty star cache, and no star list.
class GaiaArchiveFailures : public ::testing::Test {
protected:
    void SetUp() override {
        home_ = std::filesystem::temp_directory_path() /
                ("astdyn_archive_" +
                 std::string(::testing::UnitTest::GetInstance()
                                 ->current_test_info()
                                 ->name()));
        std::filesystem::remove_all(home_);
        std::filesystem::create_directories(home_ / ".ioccultcalc");
        if (const char* home = std::getenv("HOME")) saved_home_ = home;
        ::setenv("HOME", home_.c_str(), 1);
        const auto database = home_ / "empty.db";
        { std::ofstream touch(database); }
        catalog::GaiaDR3Catalog::initialize(
            R"({"catalog_type":"sqlite_dr3","sqlite_file_path":")" +
            database.string() + R"("})");
        stars().retry_archive();
    }

    void TearDown() override {
        stars().retry_archive();
        catalog::GaiaDR3Catalog::shutdown();
        ::unsetenv("ASTDYN_GAIA_TAP_URL");
        ::setenv("HOME", saved_home_.c_str(), 1);
        std::filesystem::remove_all(home_);
    }

    static const catalog::GaiaDR3Catalog& stars() {
        return catalog::GaiaDR3Catalog::instance();
    }
    static void use(const FakeArchive& archive) {
        ::setenv("ASTDYN_GAIA_TAP_URL", archive.url().c_str(), 1);
    }

private:
    std::filesystem::path home_;
    std::string saved_home_;
};

pipeline::Candidate candidate_without_data() {
    pipeline::Candidate candidate;
    candidate.asteroid_id = "9091";
    candidate.star.source_id = FIRST;
    candidate.star.g_mag = 12.5;
    candidate.params.t_ca = time::EpochTDB::from_mjd(61500.0);
    candidate.params.is_star_error_missing = true;
    return candidate;
}

astrometry::OccultationEvent exported(const pipeline::Candidate& candidate) {
    pipeline::AsteroidPhysics body;
    body.h_mag = 12.0;
    body.diameter_km = 10.0;
    return pipeline::to_occult_event(candidate, {}, body);
}

}  // namespace

TEST_F(GaiaArchiveFailures, OneAnswerServesErrorsAndColoursOfEveryStar) {
    FakeArchive archive({good(row(FIRST) + row(SECOND))});
    use(archive);
    EXPECT_EQ(stars().prefetch_astrometric_errors({FIRST, SECOND}), 2u);
    EXPECT_EQ(stars().prefetch_photometry({FIRST, SECOND}), 0u);
    ASSERT_TRUE(stars().fetch_astrometric_errors(SECOND).has_value());
    EXPECT_DOUBLE_EQ(stars().fetch_astrometric_errors(FIRST)->ra_error_mas,
                     0.015);
    EXPECT_DOUBLE_EQ(stars().fetch_photometry(SECOND)->bp_mag, 12.9);
    EXPECT_EQ(archive.questions(), 1);
}

TEST_F(GaiaArchiveFailures, Error500IsTriedTwiceAndNeverStarByStar) {
    FakeArchive archive({ERROR_500});
    use(archive);
    EXPECT_EQ(stars().prefetch_astrometric_errors({FIRST, SECOND}), 0u);
    EXPECT_EQ(stars().prefetch_photometry({FIRST, SECOND}), 0u);
    EXPECT_FALSE(stars().fetch_astrometric_errors(FIRST).has_value());
    EXPECT_FALSE(stars().fetch_photometry(SECOND).has_value());
    EXPECT_EQ(archive.questions(), 2);
}

TEST_F(GaiaArchiveFailures, FailureIsNotCachedAndTheNextSearchAsksAgain) {
    FakeArchive archive({ERROR_500, ERROR_500, good(row(FIRST))});
    use(archive);
    EXPECT_EQ(stars().prefetch_photometry({FIRST}), 0u);
    stars().retry_archive();
    EXPECT_EQ(stars().prefetch_photometry({FIRST}), 1u);
    EXPECT_DOUBLE_EQ(stars().fetch_photometry(FIRST)->rp_mag, 11.8);
}

TEST_F(GaiaArchiveFailures, FailedSingleStarStopsTheOtherQuestions) {
    FakeArchive archive({ERROR_500});
    use(archive);
    EXPECT_FALSE(stars().fetch_photometry(FIRST).has_value());
    EXPECT_FALSE(stars().fetch_photometry(SECOND).has_value());
    EXPECT_EQ(archive.questions(), 2);
}

TEST_F(GaiaArchiveFailures, AnswerCutInsideALineIsAskedAgain) {
    const std::string whole = row(FIRST) + row(SECOND);
    FakeArchive archive({good(whole.substr(0, whole.size() - 40)),
                         good(whole)});
    use(archive);
    EXPECT_EQ(stars().prefetch_photometry({FIRST, SECOND}), 2u);
    EXPECT_EQ(archive.questions(), 2);
}

TEST_F(GaiaArchiveFailures, StarLeftOutOfTheAnswerIsNotCached) {
    FakeArchive archive({good(row(FIRST)), good(row(SECOND))});
    use(archive);
    EXPECT_EQ(stars().prefetch_photometry({FIRST, SECOND}), 1u);
    EXPECT_TRUE(stars().fetch_photometry(FIRST).has_value());
    EXPECT_FALSE(stars().fetch_photometry(SECOND).has_value());
    EXPECT_EQ(archive.questions(), 1);
    stars().retry_archive();
    EXPECT_EQ(stars().prefetch_photometry({FIRST, SECOND}), 1u);
    EXPECT_TRUE(stars().fetch_photometry(SECOND).has_value());
}

TEST_F(GaiaArchiveFailures, SilentArchiveIsTriedTwice) {
    FakeArchive archive({});
    ioc::gaia::GaiaTapSession session(ioc::gaia::GaiaRelease::DR3);
    session.tap_url = archive.url();
    session.timeout_seconds = 1;
    session.max_retries = 1;
    session.rate_limiter.set_rate(0);
    const auto start = std::chrono::steady_clock::now();
    EXPECT_THROW((void)session.stars_of_query("SELECT 1"),
                 ioc::gaia::GaiaException);
    const std::chrono::duration<double> waited =
        std::chrono::steady_clock::now() - start;
    EXPECT_EQ(archive.questions(), 2);
    EXPECT_LT(waited.count(), 10.0);
}

TEST_F(GaiaArchiveFailures, EventSaysWhatIsMissingInTheJsonOnly) {
    FakeArchive archive({ERROR_500});
    use(archive);
    auto event = exported(candidate_without_data());
    EXPECT_EQ(event.warnings,
              (std::vector<std::string>{"star_errors_missing",
                                        "star_colours_missing"}));
    EXPECT_DOUBLE_EQ(event.mag_v, 12.5);
    const std::string json = io::OccultationJSONIO::write_string({event});
    EXPECT_NE(json.find("\"mag_drop_approximate\": true"), std::string::npos);
    const std::string xml = io::OccultationXMLIO::write_string({event});
    event.warnings.clear();
    event.is_mag_v_from_g = false;
    EXPECT_EQ(io::OccultationXMLIO::write_string({event}), xml);
}

TEST_F(GaiaArchiveFailures, EventWithEveryDatumHasNoNewKeys) {
    FakeArchive archive({good(row(FIRST))});
    use(archive);
    auto candidate = candidate_without_data();
    candidate.params.is_star_error_missing = false;
    const auto event = exported(candidate);
    EXPECT_TRUE(event.warnings.empty());
    const std::string json = io::OccultationJSONIO::write_string({event});
    EXPECT_EQ(json.find("mag_drop_approximate"), std::string::npos);
    EXPECT_EQ(json.find("\"warnings\""), std::string::npos);
}
#else
TEST(GaiaArchiveFailures, FakeArchive) { GTEST_SKIP() << "POSIX sockets"; }
#endif
