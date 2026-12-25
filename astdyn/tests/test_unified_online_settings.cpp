// The online catalogue of UnifiedGaiaCatalog must use the configured
// server_url and timeout_seconds (v4.2.0 and earlier read them and then
// ignored them: always the ESA archive, always 60 s).
#include "../src/catalog/gaia/UnifiedCatalogState.hpp"

#include <astdyn/catalog/gaia/gaia_client.h>
#include <astdyn/io/NetworkPolicy.hpp>
#include <gtest/gtest.h>

#include <chrono>
#include <map>
#include <string>

#ifndef _WIN32
#include <arpa/inet.h>
#include <netinet/in.h>
#include <sys/socket.h>
#include <unistd.h>
#endif

#if defined(__GNUC__) || defined(__clang__)
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#endif

namespace {

using Fields = std::map<std::string, std::string>;

Fields online_fields(const std::string& url, const std::string& timeout) {
    return {{"catalog_type", "online_esa"},
            {"server_url", url},
            {"timeout_seconds", timeout}};
}

}  // namespace

TEST(UnifiedOnlineSettings, ServerUrlReachesTheClient) {
    ioc::gaia::UnifiedCatalogState state;
    Fields fields = online_fields("http://127.0.0.1:9/tap/sync", "5");
    ASSERT_TRUE(state.configure(fields));
    EXPECT_EQ(state.backends.online->getTapUrl(),
              "http://127.0.0.1:9/tap/sync");
    EXPECT_EQ(state.config.timeout_seconds, 5);
}

#ifndef _WIN32
namespace {

/// A local TCP port that accepts connections and never answers.
class SilentServer {
public:
    SilentServer() : socket_(::socket(AF_INET, SOCK_STREAM, 0)) {
        sockaddr_in address{};
        address.sin_family = AF_INET;
        address.sin_addr.s_addr = htonl(INADDR_LOOPBACK);
        ::bind(socket_, reinterpret_cast<sockaddr*>(&address),
               sizeof(address));
        ::listen(socket_, 1);
        socklen_t length = sizeof(address);
        ::getsockname(socket_, reinterpret_cast<sockaddr*>(&address),
                      &length);
        port_ = ntohs(address.sin_port);
    }
    ~SilentServer() { ::close(socket_); }

    std::string url() const {
        return "http://127.0.0.1:" + std::to_string(port_) + "/tap/sync";
    }

private:
    int socket_;
    int port_ = 0;
};

}  // namespace

TEST(UnifiedOnlineSettings, TimeoutBoundsTheWaitForASilentServer) {
    // The client must reach the network even if an earlier test in this
    // process left offline mode on.
    astdyn::io::set_offline_mode(astdyn::core::Switch::Off);
    SilentServer server;
    ioc::gaia::UnifiedCatalogState state;
    Fields fields = online_fields(server.url(), "1");
    ASSERT_TRUE(state.configure(fields));
    state.backends.online->setMaxRetries(0);

    const auto start = std::chrono::steady_clock::now();
    EXPECT_THROW(state.backends.online->queryBySourceIds({1}),
                 ioc::gaia::GaiaException);
    const std::chrono::duration<double> waited =
        std::chrono::steady_clock::now() - start;
    EXPECT_LT(waited.count(), 10.0);
}
#else
TEST(UnifiedOnlineSettings, TimeoutBoundsTheWaitForASilentServer) {
    GTEST_SKIP() << "POSIX sockets only";
}
#endif
