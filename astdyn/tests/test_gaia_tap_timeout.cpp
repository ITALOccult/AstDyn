// GaiaClient::setTimeout must bound the wait for a silent Gaia archive.
#include "../src/catalog/gaia/GaiaTapSession.hpp"

#include <gtest/gtest.h>

#include <chrono>
#include <string>

#ifndef _WIN32
#include <arpa/inet.h>
#include <netinet/in.h>
#include <sys/socket.h>
#include <unistd.h>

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

TEST(GaiaTapSession, ConfiguredTimeoutBoundsTheWait) {
    SilentServer server;
    ioc::gaia::GaiaTapSession session(ioc::gaia::GaiaRelease::DR3);
    session.tap_url = server.url();
    session.timeout_seconds = 1;
    session.max_retries = 0;
    session.rate_limiter.set_rate(0);

    auto start = std::chrono::steady_clock::now();
    try {
        session.stars_of_query("SELECT 1");
        FAIL() << "a silent server must not produce stars";
    } catch (const ioc::gaia::GaiaException& error) {
        EXPECT_EQ(error.code(), ioc::gaia::ErrorCode::NETWORK_ERROR);
    }
    std::chrono::duration<double> waited =
        std::chrono::steady_clock::now() - start;
    EXPECT_LT(waited.count(), 10.0);
}
#else
TEST(GaiaTapSession, ConfiguredTimeoutBoundsTheWait) {
    GTEST_SKIP() << "POSIX sockets only";
}
#endif
