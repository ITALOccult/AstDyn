// SPKReader on SPK types 13 and 21, against SPICE N0067 on the same files
// (tests/data/spk, generators beside them).
//
// v4.2.0 and earlier: type 13 used a cubic between two states and read
// the epochs one place off when the epoch directory was present (N > 100):
// errors of 1e6 km on the DE440s states of the fixture. Type 21 was read
// as Chebyshev coefficients (it holds modified difference arrays, the
// format of JPL Horizons small-body files) and printed to stdout.
#include <astdyn/io/SPKReader.hpp>
#include <gtest/gtest.h>

#include <cmath>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

namespace {

struct ReferenceState {
    int body;
    double et;
    Eigen::Matrix<double, 6, 1> state;
};

std::vector<ReferenceState> references(const std::string& path) {
    std::vector<ReferenceState> result;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        if (line.empty() || line[0] == '#') continue;
        std::istringstream fields(line);
        ReferenceState reference;
        fields >> reference.body >> reference.et;
        for (int i = 0; i < 6; ++i) fields >> reference.state[i];
        result.push_back(reference);
    }
    return result;
}

void expect_spice_states(const std::string& name, double position_tolerance,
                         double velocity_tolerance) {
    const std::string dir = std::string(ASTDYN_TEST_DATA_DIR) + "/spk/";
    astdyn::io::SPKReader reader(dir + name + ".bsp");
    const auto expected = references(dir + name + "_ref.txt");
    ASSERT_GE(expected.size(), 7u);
    for (const auto& reference : expected) {
        const auto state = reader.getState(reference.body, reference.et);
        const auto& want = reference.state;
        EXPECT_LT((state.head<3>() - want.head<3>()).norm(),
                  position_tolerance * want.head<3>().norm())
            << name << " body " << reference.body << " et " << reference.et;
        EXPECT_LT((state.tail<3>() - want.tail<3>()).norm(),
                  velocity_tolerance * want.tail<3>().norm())
            << name << " body " << reference.body << " et " << reference.et;
    }
}

}  // namespace

// Windows of 4 (degree 7) and 5 (degree 9) states, 110 states per segment.
TEST(SpkTypes, Type13MatchesSpice) {
    expect_spice_states("type13_de440s", 1e-14, 1e-11);
}

TEST(SpkTypes, Type21MatchesSpice) {
    testing::internal::CaptureStdout();
    expect_spice_states("type21_spice", 1e-14, 1e-14);
    EXPECT_EQ(testing::internal::GetCapturedStdout(), "");
}
