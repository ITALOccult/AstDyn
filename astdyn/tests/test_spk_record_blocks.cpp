// SPKReader reads type 2 records in blocks: the states must be the ones of
// each record evaluated alone, in whatever order the epochs come, and a body
// or an epoch the file lacks must not cost an exception with findState().
// The force fields share the perturbers and the positions already computed:
// the forces must be the ones of perturbers loaded for the occasion.
#include <astdyn/ephemeris/AsteroidPerturbations.hpp>
#include <astdyn/ephemeris/EpochPositions.hpp>
#include <astdyn/io/SPKReader.hpp>
#include <astdyn/propagation/ForceField.hpp>
#include <gtest/gtest.h>

#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <memory>
#include <stdexcept>
#include <string>
#include <system_error>
#include <thread>
#include <vector>

#ifndef _WIN32
#include <sys/stat.h>
#endif

namespace {

constexpr int RECORD_BYTES = 1024;
constexpr int FIRST_DATA_WORD = 385;  // after file, summary and name records
constexpr int DEGREES = 8;
constexpr int RECORD_WORDS = 2 + 3 * DEGREES;
constexpr double RECORD_SECONDS = 2764800.0;
constexpr int CERES = 2000001;
constexpr int VESTA = 2000004;
constexpr int PALLAS = 2000002;

struct Segment {
    int body;
    int records;
    double start_et;
    double end_et() const { return start_et + records * RECORD_SECONDS; }
};

double coefficient(int body, int record, int k) {
    return 1.0e8 * std::sin(0.7 * body + 1.3 * record + 2.1 * k) / (k + 1);
}

std::vector<double> record_words(const Segment& segment, int record) {
    std::vector<double> words = {
        segment.start_et + (record + 0.5) * RECORD_SECONDS, RECORD_SECONDS / 2};
    for (int k = 0; k < 3 * DEGREES; ++k)
        words.push_back(coefficient(segment.body, record, k));
    return words;
}

template <typename T>
void put(std::vector<char>& bytes, std::size_t offset, T value) {
    std::memcpy(bytes.data() + offset, &value, sizeof(T));
}

/// A path of the running test: ctest runs the tests at the same time.
std::string own_path() {
    const std::string test =
        testing::UnitTest::GetInstance()->current_test_info()->name();
    return (std::filesystem::temp_directory_path() /
            ("astdyn_record_blocks_" + test + ".bsp"))
        .string();
}

/// A little DAF/SPK with one summary record.
class KernelFile {
public:
    explicit KernelFile(const std::vector<Segment>& segments)
        : path_(own_path()) {
        std::vector<char> head(3 * RECORD_BYTES, 0);
        put<int>(head, 8, 2);
        put<int>(head, 12, 6);
        put<int>(head, 76, 2);
        put<double>(head, RECORD_BYTES + 16, segments.size());
        std::vector<double> data;
        for (std::size_t i = 0; i < segments.size(); ++i)
            add_segment(segments[i], RECORD_BYTES + 24 + 40 * i, head, data);
        std::ofstream out(path_, std::ios::binary);
        out.write(head.data(), head.size());
        out.write(reinterpret_cast<const char*>(data.data()),
                  data.size() * sizeof(double));
    }
    ~KernelFile() { std::filesystem::remove(path_); }
    const std::string& path() const { return path_; }

private:
    static void add_segment(const Segment& segment, std::size_t summary,
                            std::vector<char>& head,
                            std::vector<double>& data) {
        const int first = FIRST_DATA_WORD + static_cast<int>(data.size());
        for (int record = 0; record < segment.records; ++record) {
            const auto words = record_words(segment, record);
            data.insert(data.end(), words.begin(), words.end());
        }
        data.insert(data.end(), {segment.start_et, RECORD_SECONDS,
                                 double(RECORD_WORDS), double(segment.records)});
        const int last = FIRST_DATA_WORD + static_cast<int>(data.size()) - 1;
        put(head, summary, segment.start_et);
        put(head, summary + 8, segment.end_et());
        const std::array<int, 6> ints = {segment.body, 10, 1, 2, first, last};
        for (int i = 0; i < 6; ++i) put(head, summary + 16 + 4 * i, ints[i]);
    }

    std::string path_;
};

/// The formulas of the reader up to 4.5.0, on one record alone.
Eigen::Matrix<double, 6, 1> state_of_record(const Segment& segment, double et) {
    const int index =
        static_cast<int>(std::floor((et - segment.start_et) / RECORD_SECONDS));
    const auto record = record_words(segment, index);
    const double x = (et - record[0]) / record[1];
    std::vector<double> t(DEGREES), u(DEGREES);
    t[0] = 1.0, t[1] = x, u[0] = 0.0, u[1] = 1.0;
    for (int k = 2; k < DEGREES; ++k) {
        t[k] = 2.0 * x * t[k - 1] - t[k - 2];
        u[k] = 2.0 * x * u[k - 1] - u[k - 2] + 2.0 * t[k - 1];
    }
    Eigen::Matrix<double, 6, 1> state = Eigen::Matrix<double, 6, 1>::Zero();
    for (int axis = 0; axis < 3; ++axis) {
        for (int k = 0; k < DEGREES; ++k) {
            state[axis] += record[2 + axis * DEGREES + k] * t[k];
            state[axis + 3] += record[2 + axis * DEGREES + k] * u[k];
        }
        state[axis + 3] /= record[1];
    }
    return state;
}

/// Whether this process has the file open. Windows would refuse to rename it.
bool is_open_here(const std::string& path) {
#ifdef _WIN32
    std::error_code refused;
    std::filesystem::rename(path, path + ".moved", refused);
    if (!refused) std::filesystem::rename(path + ".moved", path);
    return static_cast<bool>(refused);
#else
    struct stat wanted {};
    if (stat(path.c_str(), &wanted) != 0) return false;
    constexpr int DESCRIPTORS = 1024;
    for (int descriptor = 0; descriptor < DESCRIPTORS; ++descriptor) {
        struct stat found {};
        if (fstat(descriptor, &found) == 0 && found.st_dev == wanted.st_dev &&
            found.st_ino == wanted.st_ino)
            return true;
    }
    return false;
#endif
}

const Segment CERES_SEGMENT{CERES, 200, -1.0e9};  // 3 blocks and a bit
const Segment VESTA_EARLY{VESTA, 70, -1.0e9};
const Segment VESTA_LATE{VESTA, 70, -1.0e9 + 70 * RECORD_SECONDS};

void expect_same_state(astdyn::io::SPKReader& reader, const Segment& segment,
                       double et) {
    const auto want = state_of_record(segment, et);
    const auto got = reader.getState(segment.body, et);
    EXPECT_LE((got - want).norm(), 4.0e-16 * want.norm()) << "et " << et;
}

}  // namespace

TEST(SpkRecordBlocks, StatesDoNotDependOnTheOrderOfTheEpochs) {
    const KernelFile kernel({CERES_SEGMENT, VESTA_EARLY, VESTA_LATE});
    astdyn::io::SPKReader reader(kernel.path());
    const double span = CERES_SEGMENT.end_et() - CERES_SEGMENT.start_et;
    for (int i = 0; i < 2000; ++i) {
        const double jump = std::fmod(i * 0.6180339887, 1.0);
        for (double fraction : {i / 2000.0, 1.0 - (i + 1) / 2001.0, jump})
            expect_same_state(reader, CERES_SEGMENT,
                              CERES_SEGMENT.start_et + fraction * span);
        for (const auto& vesta : {VESTA_EARLY, VESTA_LATE})
            expect_same_state(
                reader, vesta,
                vesta.start_et + (0.001 + 0.998 * jump) * 70 * RECORD_SECONDS);
    }
}

TEST(SpkRecordBlocks, TheSameEpochGivesTheSameBitsAfterAnotherBlock) {
    const KernelFile kernel({CERES_SEGMENT});
    astdyn::io::SPKReader reader(kernel.path());
    const double et = CERES_SEGMENT.start_et + 63.999 * RECORD_SECONDS;
    const auto before = reader.getState(CERES, et);
    reader.getState(CERES, CERES_SEGMENT.start_et + 190.5 * RECORD_SECONDS);
    EXPECT_EQ(before, reader.getState(CERES, et));
}

TEST(SpkRecordBlocks, AMissingBodyOrEpochIsAnAnswer) {
    const KernelFile kernel({CERES_SEGMENT});
    astdyn::io::SPKReader reader(kernel.path());
    EXPECT_FALSE(reader.findState(PALLAS, 0.0).has_value());
    EXPECT_FALSE(reader.findState(CERES, CERES_SEGMENT.start_et - 1.0));
    EXPECT_FALSE(reader.findState(CERES, CERES_SEGMENT.end_et() + 1.0));
    EXPECT_TRUE(reader.findState(CERES, CERES_SEGMENT.start_et));
    EXPECT_THROW(reader.getState(PALLAS, 0.0), std::runtime_error);
    EXPECT_THROW(reader.getState(CERES, CERES_SEGMENT.end_et() + 1.0),
                 std::runtime_error);
}

// The last epoch belongs to a record after the last one: an error as before,
// and the reader still works afterwards.
TEST(SpkRecordBlocks, ARecordOutsideTheSegmentThrows) {
    const KernelFile kernel({CERES_SEGMENT});
    astdyn::io::SPKReader reader(kernel.path());
    EXPECT_THROW(reader.getState(CERES, CERES_SEGMENT.end_et()),
                 std::runtime_error);
    expect_same_state(reader, CERES_SEGMENT,
                      CERES_SEGMENT.end_et() - 0.5 * RECORD_SECONDS);
}

TEST(SpkRecordBlocks, ThreadsShareAReader) {
    const KernelFile kernel({CERES_SEGMENT});
    astdyn::io::SPKReader reader(kernel.path());
    const auto walk = [&](int start) {
        for (int i = 0; i < 4000; ++i)
            expect_same_state(reader, CERES_SEGMENT,
                              CERES_SEGMENT.start_et +
                                  ((start + 37 * i) % 1999) * 0.1 *
                                      RECORD_SECONDS);
    };
    std::vector<std::thread> threads;
    for (int start : {0, 500, 1000, 1500}) threads.emplace_back(walk, start);
    for (auto& thread : threads) thread.join();
}

TEST(SpkRecordBlocks, AReleasedFileIsOpenedAgainForAnotherBlock) {
    const KernelFile kernel({CERES_SEGMENT});
    astdyn::io::SPKReader reader(kernel.path());
    EXPECT_TRUE(is_open_here(kernel.path()));
    for (const double record : {10.5, 11.5, 190.5}) {
        reader.release_file();
        EXPECT_FALSE(is_open_here(kernel.path()));
        expect_same_state(reader, CERES_SEGMENT,
                          CERES_SEGMENT.start_et + record * RECORD_SECONDS);
    }
}

// Pluto is in every perturber set and in no asteroid kernel: two failed
// lookups per evaluation of the force, then its elements, as before.
TEST(SpkRecordBlocks, ABodyOutsideTheKernelFollowsItsElements) {
    const KernelFile kernel({CERES_SEGMENT});
    astdyn::ephemeris::AsteroidPerturbations with_kernel, elements_only;
    with_kernel.loadAstDynDefaultSet();
    elements_only.loadAstDynDefaultSet();
    with_kernel.loadSPK(kernel.path());
    const auto t = astdyn::time::EpochTDB::from_mjd(45000.0);
    const auto& pluto = with_kernel.getAsteroids().front();
    ASSERT_EQ(pluto.name, "Pluto");
    EXPECT_EQ(with_kernel.getPosition(pluto, t).to_eigen_si(),
              elements_only.getPosition(pluto, t).to_eigen_si());
}

namespace {

using astdyn::propagation::ForceField;
using astdyn::propagation::PropagatorSettings;

PropagatorSettings settings_with(const std::string& kernel) {
    PropagatorSettings settings;
    settings.include_asteroids = true;
    settings.asteroid_ephemeris_file = kernel;
    return settings;
}

const astdyn::ephemeris::AsteroidPerturbations* perturbers_of(
    const PropagatorSettings& settings) {
    return ForceField(settings).asteroid_perturbations();
}

Eigen::Vector3d pull(const astdyn::ephemeris::AsteroidPerturbations& bodies,
                     double mjd) {
    return bodies.computePerturbationRaw(
        {1.1, 2.2, 0.3}, mjd, Eigen::Vector3d::Zero(),
        astdyn::ephemeris::PerturbationFrame::ECLIPTIC);
}

}  // namespace

TEST(SharedPerturbers, TheSameRequestIsLoadedOnce) {
    const KernelFile kernel({CERES_SEGMENT});
    const ForceField first(settings_with(kernel.path()));
    EXPECT_EQ(first.asteroid_perturbations(),
              perturbers_of(settings_with(kernel.path())));
}

TEST(SharedPerturbers, AnotherRequestIsNotAnsweredWithTheOldBodies) {
    const KernelFile kernel({CERES_SEGMENT});
    const ForceField all(settings_with(kernel.path()));
    PropagatorSettings without_ceres = settings_with(kernel.path());
    without_ceres.exclude_asteroids_list = {1};
    const ForceField fewer(without_ceres);
    EXPECT_TRUE(all.asteroid_perturbations()->isAsteroidEnabled(1));
    EXPECT_FALSE(fewer.asteroid_perturbations()->isAsteroidEnabled(1));
    EXPECT_NE(pull(*all.asteroid_perturbations(), 45000.0),
              pull(*fewer.asteroid_perturbations(), 45000.0));
}

TEST(SharedPerturbers, AFileWrittenAgainIsReadAgain) {
    const KernelFile kernel({CERES_SEGMENT});
    const ForceField before(settings_with(kernel.path()));
    const auto written = std::filesystem::last_write_time(kernel.path());
    std::filesystem::last_write_time(kernel.path(),
                                     written + std::chrono::seconds(5));
    const ForceField after(settings_with(kernel.path()));
    EXPECT_NE(before.asteroid_perturbations(), after.asteroid_perturbations());
}

// On Windows an open file cannot be deleted, nor replaced by a new download.
TEST(SharedPerturbers, TheLastForceFieldClosesTheFile) {
    const KernelFile kernel({CERES_SEGMENT});
    const astdyn::ephemeris::AsteroidPerturbations* loaded = nullptr;
    {
        const ForceField first(settings_with(kernel.path()));
        loaded = first.asteroid_perturbations();
        { const ForceField second(settings_with(kernel.path())); }
        EXPECT_TRUE(is_open_here(kernel.path()));
    }
    EXPECT_FALSE(is_open_here(kernel.path()));
    const ForceField again(settings_with(kernel.path()));
    EXPECT_EQ(again.asteroid_perturbations(), loaded);
    astdyn::ephemeris::AsteroidPerturbations fresh;
    fresh.loadAstDynDefaultSet();
    fresh.loadSPK(kernel.path());
    for (const double mjd : {41000.0, 45000.0, 46000.0})
        EXPECT_EQ(pull(*again.asteroid_perturbations(), mjd),
                  pull(fresh, mjd));
}

TEST(SharedPerturbers, ThreadsGetTheForcesOfFreshPerturbers) {
    const KernelFile kernel({CERES_SEGMENT, VESTA_EARLY});
    const auto epoch = [](int i) { return 41000.0 + 0.37 * (i % 3000); };
    std::vector<Eigen::Vector3d> expected;
    {
        astdyn::ephemeris::AsteroidPerturbations fresh;
        fresh.loadAstDynDefaultSet();
        fresh.loadSPK(kernel.path());
        for (int i = 0; i < 3000; ++i) expected.push_back(pull(fresh, epoch(i)));
    }
    const ForceField shared(settings_with(kernel.path()));
    std::array<int, 4> different{};
    std::vector<std::thread> threads;
    for (int thread = 0; thread < 4; ++thread)
        threads.emplace_back([&, thread] {
            for (int i = 0; i < 6000; ++i) {
                const int k = (i + 700 * thread) % 3000;
                if (pull(*shared.asteroid_perturbations(), epoch(k)) !=
                    expected[k])
                    ++different[thread];
            }
        });
    for (auto& thread : threads) thread.join();
    EXPECT_EQ(different, (std::array<int, 4>{}));
}

TEST(EpochPositions, ForgetsButNeverInvents) {
    astdyn::ephemeris::EpochPositions known;
    EXPECT_EQ(known.find(60000.0), nullptr);
    for (int i = 0; i < 5000; ++i)
        known.store(i, std::make_shared<const std::vector<Eigen::Vector3d>>(
                           1, Eigen::Vector3d::Constant(i)));
    int kept = 0;
    for (int i = 0; i < 5000; ++i) {
        const auto positions = known.find(i);
        if (!positions) continue;
        ++kept;
        EXPECT_EQ(positions->front().x(), i);
    }
    EXPECT_GT(kept, 0);
    EXPECT_LE(kept, 1024);
    known.clear();
    EXPECT_EQ(known.find(4999.0), nullptr);
}
