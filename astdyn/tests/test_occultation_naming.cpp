// Names given to the candidates found by a multi-body search.
#include <gtest/gtest.h>

#include "../src/astrometry/OccultationCandidates.hpp"

#include <string>
#include <vector>

using astdyn::astrometry::OccultationCandidate;

// A star approached twice in one segment yields two candidates: both
// must carry the body's name, not only the last one.
TEST(OccultationNaming, NamesEveryUnnamedCandidate) {
    std::vector<OccultationCandidate> found(3);
    found[0].asteroid_id = "9091";
    astdyn::astrometry::occultation::name_unnamed(found, "420248");
    EXPECT_EQ(found[0].asteroid_id, "9091");
    EXPECT_EQ(found[1].asteroid_id, "420248");
    EXPECT_EQ(found[2].asteroid_id, "420248");
}
