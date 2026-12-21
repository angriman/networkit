#include <map>
#include <set>
#include <stdexcept>

#include <gmock/gmock.h>
#include <gtest/gtest.h>

#include <networkit/graph/Graph.hpp>
#include <networkit/scd/SCDGroundTruthComparison.hpp>
#include <networkit/structures/Cover.hpp>

namespace NetworKit {
namespace {

using ::testing::DoubleEq;
using ::testing::ElementsAre;
using ::testing::HasSubstr;
using ::testing::Pair;
using ::testing::ThrowsMessage;

class SCDGroundTruthComparisonGTest : public testing::Test {
protected:
    // Ground truth communities 0 = {0, 1, 2} and 1 = {2, 3, 4, 5}.
    static Cover groundTruth() {
        Cover cover(6);
        cover.setUpperBound(2);
        for (node u : {0, 1, 2}) {
            cover.addToSubset(0, u);
        }
        for (node u : {2, 3, 4, 5}) {
            cover.addToSubset(1, u);
        }
        return cover;
    }
};

TEST_F(SCDGroundTruthComparisonGTest, testScoresAgainstCommunitiesOfSeed) {
    const Graph G(6);
    const Cover truth = groundTruth();
    // Node 3 of the first community is only in the ground truth community of the other seed.
    const std::map<node, std::set<node>> found{{0, {0, 1, 3}}, {4, {3, 4, 5}}};

    SCDGroundTruthComparison comparison(G, truth, found);
    comparison.run();

    EXPECT_THAT(comparison.getIndividualJaccard(),
                ElementsAre(Pair(node{0}, DoubleEq(0.5)), Pair(node{4}, DoubleEq(0.75))));
    EXPECT_THAT(comparison.getIndividualPrecision(),
                ElementsAre(Pair(node{0}, DoubleEq(2.0 / 3.0)), Pair(node{4}, DoubleEq(1.0))));
    EXPECT_THAT(comparison.getIndividualRecall(),
                ElementsAre(Pair(node{0}, DoubleEq(2.0 / 3.0)), Pair(node{4}, DoubleEq(0.75))));
    EXPECT_THAT(comparison.getIndividualF1(), ElementsAre(Pair(node{0}, DoubleEq(2.0 / 3.0)),
                                                          Pair(node{4}, DoubleEq(6.0 / 7.0))));
    EXPECT_DOUBLE_EQ(comparison.getAverageJaccard(), 0.625);
    EXPECT_DOUBLE_EQ(comparison.getAveragePrecision(), 5.0 / 6.0);
    EXPECT_DOUBLE_EQ(comparison.getAverageRecall(), 17.0 / 24.0);
    EXPECT_DOUBLE_EQ(comparison.getAverageF1(), 16.0 / 21.0);
}

TEST_F(SCDGroundTruthComparisonGTest, testCommunityWithoutSeedCommunityScoresZero) {
    const Graph G(6);
    const Cover truth = groundTruth();
    const std::map<node, std::set<node>> found{{0, {3, 4, 5}}};

    SCDGroundTruthComparison comparison(G, truth, found);
    comparison.run();

    EXPECT_THAT(comparison.getIndividualJaccard(), ElementsAre(Pair(node{0}, DoubleEq(0.0))));
    EXPECT_THAT(comparison.getIndividualF1(), ElementsAre(Pair(node{0}, DoubleEq(0.0))));
}

TEST_F(SCDGroundTruthComparisonGTest, testIgnoreSeedsComparesWithAllCommunities) {
    const Graph G(6);
    const Cover truth = groundTruth();
    const std::map<node, std::set<node>> found{{0, {3, 4, 5}}};

    SCDGroundTruthComparison comparison(G, truth, found, true);
    comparison.run();

    EXPECT_THAT(comparison.getIndividualJaccard(), ElementsAre(Pair(node{0}, DoubleEq(0.75))));
    EXPECT_THAT(comparison.getIndividualPrecision(), ElementsAre(Pair(node{0}, DoubleEq(1.0))));
}

TEST_F(SCDGroundTruthComparisonGTest, testIgnoredSeedOutsideOfGraph) {
    const Graph G(6);
    const Cover truth = groundTruth();
    const std::map<node, std::set<node>> found{{10, {3, 4, 5}}};

    SCDGroundTruthComparison comparison(G, truth, found, true);
    comparison.run();

    EXPECT_THAT(comparison.getIndividualJaccard(), ElementsAre(Pair(node{10}, DoubleEq(0.75))));
}

TEST_F(SCDGroundTruthComparisonGTest, testSkipsDeletedNodes) {
    Graph G(6);
    G.removeNode(1);
    const Cover truth = groundTruth();
    const std::map<node, std::set<node>> found{{0, {0, 1, 2}}};

    SCDGroundTruthComparison comparison(G, truth, found);
    comparison.run();

    EXPECT_THAT(comparison.getIndividualJaccard(), ElementsAre(Pair(node{0}, DoubleEq(1.0))));
}

TEST_F(SCDGroundTruthComparisonGTest, testRejectsSeedOutsideOfGraph) {
    const Graph G(6);
    const Cover truth = groundTruth();
    const std::map<node, std::set<node>> found{{10, {3, 4, 5}}};

    SCDGroundTruthComparison comparison(G, truth, found);

    EXPECT_THAT([&]() -> void { comparison.run(); },
                ThrowsMessage<std::runtime_error>(HasSubstr("does not contain the seed node 10")));
}

TEST_F(SCDGroundTruthComparisonGTest, testRejectsSmallerGroundTruth) {
    const Graph G(7);
    const Cover truth = groundTruth();
    const std::map<node, std::set<node>> found{{0, {0, 1}}};

    SCDGroundTruthComparison comparison(G, truth, found);

    EXPECT_THAT([&]() -> void { comparison.run(); },
                ThrowsMessage<std::invalid_argument>(HasSubstr("fewer elements")));
}

} // namespace
} // namespace NetworKit
