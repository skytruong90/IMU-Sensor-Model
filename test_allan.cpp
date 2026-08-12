// Tests for the Allan variance implementation.
//
// This is the most important file in the suite. Allan variance is how an IMU's noise is
// specified, so if it is wrong then every number this library reports is wrong in a way that
// looks entirely plausible. Each test injects noise with a known coefficient and checks the
// coefficient comes back out.
#include "imu/AllanVariance.hpp"
#include "imu/GaussMarkov.hpp"
#include "imu/Random.hpp"
#include <cmath>
#include <gtest/gtest.h>

using namespace imu;

namespace {
constexpr double kSampleRate = 100.0;
constexpr double kDt = 1.0 / kSampleRate;
constexpr long   kSamples = 2000000;   // 20000 seconds
} // namespace

TEST(AllanTest, RecoversWhiteNoiseCoefficient) {
    // White noise appears as a -1/2 slope, and its coefficient is the deviation at one second.
    const double noiseDensity = 0.01;
    Random rng(42);

    std::vector<double> data(kSamples);
    for (long i = 0; i < kSamples; ++i) data[i] = rng.gaussian(noiseDensity / std::sqrt(kDt));

    const auto params = AllanVariance::fit(AllanVariance::compute(data, kSampleRate));
    EXPECT_NEAR(params.randomWalkNoise, noiseDensity, 0.05 * noiseDensity);
}

TEST(AllanTest, WhiteNoiseFollowsTheInverseRootTauLaw) {
    const double noiseDensity = 0.05;
    Random rng(1);

    std::vector<double> data(kSamples);
    for (long i = 0; i < kSamples; ++i) data[i] = rng.gaussian(noiseDensity / std::sqrt(kDt));

    const auto curve = AllanVariance::compute(data, kSampleRate);
    ASSERT_GT(curve.size(), 20u);

    // Averaging ten times longer should cut the deviation by the square root of ten.
    for (const auto& p : curve) {
        if (p.tau < 0.5 || p.tau > 100.0) continue;
        EXPECT_NEAR(p.deviation, noiseDensity / std::sqrt(p.tau), 0.1 * p.deviation);
    }
}

TEST(AllanTest, RecoversRateRandomWalkCoefficient) {
    // Rate random walk appears as a +1/2 slope at long averaging times.
    const double k = 0.001;
    Random rng(42);
    RandomWalk rw(k);

    std::vector<double> data(kSamples);
    for (long i = 0; i < kSamples; ++i) data[i] = rw.update(kDt, rng).x;

    const auto params = AllanVariance::fit(AllanVariance::compute(data, kSampleRate));
    // A single realization only pins this down to roughly ten percent, because the long-tau
    // points rest on few independent clusters. That is the estimator, not the code.
    EXPECT_NEAR(params.rateRandomWalk, k, 0.25 * k);
}

TEST(AllanTest, RecoversGaussMarkovParameters) {
    // A Gauss-Markov process does not produce the flat floor that the usual 0.664 factor
    // assumes. Its curve peaks and then falls, so it is fitted through the peak instead.
    const double sigma = 0.02, tau = 100.0;
    Random rng(7);
    GaussMarkov gm(sigma, tau);
    gm.initialize(rng);

    std::vector<double> data(kSamples);
    for (long i = 0; i < kSamples; ++i) data[i] = gm.update(kDt, rng).x;

    const auto est = AllanVariance::fitGaussMarkov(AllanVariance::compute(data, kSampleRate));
    ASSERT_TRUE(est.valid);
    EXPECT_NEAR(est.sigma, sigma, 0.20 * sigma);
    // The peak is broad and the curve is sampled ten points per decade, so the averaging time
    // it sits at can only be located to within about a quarter of a decade.
    EXPECT_NEAR(est.correlationTime, tau, 0.5 * tau);
}

TEST(AllanTest, GaussMarkovPeakMatchesTheClosedForm) {
    // Checks the constants used to interpret the peak, which were derived from the process's
    // analytic Allan variance rather than taken from a table.
    const double sigma = 0.05, tau = 50.0;
    Random rng(21);
    GaussMarkov gm(sigma, tau);
    gm.initialize(rng);

    std::vector<double> data(kSamples);
    for (long i = 0; i < kSamples; ++i) data[i] = gm.update(kDt, rng).x;

    const auto curve = AllanVariance::compute(data, kSampleRate);
    double peak = 0.0, peakTau = 0.0;
    for (const auto& p : curve) {
        if (p.deviation > peak) { peak = p.deviation; peakTau = p.tau; }
    }

    EXPECT_NEAR(peak / sigma, AllanVariance::kGmPeakFactor, 0.12);
    EXPECT_NEAR(peakTau / tau, AllanVariance::kGmPeakTauFactor, 0.9);
}

TEST(AllanTest, CurveIsSortedAndPhysicallySensible) {
    Random rng(5);
    std::vector<double> data(200000);
    for (auto& v : data) v = rng.gaussian(0.01);

    const auto curve = AllanVariance::compute(data, kSampleRate);
    ASSERT_FALSE(curve.empty());

    for (std::size_t i = 1; i < curve.size(); ++i) {
        EXPECT_GT(curve[i].tau, curve[i - 1].tau);        // averaging times increase
        EXPECT_LT(curve[i].clusters, curve[i - 1].clusters + 1);  // and clusters fall
    }
    for (const auto& p : curve) {
        EXPECT_GT(p.deviation, 0.0);
        EXPECT_GE(p.clusters, 3);
    }
}

TEST(AllanTest, LongestAveragingTimeIsBoundedByRecordLength) {
    Random rng(6);
    std::vector<double> data(100000);   // 1000 seconds
    for (auto& v : data) v = rng.gaussian(0.01);

    const auto curve = AllanVariance::compute(data, kSampleRate);
    ASSERT_FALSE(curve.empty());
    // Nothing beyond a third of the record can be estimated with three clusters.
    EXPECT_LT(curve.back().tau, 1000.0 / 2.9);
}

TEST(AllanTest, TooFewSamplesReturnsNothingRatherThanGuessing) {
    const std::vector<double> tiny(8, 1.0);
    EXPECT_TRUE(AllanVariance::compute(tiny, kSampleRate).empty());
}

TEST(AllanTest, GaussMarkovFitRefusesWhenThePeakIsOutsideTheRecord) {
    // A record far shorter than the correlation time cannot show the peak, so the fit should
    // decline rather than report a confident wrong answer.
    Random rng(9);
    GaussMarkov gm(0.02, 10000.0);
    gm.initialize(rng);

    std::vector<double> data(20000);   // 200 seconds against a 10000 second correlation time
    for (auto& v : data) v = gm.update(kDt, rng).x;

    const auto est = AllanVariance::fitGaussMarkov(AllanVariance::compute(data, kSampleRate));
    EXPECT_FALSE(est.valid);
}
