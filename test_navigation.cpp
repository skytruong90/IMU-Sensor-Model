// Tests for the navigation chain: strapdown integration, the error budget, and Monte Carlo.
//
// The tests that matter here check the closed-form error formulas against numerical
// integration. Those formulas are what let an IMU be judged from its datasheet, so if the
// exponents or coefficients are wrong the whole error budget is confidently wrong.
#include "imu/ErrorBudget.hpp"
#include "imu/MonteCarlo.hpp"
#include "imu/Random.hpp"
#include "imu/Strapdown.hpp"
#include <cmath>
#include <gtest/gtest.h>

using namespace imu;

namespace {
constexpr double kG = units::kGravity;
constexpr double kDt = 0.005;
} // namespace

TEST(StrapdownTest, PerfectSensorHoldsAStationaryPosition) {
    // Held level with the accelerometers reading exactly one g, nothing should move.
    Strapdown sd;
    for (int i = 0; i < 20000; ++i) sd.update(Vec3(0, 0, kG), Vec3{}, kDt);

    EXPECT_NEAR(sd.state().position.norm(), 0.0, 1e-6);
    EXPECT_NEAR(sd.state().velocity.norm(), 0.0, 1e-9);
}

TEST(StrapdownTest, ConstantAccelerationGivesTheTextbookDistance) {
    Strapdown sd;
    const double a = 2.0, t = 10.0;
    for (int i = 0; i < static_cast<int>(t / kDt); ++i) sd.update(Vec3(a, 0, kG), Vec3{}, kDt);

    EXPECT_NEAR(sd.state().position.x, 0.5 * a * t * t, 1e-6);
    EXPECT_NEAR(sd.state().velocity.x, a * t, 1e-9);
}

TEST(StrapdownTest, AttitudeMatrixStaysARotationUnderSustainedRates) {
    // Long integration at high rate is where a mechanization quietly stops being orthogonal.
    Strapdown sd;
    for (int i = 0; i < 200000; ++i) sd.update(Vec3(0, 0, kG), Vec3(0.5, 0.3, -0.2), kDt);

    const Mat3& C = sd.state().attitude;
    const Vec3 r0(C.m[0][0], C.m[0][1], C.m[0][2]);
    const Vec3 r1(C.m[1][0], C.m[1][1], C.m[1][2]);
    EXPECT_NEAR(r0.norm(), 1.0, 1e-9);
    EXPECT_NEAR(dot(r0, r1), 0.0, 1e-9);
}

TEST(StrapdownTest, FullTurnReturnsToTheStartingAttitude) {
    Strapdown sd;
    const double rate = 1.0;                       // rad/s about z
    const double duration = 2.0 * M_PI / rate;     // exactly one revolution
    for (int i = 0; i < static_cast<int>(duration / kDt); ++i) {
        sd.update(Vec3(0, 0, kG), Vec3(0, 0, rate), kDt);
    }
    EXPECT_NEAR(sd.state().attitude.m[0][0], 1.0, 1e-4);
    EXPECT_NEAR(sd.state().attitude.m[1][1], 1.0, 1e-4);
}

// --- The closed-form error formulas, each against numerical integration ---

TEST(ErrorBudgetTest, AccelBiasFormulaMatchesIntegration) {
    // Position error should be half b t squared.
    const double bias = 1.0e-3, t = 60.0;

    Strapdown sd;
    for (int i = 0; i < static_cast<int>(t / kDt); ++i) sd.update(Vec3(bias, 0, kG), Vec3{}, kDt);

    const double numeric = sd.state().position.x;
    const double closed = ErrorBudgetCalculator::accelBiasPositionError(bias, t);
    EXPECT_NEAR(numeric, closed, 0.01 * closed);
}

TEST(ErrorBudgetTest, GyroBiasFormulaMatchesIntegration) {
    // A tilt error leaks gravity into the level plane, so the error grows as t cubed.
    // This exponent is why gyro quality dominates the cost of an IMU.
    const double bias = 1.0e-4, t = 60.0;

    Strapdown sd;
    for (int i = 0; i < static_cast<int>(t / kDt); ++i) sd.update(Vec3(0, 0, kG), Vec3(bias, 0, 0), kDt);

    const double numeric = std::fabs(sd.state().position.y);
    const double closed = ErrorBudgetCalculator::gyroBiasPositionError(bias, t);
    EXPECT_NEAR(numeric, closed, 0.01 * closed);
}

TEST(ErrorBudgetTest, VelocityRandomWalkFormulaMatchesMonteCarlo) {
    // Accelerometer white noise integrates into a velocity random walk, and once more into
    // position, giving a spread that grows as t to the three halves.
    const double noiseDensity = 1.0e-3, t = 60.0;
    const int trials = 300;

    double sumSq = 0.0;
    for (int k = 0; k < trials; ++k) {
        Random rng(1000 + k);
        Strapdown sd;
        for (int i = 0; i < static_cast<int>(t / kDt); ++i) {
            sd.update(Vec3(rng.gaussian(noiseDensity / std::sqrt(kDt)), 0, kG), Vec3{}, kDt);
        }
        const double p = sd.state().position.x;
        sumSq += p * p;
    }

    const double measured = std::sqrt(sumSq / trials);
    const double closed = ErrorBudgetCalculator::velocityRandomWalkPositionError(noiseDensity, t);
    EXPECT_NEAR(measured, closed, 0.12 * closed);
}

TEST(ErrorBudgetTest, AngleRandomWalkFormulaMatchesMonteCarlo) {
    // Gyro white noise becomes an attitude random walk, which is then integrated twice through
    // gravity. The result grows as t to the five halves.
    const double noiseDensity = 1.0e-5, t = 60.0;
    const int trials = 300;

    double sumSq = 0.0;
    for (int k = 0; k < trials; ++k) {
        Random rng(5000 + k);
        Strapdown sd;
        for (int i = 0; i < static_cast<int>(t / kDt); ++i) {
            sd.update(Vec3(0, 0, kG), Vec3(rng.gaussian(noiseDensity / std::sqrt(kDt)), 0, 0), kDt);
        }
        const double p = sd.state().position.y;
        sumSq += p * p;
    }

    const double measured = std::sqrt(sumSq / trials);
    const double closed = ErrorBudgetCalculator::angleRandomWalkPositionError(noiseDensity, t);
    EXPECT_NEAR(measured, closed, 0.15 * closed);
}

TEST(ErrorBudgetTest, ErrorGrowsMonotonicallyWithTime) {
    ErrorBudgetCalculator calc(ImuSpec::tacticalGrade());
    double previous = 0.0;
    for (double t = 1.0; t <= 300.0; t += 10.0) {
        const double e = calc.evaluate(t).horizontalPositionError;
        EXPECT_GT(e, previous);
        previous = e;
    }
}

TEST(ErrorBudgetTest, GyroDominatesOverTimeAndAccelDominatesEarly) {
    // The whole point of the differing exponents: the accelerometer matters first, the gyro
    // matters later, and where they cross tells a designer which sensor to spend money on.
    ImuSpec spec = ImuSpec::tacticalGrade();
    spec.accel.scaleFactorSigma = 0.0;
    spec.accel.misalignmentSigma = 0.0;
    ErrorBudgetCalculator calc(spec);

    auto shareOf = [&](double t, const std::string& needle) {
        double share = 0.0;
        for (const auto& term : calc.evaluate(t).terms) {
            if (term.source.find(needle) != std::string::npos) share += term.contribution;
        }
        return share;
    };

    EXPECT_GT(shareOf(1.0, "accel"), shareOf(1.0, "gyro"));
    EXPECT_GT(shareOf(600.0, "gyro"), shareOf(600.0, "accel"));
}

TEST(ErrorBudgetTest, BetterGradesGiveSmallerErrors) {
    const double t = 60.0;
    const double consumer = ErrorBudgetCalculator(ImuSpec::consumerGrade()).evaluate(t).horizontalPositionError;
    const double tactical = ErrorBudgetCalculator(ImuSpec::tacticalGrade()).evaluate(t).horizontalPositionError;
    const double navigation = ErrorBudgetCalculator(ImuSpec::navigationGrade()).evaluate(t).horizontalPositionError;

    EXPECT_GT(consumer, tactical);
    EXPECT_GT(tactical, navigation);
}

TEST(ErrorBudgetTest, SmallAngleWarningFiresWhenTiltGetsLarge) {
    // The formulas linearise gravity leakage, so they must say when they no longer apply.
    ErrorBudgetCalculator poor(ImuSpec::consumerGrade());
    EXPECT_TRUE(poor.evaluate(5.0).smallAngleValid);
    EXPECT_FALSE(poor.evaluate(120.0).smallAngleValid);

    ErrorBudgetCalculator good(ImuSpec::navigationGrade());
    EXPECT_TRUE(good.evaluate(600.0).smallAngleValid);
}

TEST(ErrorBudgetTest, TimeToReachErrorInvertsCorrectly) {
    ErrorBudgetCalculator calc(ImuSpec::tacticalGrade());
    const double t = calc.timeToReachError(10.0);
    ASSERT_GT(t, 0.0);
    EXPECT_NEAR(calc.evaluate(t).horizontalPositionError, 10.0, 0.05);
}

// --- Monte Carlo against the closed-form budget ---

TEST(MonteCarloTest, MeanErrorMatchesTheClosedFormPrediction) {
    // Two independent routes to the same number: one integrates the sensor model step by
    // step, the other evaluates an analytic formula. Agreement is real evidence; if only one
    // existed, a wrong answer would look exactly like a right one.
    const ImuSpec spec = ImuSpec::tacticalGrade();

    MonteCarloConfig cfg;
    cfg.duration = 60.0;
    cfg.runs = 400;
    cfg.masterSeed = 2026;

    MonteCarlo mc(spec, cfg);
    const MonteCarloStats stats = mc.run(1);

    const ErrorBudget budget = ErrorBudgetCalculator(spec).evaluate(cfg.duration);
    ASSERT_TRUE(budget.smallAngleValid);

    EXPECT_NEAR(stats.meanPositionError, budget.expectedMeanHorizontalError(),
                0.15 * budget.expectedMeanHorizontalError());
}

TEST(MonteCarloTest, NavigationGradeAlsoMatchesThePrediction) {
    const ImuSpec spec = ImuSpec::navigationGrade();

    MonteCarloConfig cfg;
    cfg.duration = 120.0;
    cfg.runs = 300;
    cfg.masterSeed = 99;

    MonteCarlo mc(spec, cfg);
    const MonteCarloStats stats = mc.run(1);
    const ErrorBudget budget = ErrorBudgetCalculator(spec).evaluate(cfg.duration);

    EXPECT_NEAR(stats.meanPositionError, budget.expectedMeanHorizontalError(),
                0.20 * budget.expectedMeanHorizontalError());
}

TEST(MonteCarloTest, PercentilesAreOrdered) {
    MonteCarloConfig cfg;
    cfg.duration = 30.0;
    cfg.runs = 200;

    MonteCarlo mc(ImuSpec::tacticalGrade(), cfg);
    const MonteCarloStats s = mc.run(1);

    EXPECT_LE(s.minError, s.cep);
    EXPECT_LE(s.cep, s.p90);
    EXPECT_LE(s.p90, s.p95);
    EXPECT_LE(s.p95, s.p99);
    EXPECT_LE(s.p99, s.maxError);
    EXPECT_EQ(s.runs, 200);
}

TEST(MonteCarloTest, ThreadingDoesNotChangeTheAnswer) {
    // Each run is seeded from its index, so results must not depend on how work was scheduled.
    MonteCarloConfig cfg;
    cfg.duration = 20.0;
    cfg.runs = 120;
    cfg.masterSeed = 4242;

    MonteCarlo a(ImuSpec::tacticalGrade(), cfg);
    MonteCarlo b(ImuSpec::tacticalGrade(), cfg);

    const MonteCarloStats one = a.run(1);
    const MonteCarloStats many = b.run(4);

    EXPECT_DOUBLE_EQ(one.meanPositionError, many.meanPositionError);
    EXPECT_DOUBLE_EQ(one.cep, many.cep);
}

TEST(MonteCarloTest, CalibrationReducesTheError) {
    MonteCarloConfig raw;
    raw.duration = 60.0;
    raw.runs = 200;
    raw.applyCalibration = false;

    MonteCarloConfig calibrated = raw;
    calibrated.applyCalibration = true;

    const double rawError = MonteCarlo(ImuSpec::tacticalGrade(), raw).run(1).meanPositionError;
    const double calError = MonteCarlo(ImuSpec::tacticalGrade(), calibrated).run(1).meanPositionError;

    EXPECT_LT(calError, rawError);
}
