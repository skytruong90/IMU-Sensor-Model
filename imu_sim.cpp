// imu_sim: command line front end for the IMU model.
//
// Four modes:
//   allan       generate a static record and characterize its noise
//   budget      predict navigation error growth from the specification
//   montecarlo  run dispersed navigation cases and report statistics
//   record      write a raw measurement time history

#include "imu/AllanVariance.hpp"
#include "imu/ErrorBudget.hpp"
#include "imu/ImuSensorModel.hpp"
#include "imu/MonteCarlo.hpp"

#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <string>
#include <thread>
#include <vector>

using namespace imu;

namespace {

void usage() {
    std::printf(
        "IMU sensor model\n\n"
        "Usage: imu_sim --mode <allan|budget|montecarlo|record> [options]\n\n"
        "  --grade <consumer|tactical|navigation>   sensor grade   (default tactical)\n"
        "  --duration <s>      record or flight length             (default varies)\n"
        "  --runs <n>          Monte Carlo cases                   (default 500)\n"
        "  --threads <n>       worker threads, 0 = hardware count  (default 0)\n"
        "  --seed <n>          master seed                         (default 20260812)\n"
        "  --profile <static|turn|vibration>        motion profile (default static)\n"
        "  --calibrated        remove errors a factory calibration would know\n"
        "  --out <file>        output CSV\n"
        "  --help\n");
}

ImuSpec pickGrade(const std::string& g) {
    if (g == "consumer") return ImuSpec::consumerGrade();
    if (g == "navigation") return ImuSpec::navigationGrade();
    return ImuSpec::tacticalGrade();
}

// Prints one gyro value in both SI and datasheet units, since neither alone is readable.
void printGyro(const char* label, double radPerSec) {
    std::printf("    %-28s %10.4g rad/s   %10.4g deg/hr\n",
                label, radPerSec, units::radPerSecToDegPerHour(radPerSec));
}

void printAccel(const char* label, double mps2) {
    std::printf("    %-28s %10.4g m/s^2   %10.4g ug\n",
                label, mps2, units::metersPerSec2ToMicroG(mps2));
}

// Generates a static record from one axis, which is what Allan variance needs.
std::vector<double> staticRecord(const ImuSpec& spec, double duration, uint64_t seed,
                                 bool gyroAxis) {
    ImuSensorModel sensor(spec, seed);
    const double dt = 1.0 / spec.sampleRate;
    const long n = static_cast<long>(duration * spec.sampleRate);

    std::vector<double> out;
    out.reserve(static_cast<std::size_t>(n));

    const Vec3 trueAccel{0.0, 0.0, units::kGravity};
    const Vec3 trueGyro{};

    for (long i = 0; i < n; ++i) {
        const ImuSample s = sensor.measure(trueAccel, trueGyro, dt);
        out.push_back(gyroAxis ? s.gyro.x : s.accel.x);
    }
    return out;
}

int runAllan(const ImuSpec& spec, double duration, uint64_t seed, const std::string& out) {
    std::printf("\nGenerating a %.0f s static record at %.0f Hz (%s grade)...\n",
                duration, spec.sampleRate, spec.name.c_str());

    const auto gyroData = staticRecord(spec, duration, seed, true);
    const auto accelData = staticRecord(spec, duration, seed + 1, false);

    const auto gyroCurve = AllanVariance::compute(gyroData, spec.sampleRate);
    const auto accelCurve = AllanVariance::compute(accelData, spec.sampleRate);

    const auto gyroFit = AllanVariance::fit(gyroCurve);
    const auto accelFit = AllanVariance::fit(accelCurve);
    const auto gyroGm = AllanVariance::fitGaussMarkov(gyroCurve);

    std::printf("\n=== Gyroscope ===\n");
    std::printf("  specified:\n");
    printGyro("angle random walk (1s)", spec.gyro.noiseDensity);
    printGyro("bias instability", spec.gyro.biasInstability);
    std::printf("  recovered from the curve:\n");
    printGyro("angle random walk (1s)", gyroFit.randomWalkNoise);
    if (gyroGm.valid) {
        printGyro("bias instability", gyroGm.sigma);
        std::printf("    %-28s %10.1f s (specified %.1f s)\n",
                    "correlation time", gyroGm.correlationTime, spec.gyro.biasCorrelationTime);
    } else {
        // The peak fit only applies when the Gauss-Markov term dominates. On a full spec the
        // rate random walk keeps the curve climbing at long averaging times, so there is no
        // interior peak to find and refusing is the correct answer.
        std::printf("    no interior peak: another noise term dominates at long averaging\n");
        std::printf("    times, so the Gauss-Markov peak fit does not apply here\n");
    }

    std::printf("\n=== Accelerometer ===\n");
    std::printf("  specified:\n");
    printAccel("velocity random walk (1s)", spec.accel.noiseDensity);
    printAccel("bias instability", spec.accel.biasInstability);
    std::printf("  recovered from the curve:\n");
    printAccel("velocity random walk (1s)", accelFit.randomWalkNoise);

    if (!out.empty()) {
        AllanVariance::writeCsv(gyroCurve, out);
        std::printf("\n  gyro curve written to %s\n", out.c_str());
        AllanVariance::writeCsv(accelCurve, out + ".accel.csv");
        std::printf("  accel curve written to %s.accel.csv\n", out.c_str());
    }
    std::printf("\n");
    return 0;
}

int runBudget(const ImuSpec& spec, double duration, const std::string& out) {
    ErrorBudgetCalculator calc(spec);

    std::printf("\n=== Unaided navigation error budget: %s grade ===\n\n", spec.name.c_str());
    std::printf("  %8s  %14s  %14s  %14s\n", "time (s)", "horizontal (m)", "vertical (m)",
                "velocity (m/s)");
    std::printf("  %8s  %14s  %14s  %14s\n", "--------", "--------------", "------------",
                "--------------");

    for (double t : {1.0, 10.0, 30.0, 60.0, 300.0, 600.0}) {
        if (t > duration) break;
        const ErrorBudget b = calc.evaluate(t);
        std::printf("  %8.0f  %14.3f  %14.3f  %14.4f\n", t, b.horizontalPositionError,
                    b.verticalPositionError, b.totalVelocityError);
    }

    const ErrorBudget final = calc.evaluate(duration);
    std::printf("\n  Breakdown at %.0f s (one sigma):\n\n", duration);
    std::printf("    %-30s %12s %12s  %7s\n", "source", "horiz (m)", "vert (m)", "share");
    std::printf("    %-30s %12s %12s  %7s\n", "------", "---------", "--------", "-----");
    for (const auto& term : final.terms) {
        std::printf("    %-30s %12.4f %12.4f  %6.1f%%\n",
                    term.source.c_str(), term.horizontalPositionError,
                    term.verticalPositionError, 100.0 * term.contribution);
    }

    std::printf("\n  Predicted tilt error at %.0f s : %.3f rad (%.1f deg)\n",
                duration, final.tiltErrorRad, final.tiltErrorRad * units::kRad2Deg);
    if (!final.smallAngleValid) {
        std::printf("  WARNING: tilt error is too large for these closed forms to hold.\n");
        std::printf("           They linearise gravity leakage and will over-predict here.\n");
        std::printf("           Use --mode montecarlo for a trustworthy number.\n");
    }

    if (const BudgetTerm* dom = final.dominantTerm()) {
        std::printf("\n  Dominant source: %s (%.0f%% of the horizontal variance)\n",
                    dom->source.c_str(), 100.0 * dom->contribution);
    }

    for (double limit : {1.0, 10.0, 100.0}) {
        const double t = calc.timeToReachError(limit);
        if (t > 0.0) std::printf("  Reaches %6.0f m of error after %8.1f s\n", limit, t);
        else         std::printf("  Stays below %.0f m for the whole window\n", limit);
    }

    if (!out.empty()) {
        std::ofstream f(out);
        if (f.is_open()) {
            f << "time_s,position_error_m,velocity_error_mps\n";
            for (const auto& b : calc.sweep(duration, 200)) {
                f << b.time << ',' << b.totalPositionError << ',' << b.totalVelocityError << '\n';
            }
            std::printf("\n  Error growth written to %s\n", out.c_str());
        }
    }
    std::printf("\n");
    return 0;
}

int runMonteCarlo(const ImuSpec& spec, const MonteCarloConfig& cfg, int threads,
                  const std::string& out) {
    std::printf("\nRunning %d dispersed cases on %d threads (%s grade, %.0f s)...\n",
                cfg.runs, threads, spec.name.c_str(), cfg.duration);

    MonteCarlo mc(spec, cfg);
    const MonteCarloStats stats = mc.run(threads);

    std::printf("\n=== Horizontal position error after %.0f s ===\n", cfg.duration);
    std::printf("  mean    %10.3f m      std dev %10.3f m\n",
                stats.meanPositionError, stats.stdevPositionError);
    std::printf("  CEP     %10.3f m      p90     %10.3f m\n", stats.cep, stats.p90);
    std::printf("  p95     %10.3f m      p99     %10.3f m\n", stats.p95, stats.p99);
    std::printf("  min     %10.3f m      max     %10.3f m\n", stats.minError, stats.maxError);
    std::printf("\n  mean velocity error : %.4f m/s\n", stats.meanVelocityError);
    std::printf("  mean tilt error     : %.4f deg\n", stats.meanTiltErrorDeg);

    // The closed-form budget and the Monte Carlo are independent routes to the same number,
    // so comparing them is a real check rather than a restatement.
    ErrorBudgetCalculator calc(spec);
    const ErrorBudget b = calc.evaluate(cfg.duration);
    const double predictedMean = b.expectedMeanHorizontalError();
    std::printf("\n  Closed-form one-sigma radial  : %.3f m\n", b.horizontalPositionError);
    std::printf("  Closed-form expected mean     : %.3f m\n", predictedMean);
    std::printf("  Monte Carlo mean              : %.3f m\n", stats.meanPositionError);
    if (predictedMean > 0.0) {
        std::printf("  Ratio (want about 1.00)       : %.2f\n",
                    stats.meanPositionError / predictedMean);
    }

    if (!out.empty() && mc.writeRunLog(out)) {
        std::printf("\n  Per-run log written to %s\n", out.c_str());
    }
    std::printf("\n");
    return 0;
}

int runRecord(const ImuSpec& spec, double duration, uint64_t seed, const std::string& out) {
    const std::string path = out.empty() ? "imu_record.csv" : out;
    std::ofstream f(path);
    if (!f.is_open()) {
        std::fprintf(stderr, "Could not open %s\n", path.c_str());
        return 1;
    }

    ImuSensorModel sensor(spec, seed);
    const double dt = 1.0 / spec.sampleRate;
    const long n = static_cast<long>(duration * spec.sampleRate);

    f << "time_s,ax_mps2,ay_mps2,az_mps2,gx_radps,gy_radps,gz_radps,"
         "accel_bias_x,gyro_bias_x\n";

    const Vec3 trueAccel{0.0, 0.0, units::kGravity};
    const Vec3 trueGyro{};

    for (long i = 0; i < n; ++i) {
        const ImuSample s = sensor.measure(trueAccel, trueGyro, dt);
        f << s.time << ',' << s.accel.x << ',' << s.accel.y << ',' << s.accel.z << ','
          << s.gyro.x << ',' << s.gyro.y << ',' << s.gyro.z << ','
          << sensor.accelErrors().totalBias().x << ','
          << sensor.gyroErrors().totalBias().x << '\n';
    }

    std::printf("\n  Wrote %ld samples to %s\n\n", n, path.c_str());
    return 0;
}

} // namespace

int main(int argc, char** argv) {
    std::string mode = "budget", grade = "tactical", profile = "static", out;
    double duration = -1.0;
    int runs = 500, threads = 0;
    uint64_t seed = 20260812ULL;
    bool calibrated = false;

    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        auto next = [&]() -> std::string { return (i + 1 < argc) ? argv[++i] : ""; };
        if      (a == "--mode")       mode = next();
        else if (a == "--grade")      grade = next();
        else if (a == "--duration")   duration = std::atof(next().c_str());
        else if (a == "--runs")       runs = std::atoi(next().c_str());
        else if (a == "--threads")    threads = std::atoi(next().c_str());
        else if (a == "--seed")       seed = std::strtoull(next().c_str(), nullptr, 10);
        else if (a == "--profile")    profile = next();
        else if (a == "--calibrated") calibrated = true;
        else if (a == "--out")        out = next();
        else if (a == "--help")       { usage(); return 0; }
        else { std::printf("Unknown option: %s\n\n", a.c_str()); usage(); return 1; }
    }

    const ImuSpec spec = pickGrade(grade);
    if (threads <= 0) threads = static_cast<int>(std::thread::hardware_concurrency());
    if (threads <= 0) threads = 1;

    if (mode == "allan") {
        // Allan variance needs a long record: the curve can only reach averaging times of
        // roughly a third of the record length.
        return runAllan(spec, duration > 0 ? duration : 3600.0, seed, out);
    }
    if (mode == "budget") {
        return runBudget(spec, duration > 0 ? duration : 600.0, out);
    }
    if (mode == "montecarlo") {
        MonteCarloConfig cfg;
        cfg.duration = duration > 0 ? duration : 60.0;
        cfg.runs = runs;
        cfg.masterSeed = seed;
        cfg.applyCalibration = calibrated;
        if (profile == "turn") cfg.profile = Profile::ConstantTurn;
        else if (profile == "vibration") cfg.profile = Profile::Vibration;
        return runMonteCarlo(spec, cfg, threads, out);
    }
    if (mode == "record") {
        return runRecord(spec, duration > 0 ? duration : 60.0, seed, out);
    }

    std::printf("Unknown mode: %s\n\n", mode.c_str());
    usage();
    return 1;
}
