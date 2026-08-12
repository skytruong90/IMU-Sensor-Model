#include "imu/MonteCarlo.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <thread>

namespace imu {

void MonteCarlo::trueMotion(double t, Vec3& accel, Vec3& gyro) const {
    const double g = units::kGravity;

    switch (config_.profile) {
        case Profile::ConstantTurn:
            // Level and turning: the accelerometers still hold up gravity.
            accel = Vec3{0.0, 0.0, g};
            gyro = Vec3{0.0, 0.0, config_.turnRate};
            break;

        case Profile::Vibration: {
            // Symmetric shaking. A perfect sensor would average it to nothing; a real one
            // rectifies part of it into a steady bias.
            const double w = 2.0 * M_PI * 50.0;   // 50 Hz
            const double a = config_.vibrationGRms * g * std::sqrt(2.0) * std::sin(w * t);
            accel = Vec3{a, 0.0, g};
            gyro = Vec3{};
            break;
        }

        case Profile::Static:
        default:
            accel = Vec3{0.0, 0.0, g};
            gyro = Vec3{};
            break;
    }
}

RunResult MonteCarlo::runOne(uint64_t seed) const {
    ImuSensorModel sensor(spec_, seed);
    if (config_.profile == Profile::Vibration) sensor.setVibrationLevel(config_.vibrationGRms);

    Strapdown estimated;   // fed the measured values, so it accumulates the sensor errors
    Strapdown truth;       // fed the true values, so it is the reference

    const double dt = 1.0 / spec_.sampleRate;
    const int steps = static_cast<int>(config_.duration * spec_.sampleRate);

    for (int i = 0; i < steps; ++i) {
        const double t = i * dt;
        Vec3 trueAccel, trueGyro;
        trueMotion(t, trueAccel, trueGyro);

        ImuSample sample = sensor.measure(trueAccel, trueGyro, dt);
        if (config_.applyCalibration) sample = sensor.applyCalibration(sample);

        estimated.update(sample.accel, sample.gyro, dt);
        truth.update(trueAccel, trueGyro, dt);
    }

    const NavError err = compareStates(estimated.state(), truth.state());

    RunResult r;
    r.horizontalPositionError = err.horizontalPositionError();
    r.verticalPositionError = std::fabs(err.position.z);
    r.velocityError = err.velocity.norm();
    r.tiltError = std::sqrt(err.tilt.x * err.tilt.x + err.tilt.y * err.tilt.y);
    r.headingError = std::fabs(err.tilt.z);
    return r;
}

MonteCarloStats MonteCarlo::run(int threads) {
    const int n = config_.runs;
    results_.assign(static_cast<std::size_t>(n), RunResult{});

    if (threads < 1) threads = 1;
    threads = std::min(threads, n);

    auto worker = [&](int begin, int end) {
        for (int i = begin; i < end; ++i) {
            // Seeding per index means run 412 is identical however it was scheduled,
            // so a single odd case can be reproduced on its own later.
            results_[static_cast<std::size_t>(i)] =
                runOne(config_.masterSeed + 1000003ULL * static_cast<uint64_t>(i));
        }
    };

    if (threads == 1) {
        worker(0, n);
    } else {
        std::vector<std::thread> pool;
        const int chunk = (n + threads - 1) / threads;
        for (int t = 0; t < threads; ++t) {
            const int b = t * chunk, e = std::min(n, b + chunk);
            if (b < e) pool.emplace_back(worker, b, e);
        }
        for (auto& th : pool) th.join();
    }

    MonteCarloStats s;
    s.runs = n;
    if (results_.empty()) return s;

    for (const auto& r : results_) {
        s.sortedErrors.push_back(r.horizontalPositionError);
        s.meanPositionError += r.horizontalPositionError;
        s.meanVelocityError += r.velocityError;
        s.meanTiltErrorDeg += r.tiltError * units::kRad2Deg;
    }
    s.meanPositionError /= n;
    s.meanVelocityError /= n;
    s.meanTiltErrorDeg /= n;

    double acc = 0.0;
    for (double e : s.sortedErrors) acc += (e - s.meanPositionError) * (e - s.meanPositionError);
    s.stdevPositionError = (n > 1) ? std::sqrt(acc / (n - 1)) : 0.0;

    std::sort(s.sortedErrors.begin(), s.sortedErrors.end());
    auto pct = [&](double p) {
        const std::size_t idx = std::min(s.sortedErrors.size() - 1,
            static_cast<std::size_t>(p * (s.sortedErrors.size() - 1) + 0.5));
        return s.sortedErrors[idx];
    };
    s.cep = pct(0.50);   // CEP is by definition the radius containing half the outcomes
    s.p90 = pct(0.90);
    s.p95 = pct(0.95);
    s.p99 = pct(0.99);
    s.minError = s.sortedErrors.front();
    s.maxError = s.sortedErrors.back();
    return s;
}

bool MonteCarlo::writeRunLog(const std::string& path) const {
    std::ofstream f(path);
    if (!f.is_open()) return false;

    f << "run,horiz_pos_error_m,vert_pos_error_m,velocity_error_mps,"
         "tilt_error_deg,heading_error_deg\n";
    for (std::size_t i = 0; i < results_.size(); ++i) {
        const auto& r = results_[i];
        f << i << ',' << r.horizontalPositionError << ',' << r.verticalPositionError << ','
          << r.velocityError << ',' << r.tiltError * units::kRad2Deg << ','
          << r.headingError * units::kRad2Deg << '\n';
    }
    return true;
}

} // namespace imu
