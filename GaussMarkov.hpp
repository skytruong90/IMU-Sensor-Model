#pragma once
#include "Random.hpp"
#include "Vec3.hpp"

namespace imu {

// First-order Gauss-Markov process, used to model in-run bias instability.
//
// A bias that never changes is easy to calibrate out. A bias that wanders is not, and that
// wander is what actually limits how long an IMU can navigate unaided. This process gives a
// bias that drifts but stays bounded: it is pulled back toward zero with time constant tau,
// while noise keeps pushing it away, settling at a steady-state standard deviation of sigma.
//
// The update is the exact discrete solution, not an Euler approximation, so the steady-state
// statistics are correct for any step size rather than only for small ones.
class GaussMarkov {
public:
    GaussMarkov() = default;

    // sigma is the steady-state standard deviation; tau is the correlation time in seconds.
    GaussMarkov(double sigma, double tau) : sigma_(sigma), tau_(tau) {}

    // Starts the process at a random point in its own distribution.
    // Starting from zero instead would make every run begin artificially well-calibrated.
    void initialize(Random& rng) { state_ = rng.gaussianVec(sigma_); }

    // Advances by dt and returns the new bias.
    Vec3 update(double dt, Random& rng) {
        if (tau_ <= 0.0 || sigma_ <= 0.0) return state_;

        const double phi = std::exp(-dt / tau_);
        // Driving noise sized so the steady-state variance stays exactly sigma^2.
        const double q = sigma_ * std::sqrt(1.0 - phi * phi);
        state_ = state_ * phi + rng.gaussianVec(q);
        return state_;
    }

    Vec3 value() const { return state_; }
    void setValue(const Vec3& v) { state_ = v; }

    double sigma() const { return sigma_; }
    double tau() const { return tau_; }

private:
    Vec3   state_{};
    double sigma_{0.0};
    double tau_{0.0};
};

// Random walk: an unbounded drift, used for rate random walk on gyros.
//
// Unlike the process above there is no pull back toward zero, so the variance grows without
// limit. That is the correct model for the long-term term of an Allan curve.
class RandomWalk {
public:
    RandomWalk() = default;

    // k is the random walk coefficient, in output units per square-root second.
    explicit RandomWalk(double k) : k_(k) {}

    Vec3 update(double dt, Random& rng) {
        if (k_ <= 0.0) return state_;
        state_ += rng.gaussianVec(k_ * std::sqrt(dt));
        return state_;
    }

    Vec3 value() const { return state_; }
    void reset() { state_ = Vec3{}; }

private:
    Vec3   state_{};
    double k_{0.0};
};

} // namespace imu
