#include "imu/ErrorBudget.hpp"
#include <algorithm>
#include <cmath>

namespace imu {

const BudgetTerm* ErrorBudget::dominantTerm() const {
    if (terms.empty()) return nullptr;
    return &*std::max_element(terms.begin(), terms.end(),
                              [](const BudgetTerm& a, const BudgetTerm& b) {
                                  return a.positionError() < b.positionError();
                              });
}

ErrorBudget ErrorBudgetCalculator::evaluate(double t) const {
    ErrorBudget budget;
    budget.time = t;
    if (t <= 0.0) return budget;

    const double g = units::kGravity;

    // Each source is split into what it does to the level plane and what it does to the
    // vertical channel. Keeping them apart matters: a scale factor error acts on the one g
    // the accelerometers hold up while level, so it is almost purely vertical, and folding it
    // into a single number makes the horizontal prediction disagree with a Monte Carlo that
    // only measures horizontal error.
    auto add = [&](const std::string& name, double horiz, double vert, double vel) {
        if (horiz <= 0.0 && vert <= 0.0 && vel <= 0.0) return;
        BudgetTerm term;
        term.source = name;
        term.horizontalPositionError = horiz;
        term.verticalPositionError = vert;
        term.velocityError = vel;
        budget.terms.push_back(term);
    };

    // Two level axes contribute independently to a horizontal error, hence the root two.
    const double axes = std::sqrt(2.0);

    // Accelerometer bias acts on all three axes alike.
    add("accel turn-on bias",
        axes * accelBiasPositionError(spec_.accel.turnOnBiasSigma, t),
        accelBiasPositionError(spec_.accel.turnOnBiasSigma, t),
        axes * spec_.accel.turnOnBiasSigma * t);

    add("accel bias instability",
        axes * accelBiasPositionError(spec_.accel.biasInstability, t),
        accelBiasPositionError(spec_.accel.biasInstability, t),
        axes * spec_.accel.biasInstability * t);

    add("accel velocity random walk",
        axes * velocityRandomWalkPositionError(spec_.accel.noiseDensity, t),
        velocityRandomWalkPositionError(spec_.accel.noiseDensity, t),
        axes * spec_.accel.noiseDensity * std::sqrt(t));

    // A gyro error tilts the platform, which leaks gravity into the level plane. It produces
    // essentially no vertical error, because tilting changes the horizontal projection of
    // gravity to first order and the vertical one only to second.
    add("gyro turn-on bias",
        axes * gyroBiasPositionError(spec_.gyro.turnOnBiasSigma, t), 0.0,
        axes * g * spec_.gyro.turnOnBiasSigma * t * t / 2.0);

    add("gyro bias instability",
        axes * gyroBiasPositionError(spec_.gyro.biasInstability, t), 0.0,
        axes * g * spec_.gyro.biasInstability * t * t / 2.0);

    add("gyro angle random walk",
        axes * angleRandomWalkPositionError(spec_.gyro.noiseDensity, t), 0.0,
        axes * g * spec_.gyro.noiseDensity * std::pow(t, 1.5) / std::sqrt(3.0));

    // While level the accelerometers measure one g on the vertical axis and nothing on the
    // other two, so scale factor error shows up almost entirely as a vertical error.
    add("accel scale factor", 0.0,
        accelBiasPositionError(spec_.accel.scaleFactorSigma * g, t),
        spec_.accel.scaleFactorSigma * g * t);

    // Misalignment tips part of that same one g into the level axes.
    add("accel misalignment",
        axes * accelBiasPositionError(spec_.accel.misalignmentSigma * g, t), 0.0,
        axes * spec_.accel.misalignmentSigma * g * t);

    // Sources are independent, so variances add.
    double horizVar = 0.0, vertVar = 0.0, velVar = 0.0;
    for (const auto& term : budget.terms) {
        horizVar += term.horizontalPositionError * term.horizontalPositionError;
        vertVar += term.verticalPositionError * term.verticalPositionError;
        velVar += term.velocityError * term.velocityError;
    }
    budget.horizontalPositionError = std::sqrt(horizVar);
    budget.verticalPositionError = std::sqrt(vertVar);
    budget.totalPositionError = std::sqrt(horizVar + vertVar);
    budget.totalVelocityError = std::sqrt(velVar);

    for (auto& term : budget.terms) {
        term.contribution = (horizVar > 0.0)
            ? (term.horizontalPositionError * term.horizontalPositionError / horizVar) : 0.0;
    }

    // Total tilt error from every gyro term, which sets whether the linearisation holds.
    const double tiltBias = spec_.gyro.turnOnBiasSigma * t;
    const double tiltInstab = spec_.gyro.biasInstability * t;
    const double tiltArw = spec_.gyro.noiseDensity * std::sqrt(t);
    budget.tiltErrorRad = std::sqrt(2.0) * std::sqrt(tiltBias * tiltBias +
                                                     tiltInstab * tiltInstab +
                                                     tiltArw * tiltArw);
    budget.smallAngleValid = budget.tiltErrorRad < 0.2;

    std::sort(budget.terms.begin(), budget.terms.end(),
              [](const BudgetTerm& a, const BudgetTerm& b) {
                  return a.positionError() > b.positionError();
              });
    return budget;
}

std::vector<ErrorBudget> ErrorBudgetCalculator::sweep(double maxSeconds, int points) const {
    std::vector<ErrorBudget> out;
    if (points < 2 || maxSeconds <= 0.0) return out;
    for (int i = 1; i <= points; ++i) {
        out.push_back(evaluate(maxSeconds * i / points));
    }
    return out;
}

double ErrorBudgetCalculator::timeToReachError(double limit, double maxSeconds) const {
    if (limit <= 0.0) return 0.0;
    if (evaluate(maxSeconds).horizontalPositionError < limit) return -1.0;   // never, in this window

    // Error growth is monotonic in time, so bisection is safe and converges quickly.
    double lo = 0.0, hi = maxSeconds;
    for (int i = 0; i < 60; ++i) {
        const double mid = 0.5 * (lo + hi);
        if (evaluate(mid).horizontalPositionError < limit) lo = mid; else hi = mid;
    }
    return 0.5 * (lo + hi);
}

} // namespace imu
