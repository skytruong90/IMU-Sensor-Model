#include "imu/Strapdown.hpp"
#include <cmath>

namespace imu {

void Strapdown::update(const Vec3& accelBody, const Vec3& gyroBody, double dt) {
    if (dt <= 0.0) return;

    // --- Attitude ---
    // Rotation over one step, applied as a small-angle update to the direction cosine matrix.
    const Vec3 dTheta = gyroBody * dt;
    const double angle = dTheta.norm();

    Mat3 dC = Mat3::identity();
    if (angle > 1e-12) {
        // Rodrigues' formula, so the update stays exact for large rotations rather than
        // relying on the small-angle approximation holding at high rates.
        const Mat3 S = Mat3::skew(dTheta);
        const double s = std::sin(angle) / angle;
        const double c = (1.0 - std::cos(angle)) / (angle * angle);
        dC = Mat3::identity() + S * s + (S * S) * c;
    }
    state_.attitude = state_.attitude * dC;

    // Rounding slowly pushes the matrix away from being a true rotation, and left alone that
    // shows up as a growing attitude error that has nothing to do with the sensors.
    if (++steps_ % 100 == 0) state_.attitude.orthonormalize();

    // --- Velocity and position ---
    // Specific force is what the accelerometers measure; gravity has to be added back.
    const Vec3 accelNav = state_.attitude * accelBody + gravity_;

    // Trapezoidal position update, which removes the first-order integration bias that a
    // plain rectangular step would leave behind.
    state_.position += state_.velocity * dt + accelNav * (0.5 * dt * dt);
    state_.velocity += accelNav * dt;
    state_.time += dt;
}

NavError compareStates(const NavState& estimate, const NavState& truth) {
    NavError e;
    e.position = estimate.position - truth.position;
    e.velocity = estimate.velocity - truth.velocity;
    e.time = estimate.time;

    // Small-angle tilt error, taken from the off-diagonal terms of the attitude difference.
    const Mat3 dC = truth.attitude.transpose() * estimate.attitude;
    e.tilt = Vec3{0.5 * (dC.m[2][1] - dC.m[1][2]),
                  0.5 * (dC.m[0][2] - dC.m[2][0]),
                  0.5 * (dC.m[1][0] - dC.m[0][1])};
    return e;
}

} // namespace imu
