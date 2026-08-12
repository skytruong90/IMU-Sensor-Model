#include "imu/ImuSensorModel.hpp"
#include <cmath>

namespace imu {

ImuSensorModel::ImuSensorModel(const ImuSpec& spec, uint64_t seed)
    : spec_(spec), rng_(seed) {
    reset(seed);
}

void ImuSensorModel::reset(uint64_t seed) {
    rng_ = Random(seed);
    time_ = 0.0;
    temperature_ = spec_.temperature;

    // --- Errors that are fixed for one run but vary between runs ---
    accelErr_.turnOnBias  = rng_.gaussianVec(spec_.accel.turnOnBiasSigma);
    accelErr_.scaleFactor = rng_.gaussianVec(spec_.accel.scaleFactorSigma);
    accelMisalign_        = rng_.gaussianVec(spec_.accel.misalignmentSigma);

    gyroErr_.turnOnBias  = rng_.gaussianVec(spec_.gyro.turnOnBiasSigma);
    gyroErr_.scaleFactor = rng_.gaussianVec(spec_.gyro.scaleFactorSigma);
    gyroMisalign_        = rng_.gaussianVec(spec_.gyro.misalignmentSigma);

    accelMatrix_ = buildErrorMatrix(accelErr_.scaleFactor, accelMisalign_);
    gyroMatrix_  = buildErrorMatrix(gyroErr_.scaleFactor, gyroMisalign_);

    // --- Errors that drift during the run ---
    accelBiasGm_ = GaussMarkov(spec_.accel.biasInstability, spec_.accel.biasCorrelationTime);
    gyroBiasGm_  = GaussMarkov(spec_.gyro.biasInstability, spec_.gyro.biasCorrelationTime);
    accelBiasGm_.initialize(rng_);
    gyroBiasGm_.initialize(rng_);

    accelRw_ = RandomWalk(spec_.accel.randomWalk);
    gyroRw_  = RandomWalk(spec_.gyro.randomWalk);

    accelErr_.inRunBias = accelBiasGm_.value();
    gyroErr_.inRunBias  = gyroBiasGm_.value();
    accelErr_.randomWalkBias = Vec3{};
    gyroErr_.randomWalkBias  = Vec3{};
}

Mat3 ImuSensorModel::buildErrorMatrix(const Vec3& scaleFactor, const Vec3& misalignment) {
    // Diagonal terms are scale factor error; off-diagonal terms are the small rotations that
    // come from the sensing axes not being exactly orthogonal.
    Mat3 m = Mat3::identity();
    m.m[0][0] += scaleFactor.x;
    m.m[1][1] += scaleFactor.y;
    m.m[2][2] += scaleFactor.z;

    m.m[0][1] += misalignment.z;
    m.m[0][2] -= misalignment.y;
    m.m[1][0] -= misalignment.z;
    m.m[1][2] += misalignment.x;
    m.m[2][0] += misalignment.y;
    m.m[2][1] -= misalignment.x;
    return m;
}

Vec3 ImuSensorModel::quantize(const Vec3& v, double lsb) {
    if (lsb <= 0.0) return v;
    return {std::round(v.x / lsb) * lsb,
            std::round(v.y / lsb) * lsb,
            std::round(v.z / lsb) * lsb};
}

Vec3 ImuSensorModel::saturate(const Vec3& v, double limit) {
    if (limit <= 0.0) return v;
    auto clip = [limit](double a) { return (a > limit) ? limit : ((a < -limit) ? -limit : a); };
    return {clip(v.x), clip(v.y), clip(v.z)};
}

ImuSample ImuSensorModel::measure(const Vec3& trueAccel, const Vec3& trueGyro, double dt) {
    time_ += dt;

    // Advance the drifting bias terms.
    accelErr_.inRunBias = accelBiasGm_.update(dt, rng_);
    gyroErr_.inRunBias  = gyroBiasGm_.update(dt, rng_);
    accelErr_.randomWalkBias = accelRw_.update(dt, rng_);
    gyroErr_.randomWalkBias  = gyroRw_.update(dt, rng_);

    const double dTemp = temperature_ - spec_.calibrationTemp;

    // --- Accelerometers ---
    Vec3 a = accelMatrix_ * trueAccel;                      // scale factor and misalignment
    a += accelErr_.totalBias();                             // bias terms
    a += Vec3{dTemp * spec_.accel.tempSensitivity,          // temperature drift
              dTemp * spec_.accel.tempSensitivity,
              dTemp * spec_.accel.tempSensitivity};

    // Vibration rectification: an accelerometer with any non-linearity turns symmetric
    // vibration into a steady offset, because the positive and negative halves do not cancel.
    // It grows with the square of the vibration level, so it appears suddenly once a vehicle
    // gets rough, and it looks exactly like a bias to whatever is navigating.
    if (vibrationGRms_ > 0.0) {
        const double vre = spec_.accel.vibrationRectification * vibrationGRms_ * vibrationGRms_;
        a += Vec3{vre, vre, vre};
    }

    // Second-order non-linearity in the sensing element.
    if (spec_.accel.nonlinearity != 0.0) {
        a += Vec3{spec_.accel.nonlinearity * trueAccel.x * std::fabs(trueAccel.x),
                  spec_.accel.nonlinearity * trueAccel.y * std::fabs(trueAccel.y),
                  spec_.accel.nonlinearity * trueAccel.z * std::fabs(trueAccel.z)};
    }

    // White noise. Density is per root-hertz, so the per-sample sigma grows as dt shrinks.
    if (spec_.accel.noiseDensity > 0.0 && dt > 0.0) {
        a += rng_.gaussianVec(spec_.accel.noiseDensity / std::sqrt(dt));
    }

    a = saturate(a, spec_.accel.saturation);
    a = quantize(a, spec_.accel.quantization);

    // --- Gyroscopes ---
    Vec3 g = gyroMatrix_ * trueGyro;
    g += gyroErr_.totalBias();
    g += Vec3{dTemp * spec_.gyro.tempSensitivity,
              dTemp * spec_.gyro.tempSensitivity,
              dTemp * spec_.gyro.tempSensitivity};

    // g-sensitivity: acceleration along an axis biases the rate reading on that axis.
    // This is why a gyro that looks fine on a bench can drift badly under sustained manoeuvre.
    if (spec_.gyro.gSensitivity != 0.0) {
        g += trueAccel * spec_.gyro.gSensitivity;
    }

    if (spec_.gyro.noiseDensity > 0.0 && dt > 0.0) {
        g += rng_.gaussianVec(spec_.gyro.noiseDensity / std::sqrt(dt));
    }

    g = saturate(g, spec_.gyro.saturation);
    g = quantize(g, spec_.gyro.quantization);

    ImuSample out;
    out.accel = a;
    out.gyro = g;
    out.time = time_;
    return out;
}

ImuSample ImuSensorModel::applyCalibration(const ImuSample& raw) const {
    // Removes only what a factory calibration can know: the fixed scale factor, misalignment
    // and turn-on bias. The drifting terms and the noise are left, because nothing measured
    // on a bench can predict them.
    ImuSample out = raw;

    Vec3 a = raw.accel - accelErr_.turnOnBias;
    Vec3 g = raw.gyro - gyroErr_.turnOnBias;

    // The error matrix is close to identity, so subtracting its deviation inverts it to
    // first order, which is accurate enough for errors of this size.
    const Mat3 accelCorr = (Mat3::identity() * 2.0) + (accelMatrix_ * -1.0);
    const Mat3 gyroCorr  = (Mat3::identity() * 2.0) + (gyroMatrix_ * -1.0);

    out.accel = accelCorr * a;
    out.gyro  = gyroCorr * g;
    return out;
}

} // namespace imu
