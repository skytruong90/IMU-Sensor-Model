#pragma once
#include "Units.hpp"
#include "Vec3.hpp"
#include <string>

namespace imu {

// Error terms for one triad of sensors, either the accelerometers or the gyros.
//
// Every field is in SI. Use the helpers in Units.hpp to enter datasheet numbers, and the
// factory functions below for representative grades.
struct TriadSpec {
    // --- Bias ---
    // Turn-on bias: fixed for a run, different every power cycle. This is what a calibration
    // removes, and what a Monte Carlo has to redraw for each case.
    double turnOnBiasSigma{0.0};

    // In-run bias instability: the slow wander that calibration cannot remove.
    // Shows up as the flat floor of an Allan deviation curve.
    double biasInstability{0.0};
    double biasCorrelationTime{100.0};   // seconds

    // --- Noise ---
    // White noise density. For gyros this is angle random walk, for accelerometers velocity
    // random walk. Appears as the -1/2 slope on an Allan curve.
    double noiseDensity{0.0};

    // Rate random walk: the long-term +1/2 slope.
    double randomWalk{0.0};

    // --- Deterministic errors ---
    double scaleFactorSigma{0.0};     // fraction, so 1e-4 is 100 ppm
    double misalignmentSigma{0.0};    // radians of axis non-orthogonality
    double nonlinearity{0.0};         // second-order term, per unit of input

    // --- Environment ---
    double gSensitivity{0.0};         // gyro only: rate error per unit acceleration
    double vibrationRectification{0.0}; // accel only: rectified error per g^2 of vibration
    double tempSensitivity{0.0};      // bias change per kelvin from the calibration point

    // --- Output stage ---
    double quantization{0.0};         // least significant bit of the digital output
    double saturation{0.0};           // full-scale limit; 0 means no limit modelled
};

// A complete IMU: two triads plus the sample rate.
struct ImuSpec {
    std::string name{"generic"};
    TriadSpec   accel;
    TriadSpec   gyro;
    double      sampleRate{100.0};    // Hz
    double      temperature{25.0};    // degrees C at run start
    double      calibrationTemp{25.0};

    // Representative grades. These are illustrative figures for common classes of device,
    // not any specific product, and are here so the models have something plausible to run on.

    // Consumer MEMS: a phone or hobby drone sensor. Unusable for unaided navigation.
    static ImuSpec consumerGrade();

    // Tactical grade: guided munitions and short-duration navigation.
    static ImuSpec tacticalGrade();

    // Navigation grade: aircraft inertial navigation, tens of minutes unaided.
    static ImuSpec navigationGrade();
};

} // namespace imu
