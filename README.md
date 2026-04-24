# IMU-Sensor-Model

[![Language](https://img.shields.io/badge/C++17-%2300599C?style=flat-square&logo=c%2B%2B&logoColor=white)](https://github.com/skytruong90/IMU-Sensor-Model)
[![Domain](https://img.shields.io/badge/Domain-GNC_Navigation-red?style=flat-square)](https://github.com/skytruong90/IMU-Sensor-Model)
[![Status](https://img.shields.io/badge/Status-Active-00FF88?style=flat-square)](https://github.com/skytruong90/IMU-Sensor-Model)

## Project Overview

A C++ Inertial Measurement Unit (IMU) sensor model for 6DOF navigation simulation. Models accelerometer and gyroscope measurement errors including bias, scale factor, noise, and misalignment — enabling realistic navigation performance assessment in defense M&S environments.

---

## Features

- **Accelerometer Model** — Bias, scale factor error, white noise, and vibration rectification error.
- **Gyroscope Model** — Bias instability, angle random walk, and g-sensitivity modeling.
- **Allan Variance** — Characterizes IMU noise performance per IEEE 952 standard.
- **Error Budgeting** — Computes navigation error growth from IMU specification inputs.
- **Monte Carlo Ready** — Randomized error generation for statistical navigation performance analysis.

---

## IMU Error Model

```cpp
// IMU measurement = truth + bias + scale_factor_error + noise
Vector3D IMUSensorModel::getAccelMeasurement(const Vector3D& trueAccel) {
    Vector3D bias       = accelBias;
    Vector3D sfError    = trueAccel * accelScaleFactor;
    Vector3D noise      = sampleGaussianNoise(accelNoiseDensity, dt);
    return trueAccel + bias + sfError + noise;
}
```

---

<div align="center">

[![View Repository](https://img.shields.io/badge/View_Repository-%E2%86%97-00C8FF?style=for-the-badge&labelColor=050A0F)](https://github.com/skytruong90/IMU-Sensor-Model)

</div>
