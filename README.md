# IMU-Sensor-Model

[![Language](https://img.shields.io/badge/C++17-%2300599C?style=flat-square&logo=c%2B%2B&logoColor=white)](https://github.com/skytruong90/IMU-Sensor-Model)
[![Domain](https://img.shields.io/badge/Domain-GNC_Navigation-red?style=flat-square)](https://github.com/skytruong90/IMU-Sensor-Model)
[![Status](https://img.shields.io/badge/Status-Active-00FF88?style=flat-square)](https://github.com/skytruong90/IMU-Sensor-Model)

## Project Overview

## IMU Sensor Model

A C++17 inertial measurement unit error model for 6-DOF navigation simulation, with Allan
variance characterization, closed-form error budgeting, and Monte Carlo navigation analysis.

**59 tests, ~2,900 lines of C++, no dependencies beyond the standard library.**

The question this answers is: given a datasheet, how far off will the navigation solution be
after sixty seconds with no GPS? And can you trust the model that told you so?

---

## Quick start

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j

ctest --test-dir build --output-on-failure     # 59 tests

./build/imu_sim --mode budget     --grade tactical --duration 60
./build/imu_sim --mode allan      --grade tactical --duration 7200 --out allan.csv
./build/imu_sim --mode montecarlo --grade tactical --duration 60 --runs 2000
./build/imu_sim --mode record     --grade tactical --duration 60 --out imu.csv

python3 tools/plot_allan.py --csv allan.csv --out allan.png
```

GoogleTest is fetched automatically at configure time. Nothing else needs installing.

---

## What is modelled

**Accelerometers and gyroscopes**, each with:

| Error | Behaviour |
|---|---|
| Turn-on bias | Fixed for a run, different every power cycle |
| Bias instability | Slow wander that calibration cannot remove (Gauss-Markov) |
| White noise | Angle or velocity random walk, the −1/2 slope on an Allan curve |
| Rate random walk | Unbounded long-term drift, the +1/2 slope |
| Scale factor | Error proportional to the input, not a constant offset |
| Misalignment | Axes not quite orthogonal, so one axis leaks into another |
| Quantization | Output snapped to the least significant bit |
| Saturation | Clipping at full scale |
| Temperature | Bias shift away from the calibration point |
| g-sensitivity | *Gyro only* — acceleration biases the rate reading |
| Vibration rectification | *Accel only* — symmetric shaking becomes a steady offset |

Errors are applied in the order a real device produces them: misalignment and scale factor act
on the input, then biases and environmental terms are added, then noise, then the output stage
quantizes and saturates. The order matters — scale factor multiplies the input but not the
bias, so applying them in a different sequence gives a different answer once errors are large.

Three representative grades are built in: `consumer`, `tactical`, `navigation`. These are
illustrative figures for classes of device, not any specific product.

---

## How do we know it works?

This is the part worth reading. A sensor model that is subtly wrong produces output that looks
entirely plausible, so every number below is a round trip: inject something known, measure it
back out, compare.

### Allan variance recovers what the model injected

Generate a 2-hour static record from the tactical-grade model, compute the Allan deviation,
and read the coefficients back off the curve:

| Parameter | Specified | Recovered | Error |
|---|---|---|---|
| Gyro angle random walk | 3.000 deg/hr | 2.997 deg/hr | **0.1%** |
| Accel velocity random walk | 50.00 µg | 49.98 µg | **0.04%** |

Against synthetic signals with a single injected noise type:

| Process | Injected | Recovered | Error |
|---|---|---|---|
| White noise | N = 0.01000 | 0.00999 | −0.1% |
| Rate random walk | K = 0.001000 | 0.001014 | +1.4% |
| Gauss-Markov σ | 0.02000 | 0.02198 | +9.9% |

The measured slopes come out where theory says they should — exactly −0.50 in the white noise
region, flattening to −0.02 across the bias instability floor.

### Closed-form error formulas match numerical integration

The error budget uses analytic formulas so an IMU can be judged from its datasheet before
anything is built. Each one is checked against step-by-step integration of the actual model:

| Source | Growth | Numeric | Closed form | Error |
|---|---|---|---|---|
| Accel bias | ½·b·t² | 1.8000 m | 1.8000 m | **0.00%** |
| Gyro bias | ⅙·g·b·t³ | 35.3083 m | 35.3039 m | **0.01%** |
| Velocity random walk | N·t^1.5/√3 | 0.2648 m | 0.2683 m | −1.3% |
| Angle random walk | g·N·t^2.5/√20 | 0.6236 m | 0.6115 m | +2.0% |

The two random-walk cases are Monte Carlo estimates over 400 runs, so a couple of percent is
sampling error rather than model error.

The **exponents** are the useful part. Accelerometer bias grows as t², gyro bias as t³, because
a tilt error leaks gravity into the horizontal channel and that leak then gets integrated
twice. Past a few tens of seconds the gyro almost always dominates, which is why gyro quality
drives the price of an IMU.

### Monte Carlo agrees with the closed form

Two completely independent routes to the same number — one integrates the sensor model sample
by sample, the other evaluates a formula:

| Grade | Closed-form expected mean | Monte Carlo mean (2000 runs) | Ratio |
|---|---|---|---|
| Tactical | 31.246 m | 31.166 m | **1.00** |
| Navigation | 1.202 m | 1.186 m | **0.99** |

If only one of these existed, a wrong answer would look exactly like a right one.

---

## Three things the testing surfaced

**A remembered constant was wrong.** The relationship between a Gauss-Markov process and its
Allan curve peak — I had 0.437·σ. Deriving it from the process PSD, and checking that
derivation against the known white-noise result, gives **0.6174·σ at τ = 1.89·T**. The
simulation then matched to 0.3%. Two independent checks agreeing is what settled it.

**Gauss-Markov bias does not produce a flat Allan floor.** The familiar 0.664 factor assumes
flicker (1/f) noise, which is what real sensors show and what IEEE 952 is written around. A
Gauss-Markov process — the model used here, because it drops straight into a navigation Kalman
filter — has no flat region at all. Its curve rises to a peak and falls again. Applying the
0.664 factor to it gives an answer that is wrong by more than an order of magnitude. The
library therefore has two separate fits, and `fitGaussMarkov` refuses rather than guessing when
the peak is not inside the record.

**Horizontal and vertical error had to be separated.** The Monte Carlo measures horizontal
position error, but the budget was summing every source including accelerometer scale factor —
which acts on the 1 g the accelerometers hold up while level, and is therefore almost purely
*vertical*. Comparing the two gave a 0.78 ratio that looked like a real disagreement. Splitting
the axes brought it to 1.00. There is a second, subtler version of the same mistake: the mean
of a two-axis error magnitude is Rayleigh-distributed, not Gaussian, so it sits a further 12%
below the one-sigma radial value. Both are now handled explicitly.

---

## Grade comparison

Unaided horizontal position error, one sigma, level and static:

| Grade | After 60 s | Dominant source | Time to 10 m |
|---|---|---|---|
| Consumer MEMS | 8737 m | gyro turn-on bias | 5.8 s |
| Tactical | 35.3 m | accel turn-on bias | 35.1 s |
| Navigation | 1.36 m | accel scale factor | 160.9 s |

That the dominant source *changes* between grades is the point of doing a budget rather than
quoting a single figure. On a consumer part the gyro swamps everything; by navigation grade the
gyro has been engineered down far enough that an accelerometer scale factor error matters more.

---

## Reading an Allan curve

Each noise type has its own slope, which is why one measurement separates all of them:

```
  slope -1     quantization noise
  slope -1/2   white noise (angle or velocity random walk)
  flat         bias instability floor
  slope +1/2   rate random walk
  slope +1     rate ramp
```

Averaging for longer helps against white noise and does nothing against a slowly wandering
bias. The curve separates the two by construction, which a plain standard deviation cannot do.

`tools/plot_allan.py` draws the curve and prints the measured slope per decade.

---

## Limitations

Each of these is a scope decision rather than an oversight.

- **The strapdown mechanization is short-range.** Flat, non-rotating earth, constant gravity.
  Fine for the seconds-to-minutes regime the error budget covers. Over longer runs, earth
  rotation and the Schuler oscillation matter and this will understate the error.
- **The closed-form budget linearises gravity leakage.** Every formula treats it as g times the
  tilt angle, which holds only while that angle is small. A consumer-grade gyro integrated for
  60 s reaches 85° of tilt, where the linear form over-predicts by about 20%. The code detects
  this and prints a warning pointing at the Monte Carlo instead of quietly returning a wrong
  number — see `ErrorBudget::smallAngleValid`.
- **Bias instability is Gauss-Markov, not flicker.** Real sensors show 1/f noise. Gauss-Markov
  is the standard approximation because it has a finite state and fits in a Kalman filter, but
  it is an approximation, and its Allan signature differs as described above.
- **No coning or sculling compensation.** The mechanization uses single-sample Rodrigues
  updates. Under high-frequency angular vibration a real system needs multi-sample coning
  correction; this does not have it.
- **No temperature dynamics.** Temperature is a static offset from the calibration point, not a
  soak profile with thermal lag.
- **Not validated against hardware.** Every check here is internal consistency: closed form
  against numerical integration, Monte Carlo against closed form, Allan variance against
  injected coefficients. That is enough to establish the model does what it claims. It is not
  the same as matching a real unit on a rate table.

---

## Layout

```
include/imu/
  Vec3.hpp, Mat3.hpp     vector and matrix maths
  Units.hpp              datasheet-to-SI conversions
  Random.hpp             seeded random source
  GaussMarkov.hpp        bias instability and random walk processes
  ImuSpec.hpp            error specification and the three grades
  ImuSensorModel.hpp     the sensor model itself
  AllanVariance.hpp      IEEE 952 characterization
  Strapdown.hpp          navigation integration
  ErrorBudget.hpp        closed-form error growth
  MonteCarlo.hpp         dispersed navigation runs

src/                     implementations
apps/imu_sim.cpp         CLI: budget, allan, montecarlo, record
tests/                   59 GoogleTest cases across 5 files
tools/plot_allan.py      Allan curve plotting and slope reporting
.github/workflows/       CI: build, tests, every CLI mode, plotting tool
```

**Stack:** C++17, CMake, GoogleTest, Python 3 with matplotlib, GitHub Actions.

CI runs the tests and then exercises all four CLI modes end to end, because a mode that
compiles and crashes on startup still passes a unit test suite.

---

## Notes

All sensor parameters are synthetic figures chosen to represent classes of device. They do not
correspond to any specific product and are not taken from any manufacturer's data.

---

<div align="center">

[![View Repository](https://img.shields.io/badge/View_Repository-%E2%86%97-00C8FF?style=for-the-badge&labelColor=050A0F)](https://github.com/skytruong90/IMU-Sensor-Model)

</div>
