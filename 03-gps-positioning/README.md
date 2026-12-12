# Project 3: GPS Single Point Positioning

Computing GPS receiver position and velocity from real pseudorange and Doppler measurements using least squares.

**Tools:** MATLAB

## What I did

- Corrected pseudoranges for satellite clock, ionospheric and tropospheric errors
- Estimated receiver 3D position (ECEF) at each epoch with iterative least squares, then converted it to North-East-Up
- Estimated receiver velocity from Doppler measurements
- Added **weighted least squares (WLS)**, using each satellite's elevation angle and pseudorange standard deviation to set its weight

## Results

| Metric | RMSE |
|--------|------|
| Horizontal position | 0.81 m |
| Horizontal velocity | 0.07 m/s |
| Vertical velocity | 0.09 m/s |
| 3D velocity | 0.12 m/s |

Weighted least squares on five high-error epochs:

| Epoch | LS horizontal error (m) | WLS horizontal error (m) | Improvement |
|-------|-------------------------|--------------------------|-------------|
| 3077 | 3.07 | 2.31 | 24.6% |
| 3057 | 2.73 | 2.05 | 25.0% |
| 2174 | 3.12 | 2.49 | 20.3% |
| 2236 | 2.39 | 1.70 | 29.1% |
| 2205 | 1.92 | 1.55 | 19.3% |

Down-weighting low-elevation satellites, which suffer more from atmospheric and multipath errors, reduced horizontal error by 23.7% on average.

Estimated position (North, East, Up) against the reference solution:

![Position in NEU frame](images/position_neu.png)

Velocity errors over all epochs:

![Velocity errors](images/velocity_errors.png)

## Files

- `report.pdf`: full report with equations and analysis
- MATLAB code: one script per task (position, velocity, weighted least squares)
- Input data: the code reads GPS measurement and reference files (`.mat`) provided by the course, which are not included here
