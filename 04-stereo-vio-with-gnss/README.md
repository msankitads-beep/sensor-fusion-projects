# Project 4: Stereo Visual-Inertial Odometry with GNSS Aiding

Reproducing the Stereo Multi-State Constraint Kalman Filter (S-MSCKF) on the EuRoC MAV dataset, then testing two improvements.

**Tools:** C++, ROS Noetic, Python (evo, NumPy, Matplotlib), Ubuntu 20.04 on WSL2

## What I did

1. **Baseline:** built and ran the open-source S-MSCKF ([msckf_vio](https://github.com/KumarRobotics/msckf_vio), Sun et al., 2018) on all 11 EuRoC sequences, and measured translation and rotation error against ground truth with `evo`
2. **Improvement 1: robust adaptive camera noise.** Added innovation-based adaptive estimation (IAE) that raises the camera noise covariance when measurement residuals are larger than expected
3. **Improvement 2: simulated GNSS position update.** Added a loosely coupled 1 Hz GNSS position update to the filter, a χ² outlier test to reject bad fixes, configurable noise levels and simulated outages

## Results

- **Baseline:** 0.07–0.38 m translation RMSE (mean 0.18 m) on 10 of 11 sequences. The filter diverged on V2_03_difficult (1.29 m) because of fast motion, motion blur and dropped frames.
- **Improvement 1 (IAE):** mixed results. The real camera residuals (0.5–1 px) are much smaller than the noise the filter assumes, so adapting the noise gave no reliable gain.
- **Improvement 2 (GNSS, σ = 0.05 m):** reduced RMSE on **all 11 sequences by 4–92%**, to 0.07–0.10 m, and recovered V2_03 (1.29 m → 0.10 m).

![Translation RMSE on all sequences](images/rmse_all_sequences.png)

Trajectory on MH_01_easy, baseline vs. GNSS-aided:

![MH_01 trajectory](images/trajectory_mh01.png)

**GNSS noise test (MH_01_easy):** GNSS only helps when it is more accurate than the VIO itself (about 0.15 m here).

| Configuration | RMSE (m) | Change vs. baseline |
|---------------|----------|---------------------|
| GNSS σ = 0.05 m | 0.082 | −44% |
| GNSS σ = 0.3 m | 0.170 | +16% |
| GNSS σ = 1.0 m | 0.217 | +48% |
| GNSS σ = 0.3 m with a 30 s outage | 0.182 | +24% |

## Limitations

The GNSS fixes were simulated from ground truth, so real GNSS effects such as signal blockage and multipath were not tested.

## Files

- `report.pdf`: full report with method, equations and analysis
- `make_figures.py`: script that computes the error metrics and makes the plots
- The filter source code is not included here because the msckf_vio license does not allow sharing modified versions. The changes were made in `msckf_vio.cpp`, `msckf_vio.h` and the EuRoC launch file.
