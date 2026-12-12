# Project 2: Inertial Navigation (INS) Implementation

Implementing IMU-based motion equations to compute 3D position, velocity and attitude (PVA) in the local East-North-Up frame, and studying how IMU errors affect the result.

**Tools:** MATLAB

## What I did

- **Forward kinematics:** processed clean IMU data with quaternion-based equations to compute position, velocity and attitude
- **IMU error study:** added bias and random noise for three IMU grades and measured how the navigation solution drifts
- **Inverse kinematics:** generated simulated raw accelerometer and gyroscope data from a reference PVA trajectory
- **Closed loop check:** fed the simulated IMU data back into forward kinematics to confirm both models agree

## Results

Position, velocity and attitude RMSE for each IMU grade:

| IMU grade | 2D position (m) | Altitude (m) | Roll (deg) | Pitch (deg) | Heading (deg) |
|-----------|-----------------|--------------|------------|-------------|---------------|
| Smartphone | 275,685 | 117,589 | 32.89 | 26.24 | 177.67 |
| Automotive | 12,359 | 780 | 1.13 | 1.18 | 5.72 |
| Tactical (mission-critical) | 53.0 | 25.3 | 0.018 | 0.008 | 0.055 |

Without correction, low-cost IMUs drift by kilometres, while tactical-grade sensors stay close to the true path. This is why INS needs to be fused with other sensors such as GNSS or cameras.

Forward kinematics output compared with the reference trajectory:

![Forward kinematics PVA](images/forward_kinematics_pva.png)

Position, velocity and attitude errors over time:

![PVA errors](images/pva_errors.png)

## Files

- `report.pdf`: full report with equations and analysis
- MATLAB code: one script per task (`IMU_Code_Ankita_Task1` to `Task3b`)
- Input data: the code reads `ems_simulated_trajectory.mat`, which was provided by the course and is not included here
