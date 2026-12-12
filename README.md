# Sensor Fusion Projects

Projects from **SYSC 5702: Sensor Fusion for Autonomous Systems** at Carleton University (Fall 2026), completed as part of my MASc in Aerospace Engineering.

The projects build up from basic estimation to a full visual-inertial navigation system with GNSS aiding.

| # | Project | Tools | Key result |
|---|---------|-------|------------|
| 1 | [Least Squares and Kalman Filter](01-least-squares-and-kalman-filter) | MATLAB | Kalman filter converged from a zero initial guess to an RMSE of 0.96, compared with 1.24 for batch least squares |
| 2 | [Inertial Navigation (INS)](02-inertial-navigation) | MATLAB | Quaternion-based forward and inverse kinematics; compared drift for smartphone, automotive and tactical-grade IMUs |
| 3 | [GPS Positioning](03-gps-positioning) | MATLAB | 0.81 m horizontal position RMSE and 0.07 m/s velocity RMSE; weighted least squares cut horizontal error by 19–29% |
| 4 | [Stereo VIO with GNSS](04-stereo-vio-with-gnss) | C++, ROS, Python | Reproduced S-MSCKF on all 11 EuRoC sequences; a GNSS update reduced position RMSE by 4–92% |

Each folder has a short summary, the main plots and the full report.

## About me

I am an MASc student in Aerospace Engineering at Carleton University, with research interests in guidance, navigation and control (GNC), sensor fusion and GNSS. Before graduate school I worked as a software developer for 15+ years.
