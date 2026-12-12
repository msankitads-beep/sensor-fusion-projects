# Project 1: Least Squares and Kalman Filter Estimation

Estimating the initial position, initial velocity and constant acceleration of an object moving in a straight line, using noisy position measurements.

**Tools:** MATLAB

## What I did

- Wrote a batch least-squares (LS) estimator for the state vector [p(0), v(0), a] and used it to smooth the noisy position measurements
- Measured how the estimation error grows as measurement noise increases
- Wrote a Kalman filter (KF) that estimates the same state recursively, one sample at a time, starting from an initial guess of zero
- Compared the two methods on accuracy, run time, memory use and suitability for real-time use

## Results

| Method | RMSE of estimated state | Notes |
|--------|-------------------------|-------|
| Least squares | 1.24 | Average run time 0.02 ms (101 samples) |
| Kalman filter | 0.96 | Converged from a zero initial guess |

Least-squares fit against the noisy measurements:

![Least-squares smoothed position](images/ls_smoothed_position.png)

Kalman filter position estimate converging over time:

![Kalman filter position convergence](images/kf_position_convergence.png)

Estimation error as measurement noise increases:

![RMSE vs measurement noise](images/rmse_vs_noise.png)

## Files

- `report.pdf`: full report with equations, tuning and discussion
- MATLAB code: `LeastSquaresProject1.m` and `KalmanFilterProject1.m`
- Input data: the code reads `data_LS.txt`, which was provided by the course and is not included here
