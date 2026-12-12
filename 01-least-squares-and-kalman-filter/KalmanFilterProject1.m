%{
 *
 * SYSC 5702  - Sensor Fusion for Autonomous Systems
 * Project 1  - Kalman Filter Estimation of a Simple Moving Object
 * Created by - Ankita Das
 * Date       - 2026-10-01
 * 
%}

set(0,'DefaultFigureWindowStyle','docked');
close all;
clear;
clc;

% Noise Parameters
% System Noise scale factor used to scale Q matrix
system_noise_factor         = 0.1; 
% Measurement noise standard deviation used to scale R matrix
measurement_noise_factor    = 0.05;

% True initial position, velocity, and constant acceleration
initial_state = [7.4507 39.1441 -9.7340]';

% Loading observed (noisy) position measurements and time data
TimestampedPositionMeasurements = readmatrix('data_LS.txt');
t = TimestampedPositionMeasurements(:,1);
y = TimestampedPositionMeasurements(:,2);
DataLength = length(t);

% Initialization
% Mean is used for equally spaced time intervals
dT = mean(diff(t));

% x is Constant State Vector so Transition Matrix is as below:
F = zeros(3,3); 

% System Noise Covariance
Q = system_noise_factor*eye(3);

% Measurement Noise Covariance
R = measurement_noise_factor^2;

% System Noise Input Matrix - acceleration noise is added as it's the input
G = [0 0 0;0 0 0;0 0 0.1];

% Considering initial guess as 0
x(:,1) = [0; 0; 0];

% Large elements in covariance matrix as the initial guess is uncertain
P(:,:,1) = diag([10000; 10000; 10000]);

% Covariance elements
P_p = zeros(1,length(t)+1);
P_v = zeros(1,length(t)+1);
P_a = zeros(1,length(t)+1);

P_p(1) = P(1,1,1);
P_v(1) = P(2,2,1);
P_a(1) = P(3,3,1);


for i = 1:length(t)
    % KF Prediction
    % Calculating Transition Matrix
    Phi = eye(3,3) + F*dT;

    % Calculating System Noise Matrix
    Qd = dT^2*G*Q*G';

    % Predicting States
    x(:,i+1) = Phi*x(:,i);

    % Predicting State Error Covariance
    P(:,:,i+1) = Phi*P(:,:,i)*Phi' + Qd;

    % KF Update
    % Measurement Matrix at current time
    H = [1 t(i) 0.5*t(i)^2];

    % Calculating Kalman Gain
    K = P(:,:,i+1)*H'/(H*P(:,:,i+1)*H'+R);

    % Updating error covariance matrix P
    P(:,:,i+1) = P(:,:,i+1) - K*H*P(:,:,i+1);

    % Calculating error state
    error_states = K*(y(i) - H*x(:,i+1));

    % Correcting states
    x(:,i+1) = x(:,i+1) + error_states;

    % retaining the error state covariance diagonal elements for plotting
    P_p(i+1) = P(1,1,i+1);
    P_v(i+1) = P(2,2,i+1);
    P_a(i+1) = P(3,3,i+1);
end

% Plotting the values of x over time against the ground truth values

% Position plot
figure;
plot(t,x(1,2:end),'r');
hold on;
plot(t,initial_state(1)*ones(size(t)),'b--');
grid on;
legend('KF Position','True Position');
ylabel('Position');
xlabel('Time(s)');
title('Kalman Filter Updated Position vs. True Position');

%Velocity plot
figure;
plot(t,x(2,2:end),'r');
hold on;
plot(t,initial_state(2)*ones(size(t)),'b--');
grid on;
legend('KF Velocity','True Velocity');
ylabel('Velocity');
xlabel('Time(s)');
title('Kalman Filter Updated Velocity vs. True Velocity');
%Acceleration plot
figure;
plot(t,x(3,2:end),'r');
hold on;
plot(t,initial_state(3)*ones(size(t)),'b--');
grid on;
legend('KF Acceleration','True Acceleration');
ylabel('Acceleration');
xlabel('Time(s)');
title('Kalman Filter Updated Acceleration vs. True Acceleration');
% Calculating the Root Mean-Squared Error between final estimated x and

% Final KF Estimate
final_estimated_state = x(:,end);

% Final the final Root Mean-Square Value
RMSE_final = sqrt(mean((final_estimated_state - initial_state).^2));
ground_truth = initial_state
final_estimated_state = final_estimated_state
RMSE_final = RMSE_final

% Calculating the Size of the Matrices

size_F = size(F)
size_H = size(H)
size_Q = size(Q)
size_R = size(R)
size_P = size(P)
size_G = size(G)
size_Phi = size(Phi)
size_Qd =size(Qd)
size_K = size(K)