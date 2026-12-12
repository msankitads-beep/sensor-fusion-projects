%{
 *
 * SYSC 5702  - Sensor Fusion for Autonomous Systems
 * Project 1  - Least Squares Estimation of a Simple Moving Object
 * Created by - Ankita Das
 * Date       - 2026-10-01
 * 
%}

set(0,'DefaultFigureWindowStyle','docked');
close all;
clear;
clc;

% True initial position, velocity, and constant acceleration
True_X = [7.4507 39.1441 -9.7340]';

% Observed (noisy) position measurements and time data
TimestampedPositionMeasurements = readmatrix('data_LS.txt');
Time = TimestampedPositionMeasurements(:,1);
Obsrved_Y = TimestampedPositionMeasurements(:,2);
DataLength = length(Time);

% The true analytical solution
True_Y = True_X(1)*ones(length(Time),1) + True_X(2)*Time + 0.5*True_X(3)*Time.^2;

% Building the design matrix H
DesignMatrix_H = [ones(DataLength,1) Time 0.5*Time.^2];

% Least-square solution formula applied to find constant state vector x
Estimated_X = inv(DesignMatrix_H'*DesignMatrix_H)*DesignMatrix_H'*Obsrved_Y;

% Smoothed position measurements
Smoothed_Y = DesignMatrix_H*Estimated_X;

True_X
Estimated_X

% Root mean squared error between estimate and ground truth value of x
Estimation_error_dX = sqrt(mean((Estimated_X-True_X).^2))

%- Plotting the noisy position measurements vs smoothed measurement
figure;
plot(Time,True_Y,'b');hold on;
plot(Time,Obsrved_Y,'*g');
plot(Time,Smoothed_Y,'r');
legend('True y','Observed y','LS smoothed y');
title('Noisy Measurements vs. Smoothed Measurements');
xlabel('Time');
ylabel('Position Measurements');

% Calculating the Size of the Matrices
Size_TimestampedPositionMeasurements = size(TimestampedPositionMeasurements)
Size_True_X = size(True_X)
Size_True_Y = size(True_Y)
Size_DesignMatrix_H = size(DesignMatrix_H)
Size_Estimated_X = size(Estimated_X)
Size_Smoothed_Y = size(Smoothed_Y)

% Calculating the Average Time in Milliseconds
num_iter=100;

t_initial = tic;
for i = 1:num_iter
    Estimated_X = inv(DesignMatrix_H'*DesignMatrix_H)*DesignMatrix_H'*Obsrved_Y;
end

t_total = toc(t_initial);
avg_time_sec = t_total / num_iter;
avg_time_millisec = avg_time_sec * 1e3;

Average_Time_in_milliseconds = avg_time_millisec

% Increasing the Random Noise to the Measurement Vector y

new_noise = [ 0.1 1 10 20 30 50 100 ];
estimation_error_dX_New = zeros(length(new_noise), 1);

% Setting the seed of random number generator to get consistent results
rng(1111);
for i = 1:length(new_noise)
   
    Obsrved_Y_New = Obsrved_Y +  new_noise(i) * randn(DataLength,1);
    Estimated_X_New = inv(DesignMatrix_H' * DesignMatrix_H) * DesignMatrix_H' * Obsrved_Y_New;
    Smoothed_Y_New = DesignMatrix_H * Estimated_X_New;
    Estimation_error_dX_New(i) = sqrt(mean((Estimated_X_New - True_X).^2));
end

% Plotting the measurement noise variance and Root Mean-Squared Error of the estimation of x
figure;
plot(new_noise,Estimation_error_dX_New,'b');
grid on;
xlabel('Measurement Noise');
ylabel('Root Mean-Squared Error');
title('Measurement Noise vs. Root Mean-Squared Error');