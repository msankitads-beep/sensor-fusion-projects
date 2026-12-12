%{
 - SYSC 5702  - Sensor Fusion for Autonomous Systems
 - Project 3  - Calculation of GPS Receiver Velocity
 - Created by - Ankita Das
 - Date       - 2026-11-08
%}
% GPS Receiver Velocity Calculation using Least-Squares
clear;
clc;
close all;
set(0,'DefaultFigureWindowStyle','docked');

% Loading datasets
load('GPS_measuerments.mat'); 
load('SATXYZ.mat');          
load('BESTGPSPOS.mat');      
load('BESTGPSVEL.mat');

Threshold1 = 1;
MaximumLstSqrIterations = 10;
num_of_epochs = length(GPS_sec);

% Initialization
est_vel_east  = zeros(1, num_of_epochs);
est_vel_north = zeros(1, num_of_epochs);
est_vel_up    = zeros(1, num_of_epochs);
valid_epochs  = false(1, num_of_epochs);

% Constants for L1 frequency calculation
c = 299792458;         % Speed of light in m/s
freq_L1 = 1575.42e6;   % L1 frequency in Hz (1575.42 MHz)
lambda = c / freq_L1;

for epoch_index = 1:num_of_epochs
    current_gps_sec = GPS_sec(epoch_index);
    
    % Matching with reference position and velocity files
    index_pos = find(BGP_second == current_gps_sec, 1);
    index_vel = find(BGV_second == current_gps_sec, 1);
    
    if isempty(index_pos) || isempty(index_vel), continue; end
    
    ref_lat = BGP_Lat(index_pos);
    ref_lon = BGP_Long(index_pos);
    ref_alt = BGP_Alt(index_pos);
    
    % Extracting satellite PRNs
    prn_meas = sv_no{epoch_index}(:)';         
    prn_xyz  = Sat_Num_XYZ{epoch_index}(:)';
    
    % Common satellites in both files
    [common_prns, index_meas, index_sat_data] = intersect(prn_meas, prn_xyz);
    if length(common_prns) < 4, continue; end
    
    % Extracting satellite positions and velocities using matched indices
    index_meas = index_meas(:)';
    sat_pos = [sat_x{epoch_index}(index_meas)', sat_y{epoch_index}(index_meas)', sat_z{epoch_index}(index_meas)'];
    sat_vel = [sat_vx{epoch_index}(index_meas)', sat_vy{epoch_index}(index_meas)', sat_vz{epoch_index}(index_meas)'];
    
    % Receiver ECEF position (Converted from LLA to ECEF meters)
    rcvr_pos = lla2ecef([ref_lat, ref_lon, ref_alt]);

    % Extracting L1 Doppler measurements
    dop_val = dopp_L1{epoch_index}(index_meas(:));
    n_SV = length(common_prns);

    % Initializing H matrix and range rate measurement vector
    H  = zeros(n_SV, 4);
    delta_range_rate = zeros(n_SV, 1);

    % Initial guess of velocity
    vel_est = [0, 0, 0, 0];

    for n = 1:n_SV
        % Computing LOS Unit Vector using proper ECEF coordinates
        delta_x = rcvr_pos(1) - sat_pos(n, 1);
        delta_y = rcvr_pos(2) - sat_pos(n, 2);
        delta_z = rcvr_pos(3) - sat_pos(n, 3);
        range  = sqrt(delta_x^2 + delta_y^2 + delta_z^2);

        los_x = delta_x / range; 
        los_y = delta_y / range; 
        los_z = delta_z / range;

        % Defining H matrix
        H(n, :) = [los_x, los_y, los_z, 1];

        % Measured range-rate
        range_rate_m = -lambda * dop_val(n);

        % Estimated range-rate based on current velocity guess
        v_est_user = vel_est(1:3);
        v_sat_n    = sat_vel(n, :);
        d_est      = vel_est(4);
        range_rate_est = [los_x, los_y, los_z] * (v_est_user - v_sat_n)' + d_est;

        % Residual range rate
        delta_range_rate(n, 1) = range_rate_m - range_rate_est;
    end

    % Using Least-Squares
    delta_S_vel = (H' * H) \ (H' * delta_range_rate);

    % Updating final velocity state
    vel_state = vel_est + delta_S_vel';

    % Converting estimated ECEF velocity to local ENU frame
    [v_e, v_n, v_u] = ecef2enuv(vel_state(1), vel_state(2), vel_state(3), ref_lat, ref_lon);
    est_vel_east(epoch_index)  = v_e;
    est_vel_north(epoch_index) = v_n;
    est_vel_up(epoch_index)    = v_u;

    % Marking the current epoch as successfully processed
    valid_epochs(epoch_index) = true;
end

% RMSE Calculation
valid_indices = find(valid_epochs);
valid_times = GPS_sec(valid_indices);

calc_v_east  = zeros(size(valid_indices));
calc_v_north = zeros(size(valid_indices));
calc_v_up    = zeros(size(valid_indices));
ref_v_east   = zeros(size(valid_indices));
ref_v_north  = zeros(size(valid_indices));
ref_v_up     = zeros(size(valid_indices));

for i = 1:length(valid_indices)
    curr_idx = valid_indices(i);
    t_val = GPS_sec(curr_idx);

    % Finding exact matching index in BGV_second
    index_vel = find(BGV_second == t_val, 1);

    % Estimated ENU velocities
    calc_v_east(i)  = est_vel_east(curr_idx);
    calc_v_north(i) = est_vel_north(curr_idx);
    calc_v_up(i)    = est_vel_up(curr_idx);

    % Reference ENU velocities
    if ~isempty(index_vel)
        ref_v_east(i)  = BGV_ve(index_vel);
        ref_v_north(i) = BGV_vn(index_vel);
        ref_v_up(i)    = BGV_vu(index_vel);
    end
end

% Error calculations
err_v_east  = calc_v_east - ref_v_east;
err_v_north = calc_v_north - ref_v_north;
err_v_up    = calc_v_up - ref_v_up;

horiz_vel_err   = sqrt(err_v_east.^2 + err_v_north.^2);
vert_vel_err    = abs(err_v_up);
three_d_vel_err = sqrt(err_v_east.^2 + err_v_north.^2 + err_v_up.^2);

horizontal_v_RMSE = sqrt(mean(horiz_vel_err.^2));
vertical_v_RMSE   = sqrt(mean(vert_vel_err.^2));
three_d_v_RMSE    = sqrt(mean(three_d_vel_err.^2));

% Printing RMSE metrics
fprintf('Horizontal Velocity RMSE : %.4f m/s\n', horizontal_v_RMSE);
fprintf('Vertical Velocity RMSE   : %.4f m/s\n', vertical_v_RMSE);
fprintf('3D Velocity RMSE         : %.4f m/s\n', three_d_v_RMSE);

% Plots
epoch_axis = 1:length(valid_indices);

% Estimated Velocity vs Ground Truth
figure('Name', 'Estimated Velocity Vs Ground Truth');
subplot(3,1,1);
plot(epoch_axis, calc_v_east, '--r', 'LineWidth', 1.5); hold on; grid on;
plot(epoch_axis, ref_v_east, '-b', 'LineWidth', 1.0);
xlabel('Epoch Number'); ylabel('East Vel (m/s)'); legend('LS Estimation', 'Ground Truth', 'Location', 'Best');
title('East Velocity');

subplot(3,1,2);
plot(epoch_axis, calc_v_north, '--r', 'LineWidth', 1.5); hold on; grid on; 
plot(epoch_axis, ref_v_north, '-b', 'LineWidth', 1.0);
xlabel('Epoch Number'); ylabel('North Vel (m/s)'); legend('LS Estimation', 'Ground Truth', 'Location', 'Best');
title('North Velocity');

subplot(3,1,3);
plot(epoch_axis, calc_v_up, '--r', 'LineWidth', 1.5); hold on; grid on; 
plot(epoch_axis, ref_v_up, '-b', 'LineWidth', 1.0);
xlabel('Epoch Number'); ylabel('Up Vel (m/s)'); legend('LS Estimation', 'Ground Truth', 'Location', 'Best');
title('Up Velocity');

% Velocity Errors Over Epoch Number
figure('Name', 'GNSS Velocity Errors vs Epoch Number');
subplot(3, 1, 1);
plot(epoch_axis, horiz_vel_err, 'b-', 'LineWidth', 1.5);
ylabel('Horiz (m/s)');
title('Horizontal Velocity Error vs. Epoch Number');
grid on;

subplot(3, 1, 2);
plot(epoch_axis, vert_vel_err, 'r-', 'LineWidth', 1.5);
ylabel('Vert (m/s)');
title('Vertical Velocity Error vs. Epoch Number');
grid on;

subplot(3, 1, 3);
plot(epoch_axis, three_d_vel_err, 'g-', 'LineWidth', 1.5);
xlabel('Epoch Number');
ylabel('3D (m/s)');
title('3D Velocity Error vs. Epoch Number');
grid on;