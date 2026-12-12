%{
 *
 * SYSC 5702  - Sensor Fusion for Autonomous Systems
 * Project 3  - Calculation of GPS Receiver Position
 * Created by - Ankita Das
 * Date       - 2026-11-07
 * 
%}

% GPS Receiver Position Calculation using Least-Squares

clear;
clc;
close all;
set(0,'DefaultFigureWindowStyle','docked');

% Loading datasets
load('GPS_measuerments.mat'); 
load('SATXYZ.mat');          
load('BESTGPSPOS.mat');      

Threshold1 = 1;
MaximumLstSqrIterations = 10;
num_of_epochs = length(GPS_sec);

% Initialization
est_X = zeros(1, num_of_epochs);
est_Y = zeros(1, num_of_epochs);
est_Z = zeros(1, num_of_epochs);
est_east = zeros(1, num_of_epochs);
est_north = zeros(1, num_of_epochs);
est_up = zeros(1, num_of_epochs);
valid_epochs = false(1, num_of_epochs);

for epoch_index = 1:num_of_epochs
    current_gps_sec = GPS_sec(epoch_index);
    
    % Matching with reference position file (BESTGPSPOS.mat)
    index_pos = find(BGP_second == current_gps_sec, 1);
    if isempty(index_pos), continue; end
    ref_lat = BGP_Lat(index_pos);
    ref_lon = BGP_Long(index_pos);
    ref_alt = BGP_Alt(index_pos);
    
    % Extract satellite PRNs
    prn_meas = sv_no{epoch_index}(:)';         
    prn_xyz  = Sat_Num_XYZ{epoch_index}(:)';

    % Common satellites in both files
    [common_prns, index_meas, index_sat_data] = intersect(prn_meas, prn_xyz);
    
    if length(common_prns) < 4, continue; end
    
    % Pseudorange measurements for matched satellites
    raw_rho_data = rho_C1{epoch_index}; 
    measured_rho = raw_rho_data(index_meas); 
    measured_rho = measured_rho(:)';
    sat_x_data = sat_x{epoch_index}; 
    selected_x = sat_x_data(index_meas); 
    selected_x = selected_x(:)';
    sat_y_data = sat_y{epoch_index}; 
    selected_y = sat_y_data(index_meas); 
    selected_y = selected_y(:)';
    sat_z_data = sat_z{epoch_index}; 
    selected_z = sat_z_data(index_meas); 
    selected_z = selected_z(:)';
    sat_pos = [selected_x; selected_y; selected_z]';
    n_SV = length(common_prns);
    
    % Applying corrections for satellite clock bias, ionospheric delay, and tropospheric delay to raw pseudoranges
    clk_corr  = Sat_Clk_Corr{epoch_index}(index_sat_data);   clk_corr  = clk_corr(:)';
    iono_corr = Sat_Ion_Corr{epoch_index}(index_sat_data);  iono_corr = iono_corr(:)';
    trop_corr = Sat_Tro_Corr{epoch_index}(index_sat_data);  trop_corr = trop_corr(:)';
    pseudoranges = measured_rho + clk_corr - iono_corr - trop_corr;
    
    % Initial guess (ECEF)
    x_est = [0, 0, 0, 0]; 
    DeltaX = [10, 10, 10, 10];

    iter = 0;
    
    while (sum(DeltaX.^2) > Threshold1 && iter < MaximumLstSqrIterations)
      
        iter = iter + 1;
        % Initializing geometry matrix (H)
        H = ones(n_SV, 4);
        % Initializing Delta Pseudo range vector
        Delta_Pseudo = zeros(n_SV, 1);
        
        for n = 1:n_SV

            % Calculating distance from current estimate to satellite
            delta_x = x_est(1) - sat_pos(n, 1);
            delta_y = x_est(2) - sat_pos(n, 2);
            delta_z = x_est(3) - sat_pos(n, 3);
            range = sqrt(delta_x^2 + delta_y^2 + delta_z^2);
            
            % Building H matrix
            H(n, 1) = delta_x / range;
            H(n, 2) = delta_y / range;
            H(n, 3) = delta_z / range;
            H(n, 4) = 1;
            
            % Difference between measured and predicted pseudorange which
            % is Delta Pseudorange
            pred_range = range + x_est(4);
            Delta_Pseudo(n) = pseudoranges(n) - pred_range;

        end
        
        % Update step
        DeltaX = (H'*H) \ (H'*Delta_Pseudo);

        % Updating position and clock estimate
        x_est = x_est + DeltaX(1:4)';
        
    end
    
    % Storing the final ECEF coordinates for the current epoch
    est_X(epoch_index) = x_est(1);
    est_Y(epoch_index) = x_est(2);
    est_Z(epoch_index) = x_est(3);

    % Converting estimated ECEF coordinates to ENU frame
    [est_east(epoch_index), est_north(epoch_index), est_up(epoch_index)] = ...
        ecef2enu(x_est(1), x_est(2), x_est(3), ref_lat, ref_lon, ref_alt, referenceEllipsoid('wgs84'));
    
    % Marking the current epoch as successfully processed
    valid_epochs(epoch_index) = true;
end

% RMSE Calculation
valid_indices = find(valid_epochs);
valid_times = GPS_sec(valid_indices);

% Matching with position file (BESTGPSPOS.mat)
[~, idx_calc, idx_ref] = intersect(valid_times, BGP_second);

% Extracting estimated ECEF positions for valid epochs
est_X_valid = est_X(valid_indices(idx_calc));
est_Y_valid = est_Y(valid_indices(idx_calc));
est_Z_valid = est_Z(valid_indices(idx_calc));

% Using the first valid reference point
origin_lat = BGP_Lat(idx_ref(1));
origin_lon = BGP_Long(idx_ref(1));
origin_alt = BGP_Alt(idx_ref(1));

% Converting estimated ECEF directly to local ENU
[calc_east, calc_north, calc_up] = ecef2enu(...
    est_X_valid, est_Y_valid, est_Z_valid, ...
    origin_lat, origin_lon, origin_alt, referenceEllipsoid('wgs84'));

% Converting reference LLA to ECEF, then to local ENU
ref_xyz = lla2ecef([BGP_Lat(idx_ref), BGP_Long(idx_ref), BGP_Alt(idx_ref)]);
[ref_east_all, ref_north_all, ref_up_all] = ecef2enu(...
    ref_xyz(:,1), ref_xyz(:,2), ref_xyz(:,3), ...
    origin_lat, origin_lon, origin_alt, referenceEllipsoid('wgs84'));

% Mapping to NEU
calc_n = calc_north(:); calc_e = calc_east(:); calc_u = calc_up(:);
ref_n  = ref_north_all(:); ref_e  = ref_east_all(:); ref_u  = ref_up_all(:);

% Error calculations
err_north = calc_n - ref_n;
err_east  = calc_e - ref_e;
err_up    = calc_u - ref_u;

horiz_err     = sqrt(err_east.^2 + err_north.^2);
vert_err      = abs(err_up);
three_d_err   = sqrt(err_east.^2 + err_north.^2 + err_up.^2);

horizontal_RMSE = sqrt(mean(horiz_err.^2));
vertical_RMSE   = sqrt(mean(vert_err.^2));
three_d_RMSE    = sqrt(mean(three_d_err.^2));

% Printing RMSE metrics
fprintf('Horizontal RMSE : %.4f meters\n', horizontal_RMSE);
fprintf('Vertical RMSE   : %.4f meters\n', vertical_RMSE);
fprintf('3D RMSE         : %.4f meters\n', three_d_RMSE);

% Plots
epoch_axis = 1:length(idx_calc);

% Position Estimation vs Ground Truth
figure('Name', 'Estimated Position vs Ground Truth (NEU)');
subplot(3,1,1);
plot(epoch_axis, calc_n, '--r', 'LineWidth', 1.5); hold on; grid on;
plot(epoch_axis, ref_n, '-b', 'LineWidth', 1.0);
xlabel('Epoch Number'); ylabel('North (m)'); legend('LS Estimation', 'Ground Truth', 'Location', 'Best');
title('North Position');

subplot(3,1,2);
plot(epoch_axis, calc_e, '--r', 'LineWidth', 1.5); hold on; grid on;
plot(epoch_axis, ref_e, '-b', 'LineWidth', 1.0);
xlabel('Epoch Number'); ylabel('East (m)'); legend('LS Estimation', 'Ground Truth', 'Location', 'Best');
title('East Position');

subplot(3,1,3);
plot(epoch_axis, calc_u, '--r', 'LineWidth', 1.5); hold on; grid on;
plot(epoch_axis, ref_u, '-b', 'LineWidth', 1.0);
xlabel('Epoch Number'); ylabel('Up / Height (m)'); legend('LS Estimation', 'Ground Truth', 'Location', 'Best');
title('Up Position');

% Position Errors Over Epoch Number
figure('Name', 'GNSS Position Errors vs Epoch Number');
subplot(3, 1, 1);
plot(epoch_axis, horiz_err, 'b-', 'LineWidth', 1.5);
ylabel('Horiz (m)');
title('Horizontal Position Error vs. Epoch Number');
grid on;

subplot(3, 1, 2);
plot(epoch_axis, vert_err, 'r-', 'LineWidth', 1.5);
ylabel('Vert (m)');
title('Vertical Position Error vs. Epoch Number');
grid on;

subplot(3, 1, 3);
plot(epoch_axis, three_d_err, 'g-', 'LineWidth', 1.5);
xlabel('Epoch Number');
ylabel('3D (m)');
title('3D Position Error vs. Epoch Number');
grid on;