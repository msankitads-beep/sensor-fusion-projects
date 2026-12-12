%{
 *
- SYSC 5702  - Sensor Fusion for Autonomous Systems
- Project 3  - Weighted Least-Squares Position Estimation
- Created by - Ankita Das
- Date       - 2026-11-08
- 
%}
% Weighted Least-Squares (WLS) Position Estimation vs. Standard Least-Squares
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

% Target epochs specified
target_epochs = [3077, 3057, 2174, 2236, 2205];
num_of_epochs = length(target_epochs);

% Initialization
est_X = zeros(1, num_of_epochs);
est_Y = zeros(1, num_of_epochs);
est_Z = zeros(1, num_of_epochs);
est_east = zeros(1, num_of_epochs);
est_north = zeros(1, num_of_epochs);
est_up = zeros(1, num_of_epochs);
valid_epochs = false(1, num_of_epochs);

fprintf('-------------------------------------------------------------------------------------------------\n');
fprintf('Epoch index     GPS time (GPS_sec)     LS horizontal error     WLS horizontal error     %% Improvement\n');
fprintf('-------------------------------------------------------------------------------------------------\n');

for target_counter = 1:num_of_epochs
    epoch_index = target_epochs(target_counter);
    current_gps_sec = GPS_sec(epoch_index);
    
    % Matching with reference position file (BESTGPSPOS.mat)
    index_pos = find(BGP_second == current_gps_sec, 1);
    if isempty(index_pos), continue; end
    ref_lat = BGP_Lat(index_pos);
    ref_lon = BGP_Long(index_pos);
    ref_alt = BGP_Alt(index_pos);
    
    % Extracting satellite PRNs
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
    
    % Standard Least-Squares
    DeltaX = [10, 10, 10, 10];
    % Initial guess (ECEF)
    x_est = [0, 0, 0, 0]; 
    iter = 0;
    
    while (sum(DeltaX.^2) > Threshold1 && iter < MaximumLstSqrIterations)
        iter = iter + 1;
        H = ones(n_SV, 4);
        Delta_Pseudo = zeros(n_SV, 1);
        
        for n = 1:n_SV
            delta_x = x_est(1) - sat_pos(n, 1);
            delta_y = x_est(2) - sat_pos(n, 2);
            delta_z = x_est(3) - sat_pos(n, 3);
            range = sqrt(delta_x^2 + delta_y^2 + delta_z^2);
            if range == 0, range = 1e-6; end
            
            H(n, 1) = delta_x / range;
            H(n, 2) = delta_y / range;
            H(n, 3) = delta_z / range;
            H(n, 4) = 1;
            
            pred_range = range + x_est(4);
            Delta_Pseudo(n) = pseudoranges(n) - pred_range;
        end
        
        DeltaX = (H'*H) \ (H'*Delta_Pseudo);
        x_est = x_est + DeltaX(1:4)';
    end
    x_est_ls = x_est;
    
    % Weighted Least-Squares
    x_est = [0, 0, 0, 0]; 
    DeltaX = [10, 10, 10, 10];
    iter = 0;
    pr_std_dev = ones(1, n_SV);
    
    while (sum(DeltaX.^2) > Threshold1 && iter < MaximumLstSqrIterations)
        iter = iter + 1;
        H = ones(n_SV, 4);
        Delta_Pseudo = zeros(n_SV, 1);
        weights = zeros(n_SV, 1);
        
        for n = 1:n_SV
            delta_x = x_est(1) - sat_pos(n, 1);
            delta_y = x_est(2) - sat_pos(n, 2);
            delta_z = x_est(3) - sat_pos(n, 3);
            range = sqrt(delta_x^2 + delta_y^2 + delta_z^2);
            
            H(n, 1) = delta_x / range;
            H(n, 2) = delta_y / range;
            H(n, 3) = delta_z / range;
            H(n, 4) = 1;
            
            pred_range = range + x_est(4);
            Delta_Pseudo(n) = pseudoranges(n) - pred_range;
            
            % Weighting factor calculation
            [vel_e, vel_n, vel_u] = ecef2enuv(sat_pos(n,1)-x_est(1), sat_pos(n,2)-x_est(2), sat_pos(n,3)-x_est(3), ref_lat, ref_lon);
            elevation_angle = asin(max(min(vel_u / range, 1), -1));
            elevation_factor = max(sin(elevation_angle)^2, 0.05);
            weights(n) = elevation_factor / (pr_std_dev(n)^2);
        end
        
        R_matrix = diag(1 ./ weights);
        weighted_H = H' / R_matrix;
        DeltaX = (weighted_H * H) \ (weighted_H * Delta_Pseudo);
        x_est = x_est + DeltaX(1:4)';
    end
    x_est_wls = x_est;
    
    % Storing coordinates
    est_X(target_counter) = x_est_wls(1);
    est_Y(target_counter) = x_est_wls(2);
    est_Z(target_counter) = x_est_wls(3);
    [est_east(target_counter), est_north(target_counter), est_up(target_counter)] = ...
        ecef2enu(x_est_wls(1), x_est_wls(2), x_est_wls(3), ref_lat, ref_lon, ref_alt, referenceEllipsoid('wgs84'));
    valid_epochs(target_counter) = true;
    
    % Calculating Horizontal Errors
    [east_ls, north_ls, ~] = ecef2enu(x_est_ls(1), x_est_ls(2), x_est_ls(3), ref_lat, ref_lon, ref_alt, referenceEllipsoid('wgs84'));
    ls_horizontal_error = sqrt(east_ls^2 + north_ls^2);
    
    [east_wls, north_wls, ~] = ecef2enu(x_est_wls(1), x_est_wls(2), x_est_wls(3), ref_lat, ref_lon, ref_alt, referenceEllipsoid('wgs84'));
    wls_horizontal_error = sqrt(east_wls^2 + north_wls^2);
    
    improvement_pct = ((ls_horizontal_error - wls_horizontal_error) / ls_horizontal_error) * 100;
    
    fprintf('%-15d   %-20d   %-21.4f   %-24.4f   %+.2f%%\n', ...
        epoch_index, current_gps_sec, ls_horizontal_error, wls_horizontal_error, improvement_pct);
end
fprintf('-----------------------------------------------------------------------------------------------------\n');