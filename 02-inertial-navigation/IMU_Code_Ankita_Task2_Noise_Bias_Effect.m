%{
 *
- SYSC 5702  - Sensor Fusion for Autonomous Systems
- Project 2  - IMU - Demo (Task 2: Sensor Grades & their RMSE)
- Created by - Ankita Das
- Date       - 2026-10-25
- 
%}

set(0,'DefaultFigureWindowStyle','docked');
clear;
close all;
fclose all;
clc;

% Loading Data
load ('ems_simulated_trajectory.mat');

% Fixing the random seed
rng(111);

% Defining Earth constant parameters
a = 6378137;                                                            % Semi Major Axis of Earth (in meters)
b = 6356752.3142;                                                       % Semi Minor Axis of Earth (in meters)
e2 = 1-(b^2)/(a^2);                                                     % Used in calculating radii of curvature (RN & RM)
we = 2*pi/(24*60*60);                                                   % Earth rotation rate (in radian/seconds)

% Assigning ground truth values
ref_EP      = ems_data.east;
ref_NP      = ems_data.north;
ref_alt     = ems_data.h;
ref_ve      = ems_data.vel_N(:, 1);
ref_vn      = ems_data.vel_N(:, 2);
ref_vu      = ems_data.vel_N(:, 3);
ref_roll    = ems_data.roll;
ref_pitch   = ems_data.pitch;
ref_heading = ems_data.heading;

% Constants
R2D = 180/pi;
D2R = pi/180;

% Initialization and Time Vector
num_of_samples = length(ems_data.time);
sampling_period_in_seconds = mean(diff(ems_data.time));
time_vector_sec = ems_data.time(1:num_of_samples);

% Defining IMU Grades: [Gyro Noise (rad), Accel Noise (m/s^2), Gyro Bias (rad), Accel Bias (m/s^2)]
imu_grade_matrix = [ 
    0.0500 * D2R, 0.0113, 0.5000 * D2R, 0.1962; % Smartphone (Consumer Grade)
    0.0707 * D2R, 0.0064, 0.0200 * D2R, 0.0100; % Automotive (Industrial Grade)
    0.0014 * D2R, 0.0035, 0.00003 * D2R, 0.0005  % Mission Critical (Navigation/Tactical Grade)
];

imu_grade_names = {'Smartphone', 'Automotive', 'Mission Critical'};

% Storing Summary Results [RMSE 2D Pos, RMSE Altitude, RMSE Roll, RMSE Pitch, RMSE Heading]
rmse_results = zeros(size(imu_grade_matrix, 1), 5);


for grade = 1:size(imu_grade_matrix, 1)

    % Extracting parameters for current grade
    noise_gyro  = imu_grade_matrix(grade, 1);
    noise_accel = imu_grade_matrix(grade, 2);
    bias_gyro   = imu_grade_matrix(grade, 3);
    bias_accel  = imu_grade_matrix(grade, 4);
    
    % Storing noisy measurements in new fields in ems_data
    gyro_noisy_grade{grade}  = ems_data.gyro_clean  + bias_gyro  + (randn(num_of_samples, 3) * noise_gyro);
    accel_noisy_grade{grade} = ems_data.accel_clean + bias_accel + (randn(num_of_samples, 3) * noise_accel);

    % Initial Position
    EP_value            = zeros(num_of_samples, 1);
    NP_value            = zeros(num_of_samples, 1);
    alt_value           = zeros(num_of_samples, 1);

    % Initial Velocity
    ve_value            = zeros(num_of_samples, 1);
    vn_value            = zeros(num_of_samples, 1);
    vu_value            = zeros(num_of_samples, 1);

    % Initial Orientation (Pitch, Roll and Azimuth)
    quaternion_vector   = zeros(num_of_samples, 4);
    Euler_Pitch_value   = zeros(num_of_samples, 1);
    Euler_Roll_value    = zeros(num_of_samples, 1);
    Euler_Heading_value = zeros(num_of_samples, 1);

    % Initial Geodetic Values - Latitude, Longitude and Altitude
    lat_value           = zeros(num_of_samples, 1);
    lon_value           = zeros(num_of_samples, 1);
    lat_rad_value       = zeros(num_of_samples, 1);

    % Gravity Value Initialization
    g_value             = zeros(num_of_samples, 1);

    % State Initialization
    Euler_Roll_value(1)     = ems_data.roll(1);
    Euler_Pitch_value(1)    = ems_data.pitch(1);
    Euler_Heading_value(1)  = ems_data.heading(1);
    
    dcm = angle2dcm(Euler_Heading_value(1), Euler_Pitch_value(1), Euler_Roll_value(1), 'ZYX');
    quaternion_vector(1,:) = dcm2quat(dcm);
    
    lat_rad_value(1) = ems_data.lat(1); 
    lat_value(1)     = ems_data.lat(1) * R2D;
    lon_value(1)     = ems_data.lon(1) * R2D;
    alt_value(1)     = ems_data.h(1);
    
    EP_value(1)      = ems_data.east(1);
    NP_value(1)      = ems_data.north(1);
    g_value(1)       = 9.8;
    
    ve_value(1)      = ems_data.vel_N(1,1);
    vn_value(1)      = ems_data.vel_N(1,2);
    vu_value(1)      = ems_data.vel_N(1,3);

    %Defining scale factors
    gyr_sf_error = 0.0;
    acc_sf_error = 0.0;

    for index = 2:num_of_samples
        % Reading current grade's noisy sensor data from struct
        acc = accel_noisy_grade{grade}(index, :)';
        gyr = gyro_noisy_grade{grade}(index, :)';
        
        % Previous States from last step
        r_prev   = [EP_value(index-1); NP_value(index-1); alt_value(index-1)];
        q_prev   = quaternion_vector(index-1,:)';
        v_prev   = [ve_value(index-1); vn_value(index-1); vu_value(index-1)];
        lat_prev = lat_rad_value(index-1);
        alt_prev = alt_value(index-1);
        
        sin_lat = sin(lat_prev);
        Rn = a / sqrt(1 - e2 * sin_lat^2); 
        Rm = (a * (1-e2)) / (1 - e2 * sin_lat^2)^1.5;
        
        C_NL = [0 1 0; 1 0 0; 0 0 -1];                                         % DCM from L to N frame
        C_LN = C_NL';                                                          % DCM from N to L frame
        
        % Earth Rate and Transport Rate
        vn = v_prev(2); ve = v_prev(1);
        w_n_ie = [0; we * cos(lat_prev); we * sin(lat_prev)];
        w_n_en = [-vn / (Rm + alt_prev); ve / (Rn + alt_prev); (-ve * tan(lat_prev)) / (Rn + alt_prev)];
        w_l_il = C_LN * (w_n_en + w_n_ie);
        
        % Performing attitude quaternion mechanization
        aq = q_prev(1); bq = q_prev(2); cq = q_prev(3); dq = q_prev(4);
        
        att_quat_matrix  = [aq -bq -cq -dq; bq aq -dq cq; cq dq aq -bq; dq -cq bq aq];  

        gyro_quat_vector = [0; gyr];

        w_il_x = w_l_il(1); w_il_y = w_l_il(2); w_il_z = w_l_il(3);

        w_il_quat_matrix = [0, -w_il_x, -w_il_y, -w_il_z;...
                            w_il_x, 0, -w_il_z, w_il_y;...
                            w_il_y, w_il_z, 0, -w_il_x;...
                            w_il_z, -w_il_y, w_il_x, 0];
                        
        quat_vector = [aq; bq; cq; dq];
        
        attitude_quat_dot = 0.5 * att_quat_matrix * gyro_quat_vector - 0.5 * w_il_quat_matrix * quat_vector;
        
        % Advancing quaternion
        q_curr = q_prev + attitude_quat_dot * sampling_period_in_seconds;

        % Normalizing the quaternion
        q_curr = q_curr ./ norm(q_curr);
        
        % Calculating Euler angles from Quaternion
        [A, p, r] = quat2angle(q_curr', 'ZYX');
        
        % Resetting quaternion in case -180/180 boundaries crossed
        q_curr = angle2quat(A, p, r, 'ZYX')';
        q_curr = q_curr ./ norm(q_curr);
        
        % Calculating Gravity
        g_n = [0; 0; -9.8];
        
        % Advancing velocity
        C_BL = angle2dcm(A, p, r, 'ZYX');
        C_LB = C_BL';
        
        % Compensating for Coriolis effect
        v_n_dot = C_NL * C_LB * acc + g_n - cross((w_n_en + 2 * w_n_ie), v_prev);
        v_curr = v_prev + v_n_dot * sampling_period_in_seconds;
        
        % Advancing position
        pos_dot = v_prev - cross(w_n_en, r_prev);
        r_curr = r_prev + pos_dot * sampling_period_in_seconds;
        
        % Position Updates
        EP_curr = r_curr(1);
        NP_curr = r_curr(2);
        alt_curr = r_curr(3);
        lat_curr = lat_prev + (v_curr(2) / (Rm + alt_prev)) * sampling_period_in_seconds;
        lon_curr = lon_value(index-1) * D2R + (v_curr(1) / ((Rn + alt_prev) * cos(lat_curr))) * sampling_period_in_seconds;
        
        % Saving all outputs for current index
        lat_rad_value(index)  = lat_curr;
        lat_value(index)      = lat_curr * R2D;
        lon_value(index)      = lon_curr * R2D;
        EP_value(index)       = EP_curr;
        NP_value(index)       = NP_curr;
        alt_value(index)      = alt_curr;
        ve_value(index)       = v_curr(1);
        vn_value(index)       = v_curr(2);
        vu_value(index)       = v_curr(3);
        
        quaternion_vector(index,:) = q_curr';
        Euler_Heading_value(index) = A;
        Euler_Pitch_value(index)   = p;
        Euler_Roll_value(index)    = r;
    end

    % Calculating Errors and RMSE for current grade
    east_error    = EP_value - ref_EP;
    north_error   = NP_value - ref_NP;
    up_error      = alt_value - ref_alt;
    
    roll_error    = (Euler_Roll_value - ref_roll) * R2D;
    pitch_error   = (Euler_Pitch_value - ref_pitch) * R2D;
    heading_error = (Euler_Heading_value - ref_heading) * R2D;
    
    pos_2d_error  = sqrt(east_error.^2 + north_error.^2);
    
    rmse_pos_2d   = sqrt(mean(pos_2d_error.^2));
    rmse_alt      = sqrt(mean(up_error.^2));
    rmse_roll     = sqrt(mean(roll_error.^2));
    rmse_pitch    = sqrt(mean(pitch_error.^2));
    rmse_heading  = sqrt(mean(heading_error.^2));
    
    rmse_results(grade,:) = [rmse_pos_2d, rmse_alt, rmse_roll, rmse_pitch, rmse_heading];
    
end

% Printing RMSE of IMU Grades
fprintf('=================================================================================================\n');
fprintf('                               SUMMARY OF RMSE OF DIFFERENT GRADES                               \n');
fprintf('=================================================================================================\n');
fprintf('IMU Grade            |   2D Pos (m) |      Alt (m) |   Roll (deg) |  Pitch (deg) | Azimuth (deg)\n');
fprintf('-------------------------------------------------------------------------------------------------\n');

for i = 1:length(imu_grade_names)
    fprintf('%-20s | %12.4f | %12.4f | %12.4f | %12.4f | %13.4f\n', ...
        imu_grade_names{i}, ...
        rmse_results(i, 1), ... % 2D Position Error
        rmse_results(i, 2), ... % Vertical Position Error (Alt)
        rmse_results(i, 3), ... % Roll Error
        rmse_results(i, 4), ... % Pitch Error
        rmse_results(i, 5));    % Azimuth Error
end

fprintf('=================================================================================================\n');