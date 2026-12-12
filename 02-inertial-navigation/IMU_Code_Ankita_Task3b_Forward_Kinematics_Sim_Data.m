%{
 *
 * SYSC 5702  - Sensor Fusion for Autonomous Systems
 * Project 2  - IMU - Forward Kinematics with Simulated IMU data
 * Created by - Ankita Das
 * Date       - 2026-10-25
 * 
%}

set(0,'DefaultFigureWindowStyle','docked');
clear;
close all;
fclose all;
clc;

% Loading Data
load ('ems_inverse_kinematics_results.mat');

% Earth constant parameters
a = 6378137;                                                            %Semi Major Axis of Earth (in meters)
b = 6356752.3142;                                                       %Semi Minor Axis of Earth (in meters)
e2 = 1-(b^2)/(a^2);                                                     %Used in calculating radii of curvature (RN & RM)
we = 2*pi/(24*60*60);                                                   %Earth rotation rate (in radian/seconds)

% Assigning ground truth values
ref_EP  = ems_data.east;
ref_NP  = ems_data.north;
ref_alt = ems_data.h;

ref_ve  = ems_data.vel_N(:, 1);
ref_vn  = ems_data.vel_N(:, 2);
ref_vu  = ems_data.vel_N(:, 3);

ref_roll    = ems_data.roll;
ref_pitch   = ems_data.pitch;
ref_heading = ems_data.heading;

% Constants and Settings
R2D = 180/pi;
D2R = pi/180;

% Initialization and Time Vector
num_of_samples = length(ems_data.time);
sampling_period_in_seconds = mean(diff(ems_data.time));
time_vector_sec = ems_data.time(1:num_of_samples);

% Initial Position
EP_value      = zeros(num_of_samples,1);
NP_value      = zeros(num_of_samples,1);
alt_value     = zeros(num_of_samples,1);

% Initial Velocities
ve_value      = zeros(num_of_samples,1);
vn_value      = zeros(num_of_samples,1);
vu_value      = zeros(num_of_samples,1);

% Initial Orientation (Pitch, Roll and Azimuth)
quaternion_vector   = zeros(num_of_samples,4);
Euler_Pitch_value   = zeros(num_of_samples,1);
Euler_Roll_value    = zeros(num_of_samples,1);
Euler_Heading_value = zeros(num_of_samples,1);

% Initial Geodetic Values - Latitude, Longitude and Altitude
lat_value = zeros(num_of_samples,1);
lon_value = zeros(num_of_samples,1);
lat_rad_value = zeros(num_of_samples,1);

% Gravity Value Initialization
g_value = zeros(num_of_samples,1);

% Initializing the state
Euler_Roll_value(1)     = ems_data.roll(1);
Euler_Pitch_value(1)    = ems_data.pitch(1);
Euler_Heading_value(1)  = ems_data.heading(1);

dcm = angle2dcm(Euler_Heading_value(1), Euler_Pitch_value(1), Euler_Roll_value(1), 'ZYX');
quaternion_vector(1,:) = dcm2quat(dcm);

lat_rad_value(1) = ems_data.lat(1); % In radians for calculation
lat_value(1)  = ems_data.lat(1)*R2D;
lon_value(1)  = ems_data.lon(1)*R2D;
alt_value(1)  = ems_data.h(1);

EP_value(1) = ems_data.east(1);
NP_value(1) = ems_data.north(1);
g_value(1) = 9.8;

ve_value(1) = ems_data.vel_N(1,1);
vn_value(1) = ems_data.vel_N(1,2);
vu_value(1) = ems_data.vel_N(1,3);

for index = 2:num_of_samples

    % Clean Accelerometer Data
    clean_raw_acc_x(index) = ems_data.accel_clean(index,1);
    clean_raw_acc_y(index) = ems_data.accel_clean(index,2);
    clean_raw_acc_z(index) = ems_data.accel_clean(index,3);

    % Clean Gyroscope Data
    clean_raw_gyro_x(index) = ems_data.gyro_clean(index,1);
    clean_raw_gyro_y(index) = ems_data.gyro_clean(index,2);
    clean_raw_gyro_z(index) = ems_data.gyro_clean(index,3);

    % Noisy Accelerometer Data
    noisy_raw_acc_x(index) = ems_data.accel_noisy(index,1);
    noisy_raw_acc_y(index) = ems_data.accel_noisy(index,2);
    noisy_raw_acc_z(index) = ems_data.accel_noisy(index,3);

    % Noisy Gyroscope Data
    noisy_raw_gyro_x(index) = ems_data.gyro_noisy(index,1);
    noisy_raw_gyro_y(index) = ems_data.gyro_noisy(index,2);
    noisy_raw_gyro_z(index) = ems_data.gyro_noisy(index,3);

    % Get Current Sensor Measurements
    % For clean dataset, the accelerometer and gyroscope biases and scale
    % factor errors are assumed as nominal (scale factor = 0.0, bias = 0)
    acc = [clean_raw_acc_x(index);clean_raw_acc_y(index);clean_raw_acc_z(index)];
    gyr = [clean_raw_gyro_x(index);clean_raw_gyro_y(index);clean_raw_gyro_z(index)];
    
    % Previous States from last step
    r_prev = [EP_value(index-1);NP_value(index-1);alt_value(index-1)];
    q_prev = quaternion_vector(index-1,:)';
    v_prev = [ve_value(index-1);vn_value(index-1);vu_value(index-1)];
    lat_prev = lat_rad_value(index-1);
    alt_prev = alt_value(index-1);

    sin_lat = sin(lat_prev);
    Rn = a / sqrt(1 - e2 * sin_lat^2); 
    Rm = (a * (1-e2)) / (1 - e2 * sin_lat^2)^1.5;

    C_NL  = [0 1 0;1 0 0;0 0 -1];                                          %DCM from L to N frame
    C_LN  = C_NL';                                                         %DCM from N to L frame

    % Earth Rate and Transport Rate
    vn = v_prev(2); ve = v_prev(1);
    w_n_ie = [0; we * cos(lat_prev); we * sin(lat_prev)];
    w_n_en = [-vn/(Rm + alt_prev); ve/(Rn + alt_prev); (-ve * tan(lat_prev))/(Rn + alt_prev)];
    w_l_il = C_LN*(w_n_en + w_n_ie);

    % Performing attitude quaternion mechanization
    aq = q_prev(1); bq = q_prev(2); cq = q_prev(3); dq = q_prev(4);
    
    att_quat_matrix  = [aq -bq -cq -dq;bq aq -dq cq;cq dq aq -bq;dq -cq bq aq];    

    gyro_quat_vector = [0;gyr];

    w_il_x = w_l_il(1); w_il_y = w_l_il(2); w_il_z = w_l_il(3);

    w_il_quat_matrix = [0           -w_il_x     -w_il_y     -w_il_z;...
        w_il_x         0        -w_il_z      w_il_y;...
        w_il_y       w_il_z        0        -w_il_x;...
        w_il_z      -w_il_y      w_il_x        0   ];

    quat_vector = [aq;bq;cq;dq];

    attitude_quat_dot = 0.5*att_quat_matrix*gyro_quat_vector - 0.5*w_il_quat_matrix*quat_vector;

    % Advancing quaternion
    q_curr = q_prev + attitude_quat_dot*sampling_period_in_seconds;

    % Normalizing the quaternion
    q_curr = q_curr./norm(q_curr);

    % Converting Updated Quaternion to Euler Angles
    [A, p, r] = quat2angle(q_curr', 'ZYX');
    
    % Resetting quaternion in case -180/180 boundaries crossed
    q_curr = angle2quat(A,p,r,'ZYX');
    q_curr = q_curr./norm(q_curr);

    % Calculating Gravity
    g_n = [0; 0; -9.8];

    % Advancing velocity
    C_BL = angle2dcm(A,p,r,'ZYX');
    C_LB = C_BL';
    
    % Compensating for Coriolis effect
    v_n_dot = C_NL * C_LB * acc + g_n - cross((w_n_en + 2*w_n_ie),v_prev);
    v_curr = v_prev + v_n_dot*sampling_period_in_seconds;

    % Advancing position
    pos_dot = v_prev - cross(w_n_en,r_prev);
    r_curr = r_prev + pos_dot*sampling_period_in_seconds;

    % Position Update
    EP_curr = r_curr(1);
    NP_curr = r_curr(2);
    alt_curr = r_curr(3);

    lat_curr = lat_prev + (v_curr(2) / (Rm + alt_prev)) * sampling_period_in_seconds;
    lon_curr = lon_value(index-1)*D2R + (v_curr(1) / ((Rn + alt_prev) * cos(lat_curr))) * sampling_period_in_seconds;


    % Saving all outputs for current index
    lat_rad_value(index) = lat_curr;
    lat_value(index) = lat_curr * R2D;
    lon_value(index) = lon_curr * R2D;
    EP_value(index) = EP_curr;
    NP_value(index) = NP_curr;
    alt_value(index) = alt_curr;
    ve_value(index) = v_curr(1);
    vn_value(index) = v_curr(2);
    vu_value(index) = v_curr(3);
    
    quaternion_vector(index,:) = q_curr';
    Euler_Heading_value(index) = A;
    Euler_Pitch_value(index) = p;
    Euler_Roll_value(index) = r;

end

% Plots

% PVA Output against Ground Truth Versus Time
figure('Name','PVA Comparison: Object VS Reference');

subplot(3,3,1);
plot(time_vector_sec, EP_value, 'b-', 'LineWidth', 1.2); hold on;
plot(time_vector_sec, ref_EP, 'r--', 'LineWidth', 1.2); grid on;
ylabel('East (in meters)');
legend('Object', 'Reference', 'Location','northwest');
title('East Position');

subplot(3,3,2);
plot(time_vector_sec, NP_value, 'b-', 'LineWidth', 1.2); hold on;
plot(time_vector_sec, ref_NP, 'r--', 'LineWidth', 1.2); grid on;
ylabel('North (in meters)');
title('North Position');

subplot(3,3,3);
plot(time_vector_sec, alt_value, 'b-', 'LineWidth', 1.2); hold on;
plot(time_vector_sec, ref_alt, 'r--', 'LineWidth', 1.2); grid on;
ylabel('Up Alt (in meters)');
title('Up Position');

subplot(3,3,4);
plot(time_vector_sec, ve_value, 'b-', 'LineWidth', 1.2); hold on;
plot(time_vector_sec, ref_ve, 'r--', 'LineWidth', 1.2); grid on;
ylabel('East Vel (in m/s)');
title('East Velocity');

subplot(3,3,5);
plot(time_vector_sec, vn_value, 'b-', 'LineWidth', 1.2); hold on;
plot(time_vector_sec, ref_vn, 'r--', 'LineWidth', 1.2); grid on;
ylabel('North Velocity (in m/s)');
title('North Velocity');

subplot(3,3,6);
plot(time_vector_sec, vu_value, 'b-', 'LineWidth', 1.2); hold on;
plot(time_vector_sec, ref_vu, 'r--', 'LineWidth', 1.2); grid on;
ylabel('Up Vel (in m/s)');
title('Up Velocity');

subplot(3,3,7);
plot(time_vector_sec, rad2deg(Euler_Roll_value), 'b-', 'LineWidth', 1.2); hold on;
plot(time_vector_sec, rad2deg(ref_roll), 'r--', 'LineWidth', 1.2); grid on;
xlabel('Time (in seconds)');
ylabel('Roll (in degrees)');
title('Roll');

subplot(3,3,8);
plot(time_vector_sec, rad2deg(Euler_Pitch_value), 'b-', 'LineWidth', 1.2); hold on;
plot(time_vector_sec, rad2deg(ref_pitch), 'r--', 'LineWidth', 1.2); grid on;
xlabel('Time (in seconds)');
ylabel('Pitch (in degrees)');
title('Pitch');

subplot(3,3,9);
plot(time_vector_sec, rad2deg(Euler_Heading_value), 'b-', 'LineWidth', 1.2); hold on;
plot(time_vector_sec, rad2deg(ref_heading), 'r--', 'LineWidth', 1.2); grid on;
xlabel('Time (in seconds)');
ylabel('Heading (in degrees)');
title('Heading');

% PVA Error Versus Time
figure('Name','PVA Error vs. Time');

subplot(3,3,1);
plot(time_vector_sec, EP_value - ref_EP, 'r-', 'LineWidth', 1.2); grid on;
ylabel('Error (in meters)');
title('East Position Error');

subplot(3,3,2);
plot(time_vector_sec, NP_value - ref_NP, 'r-', 'LineWidth', 1.2); grid on;
ylabel('Error (in meters)');
title('North Position Error');

subplot(3,3,3);
plot(time_vector_sec, alt_value - ref_alt, 'r-', 'LineWidth', 1.2); grid on;
ylabel('Error (in meters)');
title('Up Position Error');

subplot(3,3,4);
plot(time_vector_sec, ve_value - ref_ve, 'r-', 'LineWidth', 1.2); grid on;
ylabel('Error (in m/s)');
title('East Velocity Error');

subplot(3,3,5);
plot(time_vector_sec, vn_value - ref_vn, 'r-', 'LineWidth', 1.2); grid on;
ylabel('Error (in m/s)');
title('North Velocity Error');

subplot(3,3,6);
plot(time_vector_sec, vu_value - ref_vu, 'r-', 'LineWidth', 1.2); grid on;
ylabel('Error (in m/s)');
title('Up Velocity Error');

subplot(3,3,7);
plot(time_vector_sec, rad2deg(Euler_Roll_value) - rad2deg(ref_roll), 'r-', 'LineWidth', 1.2); grid on;
xlabel('Time (in seconds)');
ylabel('Error (in degrees)');
title('Roll Error');

subplot(3,3,8);
plot(time_vector_sec, rad2deg(Euler_Pitch_value) - rad2deg(ref_pitch), 'r-', 'LineWidth', 1.2); grid on;
xlabel('Time (in seconds)');
ylabel('Error (in degrees)');
title('Pitch Error');

subplot(3,3,9);
plot(time_vector_sec, rad2deg(Euler_Heading_value) - rad2deg(ref_heading), 'r-', 'LineWidth', 1.2); grid on;
xlabel('Time (in seconds)');
ylabel('Error (in degrees)');
title('Heading Error');