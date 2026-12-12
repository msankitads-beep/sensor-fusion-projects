%{
 *
- SYSC 5702  - Sensor Fusion for Autonomous Systems
- Project 2  - IMU - Task 3 (Part A: Inline Inverse Kinematics & Plotting)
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
load('ems_simulated_trajectory.mat'); 

% Storing the given clean reference IMU data
accel_clean = ems_data.accel_clean;
gyro_clean  = ems_data.gyro_clean;

% Constants and Settings
dt = ems_data.time(2) - ems_data.time(1);    
f = 1/dt;                                    
we = 2*pi/(24*60*60);                         
T = length(ems_data.time) - 1;               
D2R = pi/180;
R2D = 180/pi;

% Defining Earth Parameters

a = 6378137;                % Semi Major Axis of the Earth (in metres).
b = 6356752.3142;           % Semi Minor Axis of the Earth (in metres).
e2 = 1 - (b^2)/(a^2);       % used in calculating radii of curvature (RN & RM).

% Inverse Kinematics Calculation

% Extracting position and velocity
lat_col = ems_data.lat(1:T);
h_col   = ems_data.h(1:T);
ve_col  = ems_data.vel_N(1:T, 2);
vn_col  = ems_data.vel_N(1:T, 1);

% Calculating radii of curvature
Rn = a ./ sqrt(1 - e2 .* sin(lat_col) .* sin(lat_col));
Rm = (a .* (1 - e2)) ./ ((1 - e2 .* sin(lat_col) .* sin(lat_col)).^(1.5));

g = 9.8 * ones(1, T);

% Time derivative of velocity
vL_dot = diff([ems_data.vel_N(:,2)';...
               ems_data.vel_N(:,1)';...
               ems_data.vel_N(:,3)'], 1, 2) ./ dt;

vL_dot(1,:) = vL_dot(1,:);
vL_dot(2,:) = vL_dot(2,:);
vL_dot(3,:) = -vL_dot(3,:) - g;

% Calculating Earth Rate and Transport Rate
wL_IE = [we .* cos(lat_col), zeros(T, 1), -we .* sin(lat_col)]';

wL_EL = [ ...
    vn_col ./ (Rn + h_col), ...
    -ve_col ./ (Rm + h_col), ...
    (-tan(lat_col) .* vn_col) ./ (Rn + h_col) ...
]';

% Coriolis effect
vL_dot = vL_dot + cross((wL_EL + 2 .* wL_IE), [ems_data.vel_N(1:T,2)'; ems_data.vel_N(1:T,1)'; ems_data.vel_N(1:T,3)']);    

aB = zeros(3, T);       

% Direction Cosine Matrix (DCM)
CL_B = zeros(3, 3, T+1);                                

for i = 1:T
    % Converting Euler angles to DCM 
    C_BL_value = angle2dcm(ems_data.heading(i), ems_data.pitch(i), ems_data.roll(i), 'ZYX');
    CL_B(:,:,i) = C_BL_value';

    % Transforming acceleration to body frame
    aB(:,i) = C_BL_value * vL_dot(:,i);
end

S = zeros(3, 3, T);
wB_LB = zeros(3, T);
wB = zeros(3, T);                                      

for i = 1:T
    % Skew matrix
    S(:,:,i) = (CL_B(:,:,i)' * CL_B(:,:,i+1)) - eye(3,3);
    wB_LB(:,i) = [S(3,2,i); S(1,3,i); S(2,1,i)] ./ dt;
    % Calculating angular velocity by gyroscope
    wB(:,i) = wB_LB(:,i) + (CL_B(:,:,i)' * (wL_EL(:,i) + wL_IE(:,i)));  
end

% Applying Smoothing
ems_data.gyro_clean = sgolayfilt(wB', 10, 45);
ems_data.gyro_clean = [ems_data.gyro_clean; ems_data.gyro_clean(end,:)];
ems_data.accel_clean = sgolayfilt(aB', 10, 45);
ems_data.accel_clean = [ems_data.accel_clean; ems_data.accel_clean(end,:)];



% Plotting Generated Simulated Raw IMU vs. Given Clean IMU Data
t = ems_data.time;
figure('Name', 'Task 3 Part A: Generated Simulated IMU vs Given Clean IMU');

% Accelerometer X
subplot(3, 2, 1);
plot(t, ems_data.accel_clean(:,1), 'r-', 'LineWidth', 1.2); hold on;
plot(t, accel_clean(:,1), 'r--', 'LineWidth', 1.0);
title('Accel X');
xlabel('Time (s)'); ylabel('m/s^2');
legend('Gen X', 'Clean X', 'Location', 'best');
grid on;

% Gyroscope Roll Rate
subplot(3, 2, 2);
plot(t, rad2deg(ems_data.gyro_clean(:,1)), 'r-', 'LineWidth', 1.2); hold on;
plot(t, rad2deg(gyro_clean(:,1)), 'r--', 'LineWidth', 1.0);
title('Roll Rate');
xlabel('Time (s)'); ylabel('deg/s');
legend('Gen Roll', 'Clean Roll', 'Location', 'best');
grid on;

% Accelerometer Y
subplot(3, 2, 3);
plot(t, ems_data.accel_clean(:,2), 'g-', 'LineWidth', 1.2); hold on;
plot(t, accel_clean(:,2), 'g--', 'LineWidth', 1.0);
title('Accel Y');
xlabel('Time (s)'); ylabel('m/s^2');
legend('Gen Y', 'Clean Y', 'Location', 'best');
grid on;

% Gyroscope Pitch Rate
subplot(3, 2, 4);
plot(t, rad2deg(ems_data.gyro_clean(:,2)), 'g-', 'LineWidth', 1.2); hold on;
plot(t, rad2deg(gyro_clean(:,2)), 'g--', 'LineWidth', 1.0);
title('Pitch Rate');
xlabel('Time (s)'); ylabel('deg/s');
legend('Gen Pitch', 'Clean Pitch', 'Location', 'best');
grid on;

% Accelerometer Z
subplot(3, 2, 5);
plot(t, ems_data.accel_clean(:,3), 'b-', 'LineWidth', 1.2); hold on;
plot(t, accel_clean(:,3), 'b--', 'LineWidth', 1.0);
title('Accel Z');
xlabel('Time (s)'); ylabel('m/s^2');
legend('Gen Z', 'Clean Z', 'Location', 'best');
grid on;

% Gyroscope Heading Rate
subplot(3, 2, 6);
plot(t, rad2deg(ems_data.gyro_clean(:,3)), 'b-', 'LineWidth', 1.2); hold on;
plot(t, rad2deg(gyro_clean(:,3)), 'b--', 'LineWidth', 1.0);
title('Heading Rate');
xlabel('Time (s)'); ylabel('deg/s');
legend('Gen Heading', 'Clean Heading', 'Location', 'best');
grid on;

% Saving output data to ems_inverse_kinematics_results.mat
save('ems_inverse_kinematics_results.mat', 'ems_data', 'accel_clean', 'gyro_clean');