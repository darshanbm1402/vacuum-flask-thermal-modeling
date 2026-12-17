%% Step 1: Verify MATLAB Functions & Plot Material/Convection Curves
clear; clc; close all;

% Parameters from COMSOL Documentation
T_amb = 293.15;          % Ambient air temperature [K] (20 degC)
T_hot = 363.15;          % Hot coffee temperature [K] (90 degC)
L     = 0.38;            % Flask wall height [m] (38 cm)

% Temperature range for evaluation (293.2 K to 400 K)
T_range = linspace(293.2, 400, 200);

% 1. Evaluate Foam Thermal Conductivity & Derivative
kf_vals  = k_foam(T_range);
dkf_vals = k_foam_dT(T_range);

% 2. Evaluate Steel Thermal Conductivity (from Model Definition)
ks_vals  = 71.12 + 0.115*T_range - 1.16e-4*T_range.^2 + 4.25e-8*T_range.^3;

% 3. Evaluate Natural Convection Coefficient & Derivative
h_vals   = h_nat(T_range, T_amb, L);
dh_vals  = h_nat_dT(T_range, T_amb, L);

% Print sample verification values in Command Window
fprintf('--- Verification at T = 350 K ---\n');
fprintf('k_foam(350)     = %.6f W/(m*K)\n', k_foam(350));
fprintf('k_foam_dT(350)  = %.6e W/(m*K^2)\n', k_foam_dT(350));
fprintf('h_nat(350)      = %.4f W/(m^2*K)\n', h_nat(350, T_amb, L));
fprintf('h_nat_dT(350)   = %.6f W/(m^2*K^2)\n', h_nat_dT(350, T_amb, L));

% Plot Figure 2: Foam Thermal Conductivity vs Temperature
figure('Name', 'Figure 2: Foam Thermal Conductivity', 'Color', 'w');
plot(T_range, kf_vals, 'b-', 'LineWidth', 2);
grid on;
xlabel('Temperature, T [K]');
ylabel('Thermal Conductivity, k_{foam} [W/(m\cdotK)]');
title('Thermal Conductivity of Insulating Foam vs. Temperature');
saveas(gcf, 'Figure2_k_foam.png');

% Plot Figure 3: Natural Convection Heat Transfer Coefficient vs Surface Temp
figure('Name', 'Figure 3: Natural Convection h', 'Color', 'w');
plot(T_range, h_vals, 'r-', 'LineWidth', 2);
grid on;
xlabel('Surface Temperature, T_{surface} [K]');
ylabel('Heat Transfer Coefficient, h [W/(m^2\cdotK)]');
title('Natural Convection Heat Transfer Coefficient (T_{amb} = 293.15 K, L = 0.38 m)');
saveas(gcf, 'Figure3_h_nat.png');