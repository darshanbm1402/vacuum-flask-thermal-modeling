%% Step 2: 2D Axisymmetric Steady-State Thermal Simulation of Vacuum Flask
clear; clc; close all;

% 1. Geometry & Discretization (2D Axisymmetric: r in [0, R_out], z in [0, L])
R_in   = 0.045;   % Inner cavity radius [m] (4.5 cm)
R_foam = 0.058;   % Foam insulation outer radius [m] (5.8 cm)
R_out  = 0.060;   % Outer steel shell radius [m] (6.0 cm)
L      = 0.380;   % Total flask height [m] (38 cm)
H_cav  = 0.320;   % Inner coffee cavity height [m] (32 cm)
H_cork = 0.340;   % Cork starts at z = 0.32 m up to 0.38 m

Nr = 61;          % Radial grid nodes
Nz = 191;         % Axial grid nodes
r  = linspace(0, R_out, Nr);
z  = linspace(0, L, Nz);
dr = r(2) - r(1);
dz = z(2) - z(1);
[R, Z] = meshgrid(r, z); % Size: Nz x Nr

% 2. Boundary & Material Parameters
T_hot = 363.15;   % Hot coffee inner wall temperature [K] (90 degC)
T_amb = 293.15;   % Ambient air temperature [K] (20 degC)
k_nylon = 0.25;   % Nylon cork thermal conductivity [W/(m*K)]

% Identify Domains:
% 0 = Inner hot coffee cavity (fixed at T_hot)
% 1 = Steel shell
% 2 = Insulation foam
% 3 = Nylon cork stopper
domain = ones(Nz, Nr); % Default: Steel shell
for i = 1:Nz
    for j = 1:Nr
        rij = R(i,j);
        zij = Z(i,j);
        if (rij <= R_in) && (zij >= 0.015) && (zij <= H_cav)
            domain(i,j) = 0; % Hot coffee cavity
        elseif (rij <= R_in) && (zij > H_cav)
            domain(i,j) = 3; % Nylon cork stopper
        elseif (rij > R_in + 0.002) && (rij <= R_foam) && (zij >= 0.010) && (zij <= H_cork)
            domain(i,j) = 2; % Insulation foam layer
        end
    end
end

% 3. Initialize Temperature Field & Iterative Nonlinear Solver
T = ones(Nz, Nr) * T_amb;
T(domain == 0) = T_hot;

max_iter = 4000;
tol = 1e-6;
omega = 1.4; % Successive Over-Relaxation (SOR) factor

fprintf('Solving 2D axisymmetric nonlinear heat transfer...\n');
for iter = 1:max_iter
    T_old = T;
    
    % Update temperature-dependent thermal conductivity matrix k(T)
    K = zeros(Nz, Nr);
    K(domain == 1) = 71.12 + 0.115*T(domain==1) - 1.16e-4*T(domain==1).^2 + 4.25e-8*T(domain==1).^3;
    K(domain == 2) = k_foam(T(domain == 2));
    K(domain == 3) = k_nylon;
    K(domain == 0) = 100; % High effective value inside fixed-T cavity
    
    % Compute outer surface convective heat transfer coefficient h_nat
    h_side = h_nat(T(:, end), T_amb, L);
    
    for i = 1:Nz
        for j = 1:Nr
            if domain(i,j) == 0
                T(i,j) = T_hot;
                continue;
            end
            
            % Harmonic mean conductivities at cell faces
            if j > 1,  k_w = 2*K(i,j)*K(i,j-1)/(K(i,j)+K(i,j-1)); else, k_w = K(i,j); end
            if j < Nr, k_e = 2*K(i,j)*K(i,j+1)/(K(i,j)+K(i,j+1)); else, k_e = K(i,j); end
            if i > 1,  k_s = 2*K(i,j)*K(i-1,j)/(K(i,j)+K(i-1,j)); else, k_s = K(i,j); end
            if i < Nz, k_n = 2*K(i,j)*K(i+1,j)/(K(i,j)+K(i+1,j)); else, k_n = K(i,j); end
            
            % Radial coefficients (2D Axisymmetric)
            if j == 1
                % Symmetry axis (r = 0): dT/dr = 0 -> L'Hopital's rule gives 4*k/dr^2
                aw = 0;
                ae = 4 * k_e / dr^2;
            elseif j == Nr
                % Outer vertical wall (r = R_out): Convective cooling via h_nat
                r_w = r(j) - dr/2;
                aw = (r_w / r(j)) * k_w / dr^2;
                ae = 0;
            else
                r_w = r(j) - dr/2;
                r_e = r(j) + dr/2;
                aw = (r_w / r(j)) * k_w / dr^2;
                ae = (r_e / r(j)) * k_e / dr^2;
            end
            
            % Axial coefficients
            if i == 1,  as = 0; else, as = k_s / dz^2; end
            if i == Nz, an = 0; else, an = k_n / dz^2; end
            
            % Boundary source terms for outer convection
            rhs = 0;
            ap = aw + ae + as + an;
            
            if j == Nr
                h_loc = h_side(i);
                ap  = ap + (2 * h_loc / dr);
                rhs = rhs + (2 * h_loc / dr) * T_amb;
            end
            if i == Nz
                h_top = h_nat(T(i,j), T_amb, L);
                ap  = ap + (2 * h_top / dz);
                rhs = rhs + (2 * h_top / dz) * T_amb;
            end
            if i == 1
                h_bot = h_nat(T(i,j), T_amb, L);
                ap  = ap + (2 * h_bot / dz);
                rhs = rhs + (2 * h_bot / dz) * T_amb;
            end
            
            T_new = (aw*T(max(i,1),max(j-1,1)) + ae*T(max(i,1),min(j+1,Nr)) + ...
                     as*T(max(i-1,1),j) + an*T(min(i+1,Nz),j) + rhs) / ap;
            T(i,j) = (1 - omega)*T(i,j) + omega*T_new;
        end
    end
    
    err = max(abs(T(:) - T_old(:)));
    if err < tol
        fprintf('Converged in %d iterations (max residual = %.2e K)\n', iter, err);
        break;
    end
end

% 4. Plot Figure 4: 2D Axisymmetric Temperature Distribution
figure('Name', 'Figure 4: Temperature Distribution', 'Color', 'w');
contourf(R*100, Z*100, T, 25, 'LineColor', 'none');
colormap(jet);
cb = colorbar;
cb.Label.String = 'Temperature, T [K]';
axis equal tight;
xlabel('Radius, r [cm]');
ylabel('Height, z [cm]');
title('2D Axisymmetric Temperature Distribution in Vacuum Flask');
saveas(gcf, 'Figure4_Temperature_Distribution.png');

% 5. Plot Figure 5: Heat Transfer Coefficient Along Outer Vertical Surface
h_surface = h_nat(T(:, end), T_amb, L);
figure('Name', 'Figure 5: Surface Heat Transfer Coefficient', 'Color', 'w');
plot(z*100, h_surface, 'b-', 'LineWidth', 2);
grid on;
xlabel('Axial Height along Outer Surface, z [cm]');
ylabel('Heat Transfer Coefficient, h_{nat} [W/(m^2\cdotK)]');
title('Convective Heat Transfer Coefficient Along Outer Surface');
saveas(gcf, 'Figure5_Surface_h_nat.png');