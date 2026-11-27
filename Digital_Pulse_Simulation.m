% Digital Pulse Down Lossy Transmission Line Simulation
% -----------------------------------------------------
% This script simulates the behavior of a digital pulse as it
% moves down a lossy transmission line.
%
% Features:
%      - Original Pulse vs. Fourier Reconstruction
%      - Characteristic Impedance vs. Frequency
%      - Conductor, Dielectric and Total Attenuation vs. Frequency
%      - Phase Constant Calculation
%      - Voltage Propagation at Multiple Distances
%      - Lossy and Lossless Propagation Comparison
%      - Three-Bit Eye Diagram at 10 cm
%      - Maximum Eye Opening and Optimal Sampling Time
%
% Author: Josiah Germain


% Housekeeping
% --------------------------
close all; clear; clc;


% Defining Parameters
% --------------------------

% Physical Parameters
A = 1;                       % Pulse amplitude [V]
t_0 = 100e-12;               % Pulse duration [s]
f_pulse = 1/t_0;             % Characteristic frequency [Hz]

% Microstrip Line Parameters
e_r = 2.2;                   % Relative permittivity
tan_d = 0.0009;              % Loss tangent
h = 1.575e-3;                % Height of substrate [m]
w = 4.86e-3;                 % Width of trace [m]
tk = 0.0175e-3;              % Thickness of trace [m]
sigma = 3e7;                 % Conductivity of trace [S/m]

% Positions on Line [m]
z_values = [0.01 0.05 0.10 0.20 0.40];

% Frequency Parameters
N_samples = 10001;           % Number of frequency samples
BW_mult = 10;                % Bandwidth multiplier

f_max = BW_mult*f_pulse;     % Maximum frequency [Hz]
f = linspace(-f_max, f_max, N_samples);

df = f(2) - f(1);            % Frequency resolution [Hz]
f_pos = linspace(0, f_max, N_samples);

% Time Parameters
samples_per_period = 10;     % Samples per highest-frequency period

t_d = 1/(samples_per_period*f_max);   % Time step [s]
t = -3*t_0:t_d:3*t_0;                 % Original time vector [s]

% Propagation Plot Parameters
time_scale = 1.6;            % Plot width relative to pulse arrival
min_window = 6*t_0;          % Minimum plotting window [s]

% Plot Controls
plot_verification = true;


% Original Pulse Construction
% --------------------------
v_original = A * ((t >= 0) & (t <= t_0));


% Fourier Transform of Pulse
% --------------------------
V_f = A .* t_0 .* sinc(f .* t_0) .* exp(-1j .* pi .* f .* t_0);


% Calculate Inverse Transform
% --------------------------
v_out = zeros(size(t));

for n = 1:length(t)

    % Evaluate inverse Fourier integrand
    integrand = V_f .* exp(1j * 2*pi .* f .* t(n));

    % Integrate over frequency
    v_out(n) = trapz(f, integrand);

end


% Plotting Original vs Reconstructed Pulse
% -----------------------------------------------------

if plot_verification

    figure('Color', 'w');

    % Original pulse
    plot(t*1e12, v_original, 'k--', 'LineWidth', 1.5);
    hold on;

    % Reconstructed pulse
    plot(t*1e12, real(v_out), 'b', 'LineWidth', 1.5);

    % Labels
    xlabel('Time (ps)');
    ylabel('Voltage (V)');

    % Title
    title('Original vs. Reconstructed Rectangular Pulse');

    % Numerical parameters
    subtitle(sprintf( ...
        'Bandwidth: +/- %.0f GHz | df = %.1f MHz | dt = %.2f ps', ...
        f_max/1e9, df/1e6, t_d*1e12));

    % Formatting
    legend('Original Pulse', 'Fourier Reconstruction', ...
        'Location', 'northeast');

    grid on;
    box on;

end


% Calculate Characteristic Impedance as Function of Frequency
% -----------------------------------------------------

% Effective conductor width
w_eff = w + (tk/pi)*(1 + log(2*h/tk));

% Effective relative permittivity at zero frequency
e_eff_0 = ((e_r+1)/2) + ...
    ((e_r-1)/2)*(1/sqrt(1 + 12*(h/w))) - ...
    ((e_r-1)/4.6)*((tk/h)/sqrt(w/h));

% Frequency-dependent parameter F
F_f = 4 .* (h .* f_pos ./ 3e8) .* sqrt(e_r-1) .* ...
    (0.5 + (1 + 0.868*log(1 + w/h))^2);

% Frequency-dependent effective relative permittivity
e_eff_f = (sqrt(e_eff_0) + ...
    (sqrt(e_r) - sqrt(e_eff_0)) .* ...
    (F_f.^1.5 ./ (F_f.^1.5 + 4))).^2;

% Characteristic impedance at zero frequency
Z0_0 = (120*pi) / ...
    (sqrt(e_eff_0) * ...
    ((w_eff/h) + 1.393 + ...
    0.667*log((w_eff/h) + 1.444)));

% Frequency-dependent characteristic impedance
Z0_f = Z0_0 .* ...
    ((e_eff_f - 1) ./ (e_eff_0 - 1)) .* ...
    sqrt(e_eff_0 ./ e_eff_f);


% Plotting Characteristic Impedance vs. Frequency
% -----------------------------------------------------

% Verification at 0.01 GHz
f_check = 0.01e9;
Z0_check = interp1(f_pos, Z0_f, f_check);

% Percentage change in impedance
Z0_change = ((Z0_f(end) - Z0_check)/Z0_check)*100;

% Create figure
figure('Color', 'w');

% Plot characteristic impedance
plot(f_pos/1e9, Z0_f, 'b', 'LineWidth', 1.5);

% Labels
xlabel('Frequency (GHz)');
ylabel('Characteristic Impedance (\Omega)');

% Title
title('Characteristic Impedance vs. Frequency');

% Numerical results
subtitle(sprintf( ...
    'Z_0(0.01 GHz) = %.2f Ohms | Z_0(%.0f GHz) = %.2f Ohms | Change = %.2f%%', ...
    Z0_check, f_max/1e9, Z0_f(end), Z0_change));

% Formatting
grid on;
box on;
xlim([0, f_max/1e9]);


% Calculate Conductor, Dielectric and Total Attenuation
% -----------------------------------------------------

% Dielectric Attenuation
q = sqrt(e_r ./ e_eff_f) .* ((e_eff_f-1) ./ (e_r-1));

a_d = q .* (2*pi*f_pos/3e8) .* sqrt(e_r) .* (tan_d/2);


% Skin Depth for Conductor Loss
% -----------------------------------------------------
mu_0 = 4*pi*1e-7;                        % Permeability of free space [H/m]
omega = 2*pi*f_pos;                      % Angular frequency [rad/s]

delta = sqrt(2 ./ (omega .* mu_0 .* sigma)); % Skin depth [m]
R_s = 1 ./ (sigma .* delta);                 % Surface resistance [Ohms]


% Conductor Attenuation [Np/m] (for all w/h cases)
% -----------------------------------------------------
ratio = w/h;

if ratio <= (1/(2*pi))

    a_c = (R_s ./ (h .* Z0_f)) .* (1/(2*pi)) .* ...
        (1 - (w_eff/(4*h))^2) .* ...
        (1 + h/w_eff + (h/(pi*w)) * ...
        (log(4*pi*w/tk) + tk/w));

elseif (ratio > (1/(2*pi))) && (ratio < 2)

    a_c = (R_s ./ (h .* Z0_f)) .* (1/(2*pi)) .* ...
        (1 - (w_eff/(4*h))^2) .* ...
        (1 + h/w_eff + (h/(pi*w_eff)) * ...
        (log(2*h/tk) - tk/h));

else

    a_c = (R_s ./ (h .* Z0_f)) .* ...
        (w_eff/h + (2/pi)*log( ...
        (w_eff/(2*h) + 0.94)*2*pi*exp(1))) .* ...
        (w_eff/h + (w_eff/(pi*h))/ ...
        (w_eff/(2*h) + 0.94))^(-2) .* ...
        (1 + h/w_eff + (h/(pi*w_eff)) * ...
        (log(2*h/tk) - tk/h));

end

% Total Attenuation
a_tot = a_d + a_c;        % Total attenuation [Np/m]


% Plotting Conductor, Dielectric, and Total Attenuation
% -----------------------------------------------------

figure('Color', 'w');

% Plot attenuation components
plot(f_pos/1e9, a_c, 'b', 'LineWidth', 1.5);
hold on;

plot(f_pos/1e9, a_d, 'r--', 'LineWidth', 1.5);
plot(f_pos/1e9, a_tot, 'k', 'LineWidth', 1.8);

% Labels
xlabel('Frequency (GHz)');
ylabel('Attenuation (Np/m)');

% Title
title('Microstrip Transmission Line Attenuation vs. Frequency');

% Attenuation values at maximum frequency
subtitle(sprintf( ...
    'At %.0f GHz: Conductor = %.2f | Dielectric = %.2f | Total = %.2f Np/m', ...
    f_pos(end)/1e9, a_c(end), a_d(end), a_tot(end)));

% Formatting
legend('Conductor Loss', 'Dielectric Loss', 'Total Attenuation', ...
    'Location', 'northwest');

grid on;
box on;
xlim([0, f_pos(end)/1e9]);


% Calculating Phase Constant
% -----------------------------------------------------
Beta = (2*pi*f_pos/3e8) .* sqrt(e_eff_f);


% Calculating Transmission Line Propagation Constant
% -----------------------------------------------------

% Extend attenuation and phase constant to negative frequencies
a_full = interp1(f_pos, a_tot, abs(f));           % Attenuation [Np/m]
B_full = sign(f) .* interp1(f_pos, Beta, abs(f));  % Phase constant [rad/m]

% Complex propagation constants
gamma_lossy = a_full + 1j .* B_full;
gamma_lossless = 1j .* B_full;


% Calculating Voltage at Multiple Distances
% -----------------------------------------------------

% Number of observation distances
N_distances = length(z_values);

% Store results for each distance
t_line_values = cell(1, N_distances);
v_lossy = cell(1, N_distances);
v_lossless = cell(1, N_distances);

% Propagation delays
t_prop_values = zeros(1, N_distances);

for k = 1:N_distances

    % Observation distance
    z = z_values(k);

    % Nominal propagation delay
    t_prop = z*sqrt(e_eff_0)/3e8;
    t_prop_values(k) = t_prop;

    % Time window based on propagation distance
    t_end = max(min_window, time_scale*(t_prop + t_0));

    % Physical time vector
    t_line = 0:t_d:t_end;

    % Store time vector
    t_line_values{k} = t_line;

    % Transmission line transfer functions
    H_lossy = exp(-gamma_lossy .* z);
    H_lossless = exp(-gamma_lossless .* z);

    % Output voltage spectra
    V_lossy_f = V_f .* H_lossy;
    V_lossless_f = V_f .* H_lossless;

    % Allocate output vectors
    v_temp_lossy = zeros(size(t_line));
    v_temp_lossless = zeros(size(t_line));

    % Calculate inverse Fourier transforms
    for n = 1:length(t_line)

        % Evaluate integrand
        phase = exp(1j*2*pi*f*t_line(n));

        % Lossy propagation
        v_temp_lossy(n) = trapz(f, V_lossy_f .* phase);

        % Lossless propagation
        v_temp_lossless(n) = trapz(f, V_lossless_f .* phase);

    end

    % Store calculated waveforms
    v_lossy{k} = real(v_temp_lossy);
    v_lossless{k} = real(v_temp_lossless);

end


% Determine Common Voltage Scale
% -----------------------------------------------------

% Collect all waveform values
v_all = [];

for k = 1:N_distances

    v_all = [v_all, v_lossy{k}, v_lossless{k}];

end

% Calculate common limits
v_min = min([min(v_all), 0]);
v_max = max([max(v_all), A]);

% Add margin
v_margin = 0.1*(v_max - v_min);

y_limits = [v_min-v_margin, v_max+v_margin];


% Plotting Voltage Propagation With Losses
% -----------------------------------------------------

figure('Color', 'w', 'Position', [100 100 1100 850]);

% Create subplot layout
tl = tiledlayout(3, 2, 'TileSpacing', 'compact', ...
    'Padding', 'compact');

for k = 1:N_distances

    % Select subplot
    if k == 5
        nexttile(5, [1 2]);
    else
        nexttile;
    end

    % Plot propagated pulse
    plot(t_line_values{k}*1e12, v_lossy{k}, ...
        'b', 'LineWidth', 1.5);
    hold on;

    % Mark nominal arrival time
    xline(t_prop_values(k)*1e12, 'k--', 'LineWidth', 1.0);

    % Subplot title
    title(sprintf('z = %.0f cm', z_values(k)*100));

    % Formatting
    grid on;
    box on;

    xlim([0, t_line_values{k}(end)*1e12]);
    ylim(y_limits);

end

% Overall title and labels
title(tl, 'Digital Pulse Propagation With Losses');

xlabel(tl, 'Time (ps)');
ylabel(tl, 'Voltage (V)');


% Plotting Voltage Propagation Without Losses
% -----------------------------------------------------

figure('Color', 'w', 'Position', [150 100 1100 850]);

% Create subplot layout
tl = tiledlayout(3, 2, 'TileSpacing', 'compact', ...
    'Padding', 'compact');

for k = 1:N_distances

    % Select subplot
    if k == 5
        nexttile(5, [1 2]);
    else
        nexttile;
    end

    % Plot propagated pulse
    plot(t_line_values{k}*1e12, v_lossless{k}, ...
        'b', 'LineWidth', 1.5);
    hold on;

    % Mark nominal arrival time
    xline(t_prop_values(k)*1e12, 'k--', 'LineWidth', 1.0);

    % Subplot title
    title(sprintf('z = %.0f cm', z_values(k)*100));

    % Formatting
    grid on;
    box on;

    xlim([0, t_line_values{k}(end)*1e12]);
    ylim(y_limits);

end

% Overall title and labels
title(tl, 'Digital Pulse Propagation Without Losses');

xlabel(tl, 'Time (ps)');
ylabel(tl, 'Voltage (V)');


% Plotting Lossy vs. Lossless Comparison
% -----------------------------------------------------

figure('Color', 'w', 'Position', [200 100 1100 850]);

tl = tiledlayout(3, 2, 'TileSpacing', 'compact', ...
    'Padding', 'compact');

for k = 1:N_distances

    % Select subplot
    if k == 5
        nexttile(5, [1 2]);
    else
        nexttile;
    end

    % Plot lossy waveform
    plot(t_line_values{k}*1e12, v_lossy{k}, ...
        'b', 'LineWidth', 1.5);
    hold on;

    % Plot lossless waveform
    plot(t_line_values{k}*1e12, v_lossless{k}, ...
        'r--', 'LineWidth', 1.5);

    % Mark nominal arrival time
    xline(t_prop_values(k)*1e12, 'k--', 'LineWidth', 1.0);

    % Subplot title
    title(sprintf('z = %.0f cm', z_values(k)*100));

    % Formatting
    grid on;
    box on;

    xlim([0, t_line_values{k}(end)*1e12]);
    ylim(y_limits);

end

title(tl, 'Digital Pulse Propagation: Lossy vs. Lossless Comparison');

xlabel(tl, 'Time (ps)');
ylabel(tl, 'Voltage (V)');



% Calculating Eye Diagram at z = 10 cm
% -----------------------------------------------------

% Eye Diagram Parameters
z_eye = 0.10;                           % Observation distance [m]
t_prop_eye = z_eye*sqrt(e_eff_0)/3e8;    % Nominal propagation delay [s]

% Time vector relative to nominal propagation delay
t_prime = -t_0:t_d:2*t_0;               % Shifted time vector [s]
t_eye = t_prime + t_prop_eye;           % Physical time vector [s]

% Transfer function at z = 10 cm
H_eye = exp(-gamma_lossy .* z_eye);

% Frequency-domain response of one rectangular pulse
V_eye_f = V_f .* H_eye;


% Calculate Individual Pulse Responses
% -----------------------------------------------------

% Three pulse intervals:
% Bit 1: -t_0 to 0
% Bit 2: 0 to t_0
% Bit 3: t_0 to 2*t_0

pulse_response = zeros(3, length(t_eye));

% Time shifts for the three pulses
time_shifts = [-t_0, 0, t_0];

for k = 1:3

    for n = 1:length(t_eye)

        % Evaluate inverse Fourier integrand
        integrand = V_eye_f .* exp(1j*2*pi*f* ...
            (t_eye(n) - time_shifts(k)));

        % Integrate over frequency
        pulse_response(k,n) = real(trapz(f, integrand));

    end

end


% Construct All Three-Bit Sequences
% -----------------------------------------------------

% Generate all 8 possible binary sequences
bits = dec2bin(0:7, 3) - '0';

% Combine individual pulse responses using superposition
v_eye = bits * pulse_response;


% Calculating Best Sampling Time
% -----------------------------------------------------

% Identify sequences by the value of their middle bit
idx_one = (bits(:,2) == 1);
idx_zero = (bits(:,2) == 0);

% Determine the worst-case levels for each bit value
v_one_min = min(v_eye(idx_one,:), [], 1);
v_zero_max = max(v_eye(idx_zero,:), [], 1);

% Vertical eye opening versus time
eye_opening = v_one_min - v_zero_max;

% Search only within the middle bit interval
sample_region = (t_prime >= 0) & (t_prime <= t_0);
sample_indices = find(sample_region);

% Find the sample with the largest vertical eye opening
[eye_opening_max, idx_local] = max(eye_opening(sample_region));
idx_best = sample_indices(idx_local);
t_sample_best = t_prime(idx_best);

% Midpoint decision threshold between worst-case levels
v_threshold = (v_one_min(idx_best) + v_zero_max(idx_best))/2;

% Display sampling results
fprintf('\n===== Three-Bit Eye Diagram =====\n');
fprintf('Best Sampling Time: %.2f ps\n', t_sample_best*1e12);
fprintf('Maximum Eye Opening: %.4f V\n', eye_opening_max);
fprintf('Decision Threshold: %.4f V\n', v_threshold);


% Plotting Eye Diagram
% -----------------------------------------------------

figure('Color', 'w');

% Plot all eight received sequences
plot(t_prime*1e12, v_eye.', 'LineWidth', 1.2);
hold on;

% Best sampling time within the middle bit interval
xline(t_sample_best*1e12, 'k--', 'LineWidth', 1.2);

% Labels
xlabel('Time Relative to Nominal Propagation Delay (ps)');
ylabel('Voltage (V)');

% Title
title('Three-Bit Eye Diagram at z = 10 cm');

% Numerical parameters
subtitle(sprintf( ...
    'Bit Period = %.0f ps | Best Sample = %.1f ps | Max Eye Opening = %.3f V', ...
    t_0*1e12, t_sample_best*1e12, eye_opening_max));

% Formatting
grid on;
box on;


xlim([-t_0, 2*t_0]*1e12);