clear; close all; clc;

%% =======================
% COMMON PARAMETERS
% =======================
% Parameters
A = 1; B = 2; a = 1; b = 0.5; c = 1; f0 = 5000;
%A = 1; B = 2; a = 2; b = 0.3; c = 1; f0 = 1000;
%A = 2; B = 2; a = 0.3; b = 0.3; c = 1; f0 = 6000;
 
fs = 44100;    % Hz
T  = 0.1;                  % duration for spectrum/noise analysis
t  = 0:1/fs:T-1/fs;        % time vector
N  = numel(t);
f  = (0:N-1)*fs/N;         % full frequency axis
f_single = f(1:floor(N/2));

% Clean signal x(t)
x_clean = (A/pi) * sin(2*pi*f0*(a*t.^2 + b*t + c)) + ...
          (B/(3*pi)) * cos(2*pi*f0*t);

%% =======================
% QUESTION 1: Aliasing Check (Instantaneous f vs Nyquist)
% =======================

% Instantaneous frequency: f_inst(t) = f0*(2*a*t + b)
% Solve f_inst(T_max) = fs/2  ->  f0*(2*a*T_max + b) = fs/2
T_max = (fs/(2*f0) - b) / (2*a);
fprintf('Q1: Maximum time without aliasing: T_max = %.3f seconds\n', T_max);

t_extended = 0:1/fs:(T_max * 1.2);       % extend 20% beyond T_max
f_inst = f0 * (2*a*t_extended + b);     % instantaneous frequency
f_nyq  = (fs/2) * ones(size(t_extended)); % Nyquist frequency

figure;
plot(t_extended, f_inst/1000, 'b-', 'LineWidth', 2); hold on;
plot(t_extended, f_nyq/1000,  'r--', 'LineWidth', 2);
xline(T_max, 'k--', 'LineWidth', 2, 'Label', 'T_{max}');
xlabel('Time (s)');
ylabel('Frequency (kHz)');
title('Q1: Instantaneous Frequency vs Nyquist Limit');
legend('f_{inst}(t)', 'Nyquist = f_s/2', 'Location', 'northwest');
grid on;

% Shade aliasing region (where f_inst > f_s/2)
x_fill = [T_max, max(t_extended), max(t_extended), T_max];
y_fill = [f_nyq(1)/1000, f_nyq(1)/1000, max(f_inst/1000), max(f_inst/1000)];
fill(x_fill, y_fill, 'r', 'FaceAlpha', 0.2, 'EdgeColor', 'none');

%% =======================
% QUESTION 2: Magnitude Spectrum of x(t)
% =======================

X = fft(x_clean);
X_mag = abs(X)/N * 2;               % double-sided magnitude, normalized
X_single = X_mag(1:floor(N/2));     % single-sided spectrum

figure('Position', [100, 100, 1200, 600]);

% Time-domain plot
subplot(1,2,1);
plot(t*1000, x_clean);
xlabel('Time (ms)');
ylabel('Amplitude');
title('Q2: x(t) in Time Domain');
grid on;

% Magnitude spectrum
subplot(1,2,2);
plot(f_single/1000, X_single, 'b', 'LineWidth', 1.5); hold on;
xlabel('Frequency (kHz)');
ylabel('Magnitude');
title('Q2: Magnitude Spectrum of x(t)');
xlim([0, 10]);
grid on;

% Mark cosine frequency and chirp start frequency
cosine_freq      = f0;       % 5 kHz
chirp_start_freq = f0 * b;   % 2.5 kHz

xline(cosine_freq/1000, 'r--', 'LineWidth', 2, 'Label', 'f_0');
xline(chirp_start_freq/1000, 'g--', 'LineWidth', 2, 'Label', 'f_{start}');
legend('Spectrum', 'Cosine f_0', 'Chirp start f_{start}', 'Location', 'best');

%% =======================
% QUESTION 3: Effect of Noise (Time + Spectrum)
% =======================

SNR_levels = [30, 20, 10, 0];       % dB
colors = {'b', 'g', 'r', 'm'};

figure('Position', [100, 100, 1400, 600]);

% --- 3a) Time-domain noisy signals ---
subplot(1,2,1);
segment = 1:min(2000, N);

for k = 1:numel(SNR_levels)
    SNR = SNR_levels(k);
    signal_power = mean(x_clean.^2);
    noise_power  = signal_power / (10^(SNR/10));
    noise        = sqrt(noise_power) * randn(size(x_clean));
    x_noisy      = x_clean + noise;

    plot(t(segment)*1000, x_noisy(segment), colors{k}, 'LineWidth', 1.2); 
    hold on;
end

plot(t(segment)*1000, x_clean(segment), 'k', 'LineWidth', 2.5);
xlabel('Time (ms)');
ylabel('Amplitude');
title('Q3: Noisy Signals (Time Domain)');
legend('30 dB','20 dB','10 dB','0 dB','Clean', 'Location','best');
grid on;

% --- 3b) Spectrum: clean vs noisy ---
subplot(1,2,2);
plot(f_single/1000, X_single, 'k', 'LineWidth', 2.5); hold on;

for k = 1:numel(SNR_levels)
    SNR = SNR_levels(k);
    signal_power = mean(x_clean.^2);
    noise_power  = signal_power / (10^(SNR/10));
    noise        = sqrt(noise_power) * randn(size(x_clean));
    x_noisy      = x_clean + noise;

    X_noisy = fft(x_noisy);
    X_noisy_mag    = abs(X_noisy)/N * 2;
    X_noisy_single = X_noisy_mag(1:floor(N/2));   % match f_single size

    plot(f_single/1000, X_noisy_single, colors{k}, 'LineWidth', 1.1);
end

xlabel('Frequency (kHz)');
ylabel('Magnitude');
title('Q3: Spectrum of Clean vs Noisy Signals');
xlim([0, 10]);
xline(f0/1000,    'r--', 'Label','f_0 = 5 kHz');
xline((f0*b)/1000,'b--', 'Label','f_{start} = 2.5 kHz');
legend('Clean','30 dB','20 dB','10 dB','0 dB','Location','best');
grid on;

fprintf('\nQ3: Noise raises the noise floor and makes spectral peaks less visible as SNR decreases.\n');

%% =======================
% QUESTION 4: Mean Value of x(t)
% =======================

% Compute the discrete-time mean of the clean signal
x_mean = mean(x_clean);

fprintf('Q4: Mean value of x(t) = %.6e\n', x_mean);

% Plot x(t) with its mean value
figure;
plot(t*1000, x_clean, 'b', 'LineWidth', 1.2); hold on;
yline(x_mean, 'r--', 'LineWidth', 2, ...
      'Label', sprintf('Mean = %.2e', x_mean));

xlabel('Time (ms)');
ylabel('Amplitude');
title('Q4: Time Signal x(t) and its Mean Value');
grid on;
legend('x(t)', 'Mean value', 'Location', 'best');
%% =======================
% QUESTION 5: Autocorrelation of x(t)
% =======================

% --- 5a) Autocorrelation of clean signal x(t) ---
[R_x, lags] = xcorr(x_clean, 'normalized');   % normalized autocorrelation
tau = lags / fs;                              % lag in seconds

figure;
plot(tau*1000, R_x, 'b', 'LineWidth', 1.2);
xlabel('Lag \tau (ms)');
ylabel('R_x(\tau)');
title('Q5: Autocorrelation of x(t) (clean)');
grid on;

% --- 5b) Autocorrelation with noise added ---
SNR_ac = 10;   % dB, choose one SNR for this question

signal_power = mean(x_clean.^2);
noise_power  = signal_power / (10^(SNR_ac/10));
noise        = sqrt(noise_power) * randn(size(x_clean));
x_noisy_ac   = x_clean + noise;

[R_y, lags_y] = xcorr(x_noisy_ac, 'normalized');
tau_y = lags_y / fs;

figure;
plot(tau*1000, R_x, 'b', 'LineWidth', 1.2); hold on;
plot(tau_y*1000, R_y, 'r', 'LineWidth', 1.2);
xlabel('Lag \tau (ms)');
ylabel('Autocorrelation');
title(sprintf('Q5: Autocorrelation (clean vs noisy, SNR = %d dB)', SNR_ac));
legend('Clean x(t)', 'Noisy x(t)', 'Location', 'best');
grid on;

% --- 5c) Autocorrelation when A = 0 (pure cosine) ---
A0 = 0;
x_A0 = (A0/pi) * sin(2*pi*f0*(a*t.^2 + b*t + c)) + ...
       (B/(3*pi)) * cos(2*pi*f0*t);     % effectively just the cosine term

[R_A0, lags_A0] = xcorr(x_A0, 'normalized');
tau_A0 = lags_A0 / fs;

figure;
plot(tau_A0*1000, R_A0, 'k', 'LineWidth', 1.2);
xlabel('Lag \tau (ms)');
ylabel('R_{x}(\tau) with A = 0');
title('Q5: Autocorrelation when A = 0 (pure cosine)');
grid on;
%% =======================
% QUESTION 6a: Spectrogram of x(t)
% =======================

window   = hamming(512);
noverlap = 256;
nfft     = 2048;

figure;
spectrogram(x_clean, window, noverlap, nfft, fs, 'yaxis');
title('Q6: Spectrogram of x(t)');
ylabel('Frequency (kHz)');
xlabel('Time (s)');
colorbar;

% Make y-axis nicer (Hz → kHz)
ax = gca;
yt = ax.YTick;
ax.YTickLabel = yt/1000;

%% =======================
% QUESTION 6b: EMD of x(t)
% =======================

% EMD requires the emd() function (Signal Processing / Wavelet toolbox)
[imf, residual] = emd(x_clean);

num_imf = size(imf, 2);

figure('Position', [100, 100, 800, 200 + 150*num_imf]);

subplot(num_imf+1,1,1);
plot(t, x_clean);
title('Q6: Original signal x(t)');
ylabel('x(t)');
grid on;

for k = 1:num_imf
    subplot(num_imf+1,1,k+1);
    plot(t, imf(:,k));
    ylabel(sprintf('IMF %d', k));
    grid on;
    if k == num_imf
        xlabel('Time (s)');
    end
end
%% =======================
% QUESTION 6c: VMD of x(t)
% =======================
% This assumes you have a VMD implementation on your path,
% e.g. [u, u_hat, omega] = VMD(x, alpha, tau, K, DC, init, tol);

x_vmd = x_clean;

% --- VMD parameters (typical choices, may be given by your teacher) ---
alpha = 2000;      % bandwidth constraint
tau   = 0;         % noise-tolerance (0 for no strict fidelity)
K     = 3;         % number of modes to extract (you can try 2, 3, 4...)
DC    = 0;         % no DC mode
init  = 1;         % initialize omegas uniformly
tol   = 1e-7;      % convergence tolerance

% Run VMD (assuming VMD.m exists in your path)
[u, u_hat, omega] = VMD(x_vmd, alpha, tau, K, DC, init, tol);

% u is K x N : each row is one mode in time
figure('Position', [100, 100, 800, 200 + 150*K]);

subplot(K+1,1,1);
plot(t, x_vmd);
title('Q6: Original signal x(t)');
ylabel('x(t)');
grid on;

for k = 1:K
    subplot(K+1,1,k+1);
    plot(t, u(k,:));
    ylabel(sprintf('Mode %d', k));
    grid on;
    if k == K
        xlabel('Time (s)');
    end
end
