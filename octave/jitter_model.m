% =========================================================================
% Step 3 - Pointing jitter and vibration model (GNU Octave >= 7)
% =========================================================================
% What it does (all inputs from ../project_config.json -> "jitter", "optical"):
%   1. Builds the line-of-sight (LOS) disturbance for each axis (x, y):
%        - attitude-control residual (slow, large)
%        - solar-array bending mode (0.8 Hz resonance)
%        - reaction-wheel imbalance lines (50 Hz + 100 Hz, speed slowly drifting)
%        - broadband electronics/cryocooler noise
%        - random transient events (thruster firing / momentum dump ringing a 15 Hz mode)
%   2. Passes it through the fine-pointing loop (fast steering mirror + quad cell):
%        residual = S(s)*disturbance + T(s)*sensor_noise,
%        S(s) = s^2 / (s^2 + 2 zeta wc s + wc^2),  T = 1 - S
%   3. Computes the residual pointing error, its running RMS sigma(t), and the optical
%      fade probability P_fade = exp(-theta_th^2 / (2 sigma^2)) from step 2.
%   4. Sweeps the loop bandwidth to show how much fine pointing is needed.
%
% Outputs (../results/):
%   step3_jitter_20Hz.csv        t, sigma_x, sigma_y, sigma, radial_rms, event, pfade_*   (for the controller)
%   step3_jitter_highrate_10s.csv t, ex, ey at fs (for Kalman / LSTM predictor design in step 6)
%   step3_summary.json           key numbers
%   step3_*.png                  plots
%
% Run:   octave --no-gui octave/jitter_model.m      (from the project folder)
%   or in the Octave GUI: cd to the project folder, then type  run octave/jitter_model.m
% =========================================================================
clear; close all;
here = fileparts(mfilename('fullpath'));
if isempty(here), here = pwd; end
root = fileparts(here);
cfg  = jsondecode(fileread(fullfile(root, 'project_config.json')));
res  = fullfile(root, 'results');
if ~exist(res, 'dir'), mkdir(res); end

% headless plotting (Linux without a display); on Windows the default toolkit is used
png_fmt = '-dpng';
if isunix && isempty(getenv('DISPLAY')), warning('off','all'); graphics_toolkit('gnuplot'); png_fmt = '-dpngcairo'; end

J  = cfg.jitter;
fs = J.fs_hz;  T = J.duration_s;  N = round(fs*T);
t  = (0:N-1)'/fs;
rand('seed', J.seed); randn('seed', J.seed);
printf('[1] Generating %g s of LOS disturbance at %g Hz (%d samples per axis)\n', T, fs, N);

% ---------- disturbance building blocks ----------------------------------
function y = unit_lowpass(N, fc, fs)
  a = exp(-2*pi*fc/fs);
  y = filter(sqrt(1-a^2), [1 -a], randn(N,1));
  y = y / std(y(min(end, round(5*fs/fc)+1):end));
end

function y = unit_resonance(N, f, zeta, fs)
  w = 2*pi*f; r = exp(-zeta*w/fs); wd = w*sqrt(1-zeta^2)/fs;
  y = filter(1, [1, -2*r*cos(wd), r^2], randn(N,1));
  skip = min(N-1, round(10/(zeta*f)));
  y = y / std(y(skip+1:end));
end

function d = make_axis(t, fs, J, ev_times, ev_amp)
  N = numel(t);
  d = J.acs_lowfreq.rms_rad * unit_lowpass(N, J.acs_lowfreq.corner_hz, fs);
  sa = J.solar_array_mode;
  d = d + sa.rms_rad * unit_resonance(N, sa.freq_hz, sa.zeta, fs);
  rw = J.reaction_wheels;
  f_inst = rw.fundamental_hz + rw.speed_drift_hz * sin(2*pi*t/rw.drift_period_s + 2*pi*rand);
  ph = 2*pi*cumsum(f_inst)/fs;
  for k = 1:numel(rw.harmonics)
    d = d + sqrt(2)*rw.rms_rad(k) * sin(rw.harmonics(k)*ph + 2*pi*rand);
  end
  d = d + J.broadband.rms_rad * randn(N,1);
  ev = J.events; tau = ev.decay_s; L = round(8*tau*fs); tt = (0:L-1)'/fs;
  ring = exp(-tt/tau) .* sin(2*pi*ev.mode_hz*tt);
  for k = 1:numel(ev_times)
    i0 = round(ev_times(k)*fs) + 1; i1 = min(N, i0+L-1);
    d(i0:i1) = d(i0:i1) + ev_amp(k) * ring(1:i1-i0+1);
  end
end

function p = prctile_simple(x, q)
  if isempty(x), p = NaN; return; end
  x = sort(x(:)); p = x(max(1, min(numel(x), round(q/100*numel(x)))));
end

% ---------- transient events (shared in time, random direction) ----------
ev = J.events;
ev_times = []; tc = 0;
while true
  tc = tc - ev.mean_interval_s*log(rand);
  if tc > T - 8*ev.decay_s, break; end
  ev_times(end+1) = tc; %#ok<AGROW>
end
ang = 2*pi*rand(size(ev_times));
ev_mag = ev.amp_rad_min * (ev.amp_rad_max/ev.amp_rad_min).^rand(size(ev_times));   % log-uniform size
dx = make_axis(t, fs, J, ev_times, ev_mag.*cos(ang));
dy = make_axis(t, fs, J, ev_times, ev_mag.*sin(ang));
printf('    open-loop LOS rms: x %.1f urad, y %.1f urad; %d transient events\n', ...
       1e6*std(dx), 1e6*std(dy), numel(ev_times));

% ---------- fine-pointing loop (bilinear transform with prewarping) ------
function [bS, bT, a] = loop_filters(fc, zeta, fs)
  w = 2*pi*fc; K = w/tan(w/(2*fs));
  a  = [K^2 + 2*zeta*w*K + w^2, -2*K^2 + 2*w^2, K^2 - 2*zeta*w*K + w^2];
  bS = K^2*[1 -2 1];
  bT = a - bS;
  bS = bS/a(1); bT = bT/a(1); a = a/a(1);
end

fp = J.fine_pointing;
nea = fp.sensor_nea_rad;
[bS, bT, a] = loop_filters(fp.bandwidth_hz, fp.zeta, fs);
ex = filter(bS, a, dx) + filter(bT, a, nea*randn(N,1));
ey = filter(bS, a, dy) + filter(bT, a, nea*randn(N,1));
skip = round(2*fs);  ex(1:skip) = ex(skip+1); ey(1:skip) = ey(skip+1);   % drop filter start-up
er = sqrt(ex.^2 + ey.^2);
printf('[2] Fine pointing (%g Hz loop): residual rms x %.2f, y %.2f urad; radial mean %.2f urad\n', ...
       fp.bandwidth_hz, 1e6*std(ex), 1e6*std(ey), 1e6*mean(er));

% ---------- sigma(t) on a sliding window, output at output_rate_hz --------
W  = round(J.sigma_window_s*fs);  step = round(fs/J.output_rate_hz);
idx = (skip+W:step:N)';                                % skip the loop start-up
cx = cumsum([0; ex.^2]); cy = cumsum([0; ey.^2]); cr = cumsum([0; er.^2]);
sig_x = sqrt((cx(idx+1) - cx(idx+1-W))/W);
sig_y = sqrt((cy(idx+1) - cy(idx+1-W))/W);
sig   = sqrt((sig_x.^2 + sig_y.^2)/2);                  % per-axis sigma for the Rayleigh model
rad_rms = sqrt((cr(idx+1) - cr(idx+1-W))/W);
t_out = t(idx);
evflag = zeros(size(t_out));
for k = 1:numel(ev_times)
  evflag(t_out >= ev_times(k) & t_out < ev_times(k) + 5*ev.decay_s) = 1;
end

% ---------- fade probability from the step-2 optical budget ---------------
op = cfg.optical;  h = 6.62607015e-34;  c0 = 299792458;
theta0 = op.derived.theta0_half_rad;
preq = @(rate) 10*log10(op.rx_sensitivity_photons_per_bit*h*c0/op.wavelength_m*rate*1e3);
cases = { '1000km_2p5Gbps', op.derived.prx_dBm_1000km - preq(2.5e9);
          '1000km_10Gbps',  op.derived.prx_dBm_1000km - preq(1e10);
          '5000km_0p1Gbps', op.derived.prx_dBm_5000km - preq(1e8) };
pf = zeros(numel(t_out), rows(cases));
for k = 1:rows(cases)
  M = cases{k,2};  th = theta0*sqrt(M*log(10)/20);
  pf(:,k) = exp(-th^2 ./ (2*max(sig,1e-9).^2));
  % empirical check over the whole run: fraction of samples where pointing loss > margin
  emp(k) = mean(er > th);                                   %#ok<AGROW>
  model(k) = exp(-th^2/(2*median(sig(evflag==0))^2));        %#ok<AGROW>  quiet-time Rayleigh value
  printf('    %-15s margin %5.1f dB: P_fade quiet %.2e, simulated (all time) %.2e, %%time P_fade>1e-3: %.1f %%\n', ...
         cases{k,1}, M, model(k), emp(k), 100*mean(pf(:,k) > 1e-3));
end

% ---------- loop-bandwidth sweep (first 120 s) ----------------------------
printf('[3] Loop bandwidth sweep ...\n');
bws = [10 20 50 100 150 200 300 500];  Ns = min(N, round(120*fs));
sig_bw = zeros(size(bws));
for k = 1:numel(bws)
  [b1, b2, aa] = loop_filters(bws(k), fp.zeta, fs);
  e1 = filter(b1, aa, dx(1:Ns)) + filter(b2, aa, nea*randn(Ns,1));
  e1 = e1(skip+1:end);
  sig_bw(k) = std(e1);
  printf('    %4d Hz -> residual %.2f urad rms per axis\n', bws(k), 1e6*sig_bw(k));
end

% ---------- save outputs ---------------------------------------------------
fid = fopen(fullfile(res, 'step3_jitter_20Hz.csv'), 'w');
fprintf(fid, 't_s,sigma_x_rad,sigma_y_rad,sigma_rad,radial_rms_rad,event,pfade_%s,pfade_%s,pfade_%s\n', cases{:,1});
fprintf(fid, '%.3f,%.4e,%.4e,%.4e,%.4e,%d,%.4e,%.4e,%.4e\n', [t_out sig_x sig_y sig rad_rms evflag pf]');
fclose(fid);

% 10 s high-rate snippet that contains the first event (or the start)
if isempty(ev_times), t0 = 5; else t0 = max(3, ev_times(1) - 2); end
i0 = round(t0*fs)+1; i1 = min(N, i0 + 10*fs - 1);
fid = fopen(fullfile(res, 'step3_jitter_highrate_10s.csv'), 'w');
fprintf(fid, 't_s,ex_rad,ey_rad\n');
fprintf(fid, '%.5f,%.4e,%.4e\n', [t(i0:i1) ex(i0:i1) ey(i0:i1)]');
fclose(fid);

S.open_loop_rms_urad = 1e6*[std(dx) std(dy)];
S.loop_bandwidth_hz = fp.bandwidth_hz;
S.residual_rms_urad_per_axis = 1e6*[std(ex) std(ey)];
S.residual_radial_mean_urad = 1e6*mean(er);
S.sigma_quiet_median_urad = 1e6*median(sig(evflag==0));
S.sigma_event_p95_urad = 1e6*prctile_simple(sig(evflag==1), 95);
S.n_events = numel(ev_times);
S.event_times_s = ev_times;
S.event_amp_urad = 1e6*ev_mag;
S.bandwidth_sweep_hz = bws;
S.bandwidth_sweep_sigma_urad = 1e6*sig_bw;
S.fade_cases = cases(:,1)';
S.fade_margin_dB = cell2mat(cases(:,2))';
S.pfade_model = model;
S.pfade_simulated = emp;
for k = 1:rows(cases), S.pct_time_pfade_gt_1e3(k) = 100*mean(pf(:,k) > 1e-3); end
fid = fopen(fullfile(res, 'step3_summary.json'), 'w'); fprintf(fid, '%s', jsonencode(S)); fclose(fid);

% ---------- plots ----------------------------------------------------------
printf('[4] Plotting ...\n');
function [f, P] = welch(x, fs, nfft)
  w = 0.5 - 0.5*cos(2*pi*(0:nfft-1)'/nfft); U = sum(w.^2);
  nseg = floor((numel(x)-nfft)/(nfft/2)) + 1; P = zeros(nfft/2+1, 1);
  for k = 1:nseg
    s = x((k-1)*nfft/2 + (1:nfft)); s = (s - mean(s)).*w;
    X = fft(s); P = P + abs(X(1:nfft/2+1)).^2;
  end
  P = P/(nseg*U*fs); P(2:end-1) = 2*P(2:end-1); f = (0:nfft/2)'*fs/nfft;
end

nfft = 2^15;
[f, Pd] = welch(dx, fs, nfft);  [~, Pe] = welch(ex, fs, nfft);
fig = figure('visible', 'off', 'position', [50 50 1000 560]);
loglog(f(2:end), Pd(2:end)*1e12, f(2:end), Pe(2:end)*1e12); grid on;
xlabel('frequency (Hz)'); ylabel('PSD (urad^2/Hz)'); legend('open loop (platform)', sprintf('closed loop (%g Hz FSM)', fp.bandwidth_hz));
title('Line-of-sight jitter PSD, x axis');
print(fig, fullfile(res, 'step3_psd.png'), png_fmt, '-r120'); close(fig);

fig = figure('visible', 'off', 'position', [50 50 1000 560]);
semilogx(bws, 1e6*sig_bw, 'o-'); grid on; hold on;
plot([bws(1) bws(end)], 1e6*theta0*sqrt(1*log(10)/20)*[1 1], '--');
xlabel('fine-pointing loop bandwidth (Hz)'); ylabel('residual jitter (urad rms per axis)');
legend('residual jitter', 'error that costs 1 dB'); title('How fast must the fine-pointing loop be?');
print(fig, fullfile(res, 'step3_sigma_vs_bandwidth.png'), png_fmt, '-r120'); close(fig);

fig = figure('visible', 'off', 'position', [50 50 1000 560]);
subplot(2,1,1); plot(t_out, 1e6*sig); grid on; ylabel('sigma (urad)');
title('Running jitter sigma(t) (50 ms window) - spikes are transient events');
subplot(2,1,2); semilogy(t_out, max(pf(:,1), 1e-12), t_out, max(pf(:,2), 1e-12)); grid on;
ylim([1e-12 1]); xlabel('time (s)'); ylabel('P_{fade}');
legend(strrep(cases{1,1}, '_', ' '), strrep(cases{2,1}, '_', ' '));
print(fig, fullfile(res, 'step3_sigma_timeseries.png'), png_fmt, '-r120'); close(fig);

fig = figure('visible', 'off', 'position', [50 50 1000 560]);
[nh, xh] = hist(1e6*er, 80); dxh = xh(2)-xh(1);
s2 = ((std(ex)^2 + std(ey)^2)/2)*1e12;
bar(xh, nh/(sum(nh)*dxh)); hold on;
plot(xh, xh./s2 .* exp(-xh.^2/(2*s2)), 'r', 'linewidth', 2); grid on;
xlabel('radial pointing error (urad)'); ylabel('pdf'); legend('simulation', 'Rayleigh model');
title('Residual pointing error vs the Rayleigh assumption used in step 2');
print(fig, fullfile(res, 'step3_rayleigh_check.png'), png_fmt, '-r120'); close(fig);

printf('[5] Done. Outputs in %s\n', res);
