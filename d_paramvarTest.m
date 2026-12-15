%% d_paramvarTest  -  check of a single-tone test of the parameter-varying (EST) controller
%
%   Recording (ControlDesk recorder, Data/Experiments/param var test): sine disturbance at
%   f_dist with the controller off (open loop), then on (closed loop), then whatever happened
%   before the recorder stopped (switched off: ignored).
%
%   Attenuation measured on the tone only (lock-in at f_dist on 1 s windows), not on the RMS:
%   the RMS also contains the harmonics of the shaker (2 f_dist, 4 f_dist...), which the
%   controller does not target. Compared with the |S(f_dist)| predicted on the measured FRF of
%   the same mass, compensated with the dmhat used on the setup (as in build_model).
%
%   Segments are found automatically:
%     open loop    disturbance on, controller output < 2 % of its maximum
%     closed loop  disturbance on, controller on, 2 s after the switch, and only the windows
%                  whose tone amplitude stays below 3x the closed-loop median (the end of the
%                  recording, after the controller was switched off, is dropped)
%
%   Output: table in the command window, plots/exp_<file>.pdf

clear; clc;

%% Settings
expfile  = fullfile('Data', 'Experiments', 'param var test', '7.6kg_paramvar_s40hz.mat');
f_dist   = 40;           % Hz, disturbance (TMS_freq1)
mass_kg  = 7.6;          % added mass during the test
dmhat    = [];           % dmhat set in ControlDesk ([] = from mass_kg, as in build_model)
lftname  = 'LFT_GFRF_GdmGLTIW2opt_newsim_etfe_nat_40hz_fmin10_hyb_d40';
estname  = [lftname, '_estfix0'];
ctrlname = ['EST_', estname, '_controller_order16_40hz_-50db_nperfoptiIQC_notconv_etai0.10_etaf0.27_multi_freq'];
expname  = 'newsim_etfe_nat';                   % id with the test points (GFRF_test)
iddir    = fullfile('Data', 'old_sswp10hz');   % id/LFT/controller of the test: morning id (10 Hz sweep), archived
win_s    = 1;            % lock-in window (s)
trans_s  = 2;            % skipped after the controller is switched on (s)

%% Signals
[y, d, u] = utils.loadexp(expfile);              % Payload_acc1, TMS command, x_command
R  = load(expfile);   vn = fieldnames(R);
t  = R.(vn{1}).X.Data(:);
fs = 1/median(diff(t));
N  = round(win_s*fs);
nw = floor(numel(t)/N);
tw = zeros(nw, 1);   Ay = tw;   Ad = tw;   Au = tw;
for k = 1:nw
    s  = (k-1)*N + (1:N);
    tw(k) = mean(t(s));
    Ay(k) = tone(y(s), t(s), f_dist);
    Ad(k) = tone(d(s), t(s), f_dist);
    Au(k) = tone(u(s), t(s), f_dist);
end
dist_on = Ad > 0.5*max(Ad);
ctrl_on = Au > 0.02*max(Au);
OL = dist_on & ~ctrl_on;
k_on = find(ctrl_on & dist_on, 1);
CL = dist_on & ctrl_on & (tw > tw(k_on) + trans_s);
CL = CL & Ay < 3*median(Ay(CL));
if ~any(OL) || ~any(CL), error('d_paramvarTest: open- or closed-loop segment not found.'); end

% |y/d| at the tone: insensitive to a drift of the disturbance amplitude
att_meas = mag2db(median(Ay(CL)./Ad(CL)) / median(Ay(OL)./Ad(OL)));
att_rms  = mag2db(rms(detrend(y(t >= min(tw(CL)) & t <= max(tw(CL))))) / ...
                  rms(detrend(y(t >= min(tw(OL)) & t <= max(tw(OL))))));

%% Prediction on the measured FRFs (as in build_model)
C  = load(fullfile(iddir, 'controller', [ctrlname, '.mat']), 'K_final', 'eta');
E  = load(fullfile(iddir, [estname, '.mat']), 'dm_i', 'realmass', 'GFRF');
M  = load(fullfile(iddir, [lftname, '.mat']), 'Gdmnom');
w_d  = 2*pi*f_dist;
Kd   = squeeze(freqresp(C.K_final(1,1), w_d));
Gn_d = squeeze(freqresp(M.Gdmnom, w_d));
if isempty(dmhat), dmhat = interp1(E.realmass, E.dm_i, mass_kg, 'linear', 'extrap'); end
dm_true = interp1(E.realmass, E.dm_i, mass_kg, 'linear', 'extrap');
S_pred = NaN;   src = 'no FRF at this mass';
i = find(abs(E.realmass - mass_kg) < 1e-6, 1);
if ~isempty(i)                                   % identified point: GFRF compensated with dm_i
    G = squeeze(interp(E.GFRF(i), w_d).ResponseData) / (1 + dm_true*Gn_d);
    src = sprintf('identified FRF %.1f kg', mass_kg);
else
    I = load(fullfile(iddir, ['GFRF_iddata_', expname, '.mat']), 'GFRF_test', 'realmass_test', 'label_test');
    j = find(abs(I.realmass_test - mass_kg) < 1e-6, 1);
    if ~isempty(j)
        G = squeeze(interp(I.GFRF_test(j), w_d).ResponseData);
        src = sprintf('test FRF %s', I.label_test(j));
    end
end
if exist('G', 'var'), S_pred = mag2db(abs(1/(1 + Kd*G*(1 + dmhat*Gn_d)))); end

T = table(f_dist, mass_kg, dmhat, median(Ay(OL)), median(Ay(CL)), att_meas, S_pred, att_rms, ...
    'VariableNames', {'f_Hz', 'mass_kg', 'dmhat', 'y_OL', 'y_CL', 'att_meas_dB', 'S_pred_dB', 'att_rms_dB'});
fprintf('\n%s\n  open loop %.1f-%.1f s, closed loop %.1f-%.1f s, prediction: %s\n', expfile, ...
    min(tw(OL)), max(tw(OL)), min(tw(CL)), max(tw(CL)), src);
disp(T)

%% Residual in closed loop: largest lines of the spectrum
mCL = t >= min(tw(CL)) & t <= max(tw(CL));
mOL = t >= min(tw(OL)) & t <= max(tw(OL));
nf  = 2^nextpow2(4*fs);
[Pc, f] = pwelch(detrend(y(mCL)), hann(min(nf, nnz(mCL))), [], [], fs);
[Po, ~] = pwelch(detrend(y(mOL)), hann(min(nf, nnz(mOL))), [], f, fs);
Ac = sqrt(2*Pc*(f(2)-f(1)));   Ao = sqrt(2*Po*(f(2)-f(1)));   % amplitude of a line
[pk, loc] = findpeaks(Ac, 'SortStr', 'descend', 'NPeaks', 5, 'MinPeakDistance', round(5/(f(2)-f(1))));
fprintf('Closed-loop residual lines (amplitude, m/s^2):\n');
fprintf('  %6.1f Hz  %.4f\n', [f(loc).'; pk.']);

%% Figure
if ~exist('plots', 'dir'), mkdir('plots'); end
fig = figure('Position', [100 100 1100 700]);
tl  = tiledlayout(fig, 2, 1, 'TileSpacing', 'compact');
ax = nexttile(tl);   hold(ax, 'on');   grid(ax, 'on');
plot(ax, t, abs(y), 'Color', [0.75 0.75 0.75], 'DisplayName', '|Payload\_acc1|');
semilogy(ax, tw, Ay, 'b-', 'LineWidth', 1.5, 'DisplayName', sprintf('|y| at %g Hz', f_dist));
semilogy(ax, tw, Au, 'r-', 'LineWidth', 1.2, 'DisplayName', sprintf('|u| at %g Hz', f_dist));
plot(ax, tw(OL), Ay(OL), 'ko', 'MarkerSize', 4, 'DisplayName', 'open-loop windows');
plot(ax, tw(CL), Ay(CL), 'gs', 'MarkerSize', 4, 'DisplayName', 'closed-loop windows');
set(ax, 'YScale', 'log');   ylim(ax, [1e-3 2]);
xlabel(ax, 't (s)');   ylabel(ax, 'amplitude (m/s^2)');
title(ax, sprintf('%g Hz tone: %.1f dB measured, %.1f dB predicted (%s, dmhat %.3f)', ...
    f_dist, att_meas, S_pred, strrep(src, '_', '\_'), dmhat));
legend(ax, 'Location', 'eastoutside');
ax = nexttile(tl);
loglog(ax, f, Ao, 'k', f, Ac, 'b');   grid(ax, 'on');   xlim(ax, [5 500]);
xline(ax, f_dist*(1:4), ':');
xlabel(ax, 'f (Hz)');   ylabel(ax, 'amplitude (m/s^2)');
legend(ax, 'open loop', 'closed loop', 'Location', 'eastoutside');
[~, base] = fileparts(expfile);
exportgraphics(fig, fullfile('plots', ['exp_', base, '.pdf']), 'ContentType', 'vector');

function a = tone(x, t, f)
% amplitude of the f component of x (lock-in on the window)
    a = 2*abs(mean((x - mean(x)).*exp(-2i*pi*f*t)));
end
