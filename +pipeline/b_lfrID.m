function out = b_lfrID(P)
%B_LFRID  Step b: multi-model LFR identification and residual model (paper Sec. 3.1-3.3)
%
%   out = pipeline.b_lfrID(P)
%
%   1. Grey-box fit (eq. (7)) over Omega_b = [fb_min, fb_max] of the second-order model
%      P^(s, rho, theta) = s^2/(theta s^2 + c s + k), rho = (c, k) (eq. (19)), one theta_i per
%      operating point, Tustin-discretised: Pd_i = P^d(jw, rho, theta_i). theta_bar, theta_r: centre
%      and half-range of the identified theta_i; P22 = P^(theta_bar).
%   2. Synthesis grid Omega_s (w_s): hybrid log/linear, refined around f_dist.
%   3. Residuals R_i = G_i/P^d(theta_i) (eq. (8)) and their average Rbar.
%   4. Multiplicative uncertainty filter W2 with |(R_i - Rbar)/Rbar| <= |W2| (eq. (9)).
%   5. LFR G of eq. (11): Delta = diag(dtheta, Delta2). The real block is declared in theta units,
%      theta - theta_bar in [-theta_r, theta_r] (= theta_r*dtheta, |dtheta| <= 1), Delta2 1x1 LTI.
%
%   P.expname  Data/FRF_<expname>.mat (a_frfID output)
%   P.f_dist   attenuation frequency (Hz): put on the grid, dense band around it
%   P.f_min    lower end of the synthesis grid (Hz)
%   P.phasesgn sign of the measured FRFs: the fitted model is -phasesgn*P^ (default -1: +P^)
%   P.redo     false: nothing is done when the output file exists
%
%   out.file   LFR<W2tag>_<expname>_<f_dist>hz_fmin<f_min><gridtag>  (Data/, no .mat)
%   Saved: G (LFR, eq. (11)), G_unc (uncertain model), Delta, theta_r, theta_bar, theta_i, Gi, Gi_cell,
%          m_a, W2, W2_frd, Hpf, Ri, Rbar, Ri_dev, Pd_i, P22, phasesgn, lfr_id

expname = P.expname;   f_dist = P.f_dist;   f_min = P.f_min;
phasesgn = -1;   if isfield(P, 'phasesgn'), phasesgn = P.phasesgn; end

%% Design parameters
fb_min = 25;            % Omega_b (Hz): band of the grey-box fit of P^
fb_max = 75;
grid_type    = "hybrid";  % "log": log grid + dense 25-100 Hz grid
                          % "hybrid": log f_min..f_split_grid, linear above
n_grid       = 300;       % number of grid points (n_grid - n_grid_log linear points above f_split_grid);
                          % a value other than n_grid_default is in the file name (_n<n_grid>)
n_grid_default = 300;     % grid of the existing files (no _n tag)
f_split_grid = 20;        % "hybrid": log below, linear above (Hz)
n_grid_log   = 30;        % "hybrid": points f_min..f_split_grid
f_dense_band = f_dist + [-0.5 0.5]*f_dist/80;   % extra points around f_dist (Hz), scaled with
                          % f_dist: same number of points per W1 bandwidth ([] = none)
df_dense     = 0.05*f_dist/80;    % spacing of those points (Hz): 21 points

w2_type = "frequency";   % "frequency": pointwise bound W1opt, "fit": rational fit W1
nW2     = 2;             % order of the ucover fit (used by "fit"; ucover always fits)

use_hpf     = false;     % W2 <- Hpf*W2 (Butterworth high-pass)
n_hpf       = 6;         % order of the high-pass filter
f_hpf       = 75;        % cut-off frequency (Hz)
w2_floor_db = -Inf;      % lower bound on |W2| in dB (-Inf = none, phase kept)

%% Output name (from the settings, so that an existing file can be skipped)
switch w2_type
    case "frequency", W2tag = '';        % pointwise bound: no tag
    case "fit",       W2tag = sprintf('n%d', nW2);
end
if use_hpf, W2tag = sprintf('%shpf%d', W2tag, f_hpf); end
if isfinite(w2_floor_db), W2tag = sprintf('%sfl%.0f', W2tag, -w2_floor_db); end
switch grid_type
    case "log",    gridtag = '';
    case "hybrid", gridtag = '_hyb';
    otherwise,     error('grid_type must be "log" or "hybrid".')
end
if ~isempty(f_dense_band), gridtag = sprintf('%s_d%g', gridtag, f_dist); end
if n_grid ~= n_grid_default, gridtag = sprintf('%s_n%d', gridtag, n_grid); end
out.file = sprintf('LFR%s_%s_%dhz_fmin%g%s', W2tag, expname, f_dist, f_min, gridtag);
outfile  = fullfile('Data', [out.file, '.mat']);
% P.use_existing = true: an existing file is used whatever the file dates (after a git pull
% the dates are those of the checkout)
infile = fullfile('Data', sprintf('FRF_%s.mat', expname));
if ~P.redo && ((isfield(P, 'use_existing') && P.use_existing && exist(outfile, 'file')) || utils.isuptodate(outfile, infile))
    fprintf('b_lfrID: %s up to date, skipped\n', outfile);   return
end
% a_frfID rewrote its file but the identification FRFs are the same (only the test points
% changed): the LFR is kept, so its lfr_id and controllers stay valid
if ~P.redo && exist(outfile, 'file') && sameid(outfile, infile)
    fprintf('b_lfrID: %s: same identification FRFs in %s (test points only changed), kept\n', outfile, infile);   return
end

if ~exist('plots', 'dir'), mkdir('plots'); end
S = load(fullfile('Data', sprintf('FRF_%s.mat', expname)), 'Gi', 'Gi_cell', 'm_a');
Gi = S.Gi;   Gi_cell = S.Gi_cell;   m_a = S.m_a;
nOP = numel(Gi_cell);
Ts  = Gi.Ts;

% Keep only frequencies where every FRF is finite (NaN breaks ucover's fit)
ok = squeeze(all(isfinite(Gi.ResponseData), [1 2]));
if ~all(ok)
    fprintf('Dropping %d frequencies with non-finite FRF data: %s Hz\n', ...
        nnz(~ok), mat2str(Gi.Frequency(~ok).'/2/pi, 5));
    Gi = frd(Gi.ResponseData(:, :, ok), Gi.Frequency(ok), Ts);
end

figure; bode(Gi_cell{:})
exportgraphics(gcf, fullfile('plots', 'FRF_bode.jpg'), 'Resolution', 300)

%% 1. Second-order LFR P^(s, rho, theta): grey-box fit over Omega_b (eq. (7))
[Pd_i, P22, sys_est, theta_r, theta_bar, theta_i] = utils.Phat_greyest(Gi, fb_min, fb_max, phasesgn);
exportgraphics(gcf, fullfile('plots', 'Phat_compare.jpg'), 'Resolution', 300)

T_P = param_table(sys_est, [compose("theta_%d", 1:nOP), "c", "k"]);
writetable(T_P, fullfile('plots', 'params_Phat.xlsx'))

%% 2. Synthesis grid Omega_s (n_grid points)
switch grid_type
    case "log"
        w_glob  = logspace(log10(2*pi*f_min), log10(pi/Ts), n_grid/2);
        w_dense = logspace(log10(2*pi*25), log10(2*pi*100), n_grid/2);
        w_s   = unique([w_glob(:); w_dense(:)]);
    case "hybrid"
        w_low  = logspace(log10(2*pi*f_min), log10(2*pi*f_split_grid), n_grid_log);
        w_high = linspace(2*pi*f_split_grid, pi/Ts, n_grid - n_grid_log + 1);
        w_s  = [w_low(:); w_high(2:end).'];     % f_split_grid only once
end
[~, k]  = min(abs(w_s - 2*pi*f_dist));
w_s(k) = 2*pi*f_dist;
if ~isempty(f_dense_band)
    w_dense = 2*pi*(f_dense_band(1):df_dense:f_dense_band(2)).';
    w_dense = w_dense(min(abs(w_dense - w_s(:).'), [], 2) > 1e-6);   % drop the copies of grid points (f_dist)
    w_s   = [w_s(:); w_dense];
end
w_s   = unique(w_s);   % no rounding: it moved the 500 Hz point above the FRF range
fprintf('synthesis grid: %d points, %d in %g-%g Hz\n', numel(w_s), ...
    nnz(w_s >= 2*pi*(f_dist - 1) & w_s <= 2*pi*(f_dist + 1)), f_dist - 1, f_dist + 1);
inrange = w_s >= min(Gi.Frequency) & w_s <= max(Gi.Frequency);   % no extrapolation
if ~all(inrange)
    warning('b:grid', '%d grid points outside the measured FRF range (%.3g-%.3g Hz) dropped.', ...
        nnz(~inrange), min(Gi.Frequency)/2/pi, max(Gi.Frequency)/2/pi);
end
w_s   = w_s(inrange);

%% 3. Residuals R_i = G_i/P^d(theta_i) (eq. (8)) and their average Rbar, on Omega_s
Gi_w = interp(Gi, w_s);
for i = 1:nOP
    Ri(1, i) = Gi_w(i)/Pd_i(i); %#ok<AGROW>
end
Rbar  = frd(mean(Ri.ResponseData, 2), w_s, Ts);
Ri_cell  = arrayfun(@(i) Ri(1, i), 1:nOP, 'UniformOutput', false);
Ri_array = stack(1, Ri_cell{:});

figure;
bo = bodeoptions;
bo.FreqUnits = 'Hz';
bode(Ri_array, Rbar, bo)
xlim([10 500])
legend('location', 'best')
exportgraphics(gcf, fullfile('plots', 'R_bode.jpg'), 'Resolution', 300)

%% 4. Multiplicative uncertainty filter W2 (eq. (9))
if any(~isfinite(Ri_array.ResponseData(:))) || any(~isfinite(Rbar.ResponseData(:)))
    error('R_i has non-finite values on Omega_s: ucover cannot fit W2.');
end
Ri_dev    = Rbar\(Rbar - Ri_array);
try
    [~, info] = ucover(Ri_array, Rbar, nW2);
catch ME
    % ucover also fits a rational weight (fitmagfrd), which can fail
    if w2_type == "fit", rethrow(ME); end
    warning('b:ucover', 'ucover failed (%s): W1opt computed directly.', ME.message);
    info.W1opt = frd(max(abs(Ri_dev.ResponseData), [], 4), w_s, Ts);   % max over the models
end

switch w2_type
    case "frequency"
        W2    = info.W1opt;          % pointwise max_i |relative error_i|
        W2_frd = W2;
    case "fit"
        W2    = info.W1;             % rational fit of order nW2
        W2_frd = frd(W2, w_s);
end
W2_frd.Ts = Ts;
W2_plain = W2_frd;

if use_hpf
    [b_hpf, a_hpf] = butter(n_hpf, f_hpf/(1/Ts/2), 'high');
    Hpf   = tf(b_hpf, a_hpf, Ts);
    W2_frd = frd(Hpf, w_s)*W2_frd;
else
    Hpf = tf(1, 1, Ts);
end

if isfinite(w2_floor_db)
    R      = W2_frd.ResponseData;
    low    = abs(R) < db2mag(w2_floor_db);
    R(low) = db2mag(w2_floor_db)*exp(1j*angle(R(low)));
    W2_frd.ResponseData = R;
end

bo = bodeoptions; bo.FreqUnits = 'Hz';
figure; bodemag(Ri_dev, 'b--', W2_plain, 'r', W2_frd, 'm:', bo);
legend('relative error', 'W2', 'W2 used (hpf/floor)', 'Location', 'best')
xlim([10 500])
exportgraphics(gcf, fullfile('plots', 'R_dev_W2.jpg'), 'Resolution', 300)

%% 5. LFR G of eq. (11)
% residual LFR (eq. (10)): Rbar (1 + W2 Delta2) = Fu([0, W2; Rbar, Rbar], Delta2)
R_H   = [0,    W2_frd;
         Rbar, Rbar];
R_lfr = lft(ultidyn('Delta2', 1), R_H);

% identified LFR (eq. (6), (20)): P^(theta) = P22/(1 + P22 (theta - theta_bar)), theta - theta_bar =
% theta_r*dtheta in [-theta_r, theta_r] = Fu([-P22, P22; -P22, P22], theta - theta_bar)
% (Tustin is a linear fractional map, so this is exactly the discretised model)
P22_w = frd(P22, w_s);
P_H   = [-P22_w, P22_w;
         -P22_w, P22_w];
P_lfr = lft(ureal('dtheta', 0, 'PlusMinus', theta_r), P_H);

G_unc      = P_lfr*R_lfr;   % u enters P^ first (Fig. 3)
[G, Delta] = lftdata(G_unc);

lfr_id = char(datetime('now', 'Format', 'yyyyMMdd''T''HHmmss.SSS'));   % id of this LFR, stored in its controllers
save(outfile, "G_unc", "G", "Delta", "theta_r", "theta_bar", "theta_i", "Gi", "Gi_cell", ...
    "m_a", "W2", "W2_frd", "Hpf", "Ri", "Rbar", "Ri_dev", ...
    "Pd_i", "P22", "phasesgn", "lfr_id")
fprintf('b_lfrID: saved %s\n', outfile);
end

%% Local functions
function T = param_table(sys_est, names)
%PARAM_TABLE Parameter estimates and standard deviations of a greyest model.
    Pr  = sys_est.Report.Parameters;
    val = Pr.ParVector(:);
    C   = Pr.FreeParCovariance;
    if isempty(C) || all(isnan(C(:)))
        sd = nan(size(val));
        warning('param_table:noCov', 'No covariance available for this model.')
    else
        sd = sqrt(diag(C));
    end
    names = string(names(:));
    assert(numel(names) == numel(val), 'Expected %d names, got %d.', numel(val), numel(names));
    T = table(names, val, sd, 100*sd./abs(val), ...
        'VariableNames', {'Parameter', 'Value', 'StdDev', 'RelStd_pct'});
end

function same = sameid(outfile, infile)
%SAMEID  True when the LFR was fitted on exactly the FRFs (and masses) of the a_frfID file
    A = load(outfile, 'Gi_cell', 'm_a');   B = load(infile, 'Gi_cell', 'm_a');
    same = isequal(A.m_a, B.m_a) && numel(A.Gi_cell) == numel(B.Gi_cell) && ...
        all(cellfun(@(a, b) isequal(a.Frequency, b.Frequency) && isequal(a.ResponseData, b.ResponseData), ...
        A.Gi_cell, B.Gi_cell));
end
