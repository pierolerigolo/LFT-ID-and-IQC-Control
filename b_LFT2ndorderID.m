%% b_LFT2ndorderID  -  Step 2: uncertain LFT model  G = G_dm(dm) * G_LTI * (1 + W2*Delta)
%
%   1. Grey-box fit of the mass-dependent part G_dm on fmin_dm..fmax_dm Hz
%      (one mass per operating point, common c and k).
%   2. Synthesis frequency grid w_lft (everything below is computed on it).
%   3. Residual LTI part of each operating point  G_LTI,i = G_i / G_dm,i
%      and nominal G_LTI = mean of the residuals.
%   4. Multiplicative uncertainty weight W2 covering |(G_LTI,i - G_LTI)/G_LTI|
%      (ucover): pointwise bound W1opt (w2_type = "frequency") or rational fit
%      W1 of order nW2 ("fit"). Optional high-pass (use_hpf: the uncertainty
%      below f_hpf is then dropped, so the certificate no longer covers it) and
%      lower bound on |W2| (w2_floor_db).
%   5. LFT:  dm in [-dm_bound, dm_bound] (ureal, centred, not normalised)
%            Delta: 1x1 LTI, ||Delta||_inf <= 1 (ultidyn)
%
%   Input : Data/GFRF_iddata_<expname>.mat   (from a_MultimodelFRFID)
%   Output: Data/LFT_GFRF_GdmGLTIW2<opt|n<nW2>>[hpf<f_hpf>][fl<dB>]_<expname>_<f_dist>hz_fmin<f_min>[_hyb][_d<f_dist>].mat
%           (for c_IQCcontrolSynW2)
%
clear; close all; clc

%% Config
expname = '1110gc_etfe_nat';   % GFRF_iddata_<expname>.mat from a_MultimodelFRFID + a_GainCorrectID
                              % (native etfe grid; '1110gc_etfe' = previous interpolated grid)
fmin_dm = 25;            % band (Hz) used to fit G_dm
fmax_dm = 75;
f_dist  = 40;            % disturbance frequency (Hz) targeted by W1: a grid point (80 or 40)
f_min   = 10;             % lower end (Hz) of the synthesis grid (upper end: Nyquist);
                          % 5 was tried (not enough on its own; the 0 Hz point of the c scripts is
                          % what fixes the 0 Hz pole). Below 10 Hz the FRF needs a_MultimodelFRFID f_ext
grid_type    = "hybrid";  % "log": log grid + dense 25-100 Hz grid
                          % "hybrid": log f_min..f_split_grid, linear above (finer at high frequency)
n_grid       = 300;       % number of grid points (n_grid - n_grid_log linear points above f_split_grid)
f_split_grid = 20;        % "hybrid": log below, linear above (Hz)
n_grid_log   = 30;        % "hybrid": points f_min..f_split_grid (30 for f_min = 10, 40 for f_min = 5)
f_dense_band = f_dist + [-0.5 0.5]*f_dist/80;   % extra points around f_dist (Hz) so that the
                              % narrow W1 peak (-3 dB band f_dist*(1 +/- zeta_d), 79.92-80.08 Hz
                              % at 80 Hz) is sampled on both sides and the notch of K cannot drift
                              % between grid points ([] = none). Scaled with f_dist: same number of
                              % points per W1 bandwidth (79.5-80.5 Hz at 80, 39.75-40.25 Hz at 40)
df_dense     = 0.05*f_dist/80;    % spacing of those points (Hz): 21 points, total ~320

w2_type = "frequency";   % "frequency": pointwise bound W1opt, "fit": rational fit W1
nW2     = 2;             % order of the ucover fit (used by "fit"; ucover always fits)

use_hpf     = false;     % W2 <- Hpf*W2 (Butterworth high-pass)
n_hpf       = 6;         % order of the high-pass filter
f_hpf       = 75;       % cut-off frequency (Hz)
w2_floor_db = -Inf;      % lower bound on |W2| in dB (-Inf = none, phase kept)

if ~exist('plots', 'dir'), mkdir('plots'); end
load(fullfile('Data', sprintf('GFRF_iddata_%s.mat', expname)), 'GFRF', 'GFRF_cell', 'realmass');
nOP = numel(GFRF_cell);
Ts  = GFRF.Ts;

% Keep only frequencies where every FRF is finite (interp in step 1 returns
% NaN outside the original range, e.g. at Nyquist); NaN breaks ucover's fit.
ok = squeeze(all(isfinite(GFRF.ResponseData), [1 2]));
if ~all(ok)
    fprintf('Dropping %d frequencies with non-finite FRF data: %s Hz\n', ...
        nnz(~ok), mat2str(GFRF.Frequency(~ok).'/2/pi, 5));
    GFRF = frd(GFRF.ResponseData(:, :, ok), GFRF.Frequency(ok), Ts);
end

figure; bode(GFRF_cell{:})
exportgraphics(gcf, fullfile('plots', 'GFRFbode.jpg'), 'Resolution', 300)

%% 1. Mass-dependent part G_dm
[Gdm, Gdmnom, sys_est_Gdm, dm_bound, m0, m] = utils.Gdm_greyestid(GFRF, fmin_dm, fmax_dm);
exportgraphics(gcf, fullfile('plots', 'gdmcompare.jpg'), 'Resolution', 300)

T_Gdm = param_table(sys_est_Gdm, [compose("m_%d", 1:nOP), "c", "k"]);
disp(T_Gdm)
writetable(T_Gdm, fullfile('plots', 'params_Gdm.xlsx'))

%% 2. Synthesis frequency grid (n_grid points)
% "log"   : log grid f_min .. Nyquist merged with a denser log grid on 25-100 Hz
% "hybrid": log grid f_min .. f_split_grid, then linear up to Nyquist
%           (~1.7 Hz spacing, resolves the high-frequency modes much better)
% The grid point closest to f_dist is moved onto it (no extra point), then the dense points
% of f_dense_band are added (file tag _d<f_dist>).
switch grid_type
    case "log"
        w_glob  = logspace(log10(2*pi*f_min), log10(pi/Ts), n_grid/2);
        w_dense = logspace(log10(2*pi*25), log10(2*pi*100), n_grid/2);
        w_lft   = unique([w_glob(:); w_dense(:)]);
        gridtag = '';
    case "hybrid"
        w_low  = logspace(log10(2*pi*f_min), log10(2*pi*f_split_grid), n_grid_log);
        w_high = linspace(2*pi*f_split_grid, pi/Ts, n_grid - n_grid_log + 1);
        w_lft  = [w_low(:); w_high(2:end).'];     % f_split_grid only once
        gridtag = '_hyb';
    otherwise
        error('grid_type must be "log" or "hybrid".')
end
[~, k]  = min(abs(w_lft - 2*pi*f_dist));
w_lft(k) = 2*pi*f_dist;
if ~isempty(f_dense_band)
    w_dense = 2*pi*(f_dense_band(1):df_dense:f_dense_band(2)).';
    w_dense = w_dense(min(abs(w_dense - w_lft(:).'), [], 2) > 1e-6);   % drop the copies of grid points (f_dist)
    w_lft   = [w_lft(:); w_dense];
    gridtag = sprintf('%s_d%g', gridtag, f_dist);
end
w_lft   = unique(w_lft);   % no rounding: it moved the 500 Hz point above the FRF range
fprintf('synthesis grid: %d points, %d in %g-%g Hz\n', numel(w_lft), ...
    nnz(w_lft >= 2*pi*(f_dist - 1) & w_lft <= 2*pi*(f_dist + 1)), f_dist - 1, f_dist + 1);
inrange = w_lft >= min(GFRF.Frequency) & w_lft <= max(GFRF.Frequency);   % no extrapolation
if ~all(inrange)
    warning('b:grid', ['%d grid points outside the measured FRF range (%.3g-%.3g Hz) dropped: ' ...
        'extend the frequency vector w in a_MultimodelFRFID.'], nnz(~inrange), ...
        min(GFRF.Frequency)/2/pi, max(GFRF.Frequency)/2/pi);
end
w_lft   = w_lft(inrange);

%% 3. Residual LTI part and its nominal (mean), on w_lft
GFRF_w = interp(GFRF, w_lft);
clear GLTI
for i = 1:nOP
    GLTI(1, i) = GFRF_w(i)/Gdm(i); %#ok<SAGROW>
end
GLTImean  = frd(mean(GLTI.ResponseData, 2), w_lft, Ts);
GLTIcell  = arrayfun(@(i) GLTI(1, i), 1:nOP, 'UniformOutput', false);
GLTIarray = stack(1, GLTIcell{:});

figure;
bo=bodeoptions;
bo.freqUnits='Hz';
bode(GLTIarray, GLTImean,bo)
xlim([10 500])
legend('location','best') 
exportgraphics(gcf, fullfile('plots', 'GLTIbode.jpg'), 'Resolution', 300)

%% 4. Multiplicative uncertainty weight W2
if any(~isfinite(GLTIarray.ResponseData(:))) || any(~isfinite(GLTImean.ResponseData(:)))
    error('G_LTI has non-finite values on w_lft: ucover cannot fit W2.');
end
relerr    = GLTImean\(GLTImean - GLTIarray);
try
    [~, info] = ucover(GLTIarray, GLTImean, nW2);
catch ME
    % ucover also fits a rational weight (fitmagfrd), which can fail (e.g. with
    % the Nyquist point: "Index in position 2 exceeds array bounds").
    if w2_type == "fit", rethrow(ME); end
    warning('b:ucover', 'ucover failed (%s): W1opt computed directly.', ME.message);
    info.W1opt = frd(max(abs(relerr.ResponseData), [], 4), w_lft, Ts);   % max over the models
end

switch w2_type
    case "frequency"
        W2    = info.W1opt;          % pointwise max_i |relative error_i|
        W2frd = W2;
        W2tag = 'opt';
    case "fit"
        W2    = info.W1;             % rational fit of order nW2
        W2frd = frd(W2, w_lft);
        W2tag = sprintf('n%d', nW2);
end
W2frd.Ts = Ts;
W2_plain = W2frd;

if use_hpf
    [b_hpf, a_hpf] = butter(n_hpf, f_hpf/(1/Ts/2), 'high');
    Hpf   = tf(b_hpf, a_hpf, Ts);
    W2frd = frd(Hpf, w_lft)*W2frd;
    W2tag = sprintf('%shpf%d', W2tag, f_hpf);
else
    Hpf = tf(1, 1, Ts);
end

if isfinite(w2_floor_db)
    R      = W2frd.ResponseData;
    low    = abs(R) < db2mag(w2_floor_db);
    R(low) = db2mag(w2_floor_db)*exp(1j*angle(R(low)));
    W2frd.ResponseData = R;
    W2tag = sprintf('%sfl%.0f', W2tag, -w2_floor_db);
end

bo = bodeoptions; bo.FreqUnits = 'Hz';
figure; bodemag(relerr, 'b--', W2_plain, 'r', W2frd, 'm:', bo);
legend('relative error', 'W2', 'W2 used (hpf/floor)', 'Location', 'best')
xlim([10 500])
exportgraphics(gcf, fullfile('plots', 'relerrW2bode.jpg'), 'Resolution', 300)

%% 5. LFT
% G_LTI*(1 + W2*Delta) = Fu([0, W2; G_LTI, G_LTI], Delta)
GLTI_H  = [0,        W2frd;
           GLTImean, GLTImean];
GLTILFT = lft(ultidyn('d', 1), GLTI_H);

% G_dm(m0 - dm) = Gdmnom/(1 + Gdmnom*dm) = Fu([-Gdmnom, Gdmnom; -Gdmnom, Gdmnom], dm)
Gdmnom_w = frd(Gdmnom, w_lft);
Gdm_H    = [-Gdmnom_w, Gdmnom_w;
            -Gdmnom_w, Gdmnom_w];
GdmLFT   = lft(ureal('dm', 0, 'PlusMinus', dm_bound), Gdm_H);

GLFT_delta    = GdmLFT*GLTILFT;
[GLFT, Delta] = lftdata(GLFT_delta)

save(fullfile('Data', sprintf('LFT_GFRF_GdmGLTIW2%s_%s_%dhz_fmin%g%s.mat', W2tag, expname, f_dist, f_min, gridtag)), ...
    "GLFT_delta", "GLFT", "Delta", "dm_bound", "m0", "m", "GFRF", "GFRF_cell", ...
    "realmass", "W2", "W2frd", "Hpf", "GLTI", "GLTImean", "relerr", ...
    "Gdm", "Gdmnom")

%% Local functions
function T = param_table(sys_est, names)
%PARAM_TABLE Parameter estimates and standard deviations of a greyest model.
%   names: one entry per estimated parameter (ParVector order)
    P   = sys_est.Report.Parameters;
    val = P.ParVector(:);
    C   = P.FreeParCovariance;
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
