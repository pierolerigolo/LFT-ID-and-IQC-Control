function out = b_lftID(P)
%B_LFTID  Step 2: uncertain LFT model  G = G_dm(dm) * G_LTI * (1 + W2*Delta)  (b_LFT2ndorderID)
%
%   out = pipeline.b_lftID(P)
%
%   1. Grey-box fit of the mass-dependent part G_dm on fmin_dm..fmax_dm Hz.
%   2. Synthesis frequency grid w_lft (hybrid log/linear + dense band around f_dist).
%   3. Residual LTI part of each operating point G_LTI,i = G_i / G_dm,i, nominal = mean.
%   4. Multiplicative uncertainty weight W2 covering |(G_LTI,i - G_LTI)/G_LTI|.
%   5. LFT: dm in [-dm_bound, dm_bound] (ureal), Delta 1x1 LTI (ultidyn).
%   The design parameters are below (see b_LFT2ndorderID for the history).
%
%   P.expname  Data/GFRF_iddata_<expname>.mat (a_gainCorrect output)
%   P.f_dist   disturbance frequency (Hz): moved onto the grid, dense band around it
%   P.f_min    lower end of the synthesis grid (Hz)
%   P.redo     false: nothing is done when the output file exists
%
%   out.file   LFT_GFRF_GdmGLTIW2<W2tag>_<expname>_<f_dist>hz_fmin<f_min><gridtag>  (Data/, no .mat)

expname = P.expname;   f_dist = P.f_dist;   f_min = P.f_min;

%% Design parameters
fmin_dm = 25;            % band (Hz) used to fit G_dm
fmax_dm = 75;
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
    case "frequency", W2tag = 'opt';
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
out.file = sprintf('LFT_GFRF_GdmGLTIW2%s_%s_%dhz_fmin%g%s', W2tag, expname, f_dist, f_min, gridtag);
outfile  = fullfile('Data', [out.file, '.mat']);
% P.use_existing = true: an existing file is used whatever the file dates (after a git pull
% the dates are those of the checkout)
infile = fullfile('Data', sprintf('GFRF_iddata_%s.mat', expname));
if ~P.redo && ((isfield(P, 'use_existing') && P.use_existing && exist(outfile, 'file')) || utils.isuptodate(outfile, infile))
    fprintf('b_lftID: %s up to date, skipped\n', outfile);   return
end
% a_frfID rewrote its file but the identification FRFs are the same (only the test points
% changed): the LFT is kept, so its lft_id and controllers stay valid
if ~P.redo && exist(outfile, 'file') && sameid(outfile, infile)
    fprintf('b_lftID: %s: same identification FRFs in %s (test points only changed), kept\n', outfile, infile);   return
end

if ~exist('plots', 'dir'), mkdir('plots'); end
S = load(fullfile('Data', sprintf('GFRF_iddata_%s.mat', expname)), 'GFRF', 'GFRF_cell', 'realmass');
GFRF = S.GFRF;   GFRF_cell = S.GFRF_cell;   realmass = S.realmass;
nOP = numel(GFRF_cell);
Ts  = GFRF.Ts;

% Keep only frequencies where every FRF is finite (NaN breaks ucover's fit)
ok = squeeze(all(isfinite(GFRF.ResponseData), [1 2]));
if ~all(ok)
    fprintf('Dropping %d frequencies with non-finite FRF data: %s Hz\n', ...
        nnz(~ok), mat2str(GFRF.Frequency(~ok).'/2/pi, 5));
    GFRF = frd(GFRF.ResponseData(:, :, ok), GFRF.Frequency(ok), Ts);
end

figure; bode(GFRF_cell{:})
exportgraphics(gcf, fullfile('plots', 'GFRFbode.jpg'), 'Resolution', 300)

%% 1. Mass-dependent part G_dm
[Gdm, Gdmnom, sys_est_Gdm, dm_bound, m0, m, phasesgn] = utils.Gdm_greyestid(GFRF, fmin_dm, fmax_dm, ...
    'phasesgn', 0);   % 0: sign chosen by the fit (the new-Simulink sweeps have the opposite sign)
exportgraphics(gcf, fullfile('plots', 'gdmcompare.jpg'), 'Resolution', 300)

T_Gdm = param_table(sys_est_Gdm, [compose("m_%d", 1:nOP), "c", "k"]);
writetable(T_Gdm, fullfile('plots', 'params_Gdm.xlsx'))

%% 2. Synthesis frequency grid (n_grid points)
switch grid_type
    case "log"
        w_glob  = logspace(log10(2*pi*f_min), log10(pi/Ts), n_grid/2);
        w_dense = logspace(log10(2*pi*25), log10(2*pi*100), n_grid/2);
        w_lft   = unique([w_glob(:); w_dense(:)]);
    case "hybrid"
        w_low  = logspace(log10(2*pi*f_min), log10(2*pi*f_split_grid), n_grid_log);
        w_high = linspace(2*pi*f_split_grid, pi/Ts, n_grid - n_grid_log + 1);
        w_lft  = [w_low(:); w_high(2:end).'];     % f_split_grid only once
end
[~, k]  = min(abs(w_lft - 2*pi*f_dist));
w_lft(k) = 2*pi*f_dist;
if ~isempty(f_dense_band)
    w_dense = 2*pi*(f_dense_band(1):df_dense:f_dense_band(2)).';
    w_dense = w_dense(min(abs(w_dense - w_lft(:).'), [], 2) > 1e-6);   % drop the copies of grid points (f_dist)
    w_lft   = [w_lft(:); w_dense];
end
w_lft   = unique(w_lft);   % no rounding: it moved the 500 Hz point above the FRF range
fprintf('synthesis grid: %d points, %d in %g-%g Hz\n', numel(w_lft), ...
    nnz(w_lft >= 2*pi*(f_dist - 1) & w_lft <= 2*pi*(f_dist + 1)), f_dist - 1, f_dist + 1);
inrange = w_lft >= min(GFRF.Frequency) & w_lft <= max(GFRF.Frequency);   % no extrapolation
if ~all(inrange)
    warning('b:grid', '%d grid points outside the measured FRF range (%.3g-%.3g Hz) dropped.', ...
        nnz(~inrange), min(GFRF.Frequency)/2/pi, max(GFRF.Frequency)/2/pi);
end
w_lft   = w_lft(inrange);

%% 3. Residual LTI part and its nominal (mean), on w_lft
GFRF_w = interp(GFRF, w_lft);
for i = 1:nOP
    GLTI(1, i) = GFRF_w(i)/Gdm(i); %#ok<AGROW>
end
GLTImean  = frd(mean(GLTI.ResponseData, 2), w_lft, Ts);
GLTIcell  = arrayfun(@(i) GLTI(1, i), 1:nOP, 'UniformOutput', false);
GLTIarray = stack(1, GLTIcell{:});

figure;
bo = bodeoptions;
bo.FreqUnits = 'Hz';
bode(GLTIarray, GLTImean, bo)
xlim([10 500])
legend('location', 'best')
exportgraphics(gcf, fullfile('plots', 'GLTIbode.jpg'), 'Resolution', 300)

%% 4. Multiplicative uncertainty weight W2
if any(~isfinite(GLTIarray.ResponseData(:))) || any(~isfinite(GLTImean.ResponseData(:)))
    error('G_LTI has non-finite values on w_lft: ucover cannot fit W2.');
end
relerr    = GLTImean\(GLTImean - GLTIarray);
try
    [~, info] = ucover(GLTIarray, GLTImean, nW2);
catch ME
    % ucover also fits a rational weight (fitmagfrd), which can fail
    if w2_type == "fit", rethrow(ME); end
    warning('b:ucover', 'ucover failed (%s): W1opt computed directly.', ME.message);
    info.W1opt = frd(max(abs(relerr.ResponseData), [], 4), w_lft, Ts);   % max over the models
end

switch w2_type
    case "frequency"
        W2    = info.W1opt;          % pointwise max_i |relative error_i|
        W2frd = W2;
    case "fit"
        W2    = info.W1;             % rational fit of order nW2
        W2frd = frd(W2, w_lft);
end
W2frd.Ts = Ts;
W2_plain = W2frd;

if use_hpf
    [b_hpf, a_hpf] = butter(n_hpf, f_hpf/(1/Ts/2), 'high');
    Hpf   = tf(b_hpf, a_hpf, Ts);
    W2frd = frd(Hpf, w_lft)*W2frd;
else
    Hpf = tf(1, 1, Ts);
end

if isfinite(w2_floor_db)
    R      = W2frd.ResponseData;
    low    = abs(R) < db2mag(w2_floor_db);
    R(low) = db2mag(w2_floor_db)*exp(1j*angle(R(low)));
    W2frd.ResponseData = R;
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
[GLFT, Delta] = lftdata(GLFT_delta);

lft_id = char(datetime('now', 'Format', 'yyyyMMdd''T''HHmmss.SSS'));   % id of this LFT, stored in its controllers
save(outfile, "GLFT_delta", "GLFT", "Delta", "dm_bound", "m0", "m", "GFRF", "GFRF_cell", ...
    "realmass", "W2", "W2frd", "Hpf", "GLTI", "GLTImean", "relerr", ...
    "Gdm", "Gdmnom", "phasesgn", "lft_id")
fprintf('b_lftID: saved %s\n', outfile);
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
%SAMEID  True when the LFT was fitted on exactly the FRFs (and masses) of the a_frfID file
    A = load(outfile, 'GFRF_cell', 'realmass');   B = load(infile, 'GFRF_cell', 'realmass');
    same = isequal(A.realmass, B.realmass) && numel(A.GFRF_cell) == numel(B.GFRF_cell) && ...
        all(cellfun(@(a, b) isequal(a.Frequency, b.Frequency) && isequal(a.ResponseData, b.ResponseData), ...
        A.GFRF_cell, B.GFRF_cell));
end
