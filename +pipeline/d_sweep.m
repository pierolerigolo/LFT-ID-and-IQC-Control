function T = d_sweep(P)
%D_SWEEP  Table of every controller of a sweep, best picks plotted (d_ESTsweep, both modes)
%
%   T = pipeline.d_sweep(P)
%
%   Every Data/controller/<prefix><idname>_controller_*.mat is evaluated on the measured
%   FRFs of idname (est: compensated GFRF) with utils.ctrlmetrics: |S(f_dist)| worst and
%   spread, peak |S|, min |1+L|, notch width, N_enc, and K open-loop stability.
%   Sorted by worst |S(f_dist)| among the acceptable ones (K stable, N_enc = 0,
%   min|1+L| >= min1pL_min, stage 3 reached). The n_top best are plotted (sensitivities together, one Nyquist
%   plot each), with the reference controller (P.ref_file, robust, on GFRF_raw) in grey.
%
%   P.idname    LFT file of the sweep (Data/<idname>.mat)
%   P.mode      "robust" | "est"
%   P.f_dist    disturbance frequency (Hz)
%   P.ref_file  optional reference controller ('' = none)
%   P.testname  optional a_frfID file with test points (Data/<testname>.mat: GFRF_test, realmass_test,
%               label_test): every controller is also evaluated on them (est: compensated with dmhat
%               interpolated at their mass), columns test_S80_worst_dB, test_min_1pL, test_N_enc,
%               test_ok (N_enc 0 and min|1+L| >= min1pL_min). Not used in the ranking
%   T.file      controller file names (Data/controller, no .mat), best first
%   Output: plots/d_sweep_<mode>_<f_dist>hz_table.csv and _top_* plots.

%% Settings
min1pL_min = 0.2;        % acceptable modulus margin (min |1+L| over all operating points; was 0.3)
n_top      = 0;          % best controllers plotted together (sensitivities + Nyquist); 0 = none:
                         % only the picks are plotted (c_analysis, d_summary)

if ~isfield(P, 'ref_file'), P.ref_file = ''; end
if ~isfield(P, 'tag'), P.tag = ''; end   % suffix of the output names
omega_d = 2*pi*P.f_dist;
prefix  = '';   if P.mode == "est", prefix = 'EST_'; end
L = load(fullfile('Data', [P.idname, '.mat']));
GFRF = utils.addfreq(L.GFRF, omega_d);   realmass = L.realmass;
if isfield(L, 'GFRF_raw'), GFRF_raw = utils.addfreq(L.GFRF_raw, omega_d); else, GFRF_raw = GFRF; end
nOP  = size(GFRF, 2);
nT   = 0;   % test points (not in the identification)
if isfield(P, 'testname') && ~isempty(P.testname)
    I = load(fullfile('Data', [P.testname, '.mat']));
    if isfield(I, 'GFRF_test') && ~isempty(I.GFRF_test)
        GT = utils.addfreq(I.GFRF_test, omega_d);   nT = size(GT, 2);
        if P.mode == "est"   % compensated with dmhat at the test masses, as on the setup
            Ln = load(fullfile('Data', [regexprep(P.idname, '_estfix[^_]*$', ''), '.mat']), 'Gdmnom');
            dmT = interp1(realmass, L.dm_i, I.realmass_test, 'linear', 'extrap');
            GnT = squeeze(freqresp(Ln.Gdmnom, GT.Frequency));
            for jt = 1:nT
                GT.ResponseData(1, jt, :) = squeeze(GT.ResponseData(1, jt, :)).*(1 + dmT(jt)*GnT);
            end
        end
    end
end
cdir = fullfile('Data', 'controller');
ftag = sprintf('d_sweep_%s_%dhz%s', P.mode, P.f_dist, P.tag);

%% All sweep controllers
files = dir(fullfile(cdir, [prefix, P.idname, '_controller_*.mat']));
n = numel(files);
if n == 0, warning('d:none', 'no controller %s%s_controller_*.mat', prefix, P.idname); T = table(); return, end
key = strings(n, 1);  order = nan(n, 1);  peak_dB = order;  zeta_d = order;  eta0 = order;  eta = order;
olstable = false(n, 1);  M = cell(n, 1);  MT = cell(n, 1);  NT = cell(n, 1);  Ks = cell(n, 1);  file = strings(n, 1);
for j = 1:n
    s = load(fullfile(cdir, files(j).name), 'K_final', 'W1_frd', 'eta', 'eta0', 'orderK');
    file(j) = erase(files(j).name, '.mat');
    key(j) = erase(erase(files(j).name, [prefix, P.idname, '_controller_']), '_multi_freq.mat');
    tok = regexp(key(j), 'order(\d+)_\d+hz_(-?\d+)db', 'tokens', 'once');
    order(j) = str2double(tok(1));   peak_dB(j) = str2double(tok(2));
    tz = regexp(key(j), 'db_zd([\d.e-]+)_', 'tokens', 'once');
    if isempty(tz), zeta_d(j) = 0.001; else, zeta_d(j) = str2double(tz{1}); end
    eta0(j) = s.eta0;   eta(j) = s.eta;   Ks{j} = s.K_final;
    olstable(j) = isstable(s.K_final);
    M{j} = utils.ctrlmetrics({s.K_final}, key(j), GFRF, s.W1_frd, omega_d, 'verbose', false);
    if nT > 0
        MT{j} = utils.ctrlmetrics({s.K_final}, key(j), GT, s.W1_frd, omega_d, 'verbose', false);
        NT{j} = utils.nyquistcheck(s.K_final, GT, 'verbose', false);   close(gcf)   % per test point
    end
end
M = vertcat(M{:});
T = [table(key, order, peak_dB, zeta_d, eta0, eta, olstable), M, table(file)];
if nT > 0
    MT = vertcat(MT{:});
    T.test_S80_worst_dB = MT.S80_worst_dB;   T.test_min_1pL = MT.min_1pL;   T.test_N_enc = MT.N_enc_total;
    T.test_ok = olstable & MT.N_enc_total == 0 & MT.min_1pL >= min1pL_min;
    labT = matlab.lang.makeValidName(string(I.label_test));   % per test point: N_enc, min |1+L|, its frequency
    for jt = 1:nT
        T.("N_" + labT(jt))   = cellfun(@(x) x.N_enc(jt), NT);
        T.("m_" + labT(jt))   = cellfun(@(x) x.min_1pL(jt), NT);
        T.("fHz_" + labT(jt)) = cellfun(@(x) x.f_Hz(jt), NT);
    end
end
T.Properties.RowNames = {};
T.idx = (1:n).';
T.ok = T.olstable & T.N_enc_total == 0 & T.min_1pL >= min1pL_min ...
    & contains(T.key, 'nperfoptiIQC');   % stage 3 reached: a run stopped earlier keeps its stage-1
                                         % controller (K ~ 0, |S| ~ 0 dB, eta at the cap) = no design
T = sortrows(T, {'ok', 'S80_worst_dB'}, {'descend', 'ascend'});   % S80_* = |S| at omega_d
writetable(T, fullfile('plots', [ftag, '_table.csv']));

%% Best picks: sensitivities together (n_top > 0 only)
if n_top == 0, return, end
nk  = min(n_top, height(T));
col = lines(max(3, nk));   ls = {'-', '--', '-.', ':'};
figure; hold on
if ~isempty(P.ref_file)
    R = load(fullfile(cdir, [P.ref_file, '.mat']), 'K_final', 'eta');
    for i = 1:nOP
        utils.magplot(inv(1 + R.K_final*GFRF_raw(i)), 'Color', [0.5 0.5 0.5 0.6], 'LineStyle', ls{mod(i-1, 4)+1}, ...
            'HandleVisibility', 'off');
    end
    plot(nan, nan, 'Color', [0.5 0.5 0.5], 'DisplayName', sprintf('reference, no comp. (\\eta %.2g)', R.eta))
end
lab = strings(nk, 1);
for k = 1:nk
    r = T(k, :);
    lab(k) = sprintf('order %d, %d dB, \\zeta_d %g, \\eta_0 %.2g, \\eta %.2g', r.order, r.peak_dB, r.zeta_d, r.eta0, r.eta);
    for i = 1:nOP
        vis = 'off';  if i == 1, vis = 'on'; end
        utils.magplot(inv(1 + Ks{r.idx}*GFRF(i)), 'Color', col(k, :), 'LineStyle', ls{mod(i-1, 4)+1}, ...
            'DisplayName', lab(k), 'HandleVisibility', vis);
    end
end
for i = 1:nOP
    plot(nan, nan, 'k', 'LineStyle', ls{mod(i-1, 4)+1}, 'DisplayName', sprintf('%.1f kg', realmass(i)))
end
xlim([10 500]); ylim([-60 25]); legend('Location', 'southwest')
title(sprintf('Best %s controllers: sensitivity on the measured FRFs', P.mode))
exportgraphics(gcf, fullfile('plots', [ftag, '_top_sens.pdf']), 'ContentType', 'vector')
xlim(P.f_dist*[0.75 1.25])
exportgraphics(gcf, fullfile('plots', [ftag, '_top_sens_zoom.pdf']), 'ContentType', 'vector')

%% Nyquist, one per pick
for k = 1:nk
    utils.nyquistcheck(Ks{T.idx(k)}, GFRF, 'realmass', realmass, 'name', lab(k), 'verbose', false, ...
        'file', fullfile('plots', sprintf('%s_top_nyq%d', ftag, k)));
end
end
