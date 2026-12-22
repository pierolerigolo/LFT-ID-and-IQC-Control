function T = d_sweep(P)
%D_SWEEP  Table of every controller of a synthesis sweep, ranked
%
%   T = pipeline.d_sweep(P)
%
%   Every Data/controller/<Krob|Kpdep>_<lfr>_*.mat is evaluated on the measured FRFs with the
%   loop of Fig. 7 (L_i = K C_i G_i; C_i = 1 robust, C_i = 1 + a P22 dtheta_hat_i parameter-dependent)
%   with utils.ctrlmetrics: |S(f_dist)| worst and spread, peak |S|, min |1+L|, notch width, N_enc,
%   and K open-loop stability. Sorted by worst |S(f_dist)| among the acceptable ones (K stable,
%   N_enc = 0, min|1+L| >= min1pL_min, stage 3 reached). The n_top best can be plotted
%   (sensitivities together, one Nyquist plot each), with the reference controller (P.ref_file,
%   robust, on Gi) in grey.
%
%   P.lfr       LFR file of the sweep (Data/<lfr>.mat)
%   P.mode      "robust" | "pdep"
%   P.f_dist    attenuation frequency (Hz)
%   P.ref_file  optional reference controller ('' = none)
%   P.frf       optional a_frfID file with test points (Data/<frf>.mat: Gi_test, m_a_test,
%               label_test): every controller is also evaluated on them (pdep: compensated with
%               dtheta_hat interpolated at their mass), columns test_S80_worst_dB, test_min_1pL,
%               test_N_enc, test_ok (N_enc 0 and min|1+L| >= min1pL_min). Not used in the ranking
%   T.file      controller file names (Data/controller, no .mat), best first
%   Output: plots/d_sweep_<mode>_<f_dist>hz_table.csv and _top_* plots.

%% Settings
min1pL_min = 0.2;        % acceptable modulus margin (min |1+L| over all operating points; was 0.3)
n_top      = 0;          % best controllers plotted together (sensitivities + Nyquist); 0 = none:
                         % only the picks are plotted (d_summary)

if ~isfield(P, 'ref_file'), P.ref_file = ''; end
if ~isfield(P, 'tag'), P.tag = ''; end   % suffix of the output names
omega_d = 2*pi*P.f_dist;
prefix  = 'Krob_';   if P.mode == "pdep", prefix = 'Kpdep_'; end
L = load(fullfile('Data', [P.lfr, '.mat']));
Gi = utils.addfreq(L.Gi, omega_d);   m_a = L.m_a;                  % measured FRFs G_i
if isfield(L, 'GiCi'), GiCi = utils.addfreq(L.GiCi, omega_d); else, GiCi = Gi; end   % G_i C_i
nOP  = size(GiCi, 2);
nT   = 0;   % test points (not in the identification)
if isfield(P, 'frf') && ~isempty(P.frf)
    I = load(fullfile('Data', [P.frf, '.mat']));
    if isfield(I, 'Gi_test') && ~isempty(I.Gi_test)
        GT = utils.addfreq(I.Gi_test, omega_d);   nT = size(GT, 2);
        if P.mode == "pdep"   % C = 1 + a P22 dtheta_hat, dtheta_hat interpolated at the test masses (as on the setup)
            dthT  = interp1(m_a, L.dtheta_i, I.m_a_test, 'linear', 'extrap');
            P22T  = squeeze(freqresp(L.P22, GT.Frequency));
            for jt = 1:nT
                GT.ResponseData(1, jt, :) = squeeze(GT.ResponseData(1, jt, :)).*(1 + L.a*dthT(jt)*P22T);
            end
        end
    end
end
cdir = fullfile('Data', 'controller');
ftag = sprintf('d_sweep_%s_%dhz%s', P.mode, P.f_dist, P.tag);

%% All sweep controllers
files = dir(fullfile(cdir, [prefix, P.lfr, '_order*.mat']));
n = numel(files);
if n == 0, warning('d:none', 'no controller %s%s_order*.mat', prefix, P.lfr); T = table(); return, end
key = strings(n, 1);  order = nan(n, 1);  peak_dB = order;  zeta_d = order;  eta0 = order;  eta = order;
olstable = false(n, 1);  stage = nan(n, 1);  M = cell(n, 1);  MT = cell(n, 1);  NT = cell(n, 1);  Ks = cell(n, 1);  file = strings(n, 1);
for j = 1:n
    s = load(fullfile(cdir, files(j).name), 'K', 'W1_frd', 'eta', 'eta0', 'orderK', 'STAGE');
    file(j) = erase(files(j).name, '.mat');
    key(j) = erase(erase(files(j).name, [prefix, P.lfr, '_']), '.mat');
    tok = regexp(key(j), 'order(\d+)_\d+hz_(-?\d+)db', 'tokens', 'once');
    order(j) = str2double(tok(1));   peak_dB(j) = str2double(tok(2));
    tz = regexp(key(j), 'db_zd([\d.e-]+)_', 'tokens', 'once');
    if isempty(tz), zeta_d(j) = 0.001; else, zeta_d(j) = str2double(tz{1}); end
    eta0(j) = s.eta0;   eta(j) = s.eta;   Ks{j} = s.K;   stage(j) = s.STAGE;
    olstable(j) = isstable(s.K);
    M{j} = utils.ctrlmetrics({s.K}, key(j), GiCi, s.W1_frd, omega_d, 'verbose', false);
    if nT > 0
        MT{j} = utils.ctrlmetrics({s.K}, key(j), GT, s.W1_frd, omega_d, 'verbose', false);
        NT{j} = utils.nyquistcheck(s.K, GT, 'verbose', false);   close(gcf)   % per test point
    end
end
M = vertcat(M{:});
T = [table(key, order, peak_dB, zeta_d, eta0, eta, olstable, stage), M, table(file)];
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
    & T.stage == 3;   % stage 3 reached: a run stopped earlier keeps its stage-1
                                         % controller (K ~ 0, |S| ~ 0 dB, eta at the cap) = no design
T = sortrows(T, {'ok', 'S80_worst_dB'}, {'descend', 'ascend'});   % S80_* = |S| at omega_d
writetable(T, fullfile('plots', [ftag, '_table.csv']));

%% Best picks: sensitivities together (n_top > 0 only)
if n_top == 0, return, end
nk  = min(n_top, height(T));
col = lines(max(3, nk));   ls = {'-', '--', '-.', ':'};
figure; hold on
if ~isempty(P.ref_file)
    R = load(fullfile(cdir, [P.ref_file, '.mat']), 'K', 'eta');
    for i = 1:nOP
        utils.magplot(inv(1 + R.K*Gi(i)), 'Color', [0.5 0.5 0.5 0.6], 'LineStyle', ls{mod(i-1, 4)+1}, ...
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
        utils.magplot(inv(1 + Ks{r.idx}*GiCi(i)), 'Color', col(k, :), 'LineStyle', ls{mod(i-1, 4)+1}, ...
            'DisplayName', lab(k), 'HandleVisibility', vis);
    end
end
for i = 1:nOP
    plot(nan, nan, 'k', 'LineStyle', ls{mod(i-1, 4)+1}, 'DisplayName', sprintf('%.1f kg', m_a(i)))
end
xlim([10 500]); ylim([-60 25]); legend('Location', 'southwest')
title(sprintf('Best %s controllers: sensitivity on the measured FRFs', P.mode))
exportgraphics(gcf, fullfile('plots', [ftag, '_top_sens.pdf']), 'ContentType', 'vector')
xlim(P.f_dist*[0.75 1.25])
exportgraphics(gcf, fullfile('plots', [ftag, '_top_sens_zoom.pdf']), 'ContentType', 'vector')

%% Nyquist, one per pick
for k = 1:nk
    utils.nyquistcheck(Ks{T.idx(k)}, GiCi, 'm_a', m_a, 'name', lab(k), 'verbose', false, ...
        'file', fullfile('plots', sprintf('%s_top_nyq%d', ftag, k)));
end
end
