function T = c_analysis(P)
%C_ANALYSIS  Plots and tables of one saved controller (analysis part of the c scripts)
%
%   T = pipeline.c_analysis(P)
%
%   P.ctrlfile   controller file name in Data/controller (no .mat)
%   P.idname     LFT file it was designed on (Data/<idname>.mat; with GFRF_raw = est LFT)
%   P.f_dist     disturbance frequency (Hz)
%   P.ref_file   optional robust controller (no compensation) shown for comparison,
%                evaluated on GFRF_raw ('' = none; est LFT only)
%   P.plots      true: the figures below; false (default): only the tables, in the diary
%
%   Sensitivity of the stage controllers on the nominal plant, of the final controller on
%   every measured FRF, controller magnitude and poles/zeros, Nyquist check, multiplier
%   D(w), E(w); for est controllers the performance / metric tables as well.
%   Plots: plots/<tag>_*, tag = 'w2' (robust) or 'w2est' (est), order in the name.
%   Appended to the controller's diary (Data/diaries/<ctrlfile>.txt).
%   T: Nyquist table (utils.nyquistcheck).

if ~isfield(P, 'ref_file'), P.ref_file = ''; end
if ~isfield(P, 'plots'), P.plots = false; end   % false: tables only (in the diary), no figure
omega_d = 2*pi*P.f_dist;

%% Load
C = load(fullfile('Data', 'controller', [P.ctrlfile, '.mat']));
K_final = C.K_final;   orderK = C.orderK;   eta = C.eta;   K_stage = C.K_stage;   W1_frd = C.W1_frd;
L = load(fullfile('Data', [P.idname, '.mat']));
est = isfield(L, 'GFRF_raw');
GFRF  = utils.addfreq(L.GFRF, omega_d);
nOP   = size(GFRF, 2);
W_lft = L.GLFT.Frequency;
[nq, np] = size(L.Delta);
G_hat = L.GLFT(np+1:end, nq+1:end);   % nominal plant
realmass = L.realmass;
if est
    GFRF_raw = utils.addfreq(L.GFRF_raw, omega_d);
    tag = 'w2est';   name = "W2 + dm est.";
else
    tag = 'w2';      name = "W2 robust";
end
diaryfile = fullfile('Data', 'diaries', [P.ctrlfile, '.txt']);
diary(diaryfile)
fprintf('\n===== Analysis (pipeline.c_analysis): %s =====\n', P.ctrlfile);
colors = lines(max(3, nOP));

%% Sensitivity of the stage controllers on the nominal plant
if P.plots
figure; hold on
stage_names = {'Stage 1 (robust stab.)', 'Stage 2 (nom. H_\infty, \eta_0)', 'Stage 3 (nom. H_\infty, opt. IQC)'};
for s = 1:3
    if ~isempty(K_stage{s})
        utils.magplot(frd(feedback(1, G_hat*K_stage{s}), W_lft), 'Color', colors(s, :), ...
            'DisplayName', stage_names{s});
    end
end
utils.magplot(inv(W1_frd), 'Color', [0 0 1 .3], 'DisplayName', 'W_1^{-1}');
title(sprintf('Nominal sensitivity, order %d', orderK))
exportgraphics(gcf, fullfile('plots', sprintf('%s_sensstage_order%d.pdf', tag, orderK)), 'ContentType', 'vector')
end

%% Final controller on every measured operating point
comparewithW2 = est && ~isempty(P.ref_file);   % robust controller without compensation, on GFRF_raw
if comparewithW2
    W2save = load(fullfile('Data', 'controller', [P.ref_file, '.mat']), 'K_final', 'eta');
end
if P.plots
figure; hold on
for i = 1:nOP
    utils.magplot(inv(1 + K_final*GFRF(i)), 'Color', colors(i, :), 'DisplayName', 'S OP'+string(i));
    if comparewithW2
        utils.magplot(inv(1 + W2save.K_final*GFRF_raw(i)), 'Color', [colors(i, :) .3], 'linestyle', ':', ...
            'DisplayName', sprintf('S W2 no comp. (\\eta = %.3g) OP%d', W2save.eta, i));
    end
end
utils.magplot(inv(1 + K_final*G_hat), 'Color', 'k', 'DisplayName', 'S nominal');
utils.magplot(inv(W1_frd), 'Color', 'c', 'DisplayName', 'W_1^{-1}');
title(sprintf('Sensitivity on the measured FRFs, order %d, \\eta = %.3g', orderK, eta))
exportgraphics(gcf, fullfile('plots', sprintf('%s_sensgfrf_order%d.pdf', tag, orderK)), 'ContentType', 'vector')
end

%% Tables (est: with the robust reference on the raw FRFs)
Ks_tab = {K_final};   names_tab = sprintf("%s (eta %.3g)", name, eta);   GF_tab = {GFRF};
if comparewithW2
    Ks_tab{end+1} = W2save.K_final;   names_tab(end+1) = sprintf("W2 nom. perf. (eta %.3g)", W2save.eta);
    GF_tab{end+1} = GFRF_raw;
end
utils.perftable(Ks_tab, names_tab, GFRF, omega_d, 'realmass', realmass, 'GFRFs', GF_tab, ...
    'file', fullfile('plots', sprintf('%s_perf_table_order%d.csv', tag, orderK)));
utils.ctrlmetrics(Ks_tab, names_tab, GFRF, W1_frd, omega_d, 'GFRFs', GF_tab, ...
    'file', fullfile('plots', sprintf('%s_metrics_order%d.csv', tag, orderK)));

%% Controller
if P.plots
figure; utils.magplot(K_final, 'DisplayName', 'K final'); title('Controller')
exportgraphics(gcf, fullfile('plots', sprintf('%s_cont_order%d.pdf', tag, orderK)), 'ContentType', 'vector')
figure; pzplot(K_final); title('Controller poles/zeros')
end

%% Nyquist check: L = G K_final on every operating point, closest point to -1
nyqfile = {};
if P.plots, nyqfile = {'file', fullfile('plots', sprintf('%s_nyquist_order%d', tag, orderK))}; end
T = utils.nyquistcheck(K_final, GFRF, 'G_hat', G_hat, 'realmass', realmass, ...
    'name', sprintf('%s: L = G K_final, order %d', name, orderK), nyqfile{:});
if ~P.plots, close(gcf); end      % table only

%% Mass multiplier D(w), E(w) of the final controller (stage-3 bisection)
if P.plots && isfield(C, 'D_val')
    utils.plotDE(C.D_val, C.E_val, W_lft, eta, sprintf('%s, order %d', name, orderK), ...
        fullfile('plots', sprintf('%s_multiplier_DE_order%d.pdf', tag, orderK)));
end
diary off
end
