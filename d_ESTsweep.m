%% d_ESTsweep  -  sweep of the W2 + mass-estimate (EST) controllers: table, top 3, plots
%
%   Every Data/controller/EST_<idname>_controller_*.mat (orders, peak_extra, eta0 swept
%   with c_IQCcontrolSynW2Est) is evaluated on the compensated FRFs (GFRF of idname) with
%   utils.ctrlmetrics: |S(80 Hz)| worst/spread, peak |S|, min |1+L|, notch width, N_enc.
%   K open-loop stability is checked as well. The table is sorted by the worst |S(80)|
%   among the acceptable controllers (K stable, N_enc = 0, min|1+L| >= min1pL_min).
%   The picks (top3) are plotted:
%     - sensitivities of the 3 controllers together (colour = controller, line style =
%       operating point), with the W2 nominal-performance controller (no compensation,
%       on GFRF_raw) in grey
%     - one Nyquist plot per controller (utils.nyquistcheck)
%
clear; close all; clc

%% Config
idname  = 'LFT_GFRF_GdmGLTIW2opt_1110gc_etfe_80hz_fmin10_hyb_d80_estfix0';
omega_d = 80*2*pi;
min1pL_min = 0.3;        % acceptable modulus margin (min |1+L| over all operating points)
top3 = {};               % {} = the 3 best rows of the table (ok first, then worst |S(80)|)
% top3 = {'order16_80hz_-44db_nperfoptiIQC_notconv_etai0.10_etaf0.46'     % best attenuation with margin
%         'order16_80hz_-34db_nperfoptiIQC_notconv_etai0.20_etaf0.82'     % best margin / largest eta
%         'order12_80hz_-34db_nperfoptiIQC_notconv_etai0.05_etaf0.66'};   % low order   % old (hyb) grid picks
W2file  = 'LFT_GFRF_GdmGLTIW2opt_1110gc_etfe_80hz_fmin10_hyb_d80_controller_order16_80hz_-34db_nperfoptiIQC_notconv_etai1.00_etaf1.06_multi_freq';

load(fullfile('Data', [idname, '.mat']), 'GFRF', 'GFRF_raw', 'realmass')
nOP = size(GFRF, 2);
cdir = fullfile('Data', 'controller');

%% All sweep controllers
files = dir(fullfile(cdir, ['EST_', idname, '_controller_*.mat']));
n = numel(files);
key = strings(n, 1);  order = nan(n, 1);  peak_dB = order;  eta0 = order;  eta = order;
olstable = false(n, 1);  M = cell(n, 1);
for j = 1:n
    s = load(fullfile(cdir, files(j).name), 'K_final', 'W1_frd', 'eta', 'eta0', 'orderK');
    key(j) = erase(erase(files(j).name, ['EST_', idname, '_controller_']), '_multi_freq.mat');
    tok = regexp(key(j), 'order(\d+)_80hz_(-?\d+)db', 'tokens', 'once');
    order(j) = str2double(tok(1));   peak_dB(j) = str2double(tok(2));
    eta0(j) = s.eta0;   eta(j) = s.eta;
    olstable(j) = isstable(s.K_final);
    M{j} = utils.ctrlmetrics({s.K_final}, key(j), GFRF, s.W1_frd, omega_d);
end
M = vertcat(M{:});
T = [table(key, order, peak_dB, eta0, eta, olstable), M];
T.Properties.RowNames = {};
T.ok = T.olstable & T.N_enc_total == 0 & T.min_1pL >= min1pL_min;
T = sortrows(T, {'ok', 'S80_worst_dB'}, {'descend', 'ascend'});
disp(T(:, {'order', 'peak_dB', 'eta0', 'eta', 'olstable', 'N_enc_total', 'S80_worst_dB', ...
           'S80_spread_dB', 'min_1pL', 'Speak_dB', 'notch_width_Hz', 'ok'}))
writetable(T, fullfile('plots', 'd_ESTsweep_table.csv'));

%% Picks
if isempty(top3), top3 = cellstr(T.key(1:min(3, height(T)))); end
nk = numel(top3);
W2 = load(fullfile(cdir, [W2file, '.mat']), 'K_final', 'eta');
K = cell(nk, 1);  lab = strings(nk, 1);
for k = 1:nk
    s = load(fullfile(cdir, sprintf('EST_%s_controller_%s_multi_freq.mat', idname, top3{k})), ...
        'K_final', 'eta', 'eta0', 'orderK');
    tok = regexp(top3{k}, '_(-?\d+)db', 'tokens', 'once');
    K{k} = s.K_final;
    lab(k) = sprintf('order %d, %s dB, \\eta_0 %.2g, \\eta %.2g', s.orderK, tok{1}, s.eta0, s.eta);
end

%% Sensitivities together
col = lines(max(3, nk));   ls = {'-', '--', '-.', ':'};
figure; hold on
for i = 1:nOP
    utils.magplot(inv(1 + W2.K_final*GFRF_raw(i)), 'Color', [0.5 0.5 0.5 0.6], 'LineStyle', ls{mod(i-1, 4)+1}, ...
        'HandleVisibility', 'off');
end
for k = 1:nk
    for i = 1:nOP
        vis = 'off';  if i == 1, vis = 'on'; end
        utils.magplot(inv(1 + K{k}*GFRF(i)), 'Color', col(k, :), 'LineStyle', ls{mod(i-1, 4)+1}, ...
            'DisplayName', lab(k), 'HandleVisibility', vis);
    end
end
plot(nan, nan, 'Color', [0.5 0.5 0.5], 'DisplayName', sprintf('W2 nom. perf., no comp. (\\eta %.2g)', W2.eta))
for i = 1:nOP
    plot(nan, nan, 'k', 'LineStyle', ls{mod(i-1, 4)+1}, 'DisplayName', sprintf('%.1f kg', realmass(i)))
end
xlim([10 500]); ylim([-60 25]); legend('Location', 'southwest')
title('Top EST controllers: sensitivity on the compensated FRFs')
exportgraphics(gcf, fullfile('plots', 'd_ESTsweep_top3_sens.pdf'), 'ContentType', 'vector')
xlim([60 100])
exportgraphics(gcf, fullfile('plots', 'd_ESTsweep_top3_sens_zoom.pdf'), 'ContentType', 'vector')

%% Nyquist, one per controller
for k = 1:nk
    utils.nyquistcheck(K{k}, GFRF, 'realmass', realmass, 'name', lab(k), ...
        'file', fullfile('plots', sprintf('d_ESTsweep_top3_nyq%d', k)));
end
