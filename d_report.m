%% d_report  -  Figures of the report, one section per figure (run a section with Ctrl+Enter)
%
%   Reads only saved results (Data/*.mat): nothing is identified or synthesised again.
%   Style of the earlier report figures: 442 px wide, CMU Serif, LaTeX labels, "gem" colours.
%   Output: the file names of the earlier figures in plots/ (frf_multimodel.pdf, identification.pdf),
%   so the report picks them up without change (previous versions in git)

clear; close all; clc

%% Config (shared by all sections)
expname = 'newsim38l_etfe_nat';          % identification of the report (main.m, expname_new)
f_min   = 18;                            % lower end of the synthesis grid (Hz), main.m
f_dist  = 40;                            % disturbance frequency (Hz)
W       = 442;                           % figure width (px): one column of the article (frf_multimodel)
H1      = 211;                           % height (px) of a one-panel figure (frf_multimodel)
H2      = 330;                           % height (px) of a two-panel figure (identification)
H3      = 290;                           % height (px) of the sensitivity figures (sections 3 and 4),
                                         % one y-label shared by the two tiles
f_band  = [25 75];                       % identification band Omega_b (Hz): fmin_dm, fmax_dm in +pipeline/b_lftID.m
lftname = ['LFT_GFRF_GdmGLTIW2opt_', expname, '_', num2str(f_dist), 'hz_fmin', num2str(f_min), '_hyb_d', num2str(f_dist)];   % b_lftID output
estname = [lftname, '_estfix0'];                                    % b_lftEst output (EST LFT)
% controllers of the experiments (test 2, Data/Experiments/16122026_test2_*; main.m pick.f40)
file_rob = 'LFT_GFRF_GdmGLTIW2opt_newsim38l_etfe_nat_40hz_fmin18_hyb_d40_controller_order16_40hz_-44db_nperfoptiIQC_notconv_etai1.00_etaf1.20_multi_freq';      % Krob
file_pd  = 'EST_LFT_GFRF_GdmGLTIW2opt_newsim38l_etfe_nat_40hz_fmin18_hyb_d40_estfix0_controller_order16_40hz_-50db_nperfoptiIQC_notconv_etai0.05_etaf0.41_multi_freq';   % Kparvar

%% 1. Measured FRF of each operating point (a_frfID output)
%   Magnitude of the measured FRFs. Shaded: band of the grey-box fit of G_dm (fmin_dm..fmax_dm of
%   b_lftID). Below f_min: discarded (low coherence, not used in the identification): no patch (one
%   shaded band only), curves dotted and faded, solid line at f_min, label. Dashed: attenuation
%   frequency f_dist. Identified operating points
%   in colour, test points (kept out of the identification) in black, one line style each.
show_test = strings(1, 0);               % test points shown (labels of a_frfID); strings(1, 0) = none
f_lim     = [10 500];                    % x-limits (Hz)
y_lim     = [-50 15];                    % y-limits (dB)

F = load(fullfile('Data', ['GFRF_iddata_', expname, '.mat']), ...
    'GFRF_cell', 'realmass', 'label', 'GFRF_test_cell', 'label_test');
[~, io] = sort(F.realmass);              % operating points by increasing mass
it = find(ismember(F.label_test, show_test));
missing = setdiff(show_test, F.label_test);
if ~isempty(missing), warning('d_report: test point(s) %s not in the FRF file', strjoin(missing, ', ')); end

figure('position', [969, 593, W, H1]);   % one column of the article (as frf_multimodel)
ax = gca;   hold on;   grid on
color = orderedcolors("gem");
tsty  = ["--" ":" "-."];
fill(ax, [f_band(1) f_band(2) f_band(2) f_band(1)], y_lim([1 1 2 2]), [0.5 0.5 0.5], ...
    'FaceAlpha', 0.12, 'EdgeColor', 'none', 'HandleVisibility', 'off');            % identification band
xline(ax, f_min, '-', 'Color', [0.35 0.35 0.35], 'LineWidth', 1, 'HandleVisibility', 'off');   % discarded below
curves = [num2cell(io(:)); num2cell(-it(:))];   % > 0: identified point, < 0: test point
for c = 1:numel(curves)
    k = curves{c};
    if k > 0
        G = F.GFRF_cell{k};   lc = color(c, :);   ls = '-';
        name = sprintf('%g kg', F.realmass(k));
    else
        G = F.GFRF_test_cell{-k};   lc = [0 0 0];   ls = tsty(mod(c - numel(io) - 1, 3) + 1);
        name = sprintf('%g kg (test)', str2double(regexp(F.label_test(-k), '^[\d.]+', 'match', 'once')));
    end
    f = G.Frequency/2/pi;   Hdb = mag2db(abs(squeeze(G.ResponseData)));   Hdb = Hdb(:);
    m = f >= f_min;
    plot(ax, f(m), Hdb(m), 'Color', lc, 'LineStyle', ls, 'LineWidth', 1, 'DisplayName', name);
    plot(ax, f(f <= f_min), Hdb(f <= f_min), 'Color', [lc 0.5], 'LineStyle', ':', 'LineWidth', 1, ...
        'HandleVisibility', 'off');                                                % discarded part: dotted, faded
end
xline(ax, f_dist, '--', 'Color', [0.2 0.2 0.2], 'LineWidth', 1, 'HandleVisibility', 'off');
ht = text(ax, sqrt(f_lim(1)*f_min), y_lim(2) - 0.05*diff(y_lim), 'discarded', 'Interpreter', 'latex', 'Rotation', 90, ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', 'FontSize', 13, 'Color', [0.15 0.15 0.15]);
set(ax, 'XScale', 'log', 'Layer', 'top');   xlim(ax, f_lim);   ylim(ax, y_lim);
xticks(ax, [10 18 40 100 200 500]);
ylabel(ax, 'Magnitude (dB)');   xlabel(ax, 'Frequency (Hz)')
fontsize(16, 'points')                   % font sizes of frf_multimodel (a_MultimodelFRFID)
ax.FontSize = 13;                        % tick labels
ax.LabelFontSizeMultiplier = 16/13;      % axis labels 16 pt
legend(ax, 'Interpreter', 'latex', 'FontSize', 13, 'NumColumns', 2, 'Location', 'south');
ht.FontSize = 13;                        % fontsize() above set it to 16
fontname(gcf, 'CMU Serif')
exportgraphics(gcf, fullfile('plots', 'frf_multimodel.pdf'), 'ContentType', 'vector')

%% 2. Identification: identified LFR vs data, residual variation and W2 (d_identificationfig)
%   Top    : measured FRF of each operating point (dashed, faded) and the identified grey-box model
%            at its identified mass theta_i (Gdm of b_lftID), solid, same colour; band Omega_b shaded.
%            Above each model peak: its natural frequency sqrt(k/theta_i)/(2 pi), integer Hz, same colour.
%   Bottom : relative residual |(R_i - Rbar)/Rbar| of each operating point, R_i = G_i/G_dm(theta_i)
%            (GLTI), Rbar = mean of the R_i (GLTImean), and |W2| (thick dashed). Below f_min:
%            discarded as in section 1 (residuals dotted and faded, line at f_min, label).
%            Band Omega_b shaded in both tiles.
%   All variables come from the b_lftID output (lftname). Output: plots/identification.pdf
f_top = [15 120];       % x-limits of the top tile (Hz)
f_bot = [10 500];       % x-limits of the bottom tile (Hz)

L = load(fullfile('Data', [lftname, '.mat']), 'GFRF_cell', 'Gdm', 'GLTI', 'GLTImean', 'W2frd', 'realmass');
[~, ops] = sort(L.realmass);   % by increasing mass (colours as in section 1)

figure('position', [969, 593, W, H2]);
color = orderedcolors("gem");
tl = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

% ----- Top: identified LFR vs data -----
ax1 = nexttile; hold on
w_id = 2*pi*logspace(log10(f_top(1)), log10(f_top(2)), 600);   % model evaluated on a fine grid
for c = 1:numel(ops)
    i = ops(c);
    utils.magplot(L.GFRF_cell{i}, 'Color', [color(c, :) .6], 'LineWidth', 0.75, 'LineStyle', '--', 'HandleVisibility', 'off');
    utils.magplot(frd(L.Gdm(i), w_id), 'Color', color(c, :), 'LineStyle', '-', 'LineWidth', 1, ...
        'HandleVisibility', 'off');
end
plot(nan, nan, 'Color', [0.4 0.4 0.4], 'LineWidth', 0.75, 'LineStyle', '--', 'DisplayName', '$G_i(j\omega)$');   % grey: legends do not always render alpha
plot(nan, nan, 'Color', [0 0 0], 'LineWidth', 1, 'LineStyle', '-', ...
    'DisplayName', '$\hat{P}_d(j\omega,\mbox{\boldmath$\rho$},\theta_i)$');
% natural frequency of each identified model, f_i = sqrt(k/theta_i)/(2 pi) (poles of Gdm(i)), written
% above its peak in the curve's colour (a label is moved up if it overlaps the previous one)
f_nat = zeros(1, numel(ops));   hf = gobjects(1, numel(ops));
for c = 1:numel(ops)
    f_nat(c) = min(damp(L.Gdm(ops(c))))/2/pi;
    pk = mag2db(abs(squeeze(freqresp(L.Gdm(ops(c)), 2*pi*f_nat(c)))));
    hf(c) = text(f_nat(c), pk + 1, sprintf('%.0f', f_nat(c)), 'Color', color(c, :), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Interpreter', 'latex');
end
fprintf('identification: natural frequencies %s Hz (%s kg)\n', mat2str(f_nat, 3), mat2str(L.realmass(ops)));
xlim(f_top)
yl = [-40 20];   % y-limits of the top tile (fixed: the frequency labels must fit below 20 dB)
hb = fill([f_band(1) f_band(2) f_band(2) f_band(1)], [yl(1) yl(1) yl(2) yl(2)], [0.5 0.5 0.5], ...
    'FaceAlpha', 0.1, 'EdgeColor', 'none', 'HandleVisibility', 'off');
uistack(hb, 'bottom');   ylim(yl)
xticks([20 30 50 75 100]); xlabel(''); ylabel('Magnitude (dB)'); grid on   % own x-range (15-120 Hz): tick labels kept
lg1 = legend('Interpreter', 'latex', 'Location', 'south');

% ----- Bottom: residual variation and uncertainty filter -----
ax2 = nexttile; hold on
for c = 1:numel(ops)
    i = ops(c);
    utils.magplot((L.GLTI(1, i) - L.GLTImean)/L.GLTImean, 'Color', color(c, :), 'LineWidth', 0.75, ...
        'HandleVisibility', 'off');
end
% below f_min (discarded, as in section 1): GLTI, GLTImean and W2 exist only from f_min up (b_lftID
% grid). The residuals there are recomputed from the measured FRFs and Gdm on the FRF grid
% (f <= f_min), dotted and faded; W2 is not defined there
fL = L.GFRF_cell{ops(1)}.Frequency;   mL = fL <= 2*pi*f_min;
R  = zeros(nnz(mL), numel(ops));
for c = 1:numel(ops)
    i = ops(c);
    Gi = squeeze(L.GFRF_cell{i}.ResponseData);   Gd = squeeze(freqresp(L.Gdm(i), fL(mL)));
    R(:, c) = Gi(mL)./Gd(:);
end
Rbar = mean(R, 2);
for c = 1:numel(ops)
    plot(fL(mL)/2/pi, mag2db(abs((R(:, c) - Rbar)./Rbar)), 'Color', [color(c, :) 0.5], 'LineStyle', ':', ...
        'LineWidth', 1, 'HandleVisibility', 'off');
end
utils.magplot(L.W2frd, 'Color', [0 0 0], 'LineWidth', 1.5, 'LineStyle', '--', 'HandleVisibility', 'off');
plot(nan, nan, '-', 'Color', [0 0 0], 'LineWidth', 0.75, 'DisplayName', '$|(R_i-\bar{R})/\bar{R}|$');
plot(nan, nan, 'Color', [0 0 0], 'LineWidth', 1.5, 'LineStyle', '--', 'DisplayName', '$|W_2|$');
xlim(f_bot); xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)'); grid on
yl = ylim;
hb2 = fill([f_band(1) f_band(2) f_band(2) f_band(1)], [yl(1) yl(1) yl(2) yl(2)], [0.5 0.5 0.5], ...
    'FaceAlpha', 0.1, 'EdgeColor', 'none', 'HandleVisibility', 'off');   % band Omega_b, as in the top tile
uistack(hb2, 'bottom');
xline(f_min, '-', 'Color', [0.35 0.35 0.35], 'LineWidth', 1, 'HandleVisibility', 'off');   % discarded below
ht2 = text(sqrt(f_bot(1)*f_min), yl(2) - 0.05*diff(yl), 'discarded', 'Interpreter', 'latex', 'Rotation', 90, ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', 'Color', [0.15 0.15 0.15]);
ylim(yl)
xticks([10 18 40 100 200 500])
lg2 = legend('Interpreter', 'latex', 'Position', [0.250763114998243, 0.377613633329218, 0.258643448083109, 0.108181817603834]);

% ----- Style -----
fontname(gcf, 'CMU Serif')
for ax = [ax1, ax2]
    ax.FontSize = 13;                      % tick labels
    ax.LabelFontSizeMultiplier = 16/13;    % axis labels 16 pt (default is 1.1x)
    ylabel(ax, '');                        % one label shared by the two tiles (as sections 3-4)
end
ylabel(tl, 'Magnitude (dB)', 'FontName', 'CMU Serif', 'FontSize', 16);
set([lg1, lg2], 'FontSize', 13)   % after the axes font size (which also resizes the legends)
ht2.FontSize = 13;
set(hf, 'FontSize', 11);   % natural-frequency labels (integer Hz), y-limits of the top tile kept
drawnow
for c = 2:numel(hf)   % by increasing mass (decreasing frequency): stack a label above an overlapping one
    for q = 1:c - 1
        e = hf(c).Extent;   eq = hf(q).Extent;
        if e(1) < eq(1) + eq(3) && eq(1) < e(1) + e(3) && e(2) < eq(2) + eq(4) && eq(2) < e(2) + e(4)
            hf(c).Position(2) = hf(c).Position(2) + (eq(2) + eq(4) - e(2));
        end
    end
end
exportgraphics(gcf, fullfile('plots', 'identification.pdf'), 'ContentType', 'vector')

%% 3. Sensitivity |S| = |1/(1 + K G_i)| of both controllers on the measured FRFs (d_summary, Task 2)
%   Top: robust controller on the raw FRFs (no compensation). Bottom: parameter-dependent (EST)
%   controller on the FRFs compensated with each operating point's own dmhat (b_lftEst GFRF), as on
%   the board. Background: W1^-1 (grey, thick solid); nominal plant of each synthesis (black dashed).
%   Test points (a_frfID, kept out of the identification): black, one line style each; EST
%   compensated with dmhat interpolated at their mass. The 1 Hz high-pass of the board is not
%   included (+1.4 deg at 40 Hz). Height H3, one shared y-label. Output: plots/sensitivity.pdf
show_test3 = strings(1, 0);   % test points shown (labels of a_frfID); strings(1, 0) = none

omega_d = 2*pi*f_dist;
E = load(fullfile('Data', [estname, '.mat']), 'GFRF', 'GFRF_raw', 'realmass', 'dm_i', 'GLFT', 'Delta');
GFRF = utils.addfreq(E.GFRF, omega_d);   GFRF_raw = utils.addfreq(E.GFRF_raw, omega_d);   realmass = E.realmass;
nOP = size(GFRF, 2);
ROB = load(fullfile('Data', 'controller', [file_rob, '.mat']), 'K_final', 'W1_frd');
PD  = load(fullfile('Data', 'controller', [file_pd,  '.mat']), 'K_final', 'W1_frd');
LR  = load(fullfile('Data', [lftname, '.mat']), 'GLFT', 'Delta', 'Gdmnom');
% test points: raw FRF, and compensated with dmhat interpolated at their mass
nT = 0;
if ~isempty(show_test3)
    I  = load(fullfile('Data', ['GFRF_iddata_', expname, '.mat']), 'GFRF_test', 'realmass_test', 'label_test');
    jT = find(ismember(I.label_test, show_test3));   nT = numel(jT);
    GT_raw = utils.addfreq(I.GFRF_test(1, jT), omega_d);   GT = GT_raw;
    mT = I.realmass_test(jT);   labT = strrep(string(I.label_test(jT)), "_", " ");
    dmhatT = interp1(realmass, E.dm_i, mT, 'linear', 'extrap');
    GnT = squeeze(freqresp(LR.Gdmnom, GT_raw.Frequency));
    for j = 1:nT
        GT.ResponseData(1, j, :) = squeeze(GT_raw.ResponseData(1, j, :)).*(1 + dmhatT(j)*GnT);
    end
    panT = {GT_raw; GT};
end

figure('position', [969, 593, W, H3]);
color = orderedcolors("gem");
tl = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
wplot = unique([GFRF.Frequency(:); omega_d + 2*pi*(-3:0.01:3).']);   % finer around f_dist
wplot = wplot(wplot >= min(GFRF.Frequency) & wplot <= max(GFRF.Frequency));
pan = {ROB.K_final, GFRF_raw;  PD.K_final, GFRF};
% nominal plants of the syntheses (dm = 0, Delta = 0), on the synthesis grid (from f_min):
% robust: LFT of b_lftID, EST: LFT of b_lftEst (compensated)
Gnom = cell(2, 1);
[nq, np] = size(LR.Delta);   Gnom{1} = LR.GLFT(np+1:end, nq+1:end);
[nq, np] = size(E.Delta);    Gnom{2} = E.GLFT(np+1:end, nq+1:end);
W1p  = {ROB.W1_frd, PD.W1_frd};   % performance weights: |S| <= 1/|W1| on the nominal plant
tsty = repmat(["--" ":" "-."], 1, nT);   % line style per test point
labTx = strings(1, nT);
for j = 1:nT
    labTx(j) = strtrim("$" + compose("%g", mT(j)) + "$ kg " + ...
        strrep(regexprep(labT(j), "^[\d.]+kg\s*", ""), "screwlesstight", "less tight"));
end
lab = "$" + compose("%g", realmass(:).') + "$ kg";   lab(realmass == 0) = "$m_a = 0$ kg";   % masses of the id
[~, ops] = sort(realmass);    % by increasing mass (colours as in sections 1 and 2)
ax = gobjects(2, 1);
for t = 1:2
    ax(t) = nexttile; hold on
    utils.magplot(inv(W1p{t}), 'Color', color(nOP+1, :), 'LineStyle', ':', 'LineWidth', 1.75, ...
        'DisplayName', '$W_1^{-1}$');   % background (drawn first): performance bound, solid grey (nominal is dashed)
    utils.magplot(inv(1 + pan{t, 1}*Gnom{t}), 'Color', [0 0 0], 'LineStyle', '-.', 'LineWidth', 1, 'DisplayName', 'nominal');
    for c = 1:nOP
        i  = ops(c);
        Gi = interp(pan{t, 2}(i), wplot);
        utils.magplot(inv(1 + pan{t, 1}*Gi), 'Color', color(c, :), 'LineWidth', 1, 'DisplayName', lab(i));
    end
    for j = 1:nT   % test points: black, one line style each
        Gj = interp(panT{t}(j), wplot(wplot >= min(panT{t}.Frequency) & wplot <= max(panT{t}.Frequency)));
        utils.magplot(inv(1 + pan{t, 1}*Gj), 'Color', 'k', 'LineStyle', tsty(j), 'LineWidth', 1, ...
            'DisplayName', "test " + labTx(j));
    end
    xlim([10 500]); grid on
    % hx = xline(f_min, '-', 'Color', [0.35 0.35 0.35], 'LineWidth', 1, 'HandleVisibility', 'off');   % f_min, as in sections 1-2
    % uistack(hx, 'bottom');
    xticks([10 f_min f_dist 100 200 500])
    legend off
end
xlabel(ax(1), ''); xticklabels(ax(1), {});
xlabel(ax(2), 'Frequency (Hz)');
linkaxes(ax, 'y');
ylim(ax(1), [-60 15]);   yticks(ax(1), -60:20:0);   yticks(ax(2), -60:20:0);   % limits linked, ticks per axes
% legend in the empty lower-left part of the bottom tile (below the curves, left of the notch)
lg = legend(ax(2), 'Interpreter', 'latex', 'Location', 'southeast', 'NumColumns', 2);
lg.ItemTokenSize = [12 18];   % shorter line samples
fontname(gcf, 'CMU Serif')
for t = 1:2
    ax(t).FontSize = 16;
    ax(t).LabelFontSizeMultiplier = 1;
    ylabel(ax(t), '');   % utils.magplot labels every axes: only the shared label below
end
ylabel(tl, 'Magnitude (dB)', 'FontName', 'CMU Serif', 'FontSize', 16);   % one label for both tiles (per-tile labels overhang at H3)
lg.FontSize = 13;   % after the axes font size (which also resizes the legend)
exportgraphics(gcf, fullfile('plots', 'sensitivity.pdf'), 'ContentType', 'vector')

%% 4. Measured vs predicted sensitivity at the mass extremes (d_expcompare)
%   One panel per controller (top robust, bottom parameter-dependent), the two extreme masses of the
%   identification (0 and 7.6 kg: largest spread of the robust controller). Measured: |S| = H_cl/H_ol
%   from the closed-loop sweeps (same sweep as the disturbance, open loop then the two controllers;
%   tfestimate, 2 s Hann windows), solid, semi-transparent, behind; 40 Hz sine tests (closed/open amplitude, 1 s windows,
%   median over the settled part), markers: the sweep under-resolves the 40 Hz notch (0.5 Hz bins).
%   Predicted: 1/(1 + K*HP*G_i) on the measured FRF of that mass (robust: raw FRF; EST: compensated
%   with its dmhat, as on the board), HP = 1 Hz high-pass of the board, dashed, opaque, on top.
%   Recordings: Data/Experiments/16122026_test2_* (README). Output: plots/exp_vs_th.pdf
exp_dir    = fullfile('Data', 'Experiments', '16122026_test2_newsim38l_Krob-o16-44dB_Kparvar-o16-50dB-eta0.05_hp1Hz');
exp_mass   = [0 7.6];                                                        % kg, identified points
exp_sweep  = ["0kg_sswp_paramvar_rob.mat", "7.6kg_sswp_paramvar_rob.mat"];   % one per mass
exp_order  = {["open" "est" "robust"], ["open" "est" "robust"]};             % sweeps in each recording
exp_sine   = {["0kg_sine_rob.mat" "0kg_sine_paramvar.mat"], ["7.6kg_sine_rob.mat" "7.6kg_sine_paramvar.mat"]};   % robust, EST
hp_fc      = 1;                                                              % high-pass of the board (Hz)
% (3.8 kg: "3.8kg_sswep_rob_paramvar.mat", order ["open" "robust" "est"], sines 3.8kg_sine_rob / _paramvar)

omega_d = 2*pi*f_dist;
E   = load(fullfile('Data', [estname, '.mat']), 'GFRF', 'GFRF_raw', 'realmass');
ROB = load(fullfile('Data', 'controller', [file_rob, '.mat']), 'K_final');
PD  = load(fullfile('Data', 'controller', [file_pd,  '.mat']), 'K_final');
Ts  = ROB.K_final.Ts;
HP  = 1;   if hp_fc > 0, HP = c2d(tf([1 0], [1 2*pi*hp_fc]), Ts, 'tustin'); end
Kb  = {ROB.K_final*HP, PD.K_final*HP};                % robust, EST, as on the board
[~, ops] = sort(E.realmass);                          % colours as in sections 1-3 (by increasing mass)
color = orderedcolors("gem");

nM = numel(exp_mass);
Smeas = cell(nM, 2);   Ssine = nan(nM, 2);   Gc = cell(nM, 2);   cidx = zeros(1, nM);
for k = 1:nM
    i = find(abs(E.realmass - exp_mass(k)) < 1e-6, 1);
    if isempty(i), error('d_report: %g kg is not an identified operating point', exp_mass(k)); end
    cidx(k) = find(ops == i);
    Gc{k, 1} = utils.addfreq(E.GFRF_raw(i), omega_d);   Gc{k, 2} = utils.addfreq(E.GFRF(i), omega_d);
    % sweeps: segments of nonzero command separated by > 1 s
    fsw = fullfile(exp_dir, exp_sweep(k));
    R = load(fsw);   vn = fieldnames(R);   t = R.(vn{1}).X.Data(:);   fs = 1/median(diff(t));
    [y, d] = utils.loadexp(fsw);
    idx = find(abs(d) > 1e-4);   br = [0; find(diff(idx) > fs); numel(idx)];
    if numel(br) - 1 < numel(exp_order{k}), error('d_report: %d sweeps in %s', numel(br) - 1, fsw); end
    nfft = round(2*fs);   H = cell(1, numel(exp_order{k}));
    for sg = 1:numel(exp_order{k})
        kk = idx(br(sg) + 1):idx(br(sg + 1));
        [H{sg}, fS] = tfestimate(d(kk), y(kk), hann(nfft), nfft/2, nfft, fs);
    end
    Hol = H{exp_order{k} == "open"};
    Smeas{k, 1} = H{exp_order{k} == "robust"}./Hol;   Smeas{k, 2} = H{exp_order{k} == "est"}./Hol;
    % 40 Hz sines: amplitude at f_dist in 1 s windows, closed / open loop
    for c = 1:2
        [ys, ds, us] = utils.loadexp(fullfile(exp_dir, exp_sine{k}(c)));
        nw = floor(numel(ys)/fs);   A = nan(nw, 1);   Ud = A;   Dd = A;
        for w = 1:nw
            kw = (w - 1)*round(fs) + (1:round(fs));
            ph = exp(-1j*omega_d*(kw(:) - 1)/fs);
            A(w) = 2*abs(mean(ys(kw).*ph));   Ud(w) = std(us(kw));   Dd(w) = std(ds(kw));
        end
        dist = Dd > 0.5*max(Dd);
        OL = dist & Ud < 1e-4;   CL = find(dist & Ud > 1e-2);
        CL = CL(3:end-1);        % settled closed-loop windows (switching transients out)
        if any(OL) && numel(CL) > 0, Ssine(k, c) = median(A(CL))/median(A(OL)); end
    end
end

figure('position', [969, 593, W, H3]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = gobjects(2, 1);
mS = fS >= 10 & fS <= 500;
ctrlname = ["robust" "EST"];
for c = 1:2
    ax(c) = nexttile; hold on
    for k = 1:nM
        col = color(cidx(k), :);
        lab = "$" + compose("%g", exp_mass(k)) + "$ kg";   if exp_mass(k) == 0, lab = "$m_a = 0$ kg"; end
        plot(fS(mS), mag2db(abs(Smeas{k, c}(mS))), 'Color', col + 0.5*(1 - col), 'LineWidth', 1.5, ...
            'HandleVisibility', 'off');                        % measured: solid, colour mixed 50 % with white (no alpha: overlaps do not darken), behind
        utils.magplot(inv(1 + Kb{c}*Gc{k, c}), 'Color', col, 'LineStyle', '-.', 'LineWidth', 1, ...
            'HandleVisibility', 'off');                        % prediction: dashed, opaque (on top)
        plot(nan, nan, '-', 'Color', col, 'LineWidth', 1.25, 'DisplayName', lab);   % legend: colour = mass
        plot(f_dist, mag2db(Ssine(k, c)), 'x', 'Color', col, 'MarkerSize', 8, 'LineWidth', 1.5, ...   % thin cross: curves stay visible
            'HandleVisibility', 'off');
        fprintf('d_report: %g kg, %s: |S(%g Hz)| sine %.1f dB, predicted %.1f dB\n', exp_mass(k), ...
            ctrlname(c), f_dist, mag2db(Ssine(k, c)), ...
            mag2db(abs(squeeze(interp(inv(1 + Kb{c}*Gc{k, c}), omega_d).ResponseData))));
    end
    % legend: line style = source
    plot(nan, nan, '-', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.5, 'DisplayName', 'measured');   % grey: legends do not always render alpha
    plot(nan, nan, '-.', 'Color', [0 0 0], 'LineWidth', 1, 'DisplayName', 'predicted');
    plot(nan, nan, 'x', 'Color', 'k', 'MarkerSize', 8, 'LineWidth', 1.5, 'DisplayName', 'sine');
    % hx = xline(f_min, '-', 'Color', [0.35 0.35 0.35], 'LineWidth', 1, 'HandleVisibility', 'off');   % as in sections 1-3
    % uistack(hx, 'bottom');
    set(gca, 'XScale', 'log');   xlim([10 500]);   grid on
    xticks([10 f_min f_dist 100 200 500])
    legend off
end
xlabel(ax(1), ''); xticklabels(ax(1), {});
xlabel(ax(2), 'Frequency (Hz)');
linkaxes(ax, 'y');
ylim(ax(1), [-60 15]);   yticks(ax(1), -60:20:0);   yticks(ax(2), -60:20:0);
% legend in the lower-left part of the top tile (robust: no deep notch there)
lg = legend(ax(2), 'Interpreter', 'latex', 'Location', 'southeast', 'NumColumns', 2);
lg.ItemTokenSize = [12 18];
fontname(gcf, 'CMU Serif')
for t = 1:2
    ax(t).FontSize = 16;
    ax(t).LabelFontSizeMultiplier = 1;
    ylabel(ax(t), '');   % utils.magplot labels every axes: only the shared label below
end
ylabel(tl, 'Magnitude (dB)', 'FontName', 'CMU Serif', 'FontSize', 16);   % one label for both tiles (per-tile labels overhang at H3)
lg.FontSize = 13;
exportgraphics(gcf, fullfile('plots', 'exp_vs_th.pdf'), 'ContentType', 'vector')

%% 5. Nyquist plots near -1: stability margin on every measured FRF (identified points + 5.9 kg)
%   L_i = K C_i G_i on the measured FRFs, positive frequencies (10-500 Hz), zoomed on the critical
%   point. Left: robust (C_i = 1, raw FRF). Right: parameter-dependent (C_i = 1 + dmhat_i Gnom: FRF
%   compensated with its dmhat, b_lftEst GFRF; 5.9 kg with dmhat interpolated at its mass, as on the
%   board). Grey dashed circle: |1 + L| = m_ref around -1 (modulus margin of the design choice).
%   5.9 kg: closest point to -1 marked, with its distance min|1+L| written above the segment.
%   No high-pass (as the tables, d_summary). Grid of utils.nyquistcheck: the FRFs interpolated on
%   n_interp linear points (no extrapolation), refined around the narrow poles of K (zeta < 0.05);
%   K evaluated exactly on it. N = encirclements of -1 (winding of 1 + L over -w..w), printed.
%   Output: plots/nyquist.pdf
test5    = "5.9kg_left_test2";   % test point shown (a_frfID label): the 5.9 kg mounting of the experiments
m_ref    = 0.4;                  % radius of the reference circle around -1
zoom_re  = [-2.6 0.6];           % axes limits (real, imaginary)
zoom_im  = [-1.6 1.6];
n_interp = 5000;                 % linear points of the interpolated grid (utils.nyquistcheck default)
tol_draw = 0.003;                % drawn curves: only the part in the zoom window, points >= tol_draw
                                 % apart (~0.2 px; utils.thinpath, smaller pdf). Margins/N on the full grid

omega_d = 2*pi*f_dist;
E   = load(fullfile('Data', [estname, '.mat']), 'GFRF', 'GFRF_raw', 'realmass', 'dm_i');
LR  = load(fullfile('Data', [lftname, '.mat']), 'Gdmnom');
I   = load(fullfile('Data', ['GFRF_iddata_', expname, '.mat']), 'GFRF_test', 'realmass_test', 'label_test');
ROB = load(fullfile('Data', 'controller', [file_rob, '.mat']), 'K_final');
PD  = load(fullfile('Data', 'controller', [file_pd,  '.mat']), 'K_final');
jT  = find(I.label_test == test5, 1);
if isempty(jT), error('d_report: test point %s not in the FRF file', test5); end
GT_raw = I.GFRF_test(1, jT);   mT = I.realmass_test(jT);
dmhatT = interp1(E.realmass, E.dm_i, mT, 'linear');
GT = GT_raw;
GT.ResponseData(1, 1, :) = squeeze(GT_raw.ResponseData).*(1 + dmhatT*squeeze(freqresp(LR.Gdmnom, GT_raw.Frequency)));
fprintf('d_report: %s, dmhat interpolated at %g kg = %.4f\n', test5, mT, dmhatT);

% grid of utils.nyquistcheck: linear over the measured range of G, plus the points around K's poles
wgrid = @(G, n, wK) unique([linspace(min(G.Frequency), max(G.Frequency), n).'; ...
                            wK(wK >= min(G.Frequency) & wK <= max(G.Frequency))]);
nenc  = @(L) round(sum(diff(unwrap(angle(1 + [conj(flipud(L(:))); L(:)]))))/(2*pi));   % encirclements of -1 (winding of 1 + L)
Gs  = {E.GFRF_raw, E.GFRF};   GTs = {GT_raw, GT};   Ks = {ROB.K_final, PD.K_final};
ttl = ["Robust", "Param.-dependent"];
[~, ops] = sort(E.realmass);
color = orderedcolors("gem");
figure('position', [969, 593, W, 240]);
tl = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = gobjects(1, 2);   hL = gobjects(2, numel(ops) + 1);   % line handles (legends split over the panels)
for t = 1:2
    ax(t) = nexttile; hold on; grid on
    ph = linspace(0, 2*pi, 200);
    hC = plot(-1 + m_ref*cos(ph), m_ref*sin(ph), '--', 'Color', [0.6 0.6 0.6], 'LineWidth', 1, ...
        'DisplayName', sprintf('$|1+L| = %g$', m_ref));   % reference circle (in the right legend)
    % grid: n_interp linear points over the measured range + dense points around K's narrow poles
    K = Ks{t};   pK = pole(K);   sK = log(pK)/K.Ts;   wn = abs(sK);   zK = -real(sK)./max(wn, eps);
    w_K = [];
    for q = find(imag(sK) > 0 & zK < 0.05).'
        w_K = [w_K; wn(q) + max(30*max(zK(q), 1e-4)*wn(q), 2*pi*2)*linspace(-1, 1, 4001).']; %#ok<AGROW>
    end
    Lgrid = @(G) deal(squeeze(freqresp(K, wgrid(G, n_interp, w_K))).*squeeze(interp(G, wgrid(G, n_interp, w_K)).ResponseData), ...
                      wgrid(G, n_interp, w_K)/2/pi);
    for c = 1:numel(ops)
        i = ops(c);
        [Li, fL] = Lgrid(Gs{t}(1, i));
        m = fL >= 10;
        lab = "$" + compose("%g", E.realmass(i)) + "$ kg";
        [xd, yd] = utils.thinpath(real(Li(m)), imag(Li(m)), zoom_re, zoom_im, tol_draw);
        hL(t, c) = plot(xd, yd, 'Color', color(c, :), 'LineWidth', 1, 'DisplayName', lab);
        fprintf('d_report: %s, %g kg: min|1+L| = %.2f, N = %d\n', ttl(t), E.realmass(i), min(abs(1 + Li(m))), nenc(Li(m)));
    end
    [LT, fT] = Lgrid(GTs{t});   m = fT >= 10;
    [xd, yd] = utils.thinpath(real(LT(m)), imag(LT(m)), zoom_re, zoom_im, tol_draw);
    hL(t, end) = plot(xd, yd, 'k--', 'LineWidth', 1, 'DisplayName', "$" + compose("%g", mT) + "$ kg$^\dagger$");
    [mmin, kmin] = min(abs(1 + LT(m)));   fm = fT(m);
    fprintf('d_report: %s, %s: min|1+L| = %.2f at %.0f Hz, N = %d\n', ttl(t), test5, mmin, fm(kmin), nenc(LT(m)));
    % 5.9 kg only: closest point to -1 and its distance (the identified points are covered by the circle)
    LTm = LT(m);   Lk = LTm(kmin);
    plot([-1 real(Lk)], [0 imag(Lk)], 'k-', 'LineWidth', 0.75, 'HandleVisibility', 'off');
    plot(real(Lk), imag(Lk), 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 3, 'HandleVisibility', 'off');
    text((real(Lk) - 1)/2, min(imag(Lk), 0) - 0.08, sprintf('%.2f', mmin), 'Interpreter', 'latex', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', 11, 'Tag', 'mlabel');   % inside the circle, below the segment (empty there)
    plot(-1, 0, 'k+', 'MarkerSize', 8, 'LineWidth', 1.25, 'HandleVisibility', 'off');
    axis equal;   xlim(zoom_re);   ylim(zoom_im);
    title(ttl(t), 'FontWeight', 'normal');
    xlabel('Re');
    if t == 1, ylabel('Im'); else, yticklabels({}); end
end
% legend split over the two panels, in their empty lower-left corners (Re < -1.4): left the
% three lightest masses, right the heaviest, the 5.9 kg test point and the reference circle
nl = numel(ops);
lg = [legend(ax(1), hL(1, 1:nl-1), 'Interpreter', 'latex', 'Location', 'southwest'), ...
      legend(ax(2), [hL(2, nl:end), hC], 'Interpreter', 'latex', 'Location', 'southwest')];
set(lg, 'ItemTokenSize', [12 18])
fontname(gcf, 'CMU Serif')
for t = 1:2
    ax(t).FontSize = 13;
    ax(t).LabelFontSizeMultiplier = 16/13;
    ax(t).TitleFontSizeMultiplier = 1;
end
set(lg, 'FontSize', 13)
set(findobj(gcf, 'Tag', 'mlabel'), 'FontSize', 11)   % fontname/FontSize above leave it, kept explicit
exportgraphics(gcf, fullfile('plots', 'nyquist.pdf'), 'ContentType', 'vector')


%% 5b. Check (not for the paper): whole Nyquist curves, magnitude compressed, after section 5
%   Same L_i, grid and controllers as section 5 (run it first). Each point is drawn at radius
%   log10(1 + |L|) with the phase of L: a radial, monotone map of the plane, so the winding around
%   -1 (drawn at -log10(2)) is that of the true plot, but the 40 Hz loops (|L| up to ~300) and the
%   region around -1 fit in one view. Solid: positive frequencies from 10 Hz up to the Nyquist
%   frequency; dotted: the mirror (negative frequencies), closing the contour whose winding is N.
%   Grey circle: |L| = 1. Output: plots/nyquist_full_check.pdf
cmp = @(L) L./max(abs(L), eps).*log10(1 + abs(L));    % compressed magnitude, same phase
figure('Name', 'Nyquist check, compressed magnitude', 'position', [100, 100, 1000, 500]);
tlc = tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
for t = 1:2
    nexttile;   hold on;   grid on;   axis equal
    K = Ks{t};   pK = pole(K);   sK = log(pK)/K.Ts;   wn = abs(sK);   zK = -real(sK)./max(wn, eps);
    w_K = [];
    for q = find(imag(sK) > 0 & zK < 0.05).'
        w_K = [w_K; wn(q) + max(30*max(zK(q), 1e-4)*wn(q), 2*pi*2)*linspace(-1, 1, 4001).']; %#ok<AGROW>
    end
    ph = linspace(0, 2*pi, 400);
    plot(log10(2)*cos(ph), log10(2)*sin(ph), '-', 'Color', [0.7 0.7 0.7], 'HandleVisibility', 'off');   % |L| = 1
    GG = [arrayfun(@(i) Gs{t}(1, i), ops(:).', 'UniformOutput', false), {GTs{t}}];
    lab = [compose("%g kg", E.realmass(ops(:).')), compose("%g kg (test)", mT)];
    for c = 1:numel(GG)
        w = wgrid(GG{c}, n_interp, w_K);   f = w/2/pi;
        L = squeeze(freqresp(K, w)).*squeeze(interp(GG{c}, w).ResponseData);
        L = L(f >= 10);
        if c <= numel(ops), lc = color(c, :);   lw = 0.75;   else, lc = [0 0 0];   lw = 1.5; end
        z = cmp(L);
        plot(real(z), imag(z), '-', 'Color', lc, 'LineWidth', lw, 'DisplayName', ...
            sprintf('%s: N = %d, min|1+L| = %.2f', lab(c), nenc(L), min(abs(1 + L))));
        plot(real(z), -imag(z), ':', 'Color', lc, 'LineWidth', lw, 'HandleVisibility', 'off');   % mirror
        plot(real(z(1)), imag(z(1)), 'o', 'Color', lc, 'MarkerSize', 4, 'HandleVisibility', 'off');   % 10 Hz
    end
    plot(-log10(2), 0, 'r+', 'MarkerSize', 12, 'LineWidth', 2, 'DisplayName', '-1');
    title(ttl(t) + ": L compressed to radius log_{10}(1+|L|)");
    xlabel('Re');   ylabel('Im');
    legend('Location', 'southoutside', 'Interpreter', 'none');
end
exportgraphics(gcf, fullfile('plots', 'nyquist_full_check.pdf'), 'ContentType', 'vector')
