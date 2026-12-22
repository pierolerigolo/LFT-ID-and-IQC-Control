%% paper_figures  -  All figures and tables of the paper, from saved results only
%
%   Nothing is identified or synthesised here: the script reads the FRFs, LFRs and
%   controllers (data_dir) and the closed-loop recordings (Data/raw/experiments).
%   data_dir = 'Data/paper' (default): the exact files of the paper (backup, see README.md)
%   data_dir = 'Data'                : the outputs of your own run of main.m
%   Each section makes one figure and can be run on its own after the Config section
%   (Ctrl+Enter). Figures: 442 px wide (one column), CMU Serif, LaTeX labels.
%
%   Outputs (plots/ and results/):
%     1  frf_multimodel.pdf   Fig. 5   measured FRFs G_i of the four operating points
%     2  identification.pdf   Fig. 6   identified model vs measured FRFs over Omega_b (top),
%                                      residual deviation and W2 (bottom)
%     3  sensitivity.pdf      Fig. 8   S_i of both controllers on the measured FRFs
%     4  exp_vs_th.pdf        Fig. 11  measured vs predicted sensitivity (0 and 7.6 kg)
%     5  nyquist.pdf          Fig. 9   Nyquist plots of L_i = K C_i G_i near -1 (+ 5.9 kg)
%     6  time_on_off.pdf      Fig. 10  payload acceleration at 7.6 kg, controller switched on
%     7  results_tables.tex   Table 1 (synthesis) and Table 2 (measured / predicted |S(40 Hz)|),
%                             compared with the values of the paper at the end
%   The versions of the paper are in Data/paper/figures (reference for a comparison).

clear; close all; clc
here = fileparts(mfilename('fullpath'));   if ~isempty(here), cd(here); end   % paths are relative
for d = ["plots" "results"], if ~exist(d, 'dir'), mkdir(d); end, end

%% Config (shared by all sections)
data_dir = fullfile('Data', 'paper');    % 'Data/paper': files of the paper; 'Data': your own run of main.m
exp_dir  = fullfile('Data', 'raw', 'experiments');   % closed-loop recordings (see README.md)
expname = 'newsim38l_etfe_nat';          % identification (main.m)
f_min   = 18;                            % lower end of the synthesis grid (Hz), main.m
f_max   = 500;                           % upper end of the synthesis grid (Hz, Nyquist)
f_dist  = 40;                            % disturbance frequency (Hz), main.m
% Figure sizes in layout pixels. The figures of the paper were laid out on a Mac, where MATLAB
% counts 72 px per inch: one figure pixel = 1 pt, so a W = 442 px figure is 442 pt wide around
% fonts of 13-16 pt. Windows counts 96 px per inch (1 px = 0.75 pt): the same pixel sizes give a
% figure 0.75x as wide around the same fonts, so the text looks larger. The figures are therefore
% created in points (size_px*pt_per_px): same layout on every screen. (The Mac's Retina export also
% halved the whole PDF, fonts included: the files of the paper are about half this size, with the
% same look; LaTeX scales them to the column width anyway.)
% Value on every machine (Windows, Mac, Retina or not): pt_per_px = 1. The figures are created in
% points, so the screen no longer matters; pt_per_px only scales the layout (1 = that of the paper).
pt_per_px = 1;                           % points per layout pixel (1: layout of the paper)
if ~any(strcmpi(listfonts, 'CMU Serif'))   % the figures of the paper use CMU Serif
    warning(['paper_figures: font CMU Serif not installed: MATLAB falls back to a sans-serif font ' ...
        '(other look and tick spacing). Install it (e.g. CTAN cm-unicode, the .otf files) and restart MATLAB'])
end
W       = 442;                           % figure width (px): one column of the article
H1      = 211;                           % height (px) of a one-panel figure (frf_multimodel)
H2      = 330;                           % height (px) of a two-panel figure (identification; time figure
                                         % matched to one tile of it)
H3      = 290;                           % height (px) of the sensitivity figures (sections 3 and 4),
                                         % one y-label shared by the two tiles
newfig  = @(H) figure('Units', 'points', 'Position', [100, 100, W, H]*pt_per_px);   % W x H layout px
f_band  = [25 75];                       % Omega_b (Hz): fb_min, fb_max in +pipeline/b_lfrID.m
lfr       = ['LFR_', expname, '_', num2str(f_dist), 'hz_fmin', num2str(f_min), '_hyb_d', num2str(f_dist)];   % b_lfrID output (G)
lfr_theta = [lfr, '_theta'];                                       % b_lfrTheta output (G^theta)
% controllers of the paper (and of the experiments)
file_Krob  = ['Krob_',  lfr,       '_order16_40hz_-44db_eta0_1.00_eta_1.20'];   % robust K
file_Kpdep = ['Kpdep_', lfr_theta, '_order16_40hz_-50db_eta0_0.05_eta_0.41'];   % parameter-dependent K
test59   = "5.9kg_left_test2";           % a_frfID test point: 5.9 kg mounted as in the sine tests
if ~isempty(dir(fullfile(data_dir, 'GFRF_iddata_*.mat')))   % saved with the names of the earlier code
    error('paper_figures: %s holds old-format files: run convert_saved_names(''%s'') once first', data_dir, data_dir);
end

%% 1. Measured FRF of each operating point (a_frfID output)
%   Magnitude of the measured FRFs. Shaded: Omega_b, band of the grey-box fit of P^ (fb_min..fb_max
%   of b_lfrID). Below f_min: discarded (low coherence, not used in the identification): no patch (one
%   shaded band only), curves dotted and faded, solid line at f_min, label. Dashed: attenuation
%   frequency f_dist. Identified operating points
%   in colour, test points (kept out of the identification) in black, one line style each.
show_test = strings(1, 0);               % test points shown (labels of a_frfID); strings(1, 0) = none
f_lim     = [10 500];                    % x-limits (Hz)
y_lim     = [-50 15];                    % y-limits (dB)

F = load(fullfile(data_dir, ['FRF_', expname, '.mat']), ...
    'Gi_cell', 'm_a', 'label', 'Gi_test_cell', 'label_test');
[~, io] = sort(F.m_a);              % operating points by increasing mass
it = find(ismember(F.label_test, show_test));
missing = setdiff(show_test, F.label_test);
if ~isempty(missing), warning('paper_figures: test point(s) %s not in the FRF file', strjoin(missing, ', ')); end

newfig(H1);   % one column of the article (as frf_multimodel)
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
        G = F.Gi_cell{k};   lc = color(c, :);   ls = '-';
        name = sprintf('%g kg', F.m_a(k));
    else
        G = F.Gi_test_cell{-k};   lc = [0 0 0];   ls = tsty(mod(c - numel(io) - 1, 3) + 1);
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

%% 2. Identification: identified LFR vs data, residual variation and W2
%   Top    : measured FRF of each operating point (dashed, faded) and the identified grey-box model
%            at its identified theta_i (Pd_i of b_lfrID), solid, same colour; band Omega_b shaded.
%            Above each model peak: its natural frequency sqrt(k/theta_i)/(2 pi), integer Hz, same colour.
%   Bottom : relative deviation |(R_i - Rbar)/Rbar| of each operating point, R_i = G_i/P^d(theta_i)
%            (eq. (8)), Rbar = average of the R_i, and |W2| (thick dashed). Below f_min:
%            discarded as in section 1 (residuals dotted and faded, line at f_min, label).
%            Band Omega_b shaded in both tiles.
%   All variables come from the b_lfrID output (lfr). Output: plots/identification.pdf
f_top = [15 120];       % x-limits of the top tile (Hz)
f_bot = [10 500];       % x-limits of the bottom tile (Hz)

L = load(fullfile(data_dir, [lfr, '.mat']), 'Gi_cell', 'Pd_i', 'Ri', 'Rbar', 'W2_frd', 'm_a');
[~, ops] = sort(L.m_a);   % by increasing mass (colours as in section 1)

newfig(H2);
color = orderedcolors("gem");
tl = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

% ----- Top: identified LFR vs data -----
ax1 = nexttile; hold on
w_id = 2*pi*logspace(log10(f_top(1)), log10(f_top(2)), 600);   % model evaluated on a fine grid
for c = 1:numel(ops)
    i = ops(c);
    utils.magplot(L.Gi_cell{i}, 'Color', [color(c, :) .6], 'LineWidth', 0.75, 'LineStyle', '--', 'HandleVisibility', 'off');
    utils.magplot(frd(L.Pd_i(i), w_id), 'Color', color(c, :), 'LineStyle', '-', 'LineWidth', 1, ...
        'HandleVisibility', 'off');
end
plot(nan, nan, 'Color', [0.4 0.4 0.4], 'LineWidth', 0.75, 'LineStyle', '--', 'DisplayName', '$G_i(j\omega)$');   % grey: legends do not always render alpha
plot(nan, nan, 'Color', [0 0 0], 'LineWidth', 1, 'LineStyle', '-', ...
    'DisplayName', '$\hat{P}_d(j\omega,\mbox{\boldmath$\rho$},\theta_i)$');
% natural frequency of each identified model, f_i = sqrt(k/theta_i)/(2 pi) (poles of Pd_i(i)), written
% above its peak in the curve's colour (a label is moved up if it overlaps the previous one)
f_nat = zeros(1, numel(ops));   hf = gobjects(1, numel(ops));
for c = 1:numel(ops)
    f_nat(c) = min(damp(L.Pd_i(ops(c))))/2/pi;
    pk = mag2db(abs(squeeze(freqresp(L.Pd_i(ops(c)), 2*pi*f_nat(c)))));
    hf(c) = text(f_nat(c), pk + 1, sprintf('%.0f', f_nat(c)), 'Color', color(c, :), ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Interpreter', 'latex');
end
fprintf('identification: natural frequencies %s Hz (%s kg)\n', mat2str(f_nat, 3), mat2str(L.m_a(ops)));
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
    utils.magplot((L.Ri(1, i) - L.Rbar)/L.Rbar, 'Color', color(c, :), 'LineWidth', 0.75, ...
        'HandleVisibility', 'off');
end
% below f_min (discarded, as in section 1): Ri, Rbar and W2 exist only from f_min up (b_lfrID
% grid). The residuals there are recomputed from the measured FRFs and Pd_i on the FRF grid
% (f <= f_min), dotted and faded; W2 is not defined there
fL = L.Gi_cell{ops(1)}.Frequency;   mL = fL <= 2*pi*f_min;
R  = zeros(nnz(mL), numel(ops));
for c = 1:numel(ops)
    i = ops(c);
    Gw = squeeze(L.Gi_cell{i}.ResponseData);   Gd = squeeze(freqresp(L.Pd_i(i), fL(mL)));
    R(:, c) = Gw(mL)./Gd(:);
end
Rbar = mean(R, 2);
for c = 1:numel(ops)
    plot(fL(mL)/2/pi, mag2db(abs((R(:, c) - Rbar)./Rbar)), 'Color', [color(c, :) 0.5], 'LineStyle', ':', ...
        'LineWidth', 1, 'HandleVisibility', 'off');
end
utils.magplot(L.W2_frd, 'Color', [0 0 0], 'LineWidth', 1.5, 'LineStyle', '--', 'HandleVisibility', 'off');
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

%% 3. Sensitivity |S| = |1/(1 + K G_i)| of both controllers on the measured FRFs
%   S_i = 1/(1 + G_i C_i K) (Fig. 7). Top: robust controller, C_i = 1. Bottom: parameter-dependent
%   controller, C_i = 1 + a P22 dtheta_hat_i with each operating point's own estimate (GiCi), as on
%   the board. Background: W1^-1 (grey, thick solid); nominal plant of each synthesis (black dashed).
%   Test points (a_frfID, kept out of the identification): black, one line style each;
%   param.-dependent with dtheta_hat interpolated at their mass. The 1 Hz high-pass of the board is not
%   included (+1.4 deg at 40 Hz). Height H3, one shared y-label. Output: plots/sensitivity.pdf
show_test3 = strings(1, 0);   % test points shown (labels of a_frfID); strings(1, 0) = none

omega_d = 2*pi*f_dist;
E = load(fullfile(data_dir, [lfr_theta, '.mat']), 'GiCi', 'Gi', 'm_a', 'dtheta_i', 'a', 'G', 'Delta');
GiCi = utils.addfreq(E.GiCi, omega_d);   Gi = utils.addfreq(E.Gi, omega_d);   m_a = E.m_a;
nOP = size(GiCi, 2);
ROB = load(fullfile(data_dir, 'controller', [file_Krob, '.mat']), 'K', 'W1_frd');
PDEP  = load(fullfile(data_dir, 'controller', [file_Kpdep,  '.mat']), 'K', 'W1_frd');
LR  = load(fullfile(data_dir, [lfr, '.mat']), 'G', 'Delta', 'P22');
% test points: G and G C, dtheta_hat interpolated at their mass
nT = 0;
if ~isempty(show_test3)
    I  = load(fullfile(data_dir, ['FRF_', expname, '.mat']), 'Gi_test', 'm_a_test', 'label_test');
    jT = find(ismember(I.label_test, show_test3));   nT = numel(jT);
    GiT = utils.addfreq(I.Gi_test(1, jT), omega_d);   GiCiT = GiT;
    mT = I.m_a_test(jT);   labT = strrep(string(I.label_test(jT)), "_", " ");
    dtheta_hatT = interp1(m_a, E.dtheta_i, mT, 'linear', 'extrap');
    P22T = squeeze(freqresp(LR.P22, GiT.Frequency));
    for j = 1:nT
        GiCiT.ResponseData(1, j, :) = squeeze(GiT.ResponseData(1, j, :)).*(1 + E.a*dtheta_hatT(j)*P22T);
    end
    panT = {GiT; GiCiT};
end

newfig(H3);
color = orderedcolors("gem");
tl = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
wplot = unique([GiCi.Frequency(:); omega_d + 2*pi*(-3:0.01:3).']);   % finer around f_dist
wplot = wplot(wplot >= min(GiCi.Frequency) & wplot <= max(GiCi.Frequency));
pan = {ROB.K, Gi;  PDEP.K, GiCi};
% nominal plants G0 = P22 Rbar of the syntheses (dtheta = 0, Delta2 = 0), on Omega_s (from f_min):
% G of b_lfrID (robust) and G^theta of b_lfrTheta (param.-dependent)
G0 = cell(2, 1);
[nq, np] = size(LR.Delta);   G0{1} = LR.G(np+1:end, nq+1:end);
[nq, np] = size(E.Delta);    G0{2} = E.G(np+1:end, nq+1:end);
W1p  = {ROB.W1_frd, PDEP.W1_frd};   % performance weights: |S| <= 1/|W1| on the nominal plant
tsty = repmat(["--" ":" "-."], 1, nT);   % line style per test point
labTx = strings(1, nT);
for j = 1:nT
    labTx(j) = strtrim("$" + compose("%g", mT(j)) + "$ kg " + ...
        strrep(regexprep(labT(j), "^[\d.]+kg\s*", ""), "screwlesstight", "less tight"));
end
lab = "$" + compose("%g", m_a(:).') + "$ kg";   lab(m_a == 0) = "$m_a = 0$ kg";   % masses of the id
[~, ops] = sort(m_a);    % by increasing mass (colours as in sections 1 and 2)
ax = gobjects(2, 1);
for t = 1:2
    ax(t) = nexttile; hold on
    utils.magplot(inv(W1p{t}), 'Color', color(nOP+1, :), 'LineStyle', ':', 'LineWidth', 1.75, ...
        'DisplayName', '$W_1^{-1}$');   % background (drawn first): performance bound, solid grey (nominal is dashed)
    utils.magplot(inv(1 + pan{t, 1}*G0{t}), 'Color', [0 0 0], 'LineStyle', '-.', 'LineWidth', 1, 'DisplayName', 'nominal');
    for c = 1:nOP
        i  = ops(c);
        Gw = interp(pan{t, 2}(i), wplot);
        utils.magplot(inv(1 + pan{t, 1}*Gw), 'Color', color(c, :), 'LineWidth', 1, 'DisplayName', lab(i));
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

%% 4. Measured vs predicted sensitivity at the mass extremes
%   One panel per controller (top robust, bottom parameter-dependent), the two extreme masses of the
%   identification (0 and 7.6 kg: largest spread of the robust controller). Measured: |S| = H_cl/H_ol
%   from the closed-loop sweeps (same sweep as the disturbance, open loop then the two controllers;
%   tfestimate, 2 s Hann windows), solid, semi-transparent, behind; 40 Hz sine tests (closed/open amplitude, 1 s windows,
%   median over the settled part), markers: the sweep under-resolves the 40 Hz notch (0.5 Hz bins).
%   Predicted: 1/(1 + K*HP*C_i*G_i) on the measured FRF of that mass (robust: C_i = 1;
%   param.-dependent: C_i with its dtheta_hat_i, as on the board), HP = 1 Hz high-pass of the board, dashed, opaque, on top.
%   Recordings: Data/raw/experiments (README). Output: plots/exp_vs_th.pdf
exp_mass   = [0 7.6];                                                        % kg, identified points
exp_sweep  = ["0kg_sswp_paramvar_rob.mat", "7.6kg_sswp_paramvar_rob.mat"];   % one per mass
exp_order  = {["open" "pdep" "robust"], ["open" "pdep" "robust"]};             % sweeps in each recording
exp_sine   = {["0kg_sine_rob.mat" "0kg_sine_paramvar.mat"], ["7.6kg_sine_rob.mat" "7.6kg_sine_paramvar.mat"]};   % robust, param.-dependent
hp_fc      = 1;                                                              % high-pass of the board (Hz)

omega_d = 2*pi*f_dist;
E   = load(fullfile(data_dir, [lfr_theta, '.mat']), 'GiCi', 'Gi', 'm_a');
ROB = load(fullfile(data_dir, 'controller', [file_Krob, '.mat']), 'K');
PDEP  = load(fullfile(data_dir, 'controller', [file_Kpdep,  '.mat']), 'K');
Ts  = ROB.K.Ts;
HP  = 1;   if hp_fc > 0, HP = c2d(tf([1 0], [1 2*pi*hp_fc]), Ts, 'tustin'); end
Kb  = {ROB.K*HP, PDEP.K*HP};                % robust, param.-dependent, as on the board
[~, ops] = sort(E.m_a);                          % colours as in sections 1-3 (by increasing mass)
color = orderedcolors("gem");

nM = numel(exp_mass);
Smeas = cell(nM, 2);   Ssine = nan(nM, 2);   Gc = cell(nM, 2);   cidx = zeros(1, nM);
for k = 1:nM
    i = find(abs(E.m_a - exp_mass(k)) < 1e-6, 1);
    if isempty(i), error('paper_figures: %g kg is not an identified operating point', exp_mass(k)); end
    cidx(k) = find(ops == i);
    Gc{k, 1} = utils.addfreq(E.Gi(i), omega_d);   Gc{k, 2} = utils.addfreq(E.GiCi(i), omega_d);
    % sweeps: segments of nonzero command separated by > 1 s
    fsw = fullfile(exp_dir, exp_sweep(k));
    R = load(fsw);   vn = fieldnames(R);   t = R.(vn{1}).X.Data(:);   fs = 1/median(diff(t));
    [y, d] = utils.loadexp(fsw);
    idx = find(abs(d) > 1e-4);   br = [0; find(diff(idx) > fs); numel(idx)];
    if numel(br) - 1 < numel(exp_order{k}), error('paper_figures: %d sweeps in %s', numel(br) - 1, fsw); end
    nfft = round(2*fs);   H = cell(1, numel(exp_order{k}));
    for sg = 1:numel(exp_order{k})
        kk = idx(br(sg) + 1):idx(br(sg + 1));
        [H{sg}, fS] = tfestimate(d(kk), y(kk), hann(nfft), nfft/2, nfft, fs);
    end
    Hol = H{exp_order{k} == "open"};
    Smeas{k, 1} = H{exp_order{k} == "robust"}./Hol;   Smeas{k, 2} = H{exp_order{k} == "pdep"}./Hol;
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

newfig(H3);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = gobjects(2, 1);
mS = fS >= 10 & fS <= 500;
ctrlname = ["robust" "param.-dependent"];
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
        fprintf('paper_figures: %g kg, %s: |S(%g Hz)| sine %.1f dB, predicted %.1f dB\n', exp_mass(k), ...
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
%   point. Left: robust (C_i = 1). Right: parameter-dependent (C_i = 1 + a P22 dtheta_hat_i: GiCi of
%   b_lfrTheta; 5.9 kg with dtheta_hat interpolated at its mass, as on the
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
E   = load(fullfile(data_dir, [lfr_theta, '.mat']), 'GiCi', 'Gi', 'm_a', 'dtheta_i', 'a');
LR  = load(fullfile(data_dir, [lfr, '.mat']), 'P22');
I   = load(fullfile(data_dir, ['FRF_', expname, '.mat']), 'Gi_test', 'm_a_test', 'label_test');
ROB = load(fullfile(data_dir, 'controller', [file_Krob, '.mat']), 'K');
PDEP  = load(fullfile(data_dir, 'controller', [file_Kpdep,  '.mat']), 'K');
jT  = find(I.label_test == test5, 1);
if isempty(jT), error('paper_figures: test point %s not in the FRF file', test5); end
GiT = I.Gi_test(1, jT);   mT = I.m_a_test(jT);
dtheta_hatT = interp1(E.m_a, E.dtheta_i, mT, 'linear');
GiCiT = GiT;
GiCiT.ResponseData(1, 1, :) = squeeze(GiT.ResponseData).*(1 + E.a*dtheta_hatT*squeeze(freqresp(LR.P22, GiT.Frequency)));
fprintf('paper_figures: %s, dtheta_hat interpolated at %g kg = %.4f\n', test5, mT, dtheta_hatT);

% grid of utils.nyquistcheck: linear over the measured range of G, plus the points around K's poles
wgrid = @(G, n, wK) unique([linspace(min(G.Frequency), max(G.Frequency), n).'; ...
                            wK(wK >= min(G.Frequency) & wK <= max(G.Frequency))]);
nenc  = @(L) round(sum(diff(unwrap(angle(1 + [conj(flipud(L(:))); L(:)]))))/(2*pi));   % encirclements of -1 (winding of 1 + L)
Gs  = {E.Gi, E.GiCi};   GTs = {GiT, GiCiT};   Ks = {ROB.K, PDEP.K};
ttl = ["Robust", "Param.-dependent"];
[~, ops] = sort(E.m_a);
color = orderedcolors("gem");
newfig(240);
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
        lab = "$" + compose("%g", E.m_a(i)) + "$ kg";
        [xd, yd] = utils.thinpath(real(Li(m)), imag(Li(m)), zoom_re, zoom_im, tol_draw);
        hL(t, c) = plot(xd, yd, 'Color', color(c, :), 'LineWidth', 1, 'DisplayName', lab);
        fprintf('paper_figures: %s, %g kg: min|1+L| = %.2f, N = %d\n', ttl(t), E.m_a(i), min(abs(1 + Li(m))), nenc(Li(m)));
    end
    [LT, fT] = Lgrid(GTs{t});   m = fT >= 10;
    [xd, yd] = utils.thinpath(real(LT(m)), imag(LT(m)), zoom_re, zoom_im, tol_draw);
    hL(t, end) = plot(xd, yd, 'k--', 'LineWidth', 1, 'DisplayName', "$" + compose("%g", mT) + "$ kg$^\dagger$");
    [mmin, kmin] = min(abs(1 + LT(m)));   fm = fT(m);
    fprintf('paper_figures: %s, %s: min|1+L| = %.2f at %.0f Hz, N = %d\n', ttl(t), test5, mmin, fm(kmin), nenc(LT(m)));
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

%% 6. Time-domain figure: controller off -> on, 7.6 kg
t_on    = 1;                             % s, activation instant after the shift
t_win   = [t_on - 1, t_on + 1.5];        % s, x-limits (robust transient ~1 s)
n_per   = 80;                            % 40 Hz periods in each amplitude window (2 s)
t_settle = 1;                            % s after the switch-on before the closed-loop window
sine76  = ["7.6kg_sine_rob.mat", "7.6kg_sine_paramvar.mat"];   % robust, param.-dependent
lab76   = ["Robust", "Param.-dependent"];

% Height of one tile of the sensitivity figure (section 3 layout and style)
fr = newfig(H2);
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
axr = gobjects(2, 1);
for t = 1:2
    axr(t) = nexttile;
    semilogx(axr(t), [10 500], [0 0]);   grid on
    xlim([10 500]);   ylim([-60 15]);   yticks(-60:20:0);   xticks([10 f_min f_dist 100 200 500]);
    ylabel('Magnitude (dB)');
end
xticklabels(axr(1), {});   xlabel(axr(2), 'Frequency (Hz)');
fontname(fr, 'CMU Serif')
for t = 1:2, axr(t).FontSize = 16;   axr(t).LabelFontSizeMultiplier = 1; end
drawnow
p1 = getpixelposition(axr(1));   p2 = getpixelposition(axr(2));   % inner (plot box) position, px
h_tile = mean([p1(4), p2(4)]);
close(fr)
fprintf('Sensitivity figure %d x %d layout px: tile axes height %.1f screen px (top %.1f, bottom %.1f)\n', ...
    W, H2, h_tile, p1(4), p2(4));

% Recordings, switch-on, shift
A76 = nan(2, 2);   ts = cell(1, 2);   ys = cell(1, 2);
for c = 1:2
    path = fullfile(exp_dir, sine76(c));
    R  = load(path);   vn = fieldnames(R);   Ts = median(diff(R.(vn{1}).X.Data(:)));
    [y, d, u] = utils.loadexp(path);
    [k_on, J] = switchon(u, d, 1/Ts);
    fprintf('%s: switch-on at sample %d (t = %.4f s in the recording); x_command %.3g -> %.3g, threshold %.2g\n', ...
        sine76(c), k_on, (k_on - 1)*Ts, J.u_before, J.u_after, J.th);
    t = (0:numel(y) - 1).'*Ts - (k_on - 1)*Ts + t_on;    % shift only: t(k_on) = t_on exactly
    % 40 Hz amplitude: DFT at f_dist over n_per periods, controller off (ending one period before the
    % switch-on) and on (from t_settle after it)
    nP = round(n_per/(f_dist*Ts));   n1 = round(1/(f_dist*Ts));
    k_off = k_on - n1 - nP + (0:nP - 1).';
    k_cl  = k_on + round(t_settle/Ts) + (0:nP - 1).';
    A76(c, :) = [amp40(y, k_off, omega_d, Ts), amp40(y, k_cl, omega_d, Ts)];
    fprintf('   40 Hz amplitude: off %.4g m/s^2 (t = %.2f..%.2f s), on %.4g m/s^2 (t = %.2f..%.2f s): %.1f dB\n', ...
        A76(c, 1), t(k_off(1)), t(k_off(end)), A76(c, 2), t(k_cl(1)), t(k_cl(end)), mag2db(A76(c, 2)/A76(c, 1)));
    m = t >= t_win(1) - 0.01 & t <= t_win(2) + 0.01;      % only the plotted samples (smaller pdf)
    ts{c} = t(m);   ys{c} = y(m);
end

fig = newfig(200);
tiledlayout(1, 1, 'Padding', 'compact');
ax = nexttile;   hold on;   grid on
xline(ax, t_on, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1, 'HandleVisibility', 'off');   % switch-on
h = gobjects(1, 2);
for c = 1:2   % robust first, parameter-dependent on top
    h(c) = plot(ax, ts{c}, ys{c}, 'Color', color(c, :), 'LineWidth', 0.5, 'DisplayName', lab76(c));
end
xlim(t_win);   xticks(ceil(t_win(1)):floor(t_win(2)));
ylim(1.1*max(abs(vertcat(ys{:})))*[-1 1]);
xlabel('Time (s)');   ylabel('Acceleration (m/s^2)');
fontname(fig, 'CMU Serif')
ax.FontSize = 16;   ax.LabelFontSizeMultiplier = 1;
lg = legend(ax, h, 'Interpreter', 'latex', 'Location', 'northeast');
lg.FontSize = 13;   % after the axes font size
% figure height: same plot-box height as one tile of the sensitivity figure
for it = 1:6
    drawnow
    pa = getpixelposition(ax);
    dh = h_tile - pa(4);                                   % screen px
    if abs(dh) < 0.5, break, end
    fp = getpixelposition(fig);
    fig.Position(4) = fig.Position(4) + dh*fig.Position(3)/fp(3);   % fig.Position is in points
end
pa = getpixelposition(ax);
fprintf('time_on_off: figure position [%s] pt, plot box height %.1f screen px (target %.1f), x-window %g..%g s\n', ...
    num2str(fig.Position), pa(4), h_tile, t_win);
exportgraphics(fig, fullfile('plots', 'time_on_off.pdf'), 'ContentType', 'vector')

%% 7. Tables
E  = load(fullfile(data_dir, [lfr_theta, '.mat']), 'Gi', 'm_a', 'dtheta_i', 'a');
LR = load(fullfile(data_dir, [lfr, '.mat']), 'P22', 'Rbar');
I  = load(fullfile(data_dir, ['FRF_', expname, '.mat']), 'Gi_test', 'm_a_test', 'label_test');
ROB = load(fullfile(data_dir, 'controller', [file_Krob, '.mat']), 'K', 'eta');
PDEP  = load(fullfile(data_dir, 'controller', [file_Kpdep,  '.mat']), 'K', 'eta');
K   = {ROB.K, PDEP.K};
m_a = E.m_a(:).';   nOP = numel(m_a);
[ms, is] = sort(m_a);
dtheta_hat = @(mass) interp1(ms, E.dtheta_i(is), mass, 'linear');   % linear in mass (as on the board)

% S_i = 1/(1 + G_i C_i K) on the measured FRF G_i, C_i = 1 (robust) or 1 + a P22 dtheta_hat_i (param.-dep.)
Sfun = @(G, Kc, dth, w) 1./(1 + squeeze(interp(G, w).ResponseData).*(1 + E.a*dth*squeeze(freqresp(LR.P22, w))) ...
                         .*squeeze(freqresp(Kc, w)));
dthC = {zeros(1, nOP), E.dtheta_i(:).'};   % compensation per controller and operating point

% Table 1: |S_i(40 Hz)| on the 4 identified points; min |1+L| on the dense grid of utils.nyquistcheck
% (5000 points over the FRF range + refinement at K's narrow poles, as d_summary); the value on the
% synthesis grid Omega_s, f_min..f_max (b_lfrID w_s), is printed for reference: it misses dips between its points
w_syn = LR.Rbar.Frequency;                       % synthesis grid Omega_s of b_lfrID
w_syn = w_syn(w_syn >= 2*pi*f_min*(1 - 1e-9) & w_syn <= 2*pi*f_max*(1 + 1e-9));
GA = utils.addfreq(E.Gi, omega_d);
S40 = zeros(2, nOP);   min1pL = zeros(2, nOP);   min1pL_dense = zeros(2, nOP);
for c = 1:2
    for i = 1:nOP
        S40(c, i)    = mag2db(abs(Sfun(GA(i), K{c}, dthC{c}(i), omega_d)));
        min1pL(c, i) = min(abs(1./Sfun(E.Gi(i), K{c}, dthC{c}(i), w_syn)));
    end
    % reference: dense grid (5000 points + refinement at K's narrow poles), as in d_summary
    GC = E.Gi;   P22F = squeeze(freqresp(LR.P22, GC.Frequency));
    for i = 1:nOP
        GC.ResponseData(1, i, :) = squeeze(E.Gi.ResponseData(1, i, :)).*(1 + E.a*dthC{c}(i)*P22F);
    end
    T = utils.nyquistcheck(K{c}, GC, 'm_a', m_a, 'verbose', false);   close(gcf)
    min1pL_dense(c, :) = T.min_1pL(:).';
end
TA = struct('eta', [ROB.eta, PDEP.eta], 'worst', max(S40, [], 2).', 'spread', (max(S40, [], 2) - min(S40, [], 2)).', ...
            'min1pL', min(min1pL_dense, [], 2).');
fprintf('\nTable 1 (synthesis grid: %d points, %g-%g Hz)\n', numel(w_syn), w_syn(1)/2/pi, w_syn(end)/2/pi);
fprintf('   %-10s %12s %12s\n', 'mass (kg)', 'Robust', 'Param.-dep.');
for i = 1:nOP
    fprintf('   %-10g |S(40)| %6.1f dB %6.1f dB   min|1+L| %.3f %.3f (dense grid %.3f %.3f)\n', m_a(i), ...
        S40(1, i), S40(2, i), min1pL(1, i), min1pL(2, i), min1pL_dense(1, i), min1pL_dense(2, i));
end
fprintf('   min|1+L| (table, dense grid): %.3f / %.3f; on the synthesis grid: %.3f / %.3f\n', ...
    min(min1pL_dense, [], 2), min(min1pL, [], 2));

% Table 2: measured (sine tests) and predicted |S(40 Hz)|
massB  = [0 2.1 3.8 5.9 7.6];
nameB  = ["0~kg", "2.1~kg", "3.8~kg", "5.9~kg$^\dagger$", "7.6~kg"];
sfile  = ["_sine_rob.mat", "_sine_paramvar.mat"];
jT = find(ismember(string(I.label_test), test59));
if isempty(jT), error('paper_figures: test point %s not in FRF_%s', test59, expname); end
G59 = utils.addfreq(I.Gi_test(1, jT), omega_d);   % 5.9 kg, mounted as in the test
meas = nan(numel(massB), 2);   pred = meas;   Aol = meas;   Acl = meas;
for r = 1:numel(massB)
    i = find(abs(m_a - massB(r)) < 1e-6, 1);
    for c = 1:2
        [meas(r, c), Aol(r, c), Acl(r, c)] = sineS(fullfile(exp_dir, sprintf('%gkg%s', massB(r), sfile(c))), f_dist);
        if ~isempty(i)                                  % identified point: its identified FRF
            pred(r, c) = mag2db(abs(Sfun(GA(i), K{c}, dthC{c}(i), omega_d)));
        else                                            % 5.9 kg: test-mount FRF, dtheta_hat interpolated
            pred(r, c) = mag2db(abs(Sfun(G59, K{c}, (c == 2)*dtheta_hat(massB(r)), omega_d)));
        end
    end
end
fprintf('\nTable 2: measured 20 log10(A_on/A_off) (sine tests), predicted 20 log10|S_i(40 Hz)|\n');
fprintf('   A = 2|mean(y e^{-j w t})| in 1 s windows (40 periods), median over the controller-off windows\n');
fprintf('   (disturbance on, std(u) < 1e-4) and the settled controller-on windows (std(u) > 1e-2, first 2 and last dropped)\n');
for r = 1:numel(massB)
    fprintf('   %4.1f kg  Robust %6.1f (%6.1f)   Param.-dep. %6.1f (%6.1f)   [A_off %.3g / %.3g, A_on %.3g / %.3g m/s^2]\n', ...
        massB(r), meas(r, 1), pred(r, 1), meas(r, 2), pred(r, 2), Aol(r, 1), Aol(r, 2), Acl(r, 1), Acl(r, 2));
end
fprintf('   (7.6 kg, section 6 windows: %.1f / %.1f dB)\n', mag2db(A76(:, 2)./A76(:, 1)));

% LaTeX
fid = fopen(fullfile('results', 'results_tables.tex'), 'w');
fprintf(fid, '%% Table 1 (tab:synthesis) and Table 2 (tab:experiment): paper_figures.m\n');
fprintf(fid, '\\begin{tabular}{lcc}\n    \\hline\n     & Robust & Param.-dependent \\\\\n    \\hline\n');
fprintf(fid, '    Certified $\\eta$ & %s & %s \\\\\n', num(TA.eta(1), 2), num(TA.eta(2), 2));
fprintf(fid, '    Worst $|S(40\\,\\mathrm{Hz})|$ (dB) & %s & %s \\\\\n', num(TA.worst(1), 1), num(TA.worst(2), 1));
fprintf(fid, '    Spread at 40~Hz (dB) & %s & %s \\\\\n', num(TA.spread(1), 1), num(TA.spread(2), 1));
fprintf(fid, '    $\\min_\\omega |1+L|$ & %s & %s \\\\\n', num(TA.min1pL(1), 2), num(TA.min1pL(2), 2));
fprintf(fid, '    \\hline\n\\end{tabular}\n\n');
fprintf(fid, '\\begin{tabular}{lcc}\n    \\hline\n    Added mass & Robust & Param.-dependent \\\\\n    \\hline\n');
for r = 1:numel(massB)
    fprintf(fid, '    %-18s& %-18s& %-18s\\\\\n', nameB(r), ...
        num(meas(r, 1), 1) + " (" + num(pred(r, 1), 1) + ")", num(meas(r, 2), 1) + " (" + num(pred(r, 2), 1) + ")");
end
fprintf(fid, '    \\hline\n\\end{tabular}\n');
fclose(fid);
fprintf('\n');   type(fullfile('results', 'results_tables.tex'))

%% Check against the values printed in the paper
paperT1 = [1.20 0.41; -29.2 -48.1; 11.6 1.9; 0.42 0.40];
newT1   = [round(TA.eta, 2); round(TA.worst, 1); round(TA.spread, 1); round(TA.min1pL, 2)];
rowT1   = ["eta", "worst |S(40)|", "spread", "min|1+L|"];
paperT2 = cat(3, [-32.4 -50.1; -40.6 -49.5; -40.8 -48.5; -31.2 -46.4; -29.2 -48.2], ...   % measured
                [-32.4 -50.0; -40.3 -49.0; -40.8 -48.4; -31.2 -46.4; -29.2 -48.1]);      % predicted
newT2   = cat(3, round(meas, 1), round(pred, 1));
fprintf('\nDifferences from the paper:\n');   nd = 0;
for q = 1:size(paperT1, 1)
    for c = 1:2
        if abs(newT1(q, c) - paperT1(q, c)) > 1e-9
            fprintf('   Table 1 %s, %s: paper %g, now %g\n', rowT1(q), lab76(c), paperT1(q, c), newT1(q, c));   nd = nd + 1;
        end
    end
end
kind = ["measured", "predicted"];
for r = 1:numel(massB)
    for c = 1:2
        for q = 1:2
            if abs(newT2(r, c, q) - paperT2(r, c, q)) > 1e-9
                fprintf('   Table 2 %g kg %s %s: paper %.1f, now %.1f\n', massB(r), lab76(c), kind(q), paperT2(r, c, q), newT2(r, c, q));
                nd = nd + 1;
            end
        end
    end
end
if nd == 0, fprintf('   none\n'); end

%% Local functions
function [k_on, J] = switchon(u, d, fs)
%SWITCHON first sample where the controller output leaves its controller-off level
%   Coarse: first 1 s window with the disturbance on and std(u) > 1e-2 (criterion of section 4).
%   Fine: linear trend of u on the 1 s before the window preceding it (controller off: Krob holds a
%   constant, Kparvar a slow decay), first sample of these two windows where |u - trend| exceeds
%   max(50 x residual std, 1e-4).
    N  = round(fs);   nw = floor(numel(u)/N);
    Ud = zeros(nw, 1);   Dd = Ud;
    for w = 1:nw
        k = (w - 1)*N + (1:N);   Ud(w) = std(u(k));   Dd(w) = std(d(k));
    end
    w1 = find(Dd > 0.5*max(Dd) & Ud > 1e-2, 1);
    if isempty(w1) || w1 < 3, error('switchon: no controller-off second before the switch-on'); end
    k0 = (w1 - 2)*N + 1;                  % start of the search (window before the first CL window)
    kb = (k0 - N:k0 - 1).';               % baseline, controller off
    p  = polyfit(kb - k0, u(kb), 1);
    J.th = max(50*std(u(kb) - polyval(p, kb - k0)), 1e-4);
    ks = (k0:w1*N).';
    k_on = ks(find(abs(u(ks) - polyval(p, ks - k0)) > J.th, 1));
    J.u_before = u(k_on - 1);   J.u_after = u(k_on);
end

function A = amp40(y, k, omega_d, Ts)
%AMP40 amplitude of the omega_d component of y over the samples k (DFT bin)
    A = 2*abs(mean(y(k).*exp(-1j*omega_d*(k(:) - 1)*Ts)));
end

function [S_dB, Aoff, Aon] = sineS(path, f_dist)
%SINES measured |S(f_dist)| of a sine test, as section 4: amplitude at
%   f_dist in 1 s windows; controller off = disturbance on and std(u) < 1e-4, controller on =
%   std(u) > 1e-2 without the first two windows (switching transient) and the last one
    R = load(path);   vn = fieldnames(R);   fs = 1/median(diff(R.(vn{1}).X.Data(:)));
    [y, d, u] = utils.loadexp(path);
    N = round(fs);   nw = floor(numel(y)/N);   A = nan(nw, 1);   Ud = A;   Dd = A;
    for w = 1:nw
        k = (w - 1)*N + (1:N);
        A(w) = 2*abs(mean(y(k).*exp(-1j*2*pi*f_dist*(k(:) - 1)/fs)));   Ud(w) = std(u(k));   Dd(w) = std(d(k));
    end
    dist = Dd > 0.5*max(Dd);
    OL = dist & Ud < 1e-4;   CL = find(dist & Ud > 1e-2);   CL = CL(3:end-1);
    Aoff = median(A(OL));   Aon = median(A(CL));   S_dB = mag2db(Aon/Aoff);
end

function s = num(v, nd)
%NUM number for the LaTeX tables: negative numbers in math mode
    s = sprintf(['%.', num2str(nd), 'f'], v);
    if round(v, nd) < 0, s = ['$', s, '$']; end
    s = string(s);
end

