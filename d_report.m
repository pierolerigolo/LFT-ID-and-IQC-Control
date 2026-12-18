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
f_band  = [25 75];                       % identification band Omega_b (Hz): fmin_dm, fmax_dm in +pipeline/b_lftID.m
lftname = ['LFT_GFRF_GdmGLTIW2opt_', expname, '_', num2str(f_dist), 'hz_fmin', num2str(f_min), '_hyb_d', num2str(f_dist)];   % b_lftID output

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
%   Bottom : relative residual |(R_i - Rbar)/Rbar| of each operating point, R_i = G_i/G_dm(theta_i)
%            (GLTI), Rbar = mean of the R_i (GLTImean), and |W2| (thick dashed). Below f_min:
%            discarded as in section 1 (residuals dotted and faded, line at f_min, label).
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
xlim(f_top)
yl = ylim;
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
end
set([lg1, lg2], 'FontSize', 13)   % after the axes font size (which also resizes the legends)
ht2.FontSize = 13;
exportgraphics(gcf, fullfile('plots', 'identification.pdf'), 'ContentType', 'vector')
