%% d_identificationfig  -  Paper figure: identified LFR vs data, residual variation and W2
%
%   Top    : measured FRF of each operating point (thin) and the identified grey-box model
%            at its identified mass theta_i, -s^2/(theta_i s^2 + c s + k) (Tustin, common
%            c, k; Gdm of b_LFT2ndorderID), dashed, same colour; identification band shaded.
%   Bottom : relative residual |(R_i - Rbar)/Rbar| of each operating point (thin),
%            R_i = G_i/G_dm(theta_i) (GLTI), Rbar = mean of the R_i (GLTImean), and |W2| (thick).
%   All variables come from the file written by b_LFT2ndorderID.
%   Output: plots/identification.pdf
%
clear; close all; clc

%% Config
lftname = 'LFT_GFRF_GdmGLTIW2opt_1110gc_etfe_80hz_fmin10_hyb';   % b_LFT2ndorderID output
ops     = 1:4;          % operating points shown in the top tile (e.g. [1 4]: the two extremes)
f_band  = [25 75];      % identification band Omega_b (Hz), fmin_dm..fmax_dm of b
f_top   = [15 120];     % x-limits of the top tile (Hz)
f_bot   = [10 500];     % x-limits of the bottom tile (Hz)

L = load(fullfile('Data', [lftname, '.mat']), 'GFRF_cell', 'Gdm', 'GLTI', 'GLTImean', 'W2frd');
nOP = numel(L.GFRF_cell);

%% Figure
figure('position', [969, 593, 442, 330]);   % same width as the other figures (442), taller for 2 panels
color = orderedcolors("gem");
tl = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');

% ----- Top: identified LFR vs data -----
ax1 = nexttile; hold on
w_id = 2*pi*logspace(log10(f_top(1)), log10(f_top(2)), 600);   % model evaluated on a fine grid
for i = ops
    utils.magplot(L.GFRF_cell{i}, 'Color', [color(i, :) .6], 'LineWidth', 0.75,'linestyle','--', 'HandleVisibility', 'off');
    utils.magplot(frd(L.Gdm(i), w_id), 'Color', color(i, :), 'LineStyle', '-', 'LineWidth', 1, ...
        'HandleVisibility', 'off');
end
plot(nan, nan, 'Color', [0.4 0.4 0.4], 'LineWidth', 0.75,'linestyle','--',  'DisplayName', '$G_i(j\omega)$');   % grey: legends do not always render alpha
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
for i = 1:nOP
    utils.magplot((L.GLTI(1, i) - L.GLTImean)/L.GLTImean, 'Color', color(i, :), 'LineWidth', 0.75, ...
        'HandleVisibility', 'off');
end
utils.magplot(L.W2frd, 'Color', [0 0 0], 'LineWidth', 1.5,'Linestyle','--', 'HandleVisibility', 'off');
plot(nan, nan, '-', 'Color', [0 0 0], 'LineWidth', 0.75, 'DisplayName', '$|(R_i-\bar{R})/\bar{R}|$');
plot(nan, nan, 'Color', [0 0 0], 'LineWidth', 1.5,'Linestyle','--', 'DisplayName', '$|W_2|$');
xlim(f_bot); xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)'); grid on
lg2 = legend('Interpreter', 'latex', 'Position',[0.250763114998243,0.377613633329218,0.258643448083109,0.108181817603834]);

% ----- Style -----
fontname(gcf, 'CMU Serif')
for ax = [ax1, ax2]
    ax.FontSize = 13;                      % tick labels
    ax.LabelFontSizeMultiplier = 16/13;    % axis labels 16 pt (default is 1.1x)
end
set([lg1, lg2], 'FontSize', 13)   % after the axes font size (which also resizes the legends)
exportgraphics(gcf, fullfile('plots', 'identification.pdf'), 'ContentType', 'vector')
