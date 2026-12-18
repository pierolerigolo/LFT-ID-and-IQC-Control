%% report_figures  -  Figures of the report, one section per figure (run a section with Ctrl+Enter)
%
%   Reads only saved results (Data/*.mat): nothing is identified or synthesised again.
%   Style of the earlier report figures: 442 px wide, CMU Serif, LaTeX labels, "gem" colours.
%   Output: plots/report_<name>.pdf

clear; close all; clc

%% Config (shared by all sections)
expname = 'newsim38l_etfe_nat';          % identification of the report (main.m, expname_new)
f_min   = 18;                            % lower end of the synthesis grid (Hz), main.m
f_dist  = 40;                            % disturbance frequency (Hz)
W       = 442;                           % figure width (px), as the earlier report figures

%% 1. Measured FRF of each operating point (a_frfID output)
%   Top: magnitude, bottom: phase (unwrapped from f_min up; below f_min the coherence is low and
%   the band is not used in the identification: shaded, no phase). Identified operating points in
%   colour, test points (kept out of the identification) in black, one line style each.
show_test = "5.9kg_left_test2";          % test points shown (labels of a_frfID); strings(1, 0) = none
f_lim     = [10 500];                    % x-limits (Hz)

F = load(fullfile('Data', ['GFRF_iddata_', expname, '.mat']), ...
    'GFRF_cell', 'realmass', 'label', 'GFRF_test_cell', 'label_test');
[~, io] = sort(F.realmass);              % operating points by increasing mass
it = find(ismember(F.label_test, show_test));
missing = setdiff(show_test, F.label_test);
if ~isempty(missing), warning('report_figures: test point(s) %s not in the FRF file', strjoin(missing, ', ')); end

figure('position', [969, 400, W, 390]);
color = orderedcolors("gem");
tsty  = ["--" ":" "-."];
tl = tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
ax1 = nexttile;   hold on;   grid on
ax2 = nexttile;   hold on;   grid on
curves = [num2cell(io(:)); num2cell(-it(:))];   % > 0: identified point, < 0: test point
for c = 1:numel(curves)
    k = curves{c};
    if k > 0
        G = F.GFRF_cell{k};   lo = {'Color', color(c, :), 'LineWidth', 1};
        name = sprintf('%g kg', F.realmass(k));
    else
        G = F.GFRF_test_cell{-k};   lo = {'Color', 'k', 'LineWidth', 1, 'LineStyle', tsty(mod(c - numel(io) - 1, 3) + 1)};
        name = sprintf('%g kg (test)', str2double(regexp(F.label_test(-k), '^[\d.]+', 'match', 'once')));
    end
    f = G.Frequency/2/pi;   H = squeeze(G.ResponseData);   H = H(:);
    plot(ax1, f, mag2db(abs(H)), lo{:}, 'DisplayName', name);
    m  = f >= f_min;                                   % phase from f_min up (coherent band)
    ph = rad2deg(unwrap(angle(H(m))));
    ph = ph - 360*round(ph(1)/360);                    % start within +-180 deg at f_min
    plot(ax2, f(m), ph, lo{:}, 'HandleVisibility', 'off');
end
for ax = [ax1 ax2]
    set(ax, 'XScale', 'log');   xlim(ax, f_lim);
    yl = ylim(ax);
    hb = fill(ax, [f_lim(1) f_min f_min f_lim(1)], [yl(1) yl(1) yl(2) yl(2)], [0.5 0.5 0.5], ...
        'FaceAlpha', 0.12, 'EdgeColor', 'none', 'HandleVisibility', 'off');
    uistack(hb, 'bottom');
    xline(ax, f_dist, ':', 'Color', [0.3 0.3 0.3], 'LineWidth', 1, 'HandleVisibility', 'off');
    ylim(ax, yl);
end
xticks(ax1, [10 18 40 100 200 500]);   xticklabels(ax1, []);
xticks(ax2, [10 18 40 100 200 500]);
ylabel(ax1, 'Magnitude (dB)');   ylabel(ax2, 'Phase (deg)');   xlabel(ax2, 'Frequency (Hz)')
lg = legend(ax1, 'Interpreter', 'latex', 'NumColumns', 3);
lg.Layout.Tile = 'north';                % above both panels: they keep the same height
fontname(gcf, 'CMU Serif')
set([ax1 ax2], 'FontSize', 11)
exportgraphics(gcf, fullfile('plots', 'report_frf.pdf'), 'ContentType', 'vector')
