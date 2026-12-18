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
W       = 442;                           % figure width (px): one column of the article (frf_multimodel)
H1      = 211;                           % height (px) of a one-panel figure (frf_multimodel)

%% 1. Measured FRF of each operating point (a_frfID output)
%   Magnitude of the measured FRFs. Shaded: band of the grey-box fit of G_dm (fmin_dm..fmax_dm of
%   b_lftID). Below f_min: discarded (low coherence, not used in the identification): darker
%   patch, curves faded, label. Dashed: attenuation frequency f_dist. Identified operating points
%   in colour, test points (kept out of the identification) in black, one line style each.
show_test = strings(1, 0);               % test points shown (labels of a_frfID); strings(1, 0) = none
f_lim     = [10 500];                    % x-limits (Hz)
f_band    = [25 75];                     % G_dm fit band (Hz): fmin_dm, fmax_dm in +pipeline/b_lftID.m
y_lim     = [-50 15];                    % y-limits (dB)

F = load(fullfile('Data', ['GFRF_iddata_', expname, '.mat']), ...
    'GFRF_cell', 'realmass', 'label', 'GFRF_test_cell', 'label_test');
[~, io] = sort(F.realmass);              % operating points by increasing mass
it = find(ismember(F.label_test, show_test));
missing = setdiff(show_test, F.label_test);
if ~isempty(missing), warning('report_figures: test point(s) %s not in the FRF file', strjoin(missing, ', ')); end

figure('position', [969, 593, W, H1]);   % one column of the article (as frf_multimodel)
ax = gca;   hold on;   grid on
color = orderedcolors("gem");
tsty  = ["--" ":" "-."];
fill(ax, [f_band(1) f_band(2) f_band(2) f_band(1)], y_lim([1 1 2 2]), [0.5 0.5 0.5], ...
    'FaceAlpha', 0.12, 'EdgeColor', 'none', 'HandleVisibility', 'off');            % identification band
fill(ax, [f_lim(1) f_min f_min f_lim(1)], y_lim([1 1 2 2]), [0.35 0.35 0.35], ...
    'FaceAlpha', 0.30, 'EdgeColor', 'none', 'HandleVisibility', 'off');            % discarded
xline(ax, f_min, '-', 'Color', [0.35 0.35 0.35], 'LineWidth', 1, 'HandleVisibility', 'off');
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
    plot(ax, f(f <= f_min), Hdb(f <= f_min), 'Color', [lc 0.35], 'LineStyle', ls, 'LineWidth', 0.75, ...
        'HandleVisibility', 'off');                                                % discarded part, faded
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
