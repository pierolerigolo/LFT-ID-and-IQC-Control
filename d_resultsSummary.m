%% d_resultsSummary  -  Paper results: synthesis numbers, sensitivity figure, LaTeX table
%
%   Robust controller          : W2 nominal performance + robust stability, 1110gc id with dense grid at 80 Hz (_d80), no compensation
%   Parameter-dependent        : EST controller (estfix0 LFT), compensation u = (1 + dmhat G_nom) u_K
%                                implemented with the estimate of each operating point
%   Both are evaluated on the measured FRFs of the four operating points:
%     robust         -> GFRF_raw (uncompensated FRFs)
%     param.-dep.    -> GFRF     (FRFs compensated with each operating point's own estimate)
%                       and GFRF_raw (same K, compensation switched off)
%   Outputs: results/results_summary.txt, results/results_tables.tex, plots/sensitivity.pdf
%
clear; close all; clc

%% Config
idname  = 'LFT_GFRF_GdmGLTIW2opt_1110gc_etfe_80hz_fmin10_hyb_estfix0';   % b_LFTdmhatEstimate output
file_rob = 'LFT_GFRF_GdmGLTIW2opt_1110gc_etfe_80hz_fmin10_hyb_d80_controller_order16_80hz_-34db_nperfoptiIQC_notconv_etai1.00_etaf1.06_multi_freq';
file_pd  = 'EST_LFT_GFRF_GdmGLTIW2opt_1110gc_etfe_80hz_fmin10_hyb_estfix0_controller_order16_80hz_-44db_nperfoptiIQC_notconv_etai0.10_etaf0.46_multi_freq';
omega_d = 2*pi*80;
S_notch_dB = -20;        % notch width: band around 80 Hz where |S| < S_notch_dB on every operating point

load(fullfile('Data', [idname, '.mat']), 'GFRF', 'GFRF_raw', 'realmass')
nOP = size(GFRF, 2);
ROB = load(fullfile('Data', 'controller', [file_rob, '.mat']), 'K_final', 'eta', 'norminf_W1S', 'W1_frd', 'orderK');
PD  = load(fullfile('Data', 'controller', [file_pd,  '.mat']), 'K_final', 'eta', 'norminf_W1S', 'W1_frd', 'orderK');
if ~exist('results', 'dir'), mkdir('results'); end

%% Task 1: synthesis numbers
cases = {ROB.K_final, GFRF_raw, ROB.W1_frd, "Robust (order "     + ROB.orderK + ")"
         PD.K_final,  GFRF,     PD.W1_frd,  "Param.-dependent (order " + PD.orderK + "), compensated"
         PD.K_final,  GFRF_raw, PD.W1_frd,  "Param.-dependent, compensation OFF"};
R = cell(size(cases, 1), 1);
for c = 1:size(cases, 1)
    R{c} = cleval(cases{c, 1}, cases{c, 2}, cases{c, 3}, omega_d, realmass, cases{c, 4}, S_notch_dB);
end

fid = fopen(fullfile('results', 'results_summary.txt'), 'w');
pr(fid, 'Results summary (d_resultsSummary.m)\n\n');
ctrl = {ROB, "Robust", file_rob; PD, "Param.-dependent", file_pd};
for k = 1:2
    C = ctrl{k, 1};
    pr(fid, '== %s controller (order %d)\n   %s\n', ctrl{k, 2}, C.orderK, ctrl{k, 3});
    pr(fid, '   certified eta = %.3f', C.eta);
    if k == 1
        pr(fid, '  (eta >= 1: %s, the whole identified mass range is covered)\n', string(C.eta >= 1));
    else
        pr(fid, '  (estimation error |dm - dmhat| as a fraction of the mass half-range)\n');
    end
    pr(fid, '   gamma = ||W1 S0||_inf on the nominal model = %.3f  (with its own W1: peak %.0f dB)\n', ...
        C.norminf_W1S, mag2db(min(abs(1./squeeze(C.W1_frd.ResponseData)))));
    pr(fid, '   K open-loop stable: %s\n\n', string(isstable(C.K_final)));
end
for c = 1:size(cases, 1)
    printcase(fid, R{c}, realmass);
end
pr(fid, ['Note: the spread of 13.2 dB at 80 Hz is the ROBUST controller on the measured FRFs. The\n' ...
    'param.-dependent K without compensation gives %.1f dB, but its loop at 0 kg is then unstable.\n\n'], R{3}.spread);
fclose(fid);

%% Task 2: sensitivity figure
figure('position', [969, 593, 442, 330]);
color = orderedcolors("gem");
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
wplot = unique([GFRF.Frequency(:); omega_d + 2*pi*(-3:0.01:3).']);   % finer around 80 Hz
wplot = wplot(wplot >= min(GFRF.Frequency) & wplot <= max(GFRF.Frequency));
pan = {ROB.K_final, GFRF_raw;  PD.K_final, GFRF};
lab = ["$m_a = 0$ kg", "$2.1$ kg", "$5.9$ kg", "$7.6$ kg"];
ax = gobjects(2, 1);
for t = 1:2
    ax(t) = nexttile; hold on
    for i = 1:nOP
        Gi = interp(pan{t, 2}(i), wplot);
        utils.magplot(inv(1 + pan{t, 1}*Gi), 'Color', color(i, :), 'LineWidth', 1, 'DisplayName', lab(i));
    end
    hx = xline(80, '--', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.75, 'HandleVisibility', 'off');
    uistack(hx, 'bottom');   % 80 Hz marker drawn below the curves
    xlim([10 500]); ylabel('Magnitude (dB)'); grid on
    legend off
end
xlabel(ax(1), ''); xticklabels(ax(1), {});
xlabel(ax(2), 'Frequency (Hz)');
linkaxes(ax, 'y');
ylim(ax(1), [-60 15]);   yticks(ax(1), -60:20:0);   yticks(ax(2), -60:20:0);   % limits linked, ticks per axes
% legend in the empty lower-left part of the bottom tile (below the curves, left of the notch)
lg = legend(ax(2), 'Interpreter', 'latex', 'Location', 'southwest', 'NumColumns', 2);
lg.ItemTokenSize = [12 18];   % shorter line samples
fontname(gcf, 'CMU Serif')
for t = 1:2
    ax(t).FontSize = 16;
    ax(t).LabelFontSizeMultiplier = 1;
end
lg.FontSize = 13;   % after the axes font size (which also resizes the legend)
exportgraphics(gcf, fullfile('plots', 'sensitivity.pdf'), 'ContentType', 'vector')

%% Task 4: LaTeX table A (synthesis); table B needs the experiment recordings (Task 3)
fid = fopen(fullfile('results', 'results_tables.tex'), 'w');
fprintf(fid, '%% Table A: synthesis (d_resultsSummary.m)\n');
fprintf(fid, '\\begin{tabular}{|l|c|c|}\n\\hline\n & Robust & Param.-dependent \\\\\n\\hline\n');
fprintf(fid, 'Certified $\\eta$ & %.2f & %.2f \\\\\n', ROB.eta, PD.eta);
fprintf(fid, 'Worst $|S(80\\,\\mathrm{Hz})|$ (dB) & %.1f & %.1f \\\\\n', R{1}.worst, R{2}.worst);
fprintf(fid, 'Spread at 80 Hz (dB) & %.1f & %.1f \\\\\n', R{1}.spread, R{2}.spread);
fprintf(fid, '$\\min |1+L|$ & %.1f & %.1f \\\\\n', min(R{1}.min1pL), min(R{2}.min1pL));
fprintf(fid, '\\hline\n\\end{tabular}\n');
fclose(fid);
type(fullfile('results', 'results_tables.tex'))

%% Local functions
function R = cleval(K, G, W1, omega_d, realmass, name, S_notch_dB)
%CLEVAL |S(80 Hz)| per operating point, worst/spread, min |1+L|, Nyquist stability, notch width
    nOP = size(G, 2);
    R.name = name;
    K80 = squeeze(freqresp(K, omega_d));
    R.S80 = zeros(1, nOP);
    for i = 1:nOP
        R.S80(i) = mag2db(abs(1/(1 + K80*squeeze(interp(G(i), omega_d).ResponseData))));
    end
    R.worst  = max(R.S80);
    R.spread = max(R.S80) - min(R.S80);
    T = utils.nyquistcheck(K, G, 'realmass', realmass, 'name', name);   % refined at K's narrow poles
    close(gcf)
    R.min1pL = T.min_1pL(:).';   R.f1pL = T.f_Hz(:).';   R.peakS = T.peak_S_dB(:).';
    R.N_enc  = T.N_enc(:).';     R.stable = logical(T.CL_stable(:).') & isstable(K);
    M = utils.ctrlmetrics({K}, name, G, W1, omega_d, 'S_notch_dB', S_notch_dB);
    R.notch = M.notch_width_Hz;
end

function printcase(fid, R, realmass)
    pr(fid, '-- %s\n', R.name);
    pr(fid, '   %-10s %12s %10s %12s %8s %8s\n', 'mass (kg)', '|S(80)| dB', 'min|1+L|', 'peak|S| dB', 'N_enc', 'stable');
    for i = 1:numel(R.S80)
        pr(fid, '   %-10.1f %12.1f %10.2f %12.1f %8d %8s\n', realmass(i), R.S80(i), R.min1pL(i), R.peakS(i), ...
            R.N_enc(i), string(R.stable(i)));
    end
    pr(fid, '   worst |S(80)| = %.1f dB, spread = %.1f dB, min |1+L| = %.2f (peak |S| %.1f dB), notch (< -20 dB, all OPs) = %.2f Hz\n\n', ...
        R.worst, R.spread, min(R.min1pL), max(R.peakS), R.notch);
end

function pr(fid, varargin)
%PR print to the command window and to the summary file
    fprintf(varargin{:});
    fprintf(fid, varargin{:});
end
