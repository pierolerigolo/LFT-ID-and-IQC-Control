function d_summary(P)
%D_SUMMARY  Results: synthesis numbers, sensitivity figure, LaTeX table (d_resultsSummary)
%
%   pipeline.d_summary(P)
%
%   Robust controller    : W2 nominal performance + robust stability, no compensation,
%                          evaluated on GFRF_raw (uncompensated FRFs)
%   Param.-dependent     : EST controller (estfix0 LFT), compensation u = (1 + dmhat G_nom) u_K,
%                          on GFRF (FRFs compensated with each operating point's own estimate)
%                          and on GFRF_raw (same K, compensation switched off)
%
%   P.estname   est LFT file (Data/<estname>.mat, b_lftEst output: GFRF and GFRF_raw)
%   P.file_rob  robust controller (Data/controller/<file_rob>.mat)
%   P.file_pd   EST controller
%   P.f_dist    disturbance frequency (Hz)
%   P.tag       suffix of the output names ('' default, e.g. '_new' for the new-Simulink id)
%   P.idname    a_frfID file with the test points (Data/<idname>.mat: GFRF_test, realmass_test,
%               label_test), optional. Each test point is evaluated with both controllers (EST:
%               compensated with dmhat interpolated at its mass, as on the board) and drawn dashed
%   Outputs: results/results_summary_<f_dist>hz<tag>.txt, results/results_tables_<f_dist>hz<tag>.tex,
%            plots/sensitivity_<f_dist>hz<tag>.pdf; with test points also plots/cl_test_<f_dist>hz<tag>.pdf
%            (|S|, |T|) and plots/nyquist_test_{robust,est}_<f_dist>hz<tag>.pdf (+ .csv)

if ~isfield(P, 'tag'), P.tag = ''; end
tag = P.tag;
omega_d    = 2*pi*P.f_dist;
S_notch_dB = -20;        % notch width: band around f_dist where |S| < S_notch_dB on every operating point
file_rob = P.file_rob;   file_pd = P.file_pd;

L = load(fullfile('Data', [P.estname, '.mat']), 'GFRF', 'GFRF_raw', 'realmass');
GFRF = utils.addfreq(L.GFRF, omega_d);   GFRF_raw = utils.addfreq(L.GFRF_raw, omega_d);   realmass = L.realmass;
nOP = size(GFRF, 2);
% test points (not in the identification): raw FRF, and compensated with dmhat at their mass
nT = 0;
if isfield(P, 'idname') && ~isempty(P.idname)
    I = load(fullfile('Data', [P.idname, '.mat']));
    if isfield(I, 'GFRF_test') && ~isempty(I.GFRF_test)
        E  = load(fullfile('Data', [P.estname, '.mat']), 'dm_i');
        Ln = load(fullfile('Data', [regexprep(P.estname, '_estfix[^_]*$', ''), '.mat']), 'Gdmnom');
        GT_raw = utils.addfreq(I.GFRF_test, omega_d);   GT = GT_raw;   nT = size(GT_raw, 2);
        mT = I.realmass_test;   labT = strrep(string(I.label_test), "_", " ");
        dmhatT = interp1(realmass, E.dm_i, mT, 'linear', 'extrap');
        GnT = squeeze(freqresp(Ln.Gdmnom, GT_raw.Frequency));
        for j = 1:nT
            GT.ResponseData(1, j, :) = squeeze(GT_raw.ResponseData(1, j, :)).*(1 + dmhatT(j)*GnT);
        end
    end
end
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

fid = fopen(fullfile('results', sprintf('results_summary_%dhz%s.txt', P.f_dist, tag)), 'w');
pr(fid, 'Results summary (pipeline.d_summary), disturbance at %g Hz\n\n', P.f_dist);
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
    printcase(fid, R{c}, compose("%.1f", realmass(:).'));
end
RT = {};
if nT > 0
    pr(fid, '== Test points (not in the identification): %s; EST compensated with dmhat = %s\n\n', ...
        strjoin(labT, ', '), mat2str(dmhatT, 3));
    casesT = {ROB.K_final, GT_raw, ROB.W1_frd, "TEST Robust (order " + ROB.orderK + ")"
              PD.K_final,  GT,     PD.W1_frd,  "TEST Param.-dependent (order " + PD.orderK + "), compensated"
              PD.K_final,  GT_raw, PD.W1_frd,  "TEST Param.-dependent, compensation OFF"};
    RT = cell(size(casesT, 1), 1);
    for c = 1:size(casesT, 1)
        RT{c} = cleval(casesT{c, 1}, casesT{c, 2}, casesT{c, 3}, omega_d, mT, casesT{c, 4}, S_notch_dB);
        printcase(fid, RT{c}, labT);
    end
end
fclose(fid);

%% Task 2: sensitivity figure
figure('position', [969, 593, 442, 330]);
color = orderedcolors("gem");
tiledlayout(2, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
wplot = unique([GFRF.Frequency(:); omega_d + 2*pi*(-3:0.01:3).']);   % finer around f_dist
wplot = wplot(wplot >= min(GFRF.Frequency) & wplot <= max(GFRF.Frequency));
pan = {ROB.K_final, GFRF_raw;  PD.K_final, GFRF};
% nominal plants of the syntheses (dm = 0, Delta = 0), on the synthesis grid (from f_min):
% robust: LFT of b_lftID, EST: LFT of b_lftEst (compensated)
LR = load(fullfile('Data', [regexprep(P.estname, '_estfix[^_]*$', ''), '.mat']), 'GLFT', 'Delta');
LE = load(fullfile('Data', [P.estname, '.mat']), 'GLFT', 'Delta');
Gnom = cell(2, 1);
[nq, np] = size(LR.Delta);   Gnom{1} = LR.GLFT(np+1:end, nq+1:end);
[nq, np] = size(LE.Delta);   Gnom{2} = LE.GLFT(np+1:end, nq+1:end);
W1p  = {ROB.W1_frd, PD.W1_frd};   % performance weights: |S| <= 1/|W1| on the nominal plant
if nT > 0, panT = {GT_raw; GT}; end
tsty = repmat(["--" ":" "-."], 1, nT);   % line style per test point
% test labels for the LaTeX legend: "5.9kg_left" -> "$5.9$ kg left", "screwlesstight" -> "less tight"
labTx = strings(1, nT);
for j = 1:nT
    labTx(j) = strtrim("$" + compose("%g", mT(j)) + "$ kg " + ...
        strrep(regexprep(labT(j), "^[\d.]+kg\s*", ""), "screwlesstight", "less tight"));
end
lab = "$" + compose("%g", realmass(:).') + "$ kg";   lab(realmass == 0) = "$m_a = 0$ kg";   % masses of the id
ax = gobjects(2, 1);
for t = 1:2
    ax(t) = nexttile; hold on
    utils.magplot(inv(W1p{t}), 'Color', [0.75 0.75 0.75], 'LineStyle', '--', 'LineWidth', 0.75, ...
        'DisplayName', '$1/W_1$');   % background: performance bound
    for i = 1:nOP
        Gi = interp(pan{t, 2}(i), wplot);
        utils.magplot(inv(1 + pan{t, 1}*Gi), 'Color', color(i, :), 'LineWidth', 1, 'DisplayName', lab(i));
    end
    for j = 1:nT   % test points: black, one line style each
        Gj = interp(panT{t}(j), wplot(wplot >= min(panT{t}.Frequency) & wplot <= max(panT{t}.Frequency)));
        utils.magplot(inv(1 + pan{t, 1}*Gj), 'Color', 'k', 'LineStyle', tsty(j), 'LineWidth', 1, ...
            'DisplayName', "test " + labTx(j));
    end
    utils.magplot(inv(1 + pan{t, 1}*Gnom{t}), 'Color', 'k', 'LineWidth', 1.5, 'DisplayName', 'nominal');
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
exportgraphics(gcf, fullfile('plots', sprintf('sensitivity_%dhz%s.pdf', P.f_dist, tag)), 'ContentType', 'vector')

%% Task 2b: test points, closed loop on the measured FRFs (|S|, |T|) and Nyquist of L = G K
% identification masses (colour) and test points (black dashed) on the common FRF grid;
% robust: raw FRFs, EST: compensated (test points with dmhat at their mass)
if nT > 0
    wc = GFRF_raw.Frequency;   wc = wc(wc >= min(GT_raw.Frequency) & wc <= max(GT_raw.Frequency));
    GA = {[interp(GFRF_raw, wc), interp(GT_raw, wc)], [interp(GFRF, wc), interp(GT, wc)]};
    labA = [compose("%g kg", realmass(:)); "test " + labT(:)];
    KA = {ROB.K_final, PD.K_final};   nameA = ["robust", "est"];   clname = ["|S| = |1/(1+L)|", "|T| = |L/(1+L)|"];
    ttl = ["Robust (order " + ROB.orderK + ", eta " + compose("%.2f", ROB.eta) + ")", ...
           "EST (order " + PD.orderK + ", eta " + compose("%.2f", PD.eta) + "), compensated"];
    for t = 1:2   % Nyquist of L: N_enc and closest point to -1 for every curve
        utils.nyquistcheck(KA{t}, GA{t}, 'labels', labA, 'name', ttl(t) + ": L = G K", 'verbose', false, ...
            'file', fullfile('plots', sprintf('nyquist_test_%s_%dhz%s', nameA(t), P.f_dist, tag)));
    end
    figure('Name', 'Closed loop on the measured FRFs, test points dashed', 'Position', [100 100 1000 600]);
    tl = tiledlayout(2, 2, 'TileSpacing', 'compact');
    for t = 1:2
        for c = 1:2
            nexttile(tl, (t - 1)*2 + c);   hold on;   grid on
            for i = 1:size(GA{t}, 2)
                L  = KA{t}*GA{t}(i);
                CL = inv(1 + L);   if c == 2, CL = L*CL; end
                if i <= nOP
                    utils.magplot(CL, 'Color', color(i, :), 'LineWidth', 1, 'DisplayName', labA(i));
                else
                    utils.magplot(CL, 'Color', 'k', 'LineStyle', tsty(i - nOP), 'LineWidth', 1.2, 'DisplayName', labA(i));
                end
            end
            xline(P.f_dist, ':', 'HandleVisibility', 'off');   xlim([10 500])
            title(ttl(t) + ": " + clname(c))
        end
    end
    legend(nexttile(tl, 1), 'Location', 'southwest');
    exportgraphics(gcf, fullfile('plots', sprintf('cl_test_%dhz%s.pdf', P.f_dist, tag)), 'ContentType', 'vector')
end

%% Task 4: LaTeX table A (synthesis); table B needs the experiment recordings (Task 3)
fid = fopen(fullfile('results', sprintf('results_tables_%dhz%s.tex', P.f_dist, tag)), 'w');
fprintf(fid, '%% Table A: synthesis (pipeline.d_summary, %g Hz)\n', P.f_dist);
fprintf(fid, '\\begin{tabular}{|l|c|c|}\n\\hline\n & Robust & Param.-dependent \\\\\n\\hline\n');
fprintf(fid, 'Certified $\\eta$ & %.2f & %.2f \\\\\n', ROB.eta, PD.eta);
fprintf(fid, 'Worst $|S(%g\\,\\mathrm{Hz})|$ (dB) & %.1f & %.1f \\\\\n', P.f_dist, R{1}.worst, R{2}.worst);
fprintf(fid, 'Spread at %g Hz (dB) & %.1f & %.1f \\\\\n', P.f_dist, R{1}.spread, R{2}.spread);
fprintf(fid, '$\\min |1+L|$ & %.1f & %.1f \\\\\n', min(R{1}.min1pL), min(R{2}.min1pL));
for j = 1:nT
    fprintf(fid, 'Test %s: $|S(%g\\,\\mathrm{Hz})|$ (dB) & %.1f & %.1f \\\\\n', labT(j), P.f_dist, RT{1}.S80(j), RT{2}.S80(j));
    fprintf(fid, 'Test %s: closed-loop stable & %s & %s \\\\\n', labT(j), yn(RT{1}.stable(j)), yn(RT{2}.stable(j)));
end
fprintf(fid, '\\hline\n\\end{tabular}\n');
fclose(fid);
type(fullfile('results', sprintf('results_tables_%dhz%s.tex', P.f_dist, tag)))
end

%% Local functions
function R = cleval(K, G, W1, omega_d, realmass, name, S_notch_dB)
%CLEVAL |S(f_dist)| per operating point, worst/spread, min |1+L|, Nyquist stability, notch width
    nOP = size(G, 2);
    R.name = name;
    K80 = squeeze(freqresp(K, omega_d));
    R.S80 = zeros(1, nOP);
    for i = 1:nOP
        R.S80(i) = mag2db(abs(1/(1 + K80*squeeze(interp(G(i), omega_d).ResponseData))));
    end
    R.worst  = max(R.S80);
    R.spread = max(R.S80) - min(R.S80);
    T = utils.nyquistcheck(K, G, 'realmass', realmass, 'name', name, 'verbose', false);   % refined at K's narrow poles
    close(gcf)
    R.min1pL = T.min_1pL(:).';   R.f1pL = T.f_Hz(:).';   R.peakS = T.peak_S_dB(:).';
    R.N_enc  = T.N_enc(:).';     R.stable = logical(T.CL_stable(:).') & isstable(K);
    M = utils.ctrlmetrics({K}, name, G, W1, omega_d, 'S_notch_dB', S_notch_dB, 'verbose', false);
    R.notch = M.notch_width_Hz;
end

function printcase(fid, R, rowname)
    pr(fid, '-- %s\n', R.name);
    pr(fid, '   %-26s %12s %10s %12s %8s %8s\n', 'mass (kg)', '|S(f_d)| dB', 'min|1+L|', 'peak|S| dB', 'N_enc', 'stable');
    for i = 1:numel(R.S80)
        pr(fid, '   %-26s %12.1f %10.2f %12.1f %8d %8s\n', rowname(i), R.S80(i), R.min1pL(i), R.peakS(i), ...
            R.N_enc(i), string(R.stable(i)));
    end
    pr(fid, '   worst |S(f_d)| = %.1f dB, spread = %.1f dB, min |1+L| = %.2f (peak |S| %.1f dB), notch (< -20 dB, all OPs) = %.2f Hz\n\n', ...
        R.worst, R.spread, min(R.min1pL), max(R.peakS), R.notch);
end

function s = yn(b)
    if b, s = 'yes'; else, s = 'no'; end
end

function pr(fid, varargin)
%PR print to the command window and to the summary file
    fprintf(varargin{:});
    fprintf(fid, varargin{:});
end
