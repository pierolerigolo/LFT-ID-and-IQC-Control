function d_summary(P)
%D_SUMMARY  Results of the chosen pair of controllers: numbers, sensitivity and Nyquist plots
%
%   pipeline.d_summary(P)
%
%   Evaluated on the measured FRFs with the loop of Fig. 7, S_i = (1 + G_i C_i K)^-1:
%   Robust controller    : C_i = 1, on Gi
%   Param.-dependent     : C_i = 1 + a P22 dtheta_hat_i, on GiCi (each operating point with its own
%                          estimate) and on Gi (same K, compensation switched off)
%
%   P.lfr_theta  LFR G^theta file (Data/<lfr_theta>.mat, b_lfrTheta output: Gi, GiCi, dtheta_i)
%   P.file_Krob  robust controller (Data/controller/<file_Krob>.mat)
%   P.file_Kpdep parameter-dependent controller
%   P.f_dist     attenuation frequency (Hz)
%   P.tag        suffix of the output names ('' default)
%   P.frf        a_frfID file with the test points (Data/<frf>.mat: Gi_test, m_a_test, label_test),
%                optional. Each test point is evaluated with both controllers (parameter-dependent:
%                dtheta_hat interpolated at its mass, as on the board) and drawn dashed
%   Outputs: results/results_summary_<f_dist>hz<tag>.txt,
%            plots/sensitivity_<f_dist>hz<tag>.pdf; with test points also plots/cl_test_<f_dist>hz<tag>.pdf
%            (|S|, |T|) and plots/nyquist_test_{robust,pdep}_<f_dist>hz<tag>.pdf (+ .csv)

if ~isfield(P, 'tag'), P.tag = ''; end
tag = P.tag;
omega_d    = 2*pi*P.f_dist;
S_notch_dB = -20;        % notch width: band around f_dist where |S| < S_notch_dB on every operating point
file_Krob = P.file_Krob;   file_Kpdep = P.file_Kpdep;

L = load(fullfile('Data', [P.lfr_theta, '.mat']), 'GiCi', 'Gi', 'm_a', 'dtheta_i', 'a', 'P22');
GiCi = utils.addfreq(L.GiCi, omega_d);   Gi = utils.addfreq(L.Gi, omega_d);   m_a = L.m_a;
nOP = size(GiCi, 2);
% test points (not in the identification): G and G C, dtheta_hat interpolated at their mass
nT = 0;
if isfield(P, 'frf') && ~isempty(P.frf)
    I = load(fullfile('Data', [P.frf, '.mat']));
    if isfield(I, 'Gi_test') && ~isempty(I.Gi_test)
        GiT = utils.addfreq(I.Gi_test, omega_d);   GiCiT = GiT;   nT = size(GiT, 2);
        mT = I.m_a_test;   labT = strrep(string(I.label_test), "_", " ");
        dtheta_hatT = interp1(m_a, L.dtheta_i, mT, 'linear', 'extrap');
        P22T = squeeze(freqresp(L.P22, GiT.Frequency));
        for j = 1:nT
            GiCiT.ResponseData(1, j, :) = squeeze(GiT.ResponseData(1, j, :)).*(1 + L.a*dtheta_hatT(j)*P22T);
        end
    end
end
ROB = load(fullfile('Data', 'controller', [file_Krob, '.mat']), 'K', 'eta', 'gamma', 'W1_frd', 'orderK');
PDEP  = load(fullfile('Data', 'controller', [file_Kpdep,  '.mat']), 'K', 'eta', 'gamma', 'W1_frd', 'orderK');
if ~exist('results', 'dir'), mkdir('results'); end

%% Task 1: synthesis numbers
cases = {ROB.K, Gi, ROB.W1_frd, "Robust (order "     + ROB.orderK + ")"
         PDEP.K,  GiCi,     PDEP.W1_frd,  "Param.-dependent (order " + PDEP.orderK + "), compensated"
         PDEP.K,  Gi, PDEP.W1_frd,  "Param.-dependent, compensation OFF"};
R = cell(size(cases, 1), 1);
for c = 1:size(cases, 1)
    R{c} = cleval(cases{c, 1}, cases{c, 2}, cases{c, 3}, omega_d, m_a, cases{c, 4}, S_notch_dB);
end

fid = fopen(fullfile('results', sprintf('results_summary_%dhz%s.txt', P.f_dist, tag)), 'w');
pr(fid, 'Results summary (pipeline.d_summary), disturbance at %g Hz\n\n', P.f_dist);
ctrl = {ROB, "Robust", file_Krob; PDEP, "Param.-dependent", file_Kpdep};
for k = 1:2
    C = ctrl{k, 1};
    pr(fid, '== %s controller (order %d)\n   %s\n', ctrl{k, 2}, C.orderK, ctrl{k, 3});
    pr(fid, '   certified eta = %.3f', C.eta);
    if k == 1
        pr(fid, '  (eta >= 1: %s, the whole identified range is covered)\n', string(C.eta >= 1));
    else
        pr(fid, '  (estimation error: |theta - theta_hat| <= eta*theta_r)\n');
    end
    pr(fid, '   gamma = ||W1 S0||_inf on the nominal model = %.3f  (with its own W1: peak %.0f dB)\n', ...
        C.gamma, mag2db(min(abs(1./squeeze(C.W1_frd.ResponseData)))));
    pr(fid, '   K open-loop stable: %s\n\n', string(isstable(C.K)));
end
for c = 1:size(cases, 1)
    printcase(fid, R{c}, compose("%.1f", m_a(:).'));
end
RT = {};
if nT > 0
    pr(fid, '== Test points (not in the identification): %s; param.-dependent with dtheta_hat = %s\n\n', ...
        strjoin(labT, ', '), mat2str(dtheta_hatT, 3));
    casesT = {ROB.K, GiT, ROB.W1_frd, "TEST Robust (order " + ROB.orderK + ")"
              PDEP.K,  GiCiT,     PDEP.W1_frd,  "TEST Param.-dependent (order " + PDEP.orderK + "), compensated"
              PDEP.K,  GiT, PDEP.W1_frd,  "TEST Param.-dependent, compensation OFF"};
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
wplot = unique([GiCi.Frequency(:); omega_d + 2*pi*(-3:0.01:3).']);   % finer around f_dist
wplot = wplot(wplot >= min(GiCi.Frequency) & wplot <= max(GiCi.Frequency));
pan = {ROB.K, Gi;  PDEP.K, GiCi};
% nominal plants G0 of the syntheses (dtheta = 0, Delta2 = 0), on Omega_s: G of b_lfrID and G^theta of b_lfrTheta
LR = load(fullfile('Data', [regexprep(P.lfr_theta, '_theta[^_]*$', ''), '.mat']), 'G', 'Delta');
LE = load(fullfile('Data', [P.lfr_theta, '.mat']), 'G', 'Delta');
G0 = cell(2, 1);
[nq, np] = size(LR.Delta);   G0{1} = LR.G(np+1:end, nq+1:end);
[nq, np] = size(LE.Delta);   G0{2} = LE.G(np+1:end, nq+1:end);
W1p  = {ROB.W1_frd, PDEP.W1_frd};   % performance weights: |S| <= 1/|W1| on the nominal plant
if nT > 0, panT = {GiT; GiCiT}; end
tsty = repmat(["--" ":" "-."], 1, nT);   % line style per test point
% test labels for the LaTeX legend: "5.9kg_left" -> "$5.9$ kg left", "screwlesstight" -> "less tight"
labTx = strings(1, nT);
for j = 1:nT
    labTx(j) = strtrim("$" + compose("%g", mT(j)) + "$ kg " + ...
        strrep(regexprep(labT(j), "^[\d.]+kg\s*", ""), "screwlesstight", "less tight"));
end
lab = "$" + compose("%g", m_a(:).') + "$ kg";   lab(m_a == 0) = "$m_a = 0$ kg";   % masses of the id
ax = gobjects(2, 1);
for t = 1:2
    ax(t) = nexttile; hold on
    utils.magplot(inv(W1p{t}), 'Color', [0.75 0.75 0.75], 'LineStyle', '--', 'LineWidth', 0.75, ...
        'DisplayName', '$1/W_1$');   % background: performance bound
    for i = 1:nOP
        Gw = interp(pan{t, 2}(i), wplot);
        utils.magplot(inv(1 + pan{t, 1}*Gw), 'Color', color(i, :), 'LineWidth', 1, 'DisplayName', lab(i));
    end
    for j = 1:nT   % test points: black, one line style each
        Gj = interp(panT{t}(j), wplot(wplot >= min(panT{t}.Frequency) & wplot <= max(panT{t}.Frequency)));
        utils.magplot(inv(1 + pan{t, 1}*Gj), 'Color', 'k', 'LineStyle', tsty(j), 'LineWidth', 1, ...
            'DisplayName', "test " + labTx(j));
    end
    utils.magplot(inv(1 + pan{t, 1}*G0{t}), 'Color', 'k', 'LineWidth', 1.5, 'DisplayName', 'nominal');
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
% robust: G_i, param.-dependent: G_i C_i (test points with dtheta_hat at their mass)
if nT > 0
    wc = Gi.Frequency;   wc = wc(wc >= min(GiT.Frequency) & wc <= max(GiT.Frequency));
    GA = {[interp(Gi, wc), interp(GiT, wc)], [interp(GiCi, wc), interp(GiCiT, wc)]};
    labA = [compose("%g kg", m_a(:)); "test " + labT(:)];
    KA = {ROB.K, PDEP.K};   nameA = ["robust", "pdep"];   clname = ["|S| = |1/(1+L)|", "|T| = |L/(1+L)|"];
    ttl = ["Robust (order " + ROB.orderK + ", eta " + compose("%.2f", ROB.eta) + ")", ...
           "Param.-dependent (order " + PDEP.orderK + ", eta " + compose("%.2f", PDEP.eta) + "), compensated"];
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

end

%% Local functions
function R = cleval(K, G, W1, omega_d, m_a, name, S_notch_dB)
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
    T = utils.nyquistcheck(K, G, 'm_a', m_a, 'name', name, 'verbose', false);   % refined at K's narrow poles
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

function pr(fid, varargin)
%PR print to the command window and to the summary file
    fprintf(varargin{:});
    fprintf(fid, varargin{:});
end
