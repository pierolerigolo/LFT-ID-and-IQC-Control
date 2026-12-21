%% paper_time_and_tables  -  Time-domain figure (controller off -> on, 7.6 kg) and the paper tables
%
%   Reads only saved results: controllers (Data/controller), LFTs and FRFs (Data/*.mat, b_lftID /
%   b_lftEst / a_frfID outputs) and the test-2 recordings (Data/Experiments/16122026_test2_*).
%   Nothing is identified or synthesised again.
%
%   Part 1: payload acceleration (Payload_acc1, m/s^2: ADC -> V/g -> x 9.80655 in the Simulink model,
%           "Payload Accelerometers" subsystem) of the 40 Hz sine tests at 7.6 kg, both controllers,
%           time axis shifted so that the controller switch-on falls on t_on.
%           No enable/switch signal is logged: the switch-on is the first sample where the controller
%           output x_command departs from its controller-off level (linear trend fitted on 1 s of
%           controller-off data; threshold max(50 x residual std, 1e-4)).
%           -> plots/time_on_off.pdf
%   Part 2: Table A (synthesis) and Table B (experiment) -> results/results_tables.tex
%
%   Paper values (current draft) are kept below ONLY to flag the numbers that changed.

clear; close all; clc

%% Config (as d_report.m)
expname = 'newsim38l_etfe_nat';          % identification (main.m, expname_new)
f_min   = 18;                            % lower end of the synthesis grid (Hz)
f_max   = 500;                           % upper end of the synthesis grid (Hz, Nyquist)
f_dist  = 40;                            % disturbance frequency (Hz)
W       = 442;                           % figure width (px): one column of the article
H2      = 290;                           % height (px) of the two-panel sensitivity figure (d_report H3)
lftname = ['LFT_GFRF_GdmGLTIW2opt_', expname, '_', num2str(f_dist), 'hz_fmin', num2str(f_min), '_hyb_d', num2str(f_dist)];   % b_lftID output
estname = [lftname, '_estfix0'];                                    % b_lftEst output (EST LFT)
file_rob = 'LFT_GFRF_GdmGLTIW2opt_newsim38l_etfe_nat_40hz_fmin18_hyb_d40_controller_order16_40hz_-44db_nperfoptiIQC_notconv_etai1.00_etaf1.20_multi_freq';      % Krob
file_pd  = 'EST_LFT_GFRF_GdmGLTIW2opt_newsim38l_etfe_nat_40hz_fmin18_hyb_d40_estfix0_controller_order16_40hz_-50db_nperfoptiIQC_notconv_etai0.05_etaf0.41_multi_freq';   % Kparvar
exp_dir  = fullfile('Data', 'Experiments', '16122026_test2_newsim38l_Krob-o16-44dB_Kparvar-o16-50dB-eta0.05_hp1Hz');
test59   = "5.9kg_left_test2";           % a_frfID test point: 5.9 kg mounted as in the sine tests

omega_d = 2*pi*f_dist;
color   = orderedcolors("gem");

%% Part 1 - Time-domain figure: controller off -> on, 7.6 kg
t_on    = 1;                             % s, activation instant after the shift
t_win   = [t_on - 1, t_on + 1.5];        % s, x-limits (robust transient ~1 s)
n_per   = 80;                            % 40 Hz periods in each amplitude window (2 s)
t_settle = 1;                            % s after the switch-on before the closed-loop window
sine76  = ["7.6kg_sine_rob.mat", "7.6kg_sine_paramvar.mat"];   % robust, param.-dependent
lab76   = ["Robust", "Param.-dependent"];

% Height of one tile of the sensitivity figure (d_report section 3 layout and style)
fr = figure('position', [969, 593, W, H2]);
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
fprintf('Sensitivity figure [969 593 %d %d]: tile axes height %.1f px (top %.1f, bottom %.1f)\n', ...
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

fig = figure('position', [969, 593, W, 200]);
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
    dh = h_tile - pa(4);
    if abs(dh) < 0.5, break, end
    fig.Position(4) = fig.Position(4) + round(dh);
end
pa = getpixelposition(ax);
fprintf('time_on_off: figure position [%s], plot box height %.1f px (target %.1f), x-window %g..%g s\n', ...
    num2str(fig.Position), pa(4), h_tile, t_win);
exportgraphics(fig, fullfile('plots', 'time_on_off.pdf'), 'ContentType', 'vector')

%% Part 2 - Tables
E  = load(fullfile('Data', [estname, '.mat']), 'GFRF_raw', 'realmass', 'dm_i');
LR = load(fullfile('Data', [lftname, '.mat']), 'Gdmnom', 'GLTImean');
I  = load(fullfile('Data', ['GFRF_iddata_', expname, '.mat']), 'GFRF_test', 'realmass_test', 'label_test');
ROB = load(fullfile('Data', 'controller', [file_rob, '.mat']), 'K_final', 'eta');
PD  = load(fullfile('Data', 'controller', [file_pd,  '.mat']), 'K_final', 'eta');
K   = {ROB.K_final, PD.K_final};
realmass = E.realmass(:).';   nOP = numel(realmass);
[ms, is] = sort(realmass);
dmhat = @(mass) interp1(ms, E.dm_i(is), mass, 'linear');   % linear in mass (as on the board)

% S_i = 1/(1 + G_i C_i K) on the measured FRF G_i, C_i = 1 (robust) or 1 + dmhat_i G_nom (param.-dep.)
Sfun = @(G, Kc, dm, w) 1./(1 + squeeze(interp(G, w).ResponseData).*(1 + dm*squeeze(freqresp(LR.Gdmnom, w))) ...
                         .*squeeze(freqresp(Kc, w)));
dmC = {zeros(1, nOP), E.dm_i(:).'};   % compensation per controller and operating point

% Table A: |S_i(40 Hz)| on the 4 identified points; min |1+L| on the dense grid of utils.nyquistcheck
% (5000 points over the FRF range + refinement at K's narrow poles, as d_summary); the value on the
% synthesis grid f_min..f_max (b_lftID w_lft) is printed for reference: it misses dips between its points
w_syn = LR.GLTImean.Frequency;                       % synthesis grid of b_lftID (w_lft)
w_syn = w_syn(w_syn >= 2*pi*f_min*(1 - 1e-9) & w_syn <= 2*pi*f_max*(1 + 1e-9));
GA = utils.addfreq(E.GFRF_raw, omega_d);
S40 = zeros(2, nOP);   min1pL = zeros(2, nOP);   min1pL_dense = zeros(2, nOP);
for c = 1:2
    for i = 1:nOP
        S40(c, i)    = mag2db(abs(Sfun(GA(i), K{c}, dmC{c}(i), omega_d)));
        min1pL(c, i) = min(abs(1./Sfun(E.GFRF_raw(i), K{c}, dmC{c}(i), w_syn)));
    end
    % reference: dense grid (5000 points + refinement at K's narrow poles), as in d_summary
    GC = E.GFRF_raw;   Gn = squeeze(freqresp(LR.Gdmnom, GC.Frequency));
    for i = 1:nOP
        GC.ResponseData(1, i, :) = squeeze(E.GFRF_raw.ResponseData(1, i, :)).*(1 + dmC{c}(i)*Gn);
    end
    T = utils.nyquistcheck(K{c}, GC, 'realmass', realmass, 'verbose', false);   close(gcf)
    min1pL_dense(c, :) = T.min_1pL(:).';
end
TA = struct('eta', [ROB.eta, PD.eta], 'worst', max(S40, [], 2).', 'spread', (max(S40, [], 2) - min(S40, [], 2)).', ...
            'min1pL', min(min1pL_dense, [], 2).');
fprintf('\nTable A (synthesis grid: %d points, %g-%g Hz)\n', numel(w_syn), w_syn(1)/2/pi, w_syn(end)/2/pi);
fprintf('   %-10s %12s %12s\n', 'mass (kg)', 'Robust', 'Param.-dep.');
for i = 1:nOP
    fprintf('   %-10g |S(40)| %6.1f dB %6.1f dB   min|1+L| %.3f %.3f (dense grid %.3f %.3f)\n', realmass(i), ...
        S40(1, i), S40(2, i), min1pL(1, i), min1pL(2, i), min1pL_dense(1, i), min1pL_dense(2, i));
end
fprintf('   min|1+L| (table, dense grid): %.3f / %.3f; on the synthesis grid: %.3f / %.3f\n', ...
    min(min1pL_dense, [], 2), min(min1pL, [], 2));

% Table B: measured (sine tests) and predicted |S(40 Hz)|
massB  = [0 2.1 3.8 5.9 7.6];
nameB  = ["0~kg", "2.1~kg", "3.8~kg", "5.9~kg$^\dagger$", "7.6~kg"];
sfile  = ["_sine_rob.mat", "_sine_paramvar.mat"];
jT = find(ismember(string(I.label_test), test59));
if isempty(jT), error('paper_time_and_tables: test point %s not in GFRF_iddata_%s', test59, expname); end
GT = utils.addfreq(I.GFRF_test(1, jT), omega_d);
meas = nan(numel(massB), 2);   pred = meas;   Aol = meas;   Acl = meas;
for r = 1:numel(massB)
    i = find(abs(realmass - massB(r)) < 1e-6, 1);
    for c = 1:2
        [meas(r, c), Aol(r, c), Acl(r, c)] = sineS(fullfile(exp_dir, sprintf('%gkg%s', massB(r), sfile(c))), f_dist);
        if ~isempty(i)                                  % identified point: its identified FRF
            pred(r, c) = mag2db(abs(Sfun(GA(i), K{c}, dmC{c}(i), omega_d)));
        else                                            % 5.9 kg: test-mount FRF, dmhat interpolated
            pred(r, c) = mag2db(abs(Sfun(GT, K{c}, (c == 2)*dmhat(massB(r)), omega_d)));
        end
    end
end
fprintf('\nTable B: measured 20 log10(A_on/A_off) (sine tests), predicted 20 log10|S_i(40 Hz)|\n');
fprintf('   A = 2|mean(y e^{-j w t})| in 1 s windows (40 periods), median over the controller-off windows\n');
fprintf('   (disturbance on, std(u) < 1e-4) and the settled controller-on windows (std(u) > 1e-2, first 2 and last dropped)\n');
for r = 1:numel(massB)
    fprintf('   %4.1f kg  Robust %6.1f (%6.1f)   Param.-dep. %6.1f (%6.1f)   [A_off %.3g / %.3g, A_on %.3g / %.3g m/s^2]\n', ...
        massB(r), meas(r, 1), pred(r, 1), meas(r, 2), pred(r, 2), Aol(r, 1), Aol(r, 2), Acl(r, 1), Acl(r, 2));
end
fprintf('   (7.6 kg, Part 1 windows: %.1f / %.1f dB)\n', mag2db(A76(:, 2)./A76(:, 1)));

% LaTeX
fid = fopen(fullfile('results', 'results_tables.tex'), 'w');
fprintf(fid, '%% Table A (tab:synthesis) and Table B (tab:experiment): paper_time_and_tables.m\n');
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

%% Check against the current paper (values of the draft, used only for this comparison)
paperA = [1.20 0.41; -29.2 -48.1; 11.6 1.9; 0.42 0.40];
newA   = [round(TA.eta, 2); round(TA.worst, 1); round(TA.spread, 1); round(TA.min1pL, 2)];
rowA   = ["eta", "worst |S(40)|", "spread", "min|1+L|"];
paperB = cat(3, [-32.5 -50.0; -40.6 -49.5; -40.8 -48.5; -31.2 -46.4; -29.2 -48.2], ...   % measured
                [-32.4 -50.0; -40.3 -49.0; -40.8 -48.4; -31.2 -46.4; -29.2 -48.1]);      % predicted
newB   = cat(3, round(meas, 1), round(pred, 1));
fprintf('\nDifferences from the paper:\n');   nd = 0;
for q = 1:size(paperA, 1)
    for c = 1:2
        if abs(newA(q, c) - paperA(q, c)) > 1e-9
            fprintf('   Table A %s, %s: paper %g, now %g\n', rowA(q), lab76(c), paperA(q, c), newA(q, c));   nd = nd + 1;
        end
    end
end
kind = ["measured", "predicted"];
for r = 1:numel(massB)
    for c = 1:2
        for q = 1:2
            if abs(newB(r, c, q) - paperB(r, c, q)) > 1e-9
                fprintf('   Table B %g kg %s %s: paper %.1f, now %.1f\n', massB(r), lab76(c), kind(q), paperB(r, c, q), newB(r, c, q));
                nd = nd + 1;
            end
        end
    end
end
if nd == 0, fprintf('   none\n'); end

%% Local functions
function [k_on, J] = switchon(u, d, fs)
%SWITCHON first sample where the controller output leaves its controller-off level
%   Coarse: first 1 s window with the disturbance on and std(u) > 1e-2 (d_expcompare criterion).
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
%SINES measured |S(f_dist)| of a sine test, as d_expcompare / d_report section 4: amplitude at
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
