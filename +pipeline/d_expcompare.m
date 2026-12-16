function T = d_expcompare(P)
%D_EXPCOMPARE  Measured sensitivity on the setup vs predicted, at one mass, both controllers
%
%   T = pipeline.d_expcompare(P)
%
%   Measured |S|: one recording with the same sweep applied as the disturbance (TMS command,
%   Y(13)) three times: open loop, closed loop with the robust controller, closed loop with the
%   EST controller (P.seg_order). S_meas = H_cl/H_ol, H = Payload_acc1 / command (tfestimate).
%   40 Hz sine tests (optional): closed/open ratio of the f_dist amplitude, as markers.
%   Predicted |S|: 1/(1 + K*HP*G) on the measured FRF of that mass (robust: raw FRF; EST: FRF
%   compensated with its dmhat, as on the board), HP = high-pass in front of the controllers
%   (build_model, hp_fc), and on the nominal plant of each synthesis.
%
%   P.sweepfile  recording of the three sweeps (path)
%   P.seg_order  order of the sweeps in it (default ["open" "robust" "est"])
%   P.sinefiles  optional struct with fields robust / est: 40 Hz sine recordings (open -> closed)
%   P.file_rob, P.file_pd   controllers (Data/controller, no .mat)
%   P.estname    EST LFT (Data/<estname>.mat, b_lftEst); the robust LFT is its name without _estfix*
%   P.mass       mass of the test (kg): must be an identified operating point
%   P.f_dist     disturbance frequency (Hz)
%   P.hp_fc      high-pass in front of the controllers on the board (Hz, 0 = none; default 1)
%   P.name       suffix of the output: plots/exp_vs_th_<name>.pdf
%   T            |S(f_dist)| measured (sweep, sine) and predicted, per controller

if ~isfield(P, 'seg_order'), P.seg_order = ["open" "robust" "est"]; end
if ~isfield(P, 'sinefiles'), P.sinefiles = struct(); end
if ~isfield(P, 'hp_fc'),     P.hp_fc = 1; end
fd = P.f_dist;   omega_d = 2*pi*fd;

%% Predicted: measured FRF of that mass, controllers on the board (with the high-pass)
LE = load(fullfile('Data', [P.estname, '.mat']), 'GFRF', 'GFRF_raw', 'realmass', 'GLFT', 'Delta');
LR = load(fullfile('Data', [regexprep(P.estname, '_estfix[^_]*$', ''), '.mat']), 'GLFT', 'Delta');
i = find(abs(LE.realmass - P.mass) < 1e-6, 1);
if isempty(i), error('d_expcompare: %g kg is not an identified operating point (%s)', P.mass, mat2str(LE.realmass)); end
Gc = {utils.addfreq(LE.GFRF_raw(i), omega_d), utils.addfreq(LE.GFRF(i), omega_d)};   % robust, EST
[nq, np] = size(LR.Delta);   Gn{1} = LR.GLFT(np+1:end, nq+1:end);
[nq, np] = size(LE.Delta);   Gn{2} = LE.GLFT(np+1:end, nq+1:end);
ROB = load(fullfile('Data', 'controller', [P.file_rob, '.mat']), 'K_final', 'orderK', 'eta');
PD  = load(fullfile('Data', 'controller', [P.file_pd,  '.mat']), 'K_final', 'orderK', 'eta');
Ts  = ROB.K_final.Ts;
HP  = 1;   if P.hp_fc > 0, HP = c2d(tf([1 0], [1 2*pi*P.hp_fc]), Ts, 'tustin'); end
K   = {ROB.K_final*HP, PD.K_final*HP};
name = ["Robust (order " + ROB.orderK + ", $\eta$ " + compose("%.2f", ROB.eta) + ")", ...
        "EST (order " + PD.orderK + ", $\eta$ " + compose("%.2f", PD.eta) + ")"];
key  = ["robust", "est"];

%% Measured: sweeps (same disturbance sweep, open loop and the two closed loops)
R = load(P.sweepfile);   vn = fieldnames(R);   t = R.(vn{1}).X.Data(:);
[y, d] = utils.loadexp(P.sweepfile);
fs = 1/median(diff(t));
on = abs(d) > 1e-4;   idx = find(on);
br = [0; find(diff(idx) > fs); numel(idx)];     % sweeps separated by > 1 s of zero command
nseg = numel(br) - 1;
if nseg < numel(P.seg_order)
    error('d_expcompare: %d sweeps found in %s, %d expected', nseg, P.sweepfile, numel(P.seg_order));
end
nfft = round(2*fs);   H = cell(1, numel(P.seg_order));
for s = 1:numel(P.seg_order)
    k = idx(br(s) + 1):idx(br(s + 1));
    [H{s}, f] = tfestimate(d(k), y(k), hann(nfft), nfft/2, nfft, fs);
    fprintf('d_expcompare: %s sweep %.1f - %.1f s\n', P.seg_order(s), t(k(1)), t(k(end)));
end
Hol = H{P.seg_order == "open"};
Smeas = {H{P.seg_order == "robust"}./Hol, H{P.seg_order == "est"}./Hol};

%% Measured: 40 Hz sine tests (amplitude at f_dist in 1 s windows, open vs closed loop)
Ssine = nan(1, 2);
for c = 1:2
    if ~isfield(P.sinefiles, key(c)) || isempty(P.sinefiles.(key(c))), continue, end
    [ys, ds, us] = utils.loadexp(P.sinefiles.(key(c)));
    nw = floor(numel(ys)/fs);   A = nan(nw, 1);   Ud = A;   Dd = A;
    for w = 1:nw
        k = (w - 1)*round(fs) + (1:round(fs));
        ph = exp(-1j*omega_d*(k(:) - 1)/fs);
        A(w) = 2*abs(mean(ys(k).*ph));   Ud(w) = std(us(k));   Dd(w) = std(ds(k));
    end
    dist = Dd > 0.5*max(Dd);
    OL = dist & Ud < 1e-4;   CL = find(dist & Ud > 1e-2);
    CL = CL(3:end-1);        % settled closed-loop windows (switching transients out)
    if any(OL) && numel(CL) > 0, Ssine(c) = median(A(CL))/median(A(OL)); end
end

%% Figure
figure('Name', "Measured vs predicted |S|, " + P.mass + " kg", 'Position', [100 100 900 600]);
tl = tiledlayout(2, 1, 'TileSpacing', 'compact');
wp = Gc{1}.Frequency;
T = table('Size', [2 4], 'VariableTypes', repmat("double", 1, 4), ...
    'VariableNames', {'S_pred_dB', 'S_nominal_dB', 'S_sweep_dB', 'S_sine_dB'}, 'RowNames', cellstr(key));
for c = 1:2
    nexttile(tl);   hold on;   grid on
    m = f >= 10 & f <= 500;
    semilogx(f(m), mag2db(abs(Smeas{c}(m))), 'Color', [0.6 0.6 0.6], 'DisplayName', 'measured (sweep)');
    utils.magplot(inv(1 + K{c}*Gc{c}), 'Color', 'b', 'LineWidth', 1.2, 'DisplayName', "predicted, measured FRF " + P.mass + " kg");
    utils.magplot(inv(1 + K{c}*Gn{c}), 'Color', 'k', 'LineStyle', '--', 'LineWidth', 1, 'DisplayName', 'predicted, nominal plant');
    if ~isnan(Ssine(c))
        plot(fd, mag2db(Ssine(c)), 'rv', 'MarkerFaceColor', 'r', 'DisplayName', sprintf('measured (sine %g Hz)', fd));
    end
    set(gca, 'XScale', 'log');   xlim([10 500]);   ylim([-60 20]);   ylabel('|S| (dB)')
    title(name(c) + ", " + P.mass + " kg", 'Interpreter', 'latex')
    legend('Location', 'southwest')
    [~, kd] = min(abs(f - fd));
    T.S_pred_dB(c)    = mag2db(abs(squeeze(interp(inv(1 + K{c}*Gc{c}), omega_d).ResponseData)));
    T.S_nominal_dB(c) = mag2db(abs(squeeze(interp(inv(1 + K{c}*Gn{c}), omega_d).ResponseData)));
    T.S_sweep_dB(c)   = mag2db(abs(Smeas{c}(kd)));
    T.S_sine_dB(c)    = mag2db(Ssine(c));
end
xlabel(tl, 'Frequency (Hz)')
exportgraphics(gcf, fullfile('plots', "exp_vs_th_" + P.name + ".pdf"), 'ContentType', 'vector')
fprintf('d_expcompare: |S(%g Hz)| at %g kg (sweep: %.1f Hz resolution, notch under-resolved)\n', fd, P.mass, f(2) - f(1));
disp(T)
end
