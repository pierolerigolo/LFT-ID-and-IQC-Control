%% c_IQCcontrolSynDisk  -  Step 3 (alternative): robust controller with a disk uncertainty set
%
%   Additive disk uncertainty on the measured FRFs (no mass block, no W2),
%   Hindi, Seong, Boyd (2002), "Computing optimal uncertainty models from
%   frequency domain data", CDC  ->  MATLAB ucover (Robust Control Toolbox):
%       G(jw) in { G_hat(jw) + r(jw) delta : |delta| <= 1, delta complex }
%   Nominal model G_hat (nominal_type):
%     "chebyshev"  centre of the smallest disk holding all the operating points at
%                  every frequency (optimal nominal, smallest radius)
%     "mean"       average of the measured FRFs
%     "elliptical" nominal of find_elliptical_uncertainty (same as c_IQCcontrolSynElli)
%   Radius r(jw): ucover(..., 'Additive') around G_hat; disk_radius = "pointwise"
%   uses its pointwise bound W1opt = max_i |G_i - G_hat|, "fitted" the rational
%   weight of order nWdisk (always >= W1opt), "filter" the rational ADDITIVE
%   uncertainty filter W_add = W1/disk_margin itself (Hindi et al.: G = G_hat + W_add delta,
%   |delta| <= 1); W_add is used directly in the H-inf robustness plant.
%   The disk is the elliptical set with A(jw) = I/r(jw): same IQC, multiplier
%   PI = diag(1, -1/r^2). Same frequency grid, measured FRFs, W1 and stages as
%   c_IQCcontrolSynElli:
%     1  robust stability only (slack minimised)
%     2  min nominal H-inf  s.t. robust stability
%   with the same open-loop-stable fallbacks (final = best OL-stable stage-2 controller).
%
%   robust_method = "hinf": full Hindi et al. version, H-inf framework only (no IQC).
%     Additive disk |G - G_hat| <= r  ->  robust stability by small gain:
%         || r K/(1 + G_hat K) ||_inf <= 1      (generalised plant [0, r; -1, -G_hat])
%     stage 1  min || r K S ||_inf (until <= 1, robustly stable)
%     stage 2  min || W1 S ||_inf  s.t.  || r K S ||_inf <= 1
%   robust_method = "iqc": same disk through the IQC multiplier diag(1, -1/r^2).
%   For a SISO disk both describe the same set; "hinf" uses only datadriven.Objective.Hinf.
%
%   Output: Data/controller/DISK[HINF]_<expname>_controller_... .mat and the run diary.
%
close all; clc; clear; clear("yalmip");

%% Config
idname        = 'LFT_GFRF_GdmGLTIW2opt_1028_etfe';  % only its frequency grid and measured FRFs are used
orderK_list   = 18 %10:2:20;     % controller orders to synthesise
Ts            = 0.001;
seed          = 22;
robust_method = "hinf";      % "hinf" (Hindi et al., small gain in H-inf) | "iqc"
slack_tol     = 1e-6;        % stage 1 is feasible (robustly stable) only if its slack <= slack_tol
cl_check      = true;        % accept a controller only if K is OL stable AND L = G K does not
                             % encircle -1 on any measured FRF (utils.encirclements)

% Disk uncertainty
nominal_type  = "chebyshev"; % "chebyshev" | "mean" | "elliptical"
disk_radius   = "filter";    % "filter" (additive filter W_add of order nWdisk, Hindi et al.)
                             % | "pointwise" (ucover W1opt) | "fitted" (max(|W1|, W1opt))
nWdisk        = 4;           % order of the ucover fit (additive filter)
disk_margin   = 1.1;         % as cone(A*x + b, 1.1) in the EPFL find_elliptical_uncertainty:
                             % the FRFs lie at disk_margin*r, i.e. r = r_fit/disk_margin
                             % (1 = disks through the farthest FRF)

% Performance weight W1 = floor_gain + peak_extra * band-pass at omega_d
omega_d       = 80*2*pi;   % disturbance frequency (rad/s)
floor_gain    = 0.5;
peak_extra    = 500;
zeta_d        = 0.001;
zeta_n        = 0.0001;

% IQC
alpha_PI        = 0;         % split of the multiplier (Gupta et al. 2024, Cor. 1)
beta_PI         = 0.5;

% Optimisation
solver          = 'mosek';
mosek_near_rel  = 1e6;       % MOSEK default 1e3
max_iter        = 30;
max_iter_stage2 = 20;        % stage 2 ends after this many iterations even if the
                             % objective still oscillates (Inf = only on convergence)
obj_err         = [5e-3, 1e-3];   % convergence tolerance per stage

% Solver paths (machine specific)
% addpath(genpath("C:\Users\admin\mosek"))
% addpath(genpath("C:\Program Files\Mosek\10.1"))
% addpath(genpath("C:\Users\admin\Documents\MATLAB\tbxmanager"))
addpath(genpath("/Users/pierre/mosek"))
addpath(genpath("/Users/pierre/Documents/MATLAB/tbxmanager"))

%% Load the measured FRFs and the frequency grid
load(fullfile('Data', sprintf('%s.mat', idname)), 'GLFT', 'GFRF')
GFRF = utils.addfreq(GFRF, omega_d);   % make sure the attenuation frequency is an FRF point
realmass = [];
if ismember('realmass', who('-file', fullfile('Data', sprintf('%s.mat', idname))))
    load(fullfile('Data', sprintf('%s.mat', idname)), 'realmass')
end
W_lft   = GLFT.Frequency;
nOP     = size(GFRF, 2);
GFRF_w  = interp(GFRF, W_lft);
diskname = ['DISK_', regexprep(idname, '^.*?_(\d{4}_.*)$', '$1')];
if robust_method == "hinf", diskname = ['DISKHINF_', diskname(6:end)]; end   % e.g. DISK_1028_etfe

%% Nominal model and disk uncertainty (ucover, Hindi et al. 2002)
clear frdmodels
for i = 1:nOP
    frdmodels(1, 1, i) = GFRF_w(i); %#ok<SAGROW>   1 x 1 x nOP model array
end
Z = squeeze(frdmodels.ResponseData);           % nw x nOP
if isvector(Z), Z = Z(:); end
if size(Z, 1) ~= numel(W_lft), Z = Z.'; end
switch nominal_type
    case "chebyshev"
        c = zeros(numel(W_lft), 1);
        for k = 1:numel(W_lft)
            c(k) = min_disk(Z(k, :));
        end
        G_hat = frd(reshape(c, 1, 1, []), W_lft, GFRF_w.Ts);
    case "mean"
        G_hat = frd(reshape(mean(Z, 2), 1, 1, []), W_lft, GFRF_w.Ts);
    case "elliptical"
        model_elliptical = datadriven.find_elliptical_uncertainty(frdmodels, W_lft, 'verbosity', 1);
        G_hat = model_elliptical.NominalModel;
end
[ny, nu] = size(G_hat);

r_opt = max(abs(Z - squeeze(G_hat.ResponseData)), [], 2);   % pointwise bound
W_disk = [];
try
    [~, info_disk] = ucover(frdmodels, G_hat, nWdisk, [], 'Additive');
    W_disk = info_disk.W1;
    r_opt  = abs(squeeze(info_disk.W1opt.ResponseData));
catch ME
    % ucover's rational fit (fitmagfrd) can fail; the pointwise bound does not need it
    warning('c:ucover', 'ucover failed (%s): pointwise radius computed directly.', ME.message);
end
switch disk_radius
    case "pointwise"
        r = r_opt(:);
    case "fitted"
        if isempty(W_disk), error('disk_radius = "fitted" needs the ucover fit.'); end
        r = max(abs(squeeze(freqresp(W_disk, W_lft))), r_opt(:));
    case "filter"
        if isempty(W_disk), error('disk_radius = "filter" needs the ucover fit (W_add).'); end
        r = abs(squeeze(freqresp(W_disk, W_lft)));
        under = r < r_opt(:)*(1 - 1e-3);
        if any(under)
            warning('c:Wadd', ['The additive filter is below the pointwise radius at %d of %d frequencies ' ...
                '(worst %.1f %% at %.1f Hz): increase nWdisk.'], nnz(under), numel(r), ...
                100*max(1 - r(under)./r_opt(under)), W_lft(find(under & (1 - r./r_opt(:)) == max(1 - r(under)./r_opt(under)), 1))/2/pi);
        end
end
W_add = [];
if ~isempty(W_disk), W_add = W_disk/disk_margin; end   % additive uncertainty filter (Hindi et al.)
r = r/disk_margin;                              % IQC radius (same convention as the EPFL ellipses)
r = max(r, 1e-6*max(r));                        % no zero radius (PI = diag(1, -1/r^2))
bad = ~isfinite(r) | ~isfinite(squeeze(G_hat.ResponseData));
if any(bad)
    error('Disk set / nominal model not finite at %s Hz.', mat2str(W_lft(bad).'/2/pi, 4));
end
model_disk = struct('NominalModel', G_hat, 'Radius', frd(reshape(r, 1, 1, []), W_lft, Ts), ...
    'RadiusPointwise', r_opt(:), 'Weight', W_disk, 'nominal_type', nominal_type, ...
    'disk_radius', disk_radius, 'disk_margin', disk_margin, 'W_add', W_add);

% FRFs, nominal model and |G_hat| +/- r
Gmag = abs(squeeze(G_hat.ResponseData));
figure('Position',[635,928,560,291]); hold on
for i = 1:nOP
    utils.magplot(GFRF_w(i), 'Color', [0.7 0.7 0.7], 'LineWidth', 0.5, 'HandleVisibility', 'off');
end
utils.magplot(G_hat, 'Color', 'b', 'LineWidth', 2, 'DisplayName', 'Nominal G\_hat (' + nominal_type + ')');
plot(W_lft/2/pi, mag2db(Gmag + r), 'r--', 'DisplayName', '|G\_hat| \pm r')
plot(W_lft/2/pi, mag2db(max(Gmag - r, 0.01)), 'r--', 'HandleVisibility', 'off')
plot(W_lft/2/pi, mag2db(r), 'm', 'DisplayName', ifelse_str(disk_radius == "filter", '|W_{add}| (additive filter)', 'radius r'))
title('Measured FRFs, nominal model and disk set')
legend('location','southwest')
exportgraphics(gcf,fullfile('plots','diskbode.pdf'),'ContentType','vector')

% Nyquist: operating points and disks at a few frequencies
figure('Position',[635,928,560,291]); hold on; axis equal; grid on
plot(real(squeeze(G_hat.ResponseData)), imag(squeeze(G_hat.ResponseData)), 'b', 'DisplayName', 'G\_hat')
th = linspace(0, 2*pi, 100);
for k = round(linspace(1, numel(W_lft), 8))
    plot(real(Z(k, :)), imag(Z(k, :)), 'k.', 'MarkerSize', 12, 'HandleVisibility', 'off')
    plot(real(G_hat.ResponseData(1, 1, k)) + disk_margin*r(k)*cos(th), ...   % *disk_margin as A/1.1 for the ellipses
         imag(G_hat.ResponseData(1, 1, k)) + disk_margin*r(k)*sin(th), 'r', 'HandleVisibility', 'off')
end
xlabel('Re'); ylabel('Im'); title('Disk set (8 frequencies)')
exportgraphics(gcf,fullfile('plots','disknyquist.pdf'),'ContentType','vector')

%% Nyquist zoom: 70-120 Hz only, 8 disks spread over that band
f_zoom = [70 120];
kz  = find(W_lft/2/pi >= f_zoom(1) & W_lft/2/pi <= f_zoom(2));
Gz  = squeeze(G_hat.ResponseData);
figure('Position',[1162,936,398,302]); hold on; axis equal; grid on
for i = 1:size(Z, 2)
    plot(real(Z(kz, i)), imag(Z(kz, i)), 'Color', [0.7 0.7 0.7], 'HandleVisibility', 'off')
end
plot(real(Gz(kz)), imag(Gz(kz)), 'b', 'DisplayName', 'G\_hat')
for k = kz(round(linspace(1, numel(kz), 3))).'
    plot(real(Z(k, :)), imag(Z(k, :)), 'k.', 'MarkerSize', 12, 'HandleVisibility', 'off')
    plot(real(Gz(k)) + disk_margin*r(k)*cos(th), imag(Gz(k)) + disk_margin*r(k)*sin(th), 'r', 'HandleVisibility', 'off')
    text(real(Gz(k)), imag(Gz(k)), sprintf(' %.0f Hz', W_lft(k)/2/pi), 'FontSize', 7)
end
xlabel('Re'); ylabel('Im'); title(sprintf('Disk set (8 frequencies, %g-%g Hz)', f_zoom))
exportgraphics(gcf,fullfile('plots','disknyquistzoom.pdf'),'ContentType','vector')

%% Performance weight W1 (prewarped at omega_d so the discrete peak stays there)
W1_ct  = floor_gain + tf(peak_extra*[2*zeta_n*omega_d, 0], [1, 2*zeta_d*omega_d, omega_d^2]);
W1_frd = frd(c2d(W1_ct, Ts, c2dOptions('Method', 'tustin', 'PrewarpFrequency', omega_d)), W_lft);

%% Generalised plants
% performance: z = W1*(r - G u), y = r - G u
G_performance = mktito([W1_frd, -W1_frd*G_hat;
                        eye(ny), -G_hat], ny, nu);
% robustness: G = G_hat + delta, p = u, q = delta p (|delta| <= r), y = -q - G_hat u
G_robustness = mktito([zeros(ny*nu), eye(nu);
                       -eye(ny),     -G_hat], ny, nu);

% robustness, H-inf (Hindi et al.): z = r u, y = -w - G_hat u  ->  T_zw = -r K/(1 + G_hat K)
if disk_radius == "filter"
    r_frd = frd(W_add, W_lft);                   % rational additive filter (Hindi et al.)
    r_frd.Ts = G_hat.Ts;
else
    r_frd = frd(reshape(r, 1, 1, []), W_lft, G_hat.Ts);
end
G_robust_hinf = mktito([zeros(ny*nu), r_frd;
                        -eye(ny),     -G_hat], ny, nu);

%% IQC multiplier PI = diag(1, -1/r^2)  (elliptical set with A = I/r)
PI = frd(cat(3, reshape([ones(1, numel(r)); zeros(2, numel(r)); -1./r(:).'.^2], 2, 2, [])), W_lft, Ts);
PI = PI/norm(PI, inf);

stage_tags = {'rob', 'nperfhinf'};
for dir_ = {fullfile('Data', 'diaries'), fullfile('Data', 'controller')}
    if ~exist(dir_{1}, 'dir'), mkdir(dir_{1}); end
end

% acceptance test of a controller (used for every fallback below)
K_ok = @(Kss) isstable(Kss) && (~cl_check || all(utils.encirclements(Kss, GFRF) == 0));

%% Synthesis
for orderK = orderK_list
    fprintf('\n===== Controller order %d =====\n', orderK);
    yalmip('clear');     % YALMIP numbering restarts, as in a fresh session
    rng(seed);

    K       = datadriven.Controller.SS(orderK, ny, nu, Ts, "right");
    K0      = ss(K);   % initial controller: zero gain (C, D = 0) on a random stable pole basis (rng(seed))
    fprintf('Initial controller: ||K0||_inf = %.3g, max |pole| = %.3f\n', norm(K0, inf), max(abs(pole(K0))));
    K_stage = cell(2, 1);     % controller at the end of each stage
    K_itr   = {};

    % history of the solved iterations (to fall back on OL-stable controllers)
    hist_state  = cell(max_iter, 1);   % K.getstate() after the iteration
    hist_obj    = nan(max_iter, 1);
    hist_stable = false(max_iter, 1);  % controller open-loop stable
    hist_stage  = zeros(max_iter, 1);  % 0 = solver failed

    STAGE = 1;
    converged = false;
    nextstage = false;
    prev_obj  = Inf;          % for the convergence test
    iter_in_stage = 0;        % solved iterations in the current stage
    K_good_state  = K.getstate();   % last solved controller (rollback on failure)
    K_stage_state = cell(2, 1);     % parameters of K_stage{s} (for fallbacks)

    diaryfile = fullfile('Data', 'diaries', 'diary_temp.txt');
    if exist(diaryfile, 'file'), delete(diaryfile); end
    diary(diaryfile)

    for iter = 1:max_iter
        fprintf('Iter %3d | Stage %d\n', iter, STAGE);
        tic;
        switch STAGE
            case 1
                if robust_method == "hinf"
                    % min gamma >= || r K S ||_inf^2
                    [LMIs, OBJ] = datadriven.Objective.Hinf(G_robust_hinf, K, W_lft);
                else
                    [LMIs, OBJ] = datadriven.Objective.IQC_reduced( ...
                        G_robustness, K, PI, alpha_PI, beta_PI, W_lft, ...
                        "addSlack", true, "epsNormalisation", 1e-6, "pinorm", true);
                end
            case 2
                [LMIs, OBJ] = datadriven.Objective.Hinf(G_performance, K, W_lft);
                if robust_method == "hinf"
                    [LMIs_rob, OBJ_rob] = datadriven.Objective.Hinf(G_robust_hinf, K, W_lft);
                    LMIs_rob = [LMIs_rob, OBJ_rob <= 1];          % || r K S ||_inf <= 1
                else
                    LMIs_rob = datadriven.Objective.IQC_reduced( ...
                        G_robustness, K, PI, alpha_PI, beta_PI, W_lft, ...
                        "addSlack", false, "pinorm", true);
                end
                LMIs = [LMIs, LMIs_rob];
        end

        opts_sdp = sdpsettings('solver', solver, 'verbose', 0, ...
            'mosek.MSK_DPAR_INTPNT_CO_TOL_NEAR_REL', mosek_near_rel);
        JOB = optimize(LMIs, OBJ, opts_sdp);
        elapsed = toc;

        K_itr{iter} = ss(K); %#ok<SAGROW>   raw solver output

        % ----- Solver failure: best OL-stable controller of the stage, then stop -----
        if JOB.problem ~= 0
            fprintf('  !! Solver failed (code %d: %s)\n', JOB.problem, JOB.info);
            [ok, idx] = select_stable(hist_stage, hist_stable, hist_obj, STAGE, 'best');
            if STAGE == 2 && ok
                K.setstate(hist_state{idx});
                fprintf('  --> back to the best accepted controller (OL stable, no encirclement) of stage 2 (iter %d, obj = %.6f)\n', ...
                    idx, hist_obj(idx));
            else
                K.setstate(K_good_state);
                fprintf('  --> back to the last solved controller\n');
            end
            break
        end

        % ----- Solved iteration (oscillations of the objective are allowed) -----
        obj_val      = value(OBJ);
        K_good_state = K.getstate();
        N_enc_it     = utils.encirclements(ss(K), GFRF);
        stage1_feas  = (robust_method == "hinf" && obj_val <= 1) || (robust_method ~= "hinf" && obj_val <= slack_tol);
        K_is_stable  = (STAGE == 1 && stage1_feas) || (STAGE > 1 && isstable(ss(K)) && (~cl_check || all(N_enc_it == 0)));   % accepted
        % stage 1: accepted = feasible (slack <= slack_tol), no stability / encirclement test
        hist_state{iter}  = K_good_state;
        hist_obj(iter)    = obj_val;
        hist_stable(iter) = K_is_stable;
        hist_stage(iter)  = STAGE;
        iter_in_stage     = iter_in_stage + 1;
        if isstable(ss(K)), stab = 'stable'; else, stab = 'unstable'; end
        stab = sprintf('%s | N_enc [%s] -> %s', stab, num2str(N_enc_it.'), ...
            string(ifelse_str(STAGE == 1, ifelse_str(stage1_feas, 'stage 1 FEASIBLE', 'stage 1 not feasible yet'), ifelse_str(K_is_stable, 'accepted', 'REJECTED'))));
        fprintf('  obj = %.6f | K OL %s | time = %.2f s\n\n', obj_val, stab, elapsed);

        err = abs(prev_obj - obj_val);
        if STAGE == 1 && robust_method == "hinf"
            fprintf('  || r K S ||_inf = %.4f (robustly stable if <= 1)\n', sqrt(obj_val));
            if obj_val <= 1
                fprintf('  --> Stage 1: robust stability reached\n');
                nextstage = true;
            end
        end
        if STAGE == 2 && iter_in_stage >= max_iter_stage2
            fprintf('  --> Stage 2: %d iterations reached (max_iter_stage2)\n', iter_in_stage);
            nextstage = true;
        end
        if err < obj_err(STAGE) || err/prev_obj < obj_err(STAGE) || nextstage
            nextstage = false;
            K_stage{STAGE}       = ss(K);
            K_stage_state{STAGE} = K.getstate();
            fprintf('  --> Saved K_stage{%d}\n', STAGE);
            if STAGE < 2
                if robust_method == "hinf" && obj_val > 1
                    warning('c:robust', 'Stage 1 ended with || r K S ||_inf = %.3f > 1: no robustly stable controller, stage 2 is likely infeasible.', sqrt(obj_val));
                end
                STAGE    = STAGE + 1;
                prev_obj = Inf;
                iter_in_stage = 0;
                if STAGE == 2 && ~any(hist_stage == 1 & hist_stable)
                    warning('c:stage1', 'Stage 1 never reached a feasible controller (last slack/objective %.3g): stage 2 is likely infeasible.', obj_val);
                end
                fprintf('  --> Advancing to Stage %d\n', STAGE);
            else
                converged = true;
                fprintf('  --> Converged.\n');
                break
            end
        else
            prev_obj = obj_val;
        end
    end

    % ----- Final controller: best (lowest objective) OL-stable stage-2 one,
    %       also when the last one is stable -----
    if STAGE == 2
        [ok, idx] = select_stable(hist_stage, hist_stable, hist_obj, 2, 'best');
        if ok
            K.setstate(hist_state{idx});
            fprintf('Final controller: best accepted stage-2 controller (iter %d, obj = %.6f)\n', ...
                idx, hist_obj(idx));
        elseif ~isempty(K_stage_state{1}) && K_ok(K_stage{1})
            K.setstate(K_stage_state{1});
            fprintf('No accepted stage-2 controller: back to the stage-1 controller\n');
        else
            warning('No accepted controller found: the final controller is not accepted.');
        end
    end
    K_final = ss(K);
    K_stage{STAGE} = K_final;

    %% Nominal closed loop and save
    norminf_W1S = norm(W1_frd*frd(feedback(1, G_hat*K_final), W_lft), inf);
    norminf_rKS = norm(r_frd*frd(feedback(K_final, G_hat), W_lft), inf);   % <= 1: robustly stable (disk)
    fprintf('Order %d: || r K S ||_inf = %.3f (robust stability on the disk if <= 1)\n', orderK, norminf_rKS);
    fprintf('Order %d: ||W1 S||_inf = %.3f, K OL stable: %d, N_enc [%s]\n', orderK, norminf_W1S, isstable(K_final), num2str(utils.encirclements(K_final, GFRF).'));

    tag = stage_tags{STAGE};
    if ~converged, tag = [tag, '_notconv']; end %#ok<AGROW>
    expname = sprintf('%s_controller_order%d_%.0fhz_%.0fdb_%s', ...
        diskname, orderK, omega_d/2/pi, mag2db(min(abs(1./W1_frd.ResponseData))), tag);
    save(fullfile('Data', 'controller', sprintf('%s.mat', expname)), ...
        'K_final', 'K_stage', 'K_itr', 'hist_obj', 'hist_stable', 'hist_stage', ...
        'model_disk', 'W1_frd', 'orderK', 'idname', 'STAGE', 'converged', 'norminf_W1S', 'norminf_rKS', 'robust_method')
    diary off
    movefile(diaryfile, fullfile('Data', 'diaries', sprintf('%s.txt', expname)))
end

%% Analysis (last synthesised order)
% load a saved controller
savecont=load(fullfile('data','controller','DISK_1028_etfe_controller_order18_80hz_-34db_nperfhinf.mat'));
K_final=savecont.K_final;
K_stage=savecont.K_stage;
orderK=savecont.orderK;
W1_frd=savecont.W1_frd;
G_hat=savecont.model_disk.NominalModel;

colors = lines(max(3, nOP));

% Sensitivity of the stage controllers on the nominal plant
figure; hold on
stage_names = {'Stage 1 (robust stab.)', 'Stage 2 (nom. H_\infty + robust stab.)'};
for s = 1:2
    if ~isempty(K_stage{s})
        utils.magplot(frd(feedback(1, G_hat*K_stage{s}), W_lft), 'Color', colors(s, :), ...
            'DisplayName', stage_names{s});
    end
end
utils.magplot(inv(W1_frd), 'Color', [0 0 1 .3], 'DisplayName', 'W_1^{-1}');
title(sprintf('Nominal sensitivity (disk set), order %d', orderK))

%% Final controller on every measured operating point
figure; hold on
utils.magplot(inv(W1_frd), 'Color', 'c', 'DisplayName', 'W_1^{-1}');
for i = 1:nOP
    utils.magplot(inv(1 + K_final*GFRF(i)), 'Color', colors(i, :), 'DisplayName', 'S OP'+string(i));
end
utils.magplot(inv(1 + K_final*G_hat), 'Color', 'k', 'DisplayName', 'S nominal');
title(sprintf('Disk set: sensitivity on the measured FRFs, order %d', orderK))
ylim([-40 10])
exportgraphics(gcf,fullfile('plots','disksensbode.pdf'))

% Performance table at the disturbance frequency (tab separated in the clipboard
% -> paste in Keynote), Disk controller and the saved Ellipse controller
other_file = fullfile('data', 'controller', 'ELLI_1028_etfe_controller_order18_80hz_-34db_nperfhinf.mat');
Ks_tab = {K_final};   names_tab = "Disk";
if exist(other_file, 'file')
    other = load(other_file, 'K_final');
    Ks_tab{end+1} = other.K_final;   names_tab(end+1) = "Ellipse";
end
perf_table = utils.perftable(Ks_tab, names_tab, GFRF, omega_d, 'realmass', realmass, ...
    'G_hat', G_hat, 'file', fullfile('plots', 'disk_perf_table.csv'));
%%
figure; utils.magplot(K_final, 'DisplayName', 'K final'); title('Controller')
figure; pzplot(K_final); title('Controller poles/zeros')

%% Nyquist check: L = G K_final on every operating point, closest point to -1
if ~exist('realmass', 'var'), realmass = []; end
nyq_table = utils.nyquistcheck(K_final, GFRF, 'G_hat', G_hat, 'realmass', realmass, ...
    'name', sprintf('disk: L = G K_final, order %d', orderK), ...
    'file', fullfile('plots', sprintf('%s_nyquist_order%d', 'disk', orderK)));

%% Local functions
function s = ifelse_str(c, a, b)
    if c, s = a; else, s = b; end
end

function [ok, idx] = select_stable(hist_stage, hist_stable, hist_obj, stage, mode)
%SELECT_STABLE OL-stable solved iteration of a stage: 'best' = lowest objective,
%   'last' = most recent.
    cand = find(hist_stage == stage & hist_stable);
    ok   = ~isempty(cand);
    idx  = [];
    if ~ok, return, end
    if mode == "best"
        [~, k] = min(hist_obj(cand));
        idx = cand(k);
    else
        idx = cand(end);
    end
end

function c = min_disk(z)
%MIN_DISK Centre of the smallest disk holding the points z (complex), exact:
%   the optimal disk passes through 2 (diameter) or 3 (circumcircle) of them.
    z = z(:);   n = numel(z);
    c = z(1);   rbest = Inf;   tol = 1e-12;
    if n == 1, return, end
    for i = 1:n-1
        for j = i+1:n
            cc = (z(i) + z(j))/2;   rr = abs(z(i) - cc);
            if rr < rbest && all(abs(z - cc) <= rr*(1 + 1e-9) + tol)
                c = cc;   rbest = rr;
            end
            for k = j+1:n
                [cc, rr] = circum(z(i), z(j), z(k));
                if isfinite(rr) && rr < rbest && all(abs(z - cc) <= rr*(1 + 1e-9) + tol)
                    c = cc;   rbest = rr;
                end
            end
        end
    end
end

function [c, r] = circum(a, b, d)
%CIRCUM Circumcircle of three points of the complex plane (Inf if collinear).
    b = b - a;   d = d - a;
    den = 2*imag(conj(b)*d);
    if abs(den) < eps*max(abs([b; d]))^2
        c = NaN;   r = Inf;   return
    end
    c = -1i*(abs(b)^2*d - abs(d)^2*b)/den;
    r = abs(c);   c = c + a;
end
