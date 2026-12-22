function out = c_synthesis(P)
%C_SYNTHESIS  Step c: data-driven IQC controller synthesis (paper Sec. 3.4, eq. (15)-(18))
%
%   out = pipeline.c_synthesis(P)
%
%   Fixed-order discrete-time controller K = X Y^-1, robust stability by the IQC condition (5) on
%   H = Fl(G, K) (eq. (16)) with the multiplier Pi of eq. (15) (constant real scalar bounded by
%   eta, D(jw) > 0, E(jw) = -E(jw)*, and the H-inf-norm-bounded multiplier of Delta2), nominal
%   performance ||W1 S0||_inf < gamma on G0 = P22 Rbar (eq. (17)), on the grid Omega_s:
%     stage 1  robust stability at eta0 (slack), from K0 = 0 on a random stable pole basis
%     stage 2  min gamma with the multiplier fixed at eta0
%     stage 3  alternately: largest eta (and D, E) by bisection for the current K, then min gamma
%   Each iterate is kept only if K is stable and the loop does not encircle -1 on any measured FRF.
%
%   P.lfr             LFR file (Data/<lfr>.mat): b_lfrID output G (robust) or b_lfrTheta output
%                     G^theta (pdep)
%   P.mode            "robust" | "pdep" (parameter-dependent)
%   P.f_dist          attenuation frequency (Hz): peak of W1
%   P.orderK_list     controller orders          } swept, every combination
%   P.peak_extra_list W1 peak gains: |W1(f_dist)| = 0.5 + 0.1*peak_extra
%   P.eta0_list       initial bound eta0 (robust: |dtheta|, 1 = identified range;
%                     pdep: estimation error |theta - theta_hat|/theta_r)
%   P.zeta_d_list     optional: W1 peak widths zeta_d (default: zeta_d below). The -3 dB band of
%                     the W1 peak is f_dist*(1 +/- zeta_d); zeta_n = zeta_n_ratio*zeta_d keeps the
%                     peak height. A width other than the default is in the file name (_zd<value>)
%   P.redo            false: a run whose controller file already exists is skipped
%
%   out.files  names (no .mat) of the controllers in Data/controller, one per run:
%              <Krob|Kpdep>_<lfr>_order<n>_<f>hz_<W1 peak>db[_zd<zeta_d>]_eta0_<eta0>_eta_<eta>
%   Saved: K (final controller), eta (certified), eta0, gamma (||W1 S0||_inf), W1_frd, orderK,
%          zeta_d, theta_r, lfr_name, lfr_id, STAGE (last stage reached), converged,
%          multiplier_type, and the iteration history (K_stage, K_itr, D_itr, E_itr, eta_itr, hist_*)
%   A run whose stage 1 gives no feasible, OL-stable, non-encircling controller (within
%   max_iter_stage1 iterations, or solver failure) is stopped: no controller is saved, its diary
%   is Data/diaries/FAILED_<run>.txt and later reruns skip it (delete that file or P.redo = true).
%   Each run also writes its diary Data/diaries/<controller name>.txt.
%
%   Differences between the modes:
%     robust: G0(0 Hz) = -80 dB at the 0 Hz point, bisection cap eta 100, stage 3 also
%             starts when stage 2 has no accepted controller
%     pdep  : G0(0 Hz) = -200 dB, cap eta 2 (error twice the half-range), stops when
%             stage 2 has no accepted controller

%% Design parameters
Ts            = 0.001;
seed          = 22;
slack_tol     = 1e-6;        % stage 1 is feasible (robustly stable) only if its slack <= slack_tol
cl_check      = true;        % accept a controller only if K is OL stable AND L = G K does not
                             % encircle -1 on any measured FRF (utils.encirclements)
dc_point      = true;        % 0 Hz point: H-inf step on [0 Hz, Omega_s] (stages 2-3) and sign of Y(1)
                             % kept in every stage (dc_constraint)

% Performance weight W1 = floor_gain + peak_extra * band-pass at omega_d
omega_d       = P.f_dist*2*pi;   % disturbance frequency (rad/s)
floor_gain    = 0.5;
zeta_d        = 0.001;       % default width (-3 dB band f_dist*(1 +/- zeta_d): +/- 0.04 Hz at 40 Hz)
zeta_n_ratio  = 0.1;         % zeta_n = zeta_n_ratio*zeta_d (0.0001 for 0.001): peak height
                             % 0.5 + peak_extra*zeta_n_ratio, independent of the width

% IQC
alpha_PI        = 0;         % split of the multiplier (Gupta et al. 2024, Cor. 1)
beta_PI         = 0.5;
multiplier_type = "frequency";   % "frequency" or "constant" D, E

% Optimisation
solver          = 'mosek';
mosek_near_rel  = 1e3;       % controller steps only (MOSEK default 1e3); the eta
                             % bisection always runs at the MOSEK defaults
max_iter        = 30;
max_iter_stage1 = 15;        % stage 1 ends after this many iterations (then the run stops if it has
                             % no feasible, OL-stable, non-encircling controller)
max_iter_stage2 = 20;        % stage 2 ends after this many iterations even if the
                             % objective still oscillates (Inf = only on convergence)
obj_err         = [1e-6, 1e-3, 1e-3];   % convergence tolerance per stage

switch P.mode
    case "robust"
        G_dc_dB = -80;   eta_cap = 100;   stop_no_stage2 = false;   prefix = 'Krob_';
        label   = "robust";
    case "pdep"
        G_dc_dB = -200;  eta_cap = 2;     stop_no_stage2 = true;    prefix = 'Kpdep_';
        label   = "param.-dependent";
    otherwise
        error('P.mode must be "robust" or "pdep".')
end

% run settings from main
lfr_name        = P.lfr;
orderK_list     = P.orderK_list;
peak_extra_list = P.peak_extra_list;
eta0_list       = P.eta0_list;
zeta_d_list     = zeta_d;   if isfield(P, 'zeta_d_list'), zeta_d_list = P.zeta_d_list; end
zeta_d_default  = zeta_d;
out.files       = {};

%% Load the LFR (G of eq. (11) or G^theta of eq. (14))
lfrfile = fullfile('Data', sprintf('%s.mat', lfr_name));
S = load(lfrfile, 'G', 'Delta', 'theta_r', 'Gi', 'm_a');
if ismember('GiCi', who('-file', lfrfile)), S.GiCi = getfield(load(lfrfile, 'GiCi'), 'GiCi'); else, S.GiCi = S.Gi; end %#ok<GFLD>
lfr_id = '';   % id of the LFR (b_lfrID / b_lfrTheta)
if ismember('lfr_id', who('-file', lfrfile)), lfr_id = getfield(load(lfrfile, 'lfr_id'), 'lfr_id'); end %#ok<GFLD>
G_lfr = S.G;   Delta = S.Delta;   theta_r = S.theta_r;   m_a = S.m_a;
GiCi = utils.addfreq(S.GiCi, omega_d);   % loop L_i = K C_i G_i (C_i = 1: robust); attenuation frequency on the grid
W_s = G_lfr.Frequency;
[nout_G, nin_G] = size(G_lfr);
[nq, np] = size(Delta);          % Delta: p (plant outputs, np) -> q (plant inputs, nq)
ny    = nout_G - np;
nu    = nin_G - nq;
G0 = G_lfr(np+1:end, nq+1:end);   % nominal plant G0 = P22 Rbar (dtheta = 0, Delta2 = 0)
if dc_point   % grid of the H-inf (performance) step: 0 Hz + Omega_s
    W_perf     = [0; W_s(:)];
    G0_perf = frd(cat(3, db2mag(G_dc_dB)*ones(size(G0)), G0.ResponseData), W_perf, G0.Ts);
else
    W_perf = W_s;   G0_perf = G0;
end

%% robust stability: [p; y] = G [q; u] (eq. (11) / (14))
% y = -G(Delta) u: same NEGATIVE feedback convention as G_performance (y = r - G u)
G_robustness  = mktito(blkdiag(eye(np), -eye(ny))*G_lfr, ny, nu);

%% Stage names and diary initialization
stage_tags = {'rob', 'nperfhinf', 'nperfoptiIQC'};
for dir_ = {fullfile('Data', 'diaries'), fullfile('Data', 'controller')}
    if ~exist(dir_{1}, 'dir'), mkdir(dir_{1}); end
end

% acceptance test of a controller (used for every fallback below)
K_ok = @(Kss) isstable(Kss) && (~cl_check || all(utils.encirclements(Kss, GiCi) == 0));

%% Synthesis
for orderK = orderK_list
    for zeta_d = zeta_d_list
    zeta_n = zeta_n_ratio*zeta_d;
    zdtag  = '';   if abs(zeta_d - zeta_d_default) > 1e-12, zdtag = sprintf('_zd%g', zeta_d); end
    for peak_extra = peak_extra_list
        for eta0 = eta0_list
        
            % Performance weight W1 (prewarped at omega_d so the discrete peak stays there)
            W1_ct  = floor_gain + tf(peak_extra*[2*zeta_n*omega_d, 0], [1, 2*zeta_d*omega_d, omega_d^2]);
            W1_frd = frd(c2d(W1_ct, Ts, c2dOptions('Method', 'tustin', 'PrewarpFrequency', omega_d)), W_s);
    
            % Generalised plants
            % performance: z = W1*(r - G u), y = r - G u
            W1_perf = frd(c2d(W1_ct, Ts, c2dOptions('Method', 'tustin', 'PrewarpFrequency', omega_d)), W_perf);
            G_performance = mktito([W1_perf, -W1_perf*G0_perf;
                eye(ny), -G0_perf], ny, nu);

            % IQC multipliers, ordering (p1, p2, q1, q2)
            N     = length(W_s);
            PILTI = frd(repmat(diag([1, -1]), [1 1 N]), W_s, Ts);          % W2 block
            D0 = 1;   % D of the multiplier of the real block in stages 1-2
            PI0   = frd(repmat(diag([1, eta0^2*D0, -1, -D0]), [1 1 N]), W_s, Ts); % eq. (15) with E = 0: Delta2 block + real block at eta0, D = D0
            fprintf('real-block multiplier: D0 = %.4g (eta0 = %.4g)\n', D0, eta0);

            % already synthesised (same plant, order, W1 peak and width, eta0): skip unless P.redo
            runname = sprintf('%s%s_order%d_%.0fhz_%.0fdb%s_eta0_%.2f', prefix, lfr_name, orderK, omega_d/2/pi, ...
                mag2db(min(abs(1./W1_frd.ResponseData))), zdtag, eta0);
            done = dir(fullfile('Data', 'controller', [runname, '_eta_*.mat']));
            failfile = fullfile('Data', 'diaries', ['FAILED_', runname, '.txt']);
            % results of another LFR (b recomputed since): moved to old_lfr/ and the run is redone
            if ~P.redo
                [done, failfile_ok] = drop_other_lfr(done, failfile, lfr_id);
                if ~failfile_ok
                    fprintf('order %d, peak_extra %g, zeta_d %g, eta0 %.3g: earlier result of another LFR moved to old_lfr/, recomputed\n', ...
                        orderK, peak_extra, zeta_d, eta0);
                end
            end
            if ~P.redo && exist(failfile, 'file')
                fprintf('order %d, peak_extra %g, zeta_d %g, eta0 %.3g failed in stage 1 before (%s): skipped\n', ...
                    orderK, peak_extra, zeta_d, eta0, failfile);
                continue
            end
            if ~P.redo && ~isempty(done)
                fprintf('order %d, peak_extra %g, zeta_d %g, eta0 %.3g already saved (%s): skipped\n', ...
                    orderK, peak_extra, zeta_d, eta0, done(end).name);
                out.files{end+1} = erase(done(end).name, '.mat');
                continue
            end

            % Create a temp diary with reset if exist already
            diaryfile = fullfile('Data', 'diaries', 'diary_temp.txt');
            if exist(diaryfile, 'file'),diary off; delete(diaryfile); end
            diary(diaryfile)

            fprintf('\n===== Controller order %d, peak_extra %g, zeta_d %g, eta0 %.3g =====\n', orderK, peak_extra, zeta_d, eta0);
            fprintf('lfr_id = %s\n', lfr_id);
            try
            yalmip('clear');     % YALMIP numbering restarts, as in a fresh session
            rng(seed);
        
            Kx       = datadriven.Controller.SS(orderK, ny, nu, Ts, "right");
            K0      = ss(Kx);   % initial controller: zero gain (C, D = 0) on a random stable pole basis (rng(seed))
            fprintf('Initial controller: ||K0||_inf = %.3g, max |pole| = %.3f\n', norm(K0, inf), max(abs(pole(K0))));
            K_stage = cell(3, 1);     % controller at the end of each stage
            K_itr = {}; D_itr = {}; E_itr = {}; eta_itr = {};
        
            % history of the solved iterations (to fall back on OL-stable controllers)
            hist_state  = cell(max_iter, 1);   % K.getstate() after the iteration
            hist_obj    = nan(max_iter, 1);
            hist_stable = false(max_iter, 1);  % controller open-loop stable
            hist_stage  = zeros(max_iter, 1);  % 0 = solver failed
        
            PI    = PI0;
            eta   = eta0;
            D_val = repmat({D0}, N, 1);   E_val = repmat({0}, N, 1);   % warm start of the bisection
            STAGE = 1;
            converged = false;
            nextstage = false;
            stage1_failed = false;    % stage 1 gave no usable controller: the run is stopped
            prev_obj  = Inf;          % for the convergence test
            iter_in_stage = 0;        % solved iterations in the current stage
            K_good_state  = Kx.getstate();   % last solved controller (rollback on failure)
            K_stage_state = cell(3, 1);     % parameters of K_stage{s} (for fallbacks)
        
        
            for iter = 1:max_iter
                fprintf('Iter %3d | Stage %d\n', iter, STAGE);
                tic;
                switch STAGE
                    case 1
                        [LMIs, OBJ] = datadriven.Objective.IQC_reduced( ...
                            G_robustness, Kx, PI, alpha_PI, beta_PI, W_s, ...
                            "addSlack", true, "epsNormalisation", 1e-6, "pinorm", true);
                    case 2
                        [LMIs, OBJ] = datadriven.Objective.Hinf(G_performance, Kx, W_perf);
                        LMIs_rob = datadriven.Objective.IQC_reduced( ...
                            G_robustness, Kx, PI, alpha_PI, beta_PI, W_s, ...
                            "addSlack", false, "pinorm", true);
                        LMIs = [LMIs, LMIs_rob];
                        % if iter==9, nextstage=true;end
                    case 3
                        [LMIs, OBJ] = datadriven.Objective.Hinf(G_performance, Kx, W_perf);
                        % (a) multiplier for the current (frozen) controller,
                        %     warm-started from the previous D(w), E(w)
                        [eta, D_val, E_val, PI_matrix] = multiplier_bisection(G_robustness, PILTI, Kx, eta, D_val, E_val, ...
                            alpha_PI, beta_PI, W_s, theta_r, multiplier_type, D0, eta_cap);
                        PI = frd(PI_matrix, W_s, Ts);
                        % (b) controller step with that multiplier
                        LMIs_rob = datadriven.Objective.IQC_reduced( ...
                            G_robustness, Kx, PI, alpha_PI, beta_PI, W_s, ...
                            "addSlack", false, "pinorm", true);
                        LMIs = [LMIs, LMIs_rob];
                end
        
                if dc_point   % all stages: sign of Y(z = 1) kept (a real pole of K cannot cross z = 1)
                    LMIs = [LMIs, dc_constraint(Kx)];
                end

                opts_sdp = sdpsettings('solver', solver, 'verbose', 0, ...
                    'mosek.MSK_DPAR_INTPNT_CO_TOL_NEAR_REL', mosek_near_rel);
                JOB = optimize(LMIs, OBJ, opts_sdp);
                elapsed = toc;
        
                K_itr{iter}   = ss(Kx);    % raw solver output
                D_itr{iter}   = D_val;
                E_itr{iter}   = E_val;
                eta_itr{iter} = eta;      % multiplier bound used in this K-step
        
                % ----- Solver failure: best OL-stable controller of the stage -----
                if JOB.problem ~= 0
                    fprintf('  !! Solver failed (code %d: %s)\n', JOB.problem, JOB.info);
                    if STAGE == 1
                        Kx.setstate(K_good_state);
                        stage1_failed = true;
                        fprintf('  --> solver failure in stage 1: run stopped\n');
                        break
                    end
                    [ok, idx] = select_stable(hist_stage, hist_stable, hist_obj, STAGE, 'best');
                    if ok
                        Kx.setstate(hist_state{idx});
                        eta = eta_itr{idx};
                        fprintf('  --> back to the best accepted controller (OL stable, no encirclement) of stage %d (iter %d, obj = %.6f)\n', ...
                            STAGE, idx, hist_obj(idx));
                    elseif STAGE == 2 && ~isempty(K_stage_state{1}) && K_ok(K_stage{1})
                        Kx.setstate(K_stage_state{1});
                        fprintf('  --> no accepted controller (OL stable, no encirclement) in stage 2: back to the stage-1 controller\n');
                    else
                        Kx.setstate(K_good_state);
                        fprintf('  --> no accepted controller (OL stable, no encirclement) in stage %d: back to the last solved one\n', STAGE);
                    end
                    K_good_state = Kx.getstate();
                    if STAGE == 3, break, end
                    if ~ok && stop_no_stage2
                        % no accepted stage-2 controller: stage 3 from the robust-stability-only
                        % controller is pointless (its eta just grows towards the cap)
                        fprintf('  --> no accepted stage-2 controller: stopping (lower peak_extra or raise mosek_near_rel)\n');
                        break
                    end
                    K_stage{2}       = ss(Kx);   % stage 2: end the stage, go on with stage 3
                    K_stage_state{2} = Kx.getstate();
                    STAGE      = 3;
                    prev_obj   = Inf;
                    fprintf('  --> Advancing to Stage 3\n');
                    continue
                end
        
                % ----- Solved iteration (oscillations of the objective are allowed) -----
                obj_val      = value(OBJ);
                K_good_state = Kx.getstate();
                N_enc_it     = utils.encirclements(ss(Kx), GiCi);
                stage1_feas  = obj_val <= slack_tol;
                K_is_stable  = (STAGE == 1 && stage1_feas) || (STAGE > 1 && isstable(ss(Kx)) && (~cl_check || all(N_enc_it == 0)));   % accepted
                % stage 1: accepted = feasible (slack <= slack_tol), no stability / encirclement test
                hist_state{iter}  = K_good_state;
                hist_obj(iter)    = obj_val;
                hist_stable(iter) = K_is_stable;
                hist_stage(iter)  = STAGE;
                iter_in_stage     = iter_in_stage + 1;
                if isstable(ss(Kx)), stab = 'stable'; else
                    pK = pole(ss(Kx));   pu = pK(abs(pK) > 1);
                    stab = sprintf('unstable (%d pole(s) |z| = %s at %s Hz)', numel(pu), mat2str(abs(pu).', 4), ...
                        mat2str(abs(angle(pu)).'/(2*pi*Ts), 3));
                end
                stab = sprintf('%s | N_enc [%s] -> %s', stab, num2str(N_enc_it.'), ...
                    string(ifelse_str(STAGE == 1, ifelse_str(stage1_feas, 'stage 1 FEASIBLE', 'stage 1 not feasible yet'), ifelse_str(K_is_stable, 'accepted', 'REJECTED'))));
                fprintf('  obj = %.6f | eta = %.4g | K OL %s | time = %.2f s\n\n', obj_val, eta, stab, elapsed);
        
                err = abs(prev_obj - obj_val);
                if STAGE == 1 && iter_in_stage >= max_iter_stage1
                    fprintf('  --> Stage 1: %d iterations reached (max_iter_stage1)\n', iter_in_stage);
                    nextstage = true;
                end
                if STAGE == 2 && iter_in_stage >= max_iter_stage2
                    fprintf('  --> Stage 2: %d iterations reached (max_iter_stage2)\n', iter_in_stage);
                    nextstage = true;
                end
                if err < obj_err(STAGE) || err/prev_obj < obj_err(STAGE) || nextstage
                    nextstage = false;
                    if STAGE == 1 && ~(stage1_feas && K_ok(ss(Kx)))
                        % stage 1 -> 2 only from a feasible controller that is OL stable and does not
                        % encircle -1 (stage 2 started from an unstable one never recovers)
                        cand = find(hist_stage == 1 & hist_stable);            % feasible iterates
                        cand = cand(arrayfun(@(i) K_ok(K_itr{i}), cand));      % ... and accepted
                        if isempty(cand)
                            stage1_failed = true;
                            fprintf('  --> Stage 1: no feasible, OL-stable, non-encircling controller: run stopped\n');
                            break
                        end
                        Kx.setstate(hist_state{cand(end)});
                        K_good_state = Kx.getstate();
                        fprintf('  --> Stage 1: last controller not accepted, back to the last feasible accepted one (iter %d)\n', cand(end));
                    end
                    if STAGE == 2
                        % Stage 2 -> 3 from the best (lowest objective) OL-stable
                        % controller, also when the last one is stable
                        [ok, idx] = select_stable(hist_stage, hist_stable, hist_obj, 2, 'best');
                        if ok
                            Kx.setstate(hist_state{idx});
                            fprintf('  --> Stage 2: best accepted controller (OL stable, no encirclement) (iter %d, obj = %.6f; last iter %d, obj = %.6f)\n', ...
                                idx, hist_obj(idx), iter, obj_val);
                        elseif ~isempty(K_stage_state{1}) && K_ok(K_stage{1})
                            Kx.setstate(K_stage_state{1});
                            fprintf('  --> No accepted controller (OL stable, no encirclement) in stage 2: back to the stage-1 controller\n');
                        else
                            warning('No accepted controller found in stage 2: stage 3 starts from an unstable one.');
                        end
                        K_good_state = Kx.getstate();
                    end
                    K_stage{STAGE}       = ss(Kx);
                    K_stage_state{STAGE} = Kx.getstate();
                    fprintf('  --> Saved K_stage{%d}\n', STAGE);
                    if STAGE < 3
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
        
            if stage1_failed   % nothing saved; the FAILED diary makes later reruns skip this run
                diary off
                movefile(diaryfile, failfile)
                fprintf('order %d, peak_extra %g, zeta_d %g, eta0 %.3g: stage 1 failed, see %s\n', ...
                    orderK, peak_extra, zeta_d, eta0, failfile);
                continue
            end

            % ----- Final controller -----
            % Run ended in stage 2 (max_iter reached): best OL-stable stage-2 controller.
            if STAGE == 2
                [ok, idx] = select_stable(hist_stage, hist_stable, hist_obj, 2, 'best');
                if ok
                    Kx.setstate(hist_state{idx});
                    fprintf('Final controller: best accepted stage-2 controller (iter %d, obj = %.6f)\n', ...
                        idx, hist_obj(idx));
                elseif ~isempty(K_stage_state{1}) && K_ok(K_stage{1})
                    Kx.setstate(K_stage_state{1});
                    fprintf('No accepted stage-2 controller: back to the stage-1 controller\n');
                else
                    warning('No accepted controller found: the final controller is not accepted.');
                end
            end
            % Stage 3: the last OL-stable stage-3 controller (objective NOT compared,
            % it may be higher than earlier ones). Its eta is recomputed below.
            if STAGE == 3 && ~K_ok(ss(Kx))
                [ok, idx] = select_stable(hist_stage, hist_stable, hist_obj, 3, 'last');
                if ok
                    Kx.setstate(hist_state{idx});
                    fprintf('Final controller rejected: last accepted stage-3 controller (iter %d)\n', idx);
                elseif ~isempty(K_stage_state{2}) && K_ok(K_stage{2})
                    Kx.setstate(K_stage_state{2});
                    fprintf('No accepted stage-3 controller: back to the controller stage 3 started from\n');
                else
                    warning('No accepted controller found: the final controller is not accepted.');
                end
            end
            % Certified eta of the final controller (bisection at default MOSEK tolerances)
            if STAGE >= 2
                try
                    [eta, D_val, E_val] = multiplier_bisection(G_robustness, PILTI, Kx, eta, D_val, E_val, ...
                        alpha_PI, beta_PI, W_s, theta_r, multiplier_type, D0, eta_cap);
                catch ME
                    warning('Final eta bisection failed (%s): eta kept at %.4g.', ME.message, eta);
                end
            end
            K = ss(Kx);
            K_stage{STAGE} = K;
        
            %% Nominal closed loop and save
            gamma = norm(W1_frd*frd(feedback(1, G0*K), W_s), inf);
            fprintf('Order %d: gamma = ||W1 S0||_inf = %.3f, certified eta = %.4g (|theta - theta_hat| <= eta*theta_r, theta_r = %.4g), K OL stable: %d, N_enc [%s]\n', ...
                orderK, gamma, eta, theta_r, isstable(K), num2str(utils.encirclements(K, GiCi).'));
            if ~isstable(K)
                pK = pole(K);   pu = pK(abs(pK) > 1);
                fprintf('  K UNSTABLE: %d pole(s) |z| = %s at %s Hz\n', numel(pu), mat2str(abs(pu).', 4), ...
                    mat2str(abs(angle(pu)).'/(2*pi*Ts), 3));
            end
        
            fprintf('last stage: %d (%s), converged: %d\n', STAGE, stage_tags{STAGE}, converged);
            ctrlname = sprintf('%s_eta_%.2f', runname, eta);
            save(fullfile('Data', 'controller', sprintf('%s.mat', ctrlname)), ...
                'K', 'K_stage', 'K_itr', 'D_itr', 'E_itr', 'eta_itr', ...
                'hist_obj', 'hist_stable', 'hist_stage', 'D_val', 'E_val', ...
                'eta', 'eta0', 'theta_r', 'W1_frd', 'zeta_d', 'orderK', 'lfr_name', 'STAGE', 'converged', 'gamma', 'lfr_id', ...
                'multiplier_type')

            %% Closed-loop analysis of this run (in its diary)
            fprintf('\n----- Closed-loop analysis, order %d, peak_extra %g, eta0 %.3g, eta %.3g -----\n', ...
                orderK, peak_extra, eta0, eta);
            fprintf('K poles: max |z| = %.5f\n', max(abs(pole(K))));
            try
                utils.ctrlmetrics({K}, label, GiCi, W1_frd, omega_d, 'verbose', false);
                utils.perftable({K}, label, GiCi, omega_d, 'm_a', m_a, 'verbose', false);
                utils.nyquistcheck(K, GiCi, 'G_hat', G0, 'm_a', m_a, 'verbose', false, ...
                    'name', sprintf('order %d, eta %.3g', orderK, eta));
                close(gcf)
            catch ME
                fprintf('closed-loop analysis failed: %s\n', ME.message);
            end
            diary off
            movefile(diaryfile, fullfile('Data', 'diaries', sprintf('%s.txt', ctrlname)))
            out.files{end+1} = ctrlname;
            catch ME
                % one failed run must not stop the sweep
                diary off
                warning('c:run', 'order %d, peak_extra %g, eta0 %.3g failed: %s', ...
                    orderK, peak_extra, eta0, ME.message);
            end
        end
    end
    end
end
end

%% Local functions
function c = dc_constraint(Kx)
% 0 Hz point of the stability condition: at z = 1 the plant is 0, so the closed-loop factor
% Y - G X reduces to Y(1) (real). Keeping its sign from the current controller means no real
% pole of K = X/Y crosses the unit circle at z = 1 (the polygonal chain needs this point too)
[~, Y1] = Kx.freqresp(0);
Y1c = double(Y1);
c = real(Y1c*Y1) >= 1e-5*max(Y1c^2, 1e-12);
end

function s = ifelse_str(c, a, b)
    if c, s = a; else, s = b; end
end

function [eta, D_val, E_val, PI_matrix] = multiplier_bisection(G_robustness, PILTI, Kx, eta, D_val, E_val, ...
        alpha_PI, beta_PI, W_s, theta_r, multiplier_type, D0, eta_cap)
%MULTIPLIER_BISECTION Largest eta (and D(w), E(w)) certified for the frozen controller K,
%   warm-started from the previous D(w), E(w) when available.
    warm = {};
    if ~isempty(D_val), warm = {"D0", D_val, "E0", E_val}; end
    [eta, D_val, E_val, PI_matrix] = ...
        datadriven.Objective.IQC_reduced_combinedPI_par_fix_eta_bisection( ...
        G_robustness, PILTI, datadriven.Controller.Fixed(Kx), alpha_PI, beta_PI, W_s, ...
        "etaUpperInit", eta, "etaLower", 1e-2, "etaHardCap", eta_cap, ...
        "multiplier", multiplier_type, "epsD", 1e-2*D0, warm{:});   % D >= epsD scaled with D0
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

function [done, ok] = drop_other_lfr(done, failfile, lfr_id)
%DROP_OTHER_LFR  Keep only the saved results of the current LFR (lfr_id); move the others to old_lfr/
%   A controller (or FAILED diary) without an id belongs to an LFR without an id.
ok = true;
keep = true(size(done));
for j = 1:numel(done)
    f = fullfile(done(j).folder, done(j).name);
    id_j = '';
    if ismember('lfr_id', who('-file', f)), id_j = getfield(load(f, 'lfr_id'), 'lfr_id'); end %#ok<GFLD>
    if ~strcmp(id_j, lfr_id)
        keep(j) = false;   ok = false;
        movetoold(f);
        movetoold(fullfile('Data', 'diaries', strrep(done(j).name, '.mat', '.txt')));
    end
end
done = done(keep);
if exist(failfile, 'file')
    id_f = regexp(fileread(failfile), 'lfr_id = (\S*)', 'tokens', 'once');
    if isempty(id_f), id_f = ''; else, id_f = id_f{1}; end
    if ~strcmp(id_f, lfr_id)
        movetoold(failfile);   ok = false;
    end
end
end

function movetoold(f)
if ~exist(f, 'file'), return; end
[d, n, e] = fileparts(f);
if ~exist(fullfile(d, 'old_lfr'), 'dir'), mkdir(fullfile(d, 'old_lfr')); end
movefile(f, fullfile(d, 'old_lfr', [n, e]));
end
