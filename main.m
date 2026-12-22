%% main  -  whole pipeline: raw sweeps -> FRFs -> LFR model -> IQC syntheses -> analysis
%
%   Notation and section numbers of the paper (see README.md for the table code name <-> symbol).
%   Step a  pipeline.a_frfID       measured FRFs G_i, one per added mass m_a (Sec. 2.1, eq. (1))
%   Step b  pipeline.b_lfrID       LFR G = P^(theta) R^(Delta2), Delta = diag(dtheta, Delta2):
%                                  grey-box P^ over Omega_b, residuals R_i, Rbar, W2 (Sec. 3.1-3.3)
%           pipeline.b_lfrTheta    LFR G^theta seen by the parameter-dependent controller,
%                                  Delta = diag(eps, Delta2) (eq. (12)-(14))
%   Step c  pipeline.c_synthesis   IQC syntheses (Sec. 3.4): robust K on G, param.-dependent K on G^theta
%   Step d  pipeline.d_sweep       table of every synthesised controller (ranking)
%           pipeline.d_summary     chosen controllers: S_i on the identified operating points,
%                                  Nyquist plots of L_i = K C_i G_i (identified points + test point)
%           pipeline.d_thetahat    estimate dtheta_hat at the test point (interpolation check)
%
%   Inputs : Data/raw/identification/gfrf_<label>_xssweep_id.mat
%   Outputs: Data/ (FRFs, LFRs), Data/controller/ and Data/diaries/ (one per synthesis run),
%            plots/, results/
%   The defaults below are the configuration of the paper. Outputs that already exist are reused
%   (redo = false), so the script can be re-run after an interruption (each synthesis run is saved
%   as soon as it ends). The paper's own files are in Data/paper (see README.md); the paper figures
%   and tables are made by paper_figures.m.
%
%   Requirements: MATLAB with the Control System, Robust Control, System Identification and Signal
%   Processing toolboxes, YALMIP and MOSEK (paths below).
%
%   ======================================= REPRODUCIBILITY =======================================
%   A full run from the raw sweeps does NOT give the controllers of the paper exactly:
%   - The grey-box fit of step b (greyest) gives slightly different parameters on different
%     MATLAB versions (relative difference ~1e-8). The LFRs of the paper were identified on
%     R2025b; the syntheses were run on R2026b (MOSEK 10.1, YALMIP R20230609).
%   - The synthesis of step c is iterative, with yes/no decisions: the stage-2 stopping test
%     (objective change < 1e-3) and the eta bisections. A difference in the 6th digit flips one
%     of them, and the run then ends at another controller. Example: identifying on R2026b
%     instead of R2025b gives robust eta 1.37 (paper 1.20) and param.-dependent eta 0.33 (paper
%     0.41, min|1+L| 0.27 instead of 0.40).
%   - No tolerance setting removes this: two versions never give bit-identical fits.
%   On one machine the syntheses are deterministic (same LFR -> identical diaries).
%   To get the controllers of the paper, synthesise on the LFRs of the paper (checked on R2026b +
%   MOSEK 10.1: diaries and controllers bit-identical to Data/paper):
%       lfr_source = "paper"   (below): Data/paper/LFR_*.mat are copied to Data/ and used as they are
%   lfr_source = "identify" redoes the identification: an equivalent LFR, possibly other controllers.
%   ===============================================================================================

clear; close all; clc; clear("yalmip");
here = fileparts(mfilename('fullpath'));   if ~isempty(here), cd(here); end   % paths are relative
for d = ["plots" "results" "Data/controller" "Data/diaries"], if ~exist(d, 'dir'), mkdir(d); end, end

%% Steps to run
run_a = true;     % FRFs
run_b = true;     % LFRs
run_c = true;     % syntheses (robust and parameter-dependent)
run_d = true;     % tables, summary figures
redo  = false;    % true: recompute outputs that already exist (needed after changing a DESIGN
                  % parameter inside a pipeline function: the file names only contain the settings below)
lfr_source = "paper";  % LFRs used by steps c-d (see REPRODUCIBILITY above):
                          %  "identify": computed by step b from the FRFs (this MATLAB version)
                          %  "paper"   : the LFRs of the paper (Data/paper), copied to Data/ and
                          %              used as they are; step b computes nothing

%% Solver paths (machine specific; defaults as on the computer of the syntheses of the paper)
%   What            Folder to give                                  Default (computer of the paper)
%   YALMIP          the unzipped YALMIP-master folder (any place)    <userpath>/YALMIP-master (userpath:
%                                                                    your Documents/MATLAB folder)
%                   (paper: YALMIP R20230609)
%   MOSEK           the installation folder of MOSEK (any place)     C:\Program Files\Mosek\10.1
%                   (paper: MOSEK 10.1)
%   MOSEK licence   nothing to add: MOSEK reads it from the fixed    <user folder>\mosek\mosek.lic
%                   place <user folder>/mosek/mosek.lic             (macOS/Linux: ~/mosek/mosek.lic)
%                   (elsewhere: set the environment variable MOSEKLM_LICENSE_FILE to its full path)
%   Installation and licences (free academic or 30-day trial): README.md, "Requirements".
%   Checks: yalmiptest, mosekdiag.
%   Only YALMIP and MOSEK are needed (no tbxmanager). Steps a, b and d and paper_figures.m need neither.
yalmip_dir = fullfile(userpath, "YALMIP-master");
mosek_dir  = "C:\Program Files\Mosek\10.1";
if run_c
    for d = [yalmip_dir, mosek_dir]
        if ~isfolder(d), error('main: solver folder %s not found: set yalmip_dir / mosek_dir', d); end
        addpath(genpath(d))
    end
end

%% Data
expname     = 'newsim38l_etfe_nat';                % name of the identification (in every output file name)
id_labels   = ["0kg" "2.1kg" "3.8kg_left" "7.6kg"];   % the M = 4 operating points (added mass m_a)
test_labels = "5.9kg_left_test2";                  % kept out of the identification (validation point,
                                                   % 5.9 kg mounted as in the closed-loop tests)
f_dist      = 40;   % attenuation frequency (Hz): peak of W1, point of the synthesis grid Omega_s
f_min       = 18;   % lower end of Omega_s and of W2 (Hz): low coherence below
phasesgn    = -1;   % sign of the measured FRFs: the model fitted in step b is -phasesgn*P^,
                    % P^ = s^2/(theta s^2 + c s + k); -1 for the data of the paper. If the grey-box
                    % fit fails (fit percent near 0 or negative, Phat_compare.jpg 180 deg off),
                    % it is probably a phase issue: flip the sign

%% Syntheses (every combination of the lists is synthesised)
%   orderK      controller order
%   peak_extra  height of the W1 peak: |W1(f_dist)| = 0.5 + 0.1*peak_extra, so gamma <= 1 requires
%               |S0(f_dist)| <= -20log10(.):
%               1000 -> -40 dB, 1500 -> -44 dB, 2000 -> -46 dB, 3000 -> -50 dB, 4000 -> -52 dB, 5000 -> -54 dB
%   eta0        initial bound of the real block: robust |dtheta| <= eta0 (1 = identified range);
%               parameter-dependent: estimation error |theta - theta_hat| <= eta0*theta_r
paper_sweep = false;   % false: only the two controllers of the paper; true: the whole sweep of the paper
if ~paper_sweep
    robust.orderK_list = 16;        robust.peak_extra_list = 1500;               robust.eta0_list = 1;
    pdep.orderK_list   = 16;        pdep.peak_extra_list   = 3000;               pdep.eta0_list   = 0.05;
else
    robust.orderK_list = [16 18];   robust.peak_extra_list = [1000 1500 2000];   robust.eta0_list = 1;
    pdep.orderK_list   = 16;        pdep.peak_extra_list   = [2000 3000 4000 5000];
    pdep.eta0_list     = [0.05 0.1 0.15 0.2];
end

%% Chosen controllers (step d): by their settings, or [] for the best of the sweep table
%   (pipeline.d_sweep: K stable, no encirclement, min|1+L| >= 0.2, lowest worst |S(f_dist)|).
%   Paper: robust order 16, W1 peak -44 dB, eta0 1; parameter-dependent order 16, -50 dB, eta0 0.05,
%   chosen in the sweep for a similar modulus margin min|1+L| ~ 0.4
pick.robust = struct('order', 16, 'peak_dB', -44, 'eta0', 1);
pick.pdep   = struct('order', 16, 'peak_dB', -50, 'eta0', 0.05);

%% a: FRFs
frf = ['FRF_', expname];
if run_a
    pipeline.a_frfID(struct('outname', frf, 'labels', [id_labels, test_labels], 'test', test_labels, ...
        'f_add', f_dist, 'redo', redo));
end

%% b: LFRs (a missing file is always computed: c and d need it)
use_paper_lfr = lfr_source == "paper";
if use_paper_lfr   % copy the LFRs of the paper (G and G^theta) into Data/, replacing those there
    for f = ["", "_theta"]
        name = sprintf('LFR_%s_%dhz_fmin%g_hyb_d%d%s.mat', expname, f_dist, f_min, f_dist, f);
        if ~exist(fullfile('Data', 'paper', name), 'file')
            error('main: lfr_source = "paper" but Data/paper/%s does not exist (paper settings only)', name);
        end
        copyfile(fullfile('Data', 'paper', name), fullfile('Data', name));
    end
    fprintf('main: LFRs of the paper copied from Data/paper (identified on R2025b)\n');
elseif lfr_source ~= "identify"
    error('main: lfr_source must be "identify" or "paper"');
end
B  = pipeline.b_lfrID(struct('expname', expname, 'f_dist', f_dist, 'f_min', f_min, 'phasesgn', phasesgn, ...
    'redo', redo && run_b && ~use_paper_lfr, 'use_existing', use_paper_lfr));
BT = pipeline.b_lfrTheta(struct('lfr', B.file, 'redo', redo && run_b && ~use_paper_lfr, 'use_existing', use_paper_lfr));

%% c: syntheses
if run_c
    pipeline.c_synthesis(struct('lfr', B.file, 'mode', "robust", 'f_dist', f_dist, ...
        'orderK_list', robust.orderK_list, 'peak_extra_list', robust.peak_extra_list, ...
        'eta0_list', robust.eta0_list, 'redo', redo));
    pipeline.c_synthesis(struct('lfr', BT.file, 'mode', "pdep", 'f_dist', f_dist, ...
        'orderK_list', pdep.orderK_list, 'peak_extra_list', pdep.peak_extra_list, ...
        'eta0_list', pdep.eta0_list, 'redo', redo));
end

%% d: sweep tables, chosen controllers, summary (sensitivity and Nyquist plots)
if run_d
    T_rob = pipeline.d_sweep(struct('lfr', B.file, 'mode', "robust", 'f_dist', f_dist, 'frf', frf));
    file_Krob = findctrl(['Krob_', B.file], pick.robust, f_dist, T_rob);
    T_pdep = pipeline.d_sweep(struct('lfr', BT.file, 'mode', "pdep", 'f_dist', f_dist, 'ref_file', file_Krob, ...
        'frf', frf));
    file_Kpdep = findctrl(['Kpdep_', BT.file], pick.pdep, f_dist, T_pdep);
    fprintf('\nchosen controllers:\n  robust             : %s\n  parameter-dependent: %s\n', file_Krob, file_Kpdep);
    pipeline.d_summary(struct('lfr_theta', BT.file, 'file_Krob', file_Krob, 'file_Kpdep', file_Kpdep, ...
        'f_dist', f_dist, 'frf', frf));
    % dtheta_hat at the test point (interpolated in the mass, as on the board) vs the value fitted
    % to its measured FRF
    pipeline.d_thetahat(struct('lfr_theta', BT.file, 'frf', frf, 'file_Kpdep', file_Kpdep, 'f_dist', f_dist));
end

%% Local functions
function file = findctrl(name, pick, f_dist, T)
%FINDCTRL controller file (Data/controller, no .mat) of the given settings, or the best of the table T
    if isempty(pick)
        if height(T) == 0, error('main: no controller in the sweep table of %s', name); end
        file = char(T.file(1));   return
    end
    f = dir(fullfile('Data', 'controller', sprintf('%s_order%d_%dhz_%ddb_eta0_%.2f_eta_*.mat', ...
        name, pick.order, f_dist, pick.peak_dB, pick.eta0)));
    if isempty(f)
        error('main: no controller order %d, %d dB, eta0 %.2f for %s: run step c with these settings', ...
            pick.order, pick.peak_dB, pick.eta0, name);
    end
    file = erase(f(end).name, '.mat');
end
