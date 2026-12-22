%% main  -  whole pipeline: raw sweeps -> FRFs -> LFT model -> IQC syntheses -> analysis
%
%   Step a  pipeline.a_frfID       FRF of each operating point (one sine sweep per added mass)
%   Step b  pipeline.b_lftID       LFT model  G = G_dm(theta) G_LTI (1 + W2 Delta)
%           pipeline.b_lftEst      same LFT seen through the compensation (1 + dmhat G_nom)
%   Step c  pipeline.c_synthesis   IQC syntheses: robust and parameter-dependent controllers
%   Step d  pipeline.d_sweep       table of every synthesised controller (ranking)
%           pipeline.d_summary     chosen controllers: |S| on the identified operating points,
%                                  Nyquist plots (identified points + test point), summary
%           pipeline.d_dmhat       mass estimate dmhat at the test point (interpolation check)
%
%   Inputs : Data/raw/identification/gfrf_<label>_xssweep_id.mat
%   Outputs: Data/ (FRFs, LFTs), Data/controller/ and Data/diaries/ (one per synthesis run),
%            plots/, results/
%   The defaults below are the configuration of the paper. Outputs that already exist are reused
%   (redo = false), so the script can be re-run after an interruption (each synthesis run is saved
%   as soon as it ends). The paper's own files are in Data/paper (see README.md); the paper figures
%   and tables are made by paper_figures.m.
%
%   Requirements: MATLAB with the Control System, Robust Control, System Identification and Signal
%   Processing toolboxes, YALMIP and MOSEK (paths below).

clear; close all; clc; clear("yalmip");
here = fileparts(mfilename('fullpath'));   if ~isempty(here), cd(here); end   % paths are relative
for d = ["plots" "results" "Data/controller" "Data/diaries"], if ~exist(d, 'dir'), mkdir(d); end, end

%% Solver paths (machine specific: YALMIP and MOSEK)
% addpath(genpath("C:\path\to\tbxmanager"))     % YALMIP
% addpath(genpath("C:\Program Files\Mosek\11.2"))

%% Steps to run
run_a = true;     % FRFs
run_b = true;     % LFT models
run_c = true;     % syntheses (robust and parameter-dependent)
run_d = true;     % tables, summary figures
redo  = false;    % true: recompute outputs that already exist (needed after changing a DESIGN
                  % parameter inside a pipeline function: the file names only contain the settings below)

%% Data
expname  = 'newsim38l_etfe_nat';                 % name of the identification (in every output file name)
id_labels   = ["0kg" "2.1kg" "3.8kg_left" "7.6kg"];   % operating points of the identification
test_labels = "5.9kg_left_test2";                % kept out of the identification (validation point,
                                                 % 5.9 kg mounted as in the closed-loop tests)
f_dist   = 40;      % disturbance frequency (Hz): peak of W1, point of the synthesis grid
f_min    = 18;      % lower end of the synthesis grid and of W2 (Hz): FRFs too noisy below

%% Syntheses (every combination of the lists is synthesised)
%   orderK      controller order
%   peak_extra  height of the W1 peak: |W1(f_dist)| = 0.5 + 0.1*peak_extra, so |S0(f_dist)| <= -20log10(.)
%               1000 -> -40 dB, 1500 -> -44 dB, 2000 -> -46 dB, 3000 -> -50 dB, 4000 -> -52 dB, 5000 -> -54 dB
%   eta0        initial size of the parameter set: robust: fraction of the identified range
%               (1 = whole range); parameter-dependent: estimation error |theta - theta_hat|/theta_r
paper_sweep = false;   % false: only the two controllers of the paper; true: the whole sweep of the paper
if ~paper_sweep
    robust.orderK_list = 16;        robust.peak_extra_list = 1500;               robust.eta0_list = 1;
    est.orderK_list    = 16;        est.peak_extra_list    = 3000;               est.eta0_list    = 0.05;
else
    robust.orderK_list = [16 18];   robust.peak_extra_list = [1000 1500 2000];   robust.eta0_list = 1;
    est.orderK_list    = 16;        est.peak_extra_list    = [2000 3000 4000 5000];
    est.eta0_list      = [0.05 0.1 0.15 0.2];
end

%% Chosen controllers (step d): by their settings, or [] for the best of the sweep table
%   (pipeline.d_sweep: K stable, no encirclement, min|1+L| >= 0.2, lowest worst |S(f_dist)|).
%   Paper: robust order 16, W1 peak -44 dB, eta0 1; parameter-dependent order 16, -50 dB, eta0 0.05,
%   chosen in the sweep for a similar modulus margin min|1+L| ~ 0.4
pick.robust = struct('order', 16, 'peak_dB', -44, 'eta0', 1);
pick.est    = struct('order', 16, 'peak_dB', -50, 'eta0', 0.05);

%% a: FRFs
frfname = ['GFRF_iddata_', expname];
if run_a
    pipeline.a_frfID(struct('outname', frfname, 'labels', [id_labels, test_labels], 'test', test_labels, ...
        'f_add', f_dist, 'redo', redo));
end

%% b: LFT models (a missing file is always computed: c and d need it)
B  = pipeline.b_lftID(struct('expname', expname, 'f_dist', f_dist, 'f_min', f_min, 'redo', redo && run_b));
BE = pipeline.b_lftEst(struct('lftname', B.file, 'redo', redo && run_b));

%% c: syntheses
if run_c
    pipeline.c_synthesis(struct('idname', B.file, 'mode', "robust", 'f_dist', f_dist, ...
        'orderK_list', robust.orderK_list, 'peak_extra_list', robust.peak_extra_list, ...
        'eta0_list', robust.eta0_list, 'redo', redo));
    pipeline.c_synthesis(struct('idname', BE.file, 'mode', "est", 'f_dist', f_dist, ...
        'orderK_list', est.orderK_list, 'peak_extra_list', est.peak_extra_list, ...
        'eta0_list', est.eta0_list, 'redo', redo));
end

%% d: sweep tables, chosen controllers, summary (sensitivity and Nyquist plots)
if run_d
    T_rob = pipeline.d_sweep(struct('idname', B.file, 'mode', "robust", 'f_dist', f_dist, 'testname', frfname));
    file_rob = findctrl(B.file, pick.robust, f_dist, T_rob);
    T_est = pipeline.d_sweep(struct('idname', BE.file, 'mode', "est", 'f_dist', f_dist, 'ref_file', file_rob, ...
        'testname', frfname));
    file_pd = findctrl(['EST_', BE.file], pick.est, f_dist, T_est);
    fprintf('\nchosen controllers:\n  robust             : %s\n  parameter-dependent: %s\n', file_rob, file_pd);
    pipeline.d_summary(struct('estname', BE.file, 'file_rob', file_rob, 'file_pd', file_pd, 'f_dist', f_dist, ...
        'idname', frfname));
    % dmhat of the parameter-dependent controller at the test point (interpolated in the mass, as on
    % the board) vs the best dmhat of its measured FRF
    pipeline.d_dmhat(struct('estname', BE.file, 'idname', frfname, 'file_pd', file_pd, 'f_dist', f_dist));
end

%% Local functions
function file = findctrl(name, pick, f_dist, T)
%FINDCTRL controller file (Data/controller, no .mat) of the given settings, or the best of the table T
    if isempty(pick)
        if height(T) == 0, error('main: no controller in the sweep table of %s', name); end
        file = char(T.file(1));   return
    end
    f = dir(fullfile('Data', 'controller', sprintf('%s_controller_order%d_%dhz_%ddb_*_etai%.2f_etaf*.mat', ...
        name, pick.order, f_dist, pick.peak_dB, pick.eta0)));
    if isempty(f)
        error('main: no controller order %d, %d dB, eta0 %.2f for %s: run step c with these settings', ...
            pick.order, pick.peak_dB, pick.eta0, name);
    end
    file = erase(f(end).name, '.mat');
end
