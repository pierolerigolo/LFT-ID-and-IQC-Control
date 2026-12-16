%% main_sweep  -  synthesis sweep around the 40 Hz optimum on the new-Simulink id (second computer)
%
%   Same steps as main.m, restricted to b (LFTs), c (syntheses) and the d sweep tables:
%   no identification (Data/GFRF_iddata_newsim38l_etfe_nat.mat and its two LFTs must be pulled),
%   no summary. Runs already saved (controller or FAILED diary in Data/) are skipped, so the
%   runs of main.m (robust order 16/18 -40 dB; EST order 16 -50/-54 dB x eta0 0.1/0.15) are not redone.
%
%   Id newsim38l (0 / 2.1 / 3.8 left / 7.6 kg, f_min 18). Optima of main.m:
%     robust order 18, -40 dB, eta0 1 : eta 1.02, worst |S(40)| -27.5 dB, spread 11.7 dB
%     EST    order 16, -54 dB, eta0 0.1: eta 0.48, worst -48.5 dB, spread 1.9 dB
%   Goals: robust, better worst case at eta >= 1 (deeper W1 peak); EST, larger eta at the same
%   attenuation (eta is not monotonic in eta0: 0.1 -> 0.48, 0.15 -> 0.35). Order 18 EST dropped
%   (falls back to hinf / loses the attenuation on this id)
%
%   Budget (solver time of the main.m diaries 0.3-2 min per run, x2-3 wall clock):
%     robust order 16/18 x peak 1500/2000          = 4 new runs  x ~3 min          ~ 12 min
%     EST    order 16 : 4 peaks x 3 eta0            = 10 new runs x ~2-3 min        ~ 30 min
%
%   Outputs: Data/controller/*newsim38l_etfe_nat*, Data/diaries/*, plots/d_sweep_<mode>_40hz_new_sweep_table.csv
%
clear; close all; clc; clear("yalmip");
here = fileparts(mfilename('fullpath'));   if ~isempty(here), cd(here); end   % Data/, plots/ are relative
t_start = tic;

%% Solver paths (machine specific: admin computer)
addpath(genpath("C:\Users\admin\mosek"))
addpath(genpath("C:\Program Files\Mosek\10.1"))
addpath(genpath("C:\Users\admin\Documents\MATLAB\tbxmanager"))
% addpath(genpath("C:\Users\pgr\mosek"))
% addpath(genpath("C:\Users\pgr\OneDrive - CSEM S.A\Documents\MATLAB\tbxmanager"))
% addpath(genpath("C:\Program Files\Mosek\11.2"))

%% Settings
redo    = false;
f_dist  = 40;                        % Hz
f_min   = 18;                        % as main.m (same LFT file names)
expname = 'newsim38l_etfe_nat';      % Data/GFRF_iddata_<expname>.mat (a_frfID, source "new")
rtag    = '_new_sweep';              % suffix of the sweep tables (not the ones of main.m)

%% Sweeps around the newsim38l optimum
robust.orderK_list     = [16 18];
robust.peak_extra_list = [1000 1500 2000];   % W1 peak -40 / -44 / -46 dB (1000: done in main.m)
robust.eta0_list       = 1;                  % whole mass range
robust.zeta_d_list     = 0.001;
est.orderK_list        = 16;
est.peak_extra_list    = [2000 3000 4000 5000];   % W1 peak -46 / -50 / -52 / -54 dB
est.eta0_list          = [0.05 0.1 0.2];          % (0.1 at 3000/5000: done in main.m; 0.15 too)

%% b: LFTs (computed only if missing)
% use_existing: the LFTs pulled from git are used as they are (dates after a pull are meaningless;
% a recomputed LFT would differ from the other computer's and its controllers would not match)
B  = pipeline.b_lftID(struct('expname', expname, 'f_dist', f_dist, 'f_min', f_min, 'redo', redo, 'use_existing', true));
BE = pipeline.b_lftEst(struct('lftname', B.file, 'redo', redo, 'use_existing', true));

%% c: syntheses (robust first)
pipeline.c_synthesis(struct('idname', B.file, 'mode', "robust", 'f_dist', f_dist, ...
    'orderK_list', robust.orderK_list, 'peak_extra_list', robust.peak_extra_list, ...
    'eta0_list', robust.eta0_list, 'zeta_d_list', robust.zeta_d_list, 'redo', redo));
fprintf('\nrobust sweep done after %.0f min\n', toc(t_start)/60);
pipeline.c_synthesis(struct('idname', BE.file, 'mode', "est", 'f_dist', f_dist, ...
    'orderK_list', est.orderK_list, 'peak_extra_list', est.peak_extra_list, ...
    'eta0_list', est.eta0_list, 'redo', redo));
fprintf('\nEST sweep done after %.0f min\n', toc(t_start)/60);

%% d: sweep tables (every controller of this id on disk, best first)
T_rob = pipeline.d_sweep(struct('idname', B.file, 'mode', "robust", 'f_dist', f_dist, 'tag', rtag, ...
    'testname', ['GFRF_iddata_', expname]));
ref = '';   if height(T_rob) > 0, ref = char(T_rob.file(1)); end
T_est = pipeline.d_sweep(struct('idname', BE.file, 'mode', "est", 'f_dist', f_dist, 'ref_file', ref, 'tag', rtag, ...
    'testname', ['GFRF_iddata_', expname]));
fprintf('\nmain_sweep finished in %.0f min\n', toc(t_start)/60);
