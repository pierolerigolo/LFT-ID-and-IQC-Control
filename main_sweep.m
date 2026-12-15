%% main_sweep  -  synthesis sweep around the 40 Hz optimum on the new-Simulink id (second computer)
%
%   Same steps as main.m, restricted to b (LFTs), c (syntheses) and the d sweep tables:
%   no identification (Data/GFRF_iddata_newsim_etfe_nat.mat must be pulled), no summary.
%   Runs already saved (controller or FAILED diary in Data/) are skipped, so the run of main.m
%   on the other computer and this one only overlap if both compute the same run before pulling.
%
%   Budget ~2 h on the admin computer (solver times of the diaries of the gain-corrected
%   40 Hz sweeps, x1.5 for the rest of each run):
%     EST    order 16 : 4 peaks x 3 eta0      = 12 runs x ~1.5 min (0.6-1.6 min solver)  ~ 20 min
%     robust order 16/18 : 3 peaks x 2 zeta_d = 12 runs x ~4.5 min (1.0-4.9 min solver) ~ 55 min
%     b (LFT + EST LFT, once)                                                           ~  5 min
%   ~80 min expected, ~2 h if every robust run goes to max_iter. EST first: its results are
%   in even if the robust part is stopped.
%
%   Outputs: Data/controller/*newsim_etfe_nat*, Data/diaries/*, plots/d_sweep_<mode>_40hz_new_sweep_table.csv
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
f_min   = 10;
expname = 'newsim_etfe_nat';         % Data/GFRF_iddata_<expname>.mat (a_frfID, source "new")
rtag    = '_new_sweep';              % suffix of the sweep tables (not the ones of main.m)

%% Sweeps around the gain-corrected optimum
% robust optimum: order 16, peak_extra 1000 (-40 dB), zeta_d 0.001
robust.orderK_list     = [16 18];
robust.peak_extra_list = [700 1000 1500];    % W1 peak -37 / -40 / -44 dB
robust.eta0_list       = 1;
robust.zeta_d_list     = [0.001 0.002];
% EST optimum: order 16, peak_extra 3000 (-50 dB), eta0 0.1
est.orderK_list        = 16;
est.peak_extra_list    = [2000 3000 4000 5000];   % W1 peak -46 / -50 / -52 / -54 dB
est.eta0_list          = [0.05 0.1 0.15];

%% b: LFTs (computed only if missing)
% use_existing: the LFTs pulled from git are used as they are (dates after a pull are meaningless;
% a recomputed LFT would differ from the other computer's and its controllers would not match)
B  = pipeline.b_lftID(struct('expname', expname, 'f_dist', f_dist, 'f_min', f_min, 'redo', redo, 'use_existing', true));
BE = pipeline.b_lftEst(struct('lftname', B.file, 'redo', redo, 'use_existing', true));

%% c: syntheses (EST first, the short ones)
pipeline.c_synthesis(struct('idname', BE.file, 'mode', "est", 'f_dist', f_dist, ...
    'orderK_list', est.orderK_list, 'peak_extra_list', est.peak_extra_list, ...
    'eta0_list', est.eta0_list, 'redo', redo));
fprintf('\nEST sweep done after %.0f min\n', toc(t_start)/60);
pipeline.c_synthesis(struct('idname', B.file, 'mode', "robust", 'f_dist', f_dist, ...
    'orderK_list', robust.orderK_list, 'peak_extra_list', robust.peak_extra_list, ...
    'eta0_list', robust.eta0_list, 'zeta_d_list', robust.zeta_d_list, 'redo', redo));
fprintf('\nrobust sweep done after %.0f min\n', toc(t_start)/60);

%% d: sweep tables (every controller of this id on disk, best first)
T_rob = pipeline.d_sweep(struct('idname', B.file, 'mode', "robust", 'f_dist', f_dist, 'tag', rtag));
ref = '';   if height(T_rob) > 0, ref = char(T_rob.file(1)); end
T_est = pipeline.d_sweep(struct('idname', BE.file, 'mode', "est", 'f_dist', f_dist, 'ref_file', ref, 'tag', rtag));
fprintf('\nmain_sweep finished in %.0f min\n', toc(t_start)/60);
