%% main_sweep  -  synthesis sweep around the 40 Hz optimum on the new-Simulink id (second computer)
%
%   Same steps as main.m, restricted to b (LFTs), c (syntheses) and the d sweep tables:
%   no identification (Data/GFRF_iddata_newsim_etfe_nat.mat must be pulled), no summary.
%   Runs already saved (controller or FAILED diary in Data/) are skipped, so the run of main.m
%   on the other computer and this one only overlap if both compute the same run before pulling.
%
%   On the new id the robust run at eta0 = 1 fails in stage 1 (only OL-unstable controllers):
%   first a small robust sweep, smaller eta0 (stage 3 then raises eta as far as it can) and
%   other orders, at the W1 of the gain-corrected optimum (-40 dB, zeta_d 0.001); then the
%   EST sweep.
%
%   Budget ~1-1.5 h on the admin computer (solver times of the gain-corrected 40 Hz diaries,
%   x1.5 for the rest of each run; a run failing in stage 1 stops after ~1 min):
%     robust order 14/16/18/20 x eta0 0.5/0.75 = 8 runs x ~4.5 min                ~ 35 min
%     EST    order 16 : 4 peaks x 3 eta0       = 12 runs x ~1.5 min               ~ 20 min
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
% robust optimum (gain-corrected id): order 16, peak_extra 1000 (-40 dB), zeta_d 0.001, eta0 1
robust.orderK_list     = [14 16 18 20];
robust.peak_extra_list = 1000;               % W1 peak -40 dB  (later: 700 / 1500, -37 / -44 dB)
robust.eta0_list       = [0.5 0.75];         % eta0 1 fails in stage 1 on the new id
robust.zeta_d_list     = 0.001;              % (later: 0.002)
% EST optimum: order 16, peak_extra 3000 (-50 dB), eta0 0.1
est.orderK_list        = 16;
est.peak_extra_list    = [2000 3000 4000 5000];   % W1 peak -46 / -50 / -52 / -54 dB
est.eta0_list          = [0.05 0.1 0.15];

%% b: LFTs (computed only if missing)
% use_existing: the LFTs pulled from git are used as they are (dates after a pull are meaningless;
% a recomputed LFT would differ from the other computer's and its controllers would not match)
B  = pipeline.b_lftID(struct('expname', expname, 'f_dist', f_dist, 'f_min', f_min, 'redo', redo, 'use_existing', true));
BE = pipeline.b_lftEst(struct('lftname', B.file, 'redo', redo, 'use_existing', true));

%% c: syntheses (robust first: small sweep to find a working eta0 / order)
pipeline.c_synthesis(struct('idname', B.file, 'mode', "robust", 'f_dist', f_dist, ...
    'orderK_list', robust.orderK_list, 'peak_extra_list', robust.peak_extra_list, ...
    'eta0_list', robust.eta0_list, 'zeta_d_list', robust.zeta_d_list, 'redo', redo));
fprintf('\nrobust sweep done after %.0f min\n', toc(t_start)/60);
pipeline.c_synthesis(struct('idname', BE.file, 'mode', "est", 'f_dist', f_dist, ...
    'orderK_list', est.orderK_list, 'peak_extra_list', est.peak_extra_list, ...
    'eta0_list', est.eta0_list, 'redo', redo));
fprintf('\nEST sweep done after %.0f min\n', toc(t_start)/60);

%% d: sweep tables (every controller of this id on disk, best first)
T_rob = pipeline.d_sweep(struct('idname', B.file, 'mode', "robust", 'f_dist', f_dist, 'tag', rtag));
ref = '';   if height(T_rob) > 0, ref = char(T_rob.file(1)); end
T_est = pipeline.d_sweep(struct('idname', BE.file, 'mode', "est", 'f_dist', f_dist, 'ref_file', ref, 'tag', rtag));
fprintf('\nmain_sweep finished in %.0f min\n', toc(t_start)/60);
