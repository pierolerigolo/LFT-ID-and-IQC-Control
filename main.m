%% main  -  whole pipeline: FRF identification -> LFT -> IQC synthesis -> results
%
%   Runs the steps of +pipeline in order. Only the RUN settings (what to run, the data
%   files, the disturbance frequencies and the sweeps) are here; the design parameters
%   (W1 shape, grid, W2, IQC, solver tolerances, ...) stay inside each function.
%
%     a  pipeline.a_frfID        measured FRFs (etfe)                 (a_MultimodelFRFID)
%        pipeline.a_gainCorrect  gain-corrected FRFs                  (a_GainCorrectID)
%        pipeline.a_compareID    new-Simulink id vs gain-corrected id
%     b  pipeline.b_lftID        LFT  G_dm(dm) G_LTI (1 + W2 Delta)   (b_LFT2ndorderID)
%        pipeline.b_lftEst       LFT with the mass-estimate compensation (b_LFTdmhatEstimate)
%     c  pipeline.c_synthesis    IQC synthesis, "robust" or "est"     (c_IQCcontrolSynW2 / W2Est)
%        pipeline.c_analysis man     plots and tables of one controller
%     d  pipeline.d_sweep        table of a sweep, best controllers   (d_ESTsweep)
%        pipeline.d_summary      results summary, figure, LaTeX table (d_resultsSummary)
%
%   With redo = false, a step whose output exists and is newer than its input is skipped, and each synthesis
%   run (order, W1 peak, eta0) whose controller is already saved is skipped too, so the
%   whole file can be re-run after a change and only what is missing is computed.
%   After changing a DESIGN parameter of a step, set redo = true (or delete its output):
%   the file names only contain the run settings.
%
clear; close all; clc; clear("yalmip");
here = fileparts(mfilename('fullpath'));   if ~isempty(here), cd(here); end   % Data/, plots/ are relative

%% Solver paths (machine specific)
% addpath(genpath("C:\Users\admin\mosek"))
% addpath(genpath("C:\Program Files\Mosek\10.1"))
% addpath(genpath("C:\Users\admin\Documents\MATLAB\tbxmanager"))
addpath(genpath("C:\Users\pgr\mosek"))
addpath(genpath("C:\Users\pgr\OneDrive - CSEM S.A\Documents\MATLAB\tbxmanager"))
addpath(genpath("C:\Program Files\Mosek\11.2"))
% addpath(genpath("/Users/pierre/mosek"))
% addpath(genpath("/Users/pierre/Documents/MATLAB/tbxmanager"))

%% Steps to run
run_a        = true;    % FRF identification + gain correction
run_b        = true;    % LFTs (robust and with the mass-estimate compensation)
run_c_robust = true;    % robust (W2) synthesis sweep
run_c_est    = true;    % parameter-dependent (W2 + mass estimate) synthesis sweep
run_d        = true;    % sweep tables, analysis of the chosen controllers, summary
plot_analysis = false;  % true: all the plots of each chosen controller (c_analysis: stages, K, pzmap,
                        % Nyquist, D/E); false: only the comparison and the summary figures
redo         = false;   % true: recompute even when the output exists (a, b and every synthesis run)

%% Data and frequencies
f_dist_list = 40;                           % disturbance frequencies (Hz): one LFT + summary each
                                             % ([40 80] for the gain-corrected 80 Hz results)
synth_f_dist = 40;                           % syntheses (c) only at these f_dist; the others only
                                             % evaluate their picks (80 Hz: controllers of the previous
                                             % interpolated grid, evaluated on the native-grid FRFs)
f_min       = 18;                            % lower end of the synthesis grid (Hz): also the band of W2.
                                             % New id: below ~17 Hz the FRFs are noisy (SNR 13-17 dB) and W2
                                             % rose to +10 dB there (gain-corrected id: 0 dB), blocking eta0 1
frf_grid    = "native";                      % "native" etfe grid (0.25 Hz) or "interp" (previous grid)
id_source   = "new";                          % identification used by b, c, d:
                                             %   "gc" : old sweeps (1110) x gain correction
                                             %   "new": new-Simulink sweeps (id + control model), no correction
compare_id  = true;                          % plot the new id against the gain-corrected one (a)
frf_name    = 'GFRF_iddata_1110_etfe_nat';   % a_frfID output, old sweeps (Data/<frf_name>.mat)
expname_gc  = '1110gc_etfe_nat';             % gain-corrected FRFs: Data/GFRF_iddata_<expname_gc>.mat
expname_new = 'newsim38l_etfe_nat';          % new-Simulink FRFs:   Data/GFRF_iddata_<expname_new>.mat
id_labels   = ["0kg" "2.1kg" "3.8kg_left" "3.8kg_right" "5.9kg_left" "5.9kg_left_test2" "7.6kg"];   % new id: sweeps loaded
                                             % (Data/MIVIDA 151226/gfrf_<label>_xssweep_id.mat), id + test
id_test     = ["5.9kg_left" "5.9kg_left_test2" "3.8kg_right"];   % new id: operating points kept out of the identification, to
                                             % test the controllers on (labels of a_frfID; strings(1,0) = none)
                                             % 'newsim_etfe_nat' + "3.8kg_right": id 0/2.1/5.9/7.6 kg (5.9 kg changes
                                             % above 100 Hz at each remount; robust eta0 1 failed in stage 1)
                                             % 'newsim38_etfe_nat' + "5.9kg_left": id 0/2.1/3.8/7.6 kg
                                             % (centred 5.9 kg discarded: a_frfID uses 5.9kg_left)
                                             % 'newsim38_etfe_nat' + tests 5.9kg_left / _screwlesstight: both
                                             % controllers unstable on the tight one (resonance ~280-310 Hz);
                                             % less tight: EST stable, robust not (min|1+L| 0.07 at 377 Hz)
                                             % 'newsim59lt_etfe_nat' + "3.8kg_right": id 0/2.1/5.9 (less tight)/7.6
                                             % (a_frfID refuses two points of the same mass in the id)
                                             % -> robust eta0 1 failed in stage 1 (W2 +10 dB at 100-140 Hz,
                                             % +22 dB at ~280 Hz); EST -47.2 dB at eta 0.45
                                             % 'newsim38l_etfe_nat': id 0/2.1/3.8 (left)/7.6 kg; tests 5.9 kg
                                             % left (tight and less tight) and 3.8 kg right
                                             % "5.9kg_left_test2": 5.9 kg as mounted for the test-2 sine tests
                                             % (copy of Experiments/16122026_test2_*/5.9+kg_sswp_newid.mat),
                                             % replaces "5.9kg_left_screwlesstight" as test point
compare_sweep = true;                        % new id (1 Hz sweep, fade-in) vs the morning one (10 Hz sweep)
old_id      = 'old_sswp10hz/GFRF_iddata_newsim_etfe_nat';   % archived morning id (Data/<old_id>.mat); its raw
                                             % sweeps: Data/MIVIDA 151226/gfrf_<label>_oldsswp10hz_id.mat

%% Sweeps (every combination is synthesised)
% first pass on the new id: only the settings of the gain-corrected picks
% (full sweeps: orderK [16 18], peak_extra [500 1000], zeta_d [0.001 0.003]; est peak_extra
%  [1500 2000 3000], eta0 [0.05 0.1 0.2])
robust.orderK_list     = [16 18];
robust.peak_extra_list = 1000;               % W1 peak -40 dB  (500: -34 dB)
robust.eta0_list       = 1;                  % 1 = whole identified mass range (fmin 10 on the new id: stage 1
                                             % failed at 1, attenuation lost above eta ~0.85)
robust.zeta_d_list     = 0.001;              % (0.003 also tried; 0.006: 4-8 dB shallower)   % W1 peak width: -3 dB band f_dist*(1 +/- zeta_d),
                                             % +/- 0.04 / 0.12 / 0.24 Hz at 40 Hz, same peak height.
                                             % b's dense grid covers +/- 0.25 Hz at 40 Hz

est.orderK_list        = [16 18 ];
est.peak_extra_list    = [3000 5000];        % W1 peak -50 / -54 dB  (1500 / 2000: -44 / -46 dB)
est.eta0_list          = [0.1 0.15];         % estimation error |dm - dmhat|/dm_bound
                                             % (-54 dB / 0.15: best of the sweep on the morning id)

%% Controllers of the summary ('' = best of the sweep table: K stable, no encirclement,
% min|1+L| >= 0.2, lowest worst |S(f_dist)|). Field f<f_dist>, file name without .mat
pick.f40.robust = 'LFT_GFRF_GdmGLTIW2opt_1110gc_etfe_nat_40hz_fmin10_hyb_d40_controller_order16_40hz_-40db_nperfoptiIQC_notconv_etai1.00_etaf1.29_multi_freq';
                   % order 16, W1 -40 dB, zeta_d 0.001: -28.7 dB worst, notch 0.24 Hz, eta 1.29, min|1+L| 0.38
pick.f40.est    = 'EST_LFT_GFRF_GdmGLTIW2opt_1110gc_etfe_nat_40hz_fmin10_hyb_d40_estfix0_controller_order16_40hz_-50db_nperfoptiIQC_notconv_etai0.10_etaf0.32_multi_freq';
                   % order 16, W1 -50 dB, eta0 0.10: -47.0 dB worst, spread 2.0 dB, eta 0.32, min|1+L| 0.39
pick.f80.robust = 'LFT_GFRF_GdmGLTIW2opt_1110gc_etfe_80hz_fmin10_hyb_d80_controller_order16_80hz_-34db_nperfoptiIQC_notconv_etai1.00_etaf1.06_multi_freq';
                   % previous grid (d80), order 16: the robust controller of the 80 Hz results
pick.f80.est    = 'EST_LFT_GFRF_GdmGLTIW2opt_1110gc_etfe_80hz_fmin10_hyb_estfix0_controller_order16_80hz_-44db_nperfoptiIQC_notconv_etai0.10_etaf0.46_multi_freq';
                   % previous grid, order 16, -44 dB, eta0 0.10, eta 0.46: the EST controller of the 80 Hz results

% new id (newsim38l): controllers on the board since test 2 (picked on the test points of d_sweep;
% the best of the sweep table, robust order 16 -46 dB / EST -54 dB eta0 0.05, fail 3.8 kg right)
if id_source == "new"
    pick.f40.robust = 'LFT_GFRF_GdmGLTIW2opt_newsim38l_etfe_nat_40hz_fmin18_hyb_d40_controller_order16_40hz_-44db_nperfoptiIQC_notconv_etai1.00_etaf1.20_multi_freq';
                       % order 16, W1 -44 dB: -29.2 dB worst, eta 1.20, min|1+L| 0.42 (test points 0.30)
    pick.f40.est    = 'EST_LFT_GFRF_GdmGLTIW2opt_newsim38l_etfe_nat_40hz_fmin18_hyb_d40_estfix0_controller_order16_40hz_-50db_nperfoptiIQC_notconv_etai0.05_etaf0.41_multi_freq';
                       % order 16, W1 -50 dB, eta0 0.05: -48.1 dB worst, eta 0.41, min|1+L| 0.40 (test points 0.23)
end

%% Experiment vs prediction (d_expcompare, new id): sweep recording open / robust / EST at one mass
expcomp.run       = true;
expcomp.dir       = fullfile('Data', 'Experiments', '16122026_test2_newsim38l_Krob-o16-44dB_Kparvar-o16-50dB-eta0.05_hp1Hz');
expcomp.sweepfile = '3.8kg_sswep_rob_paramvar.mat';   % sweeps: open loop, Krob, Kparvar
expcomp.sine_rob  = '3.8kg_sine_rob.mat';
expcomp.sine_est  = '3.8kg_sine_paramvar.mat';
expcomp.mass      = 3.8;                              % kg (identified operating point, left)
expcomp.hp_fc     = 1;                                % high-pass of build_model on the board (Hz)

%% Controllers compared side by side (sensitivity on the measured FRFs + zoom at f_dist)
% Field f<f_dist>.robust / .est: cell of file names ({} = no comparison plot)
% compare.f40.robust = {'LFT_GFRF_GdmGLTIW2opt_1110gc_etfe_nat_40hz_fmin10_hyb_d40_controller_order16_40hz_-40db_nperfoptiIQC_notconv_etai1.00_etaf1.29_multi_freq'
%                       'LFT_GFRF_GdmGLTIW2opt_1110gc_etfe_nat_40hz_fmin10_hyb_d40_controller_order18_40hz_-40db_zd0.003_nperfoptiIQC_notconv_etai1.00_etaf1.03_multi_freq'};
% controller on the setup (morning id, archived) vs gain-corrected pick, each on its own FRFs;
% add the new-id EST controller here once synthesised (its etaf is in the file name)
compare.f40.est    = {'old_sswp10hz/controller/EST_LFT_GFRF_GdmGLTIW2opt_newsim_etfe_nat_40hz_fmin10_hyb_d40_estfix0_controller_order16_40hz_-50db_nperfoptiIQC_notconv_etai0.10_etaf0.27_multi_freq'
                      pick.f40.est};

%% a: measured FRFs
if id_source == "gc"
    expname = expname_gc;    rtag = '';
else
    expname = expname_new;   rtag = '_new';   % suffix of the d_summary / d_sweep / d_compare outputs
end
if run_a
    if id_source == "gc" || compare_id
        pipeline.a_frfID(struct('outname', frf_name, 'frf_grid', frf_grid, 'f_add', f_dist_list, 'redo', redo));
        pipeline.a_gainCorrect(struct('inname', frf_name, 'outname', ['GFRF_iddata_', expname_gc], 'redo', redo));
    end
    if id_source == "new" || compare_id
        pipeline.a_frfID(struct('outname', ['GFRF_iddata_', expname_new], 'source', "new", 'labels', id_labels, 'test', id_test, 'frf_grid', frf_grid, ...
            'f_add', f_dist_list, 'redo', redo));
    end
    if compare_sweep
        T_sw = pipeline.a_compareID(struct('name_ref', old_id, 'name_new', ['GFRF_iddata_', expname_new], ...
            'band', [10 40], 'lab_ref', '10 Hz sweep (morning)', 'lab_new', '1 Hz sweep, fade-in'));
        disp(T_sw)
    end
    if compare_id
        T_id = pipeline.a_compareID(struct('name_ref', ['GFRF_iddata_', expname_gc], 'name_new', ['GFRF_iddata_', expname_new]));
        disp(T_id)
    end
end

results = struct();
for f_dist = f_dist_list
    fprintf('\n################ f_dist = %g Hz ################\n', f_dist);
    fk = sprintf('f%d', f_dist);
    if ~isfield(pick, fk), pick.(fk) = struct('robust', '', 'est', ''); end
    % with the new id, picks of the gain-corrected id are ignored (best of the sweep instead).
    % The comparison lists are kept as they are: d_compare evaluates each controller on the FRFs
    % of its own identification, so gain-corrected and new controllers can be compared
    if id_source == "new"
        if ~contains(pick.(fk).robust, ['_', expname, '_']), pick.(fk).robust = ''; end
        if ~contains(pick.(fk).est,    ['_', expname, '_']), pick.(fk).est    = ''; end
    end

    %% b: LFTs (with run_b = false an existing file is never recomputed; a missing one still is,
    %  the c and d steps need it. The names are returned in every case)
    B   = pipeline.b_lftID(struct('expname', expname, 'f_dist', f_dist, 'f_min', f_min, 'redo', redo && run_b));
    BE  = pipeline.b_lftEst(struct('lftname', B.file, 'redo', redo && run_b));

    %% c: syntheses
    if run_c_robust && ismember(f_dist, synth_f_dist)
        pipeline.c_synthesis(struct('idname', B.file, 'mode', "robust", 'f_dist', f_dist, ...
            'orderK_list', robust.orderK_list, 'peak_extra_list', robust.peak_extra_list, ...
            'eta0_list', robust.eta0_list, 'zeta_d_list', robust.zeta_d_list, 'redo', redo));
    end
    if run_c_est && ismember(f_dist, synth_f_dist)
        pipeline.c_synthesis(struct('idname', BE.file, 'mode', "est", 'f_dist', f_dist, ...
            'orderK_list', est.orderK_list, 'peak_extra_list', est.peak_extra_list, ...
            'eta0_list', est.eta0_list, 'redo', redo));
    end

    %% d: tables, chosen controllers, summary
    if run_d
        file_rob = pick.(fk).robust;
        T_rob = pipeline.d_sweep(struct('idname', B.file, 'mode', "robust", 'f_dist', f_dist, 'tag', rtag, ...
            'testname', ['GFRF_iddata_', expname]));
        if isempty(file_rob) && height(T_rob) > 0, file_rob = char(T_rob.file(1)); end
        file_pd = pick.(fk).est;
        T_est = pipeline.d_sweep(struct('idname', BE.file, 'mode', "est", 'f_dist', f_dist, 'ref_file', file_rob, 'tag', rtag, ...
            'testname', ['GFRF_iddata_', expname]));
        if isempty(file_pd) && height(T_est) > 0, file_pd = char(T_est.file(1)); end
        fprintf('\nchosen at %g Hz:\n  robust: %s\n  est   : %s\n', f_dist, file_rob, file_pd);

        if ~isempty(file_rob)
            pipeline.c_analysis(struct('ctrlfile', file_rob, 'idname', B.file, 'f_dist', f_dist, 'plots', plot_analysis));
        end
        if ~isempty(file_pd)
            pipeline.c_analysis(struct('ctrlfile', file_pd, 'idname', BE.file, 'f_dist', f_dist, 'ref_file', file_rob, ...
                'plots', plot_analysis));
        end
        if isfield(compare, fk)
            if isfield(compare.(fk), 'robust') && ~isempty(compare.(fk).robust)
                pipeline.d_compare(struct('files', {compare.(fk).robust}, 'idname', B.file, 'f_dist', f_dist, 'name', ['robust', rtag]));
            end
            if isfield(compare.(fk), 'est') && ~isempty(compare.(fk).est)
                pipeline.d_compare(struct('files', {compare.(fk).est}, 'idname', BE.file, 'f_dist', f_dist, 'name', ['est', rtag]));
            end
        end
        if ~isempty(file_rob) && ~isempty(file_pd)
            pipeline.d_summary(struct('estname', BE.file, 'file_rob', file_rob, 'file_pd', file_pd, 'f_dist', f_dist, 'tag', rtag, ...
                'idname', ['GFRF_iddata_', expname]));
        end
        if id_source == "new" && ~isempty(file_pd)   % dmhat at the test points: interpolation error, loss of performance
            pipeline.d_dmhat(struct('estname', BE.file, 'idname', ['GFRF_iddata_', expname], 'file_pd', file_pd, ...
                'f_dist', f_dist, 'test', "5.9kg_left_test2", 'tag', rtag));
        end
        if id_source == "new" && expcomp.run && f_dist == 40 && ~isempty(file_rob) && ~isempty(file_pd)
            pipeline.d_expcompare(struct('sweepfile', fullfile(expcomp.dir, expcomp.sweepfile), ...
                'sinefiles', struct('robust', fullfile(expcomp.dir, expcomp.sine_rob), 'est', fullfile(expcomp.dir, expcomp.sine_est)), ...
                'file_rob', file_rob, 'file_pd', file_pd, 'estname', BE.file, 'mass', expcomp.mass, ...
                'f_dist', f_dist, 'hp_fc', expcomp.hp_fc, 'name', sprintf('%gkg_test2', expcomp.mass)));
        end
        results.(fk) = struct('lft', B.file, 'lft_est', BE.file, 'robust', file_rob, 'est', file_pd, ...
            'T_robust', T_rob, 'T_est', T_est);
    end
end
