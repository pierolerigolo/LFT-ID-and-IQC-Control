%% build_model.m %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
addpath('C:\Projects\OSIP-VIB\Simulink\PRBS')
addpath('Controller_LTI\LFT_IQC\')
addpath('Controller_LTI\Screw_Torque_Uncertainty')

clearvars
close all
clc

%% System parameters
Switch_controller = 0;

% T_end   = 20;
Fs      = 1e3;     % Hz
Ts      = 1/Fs;    % s
V_sat   = 2/10; % V (factor of 10 for dSpace conversion)
 
V_sat_TMS = 5; % V (factor of 10 for dSpace conversion)
% Sensitivities Wilcoxon accelerometer
% SN #4546
S(1)            = 10.5;     % V/g
% SN #4786
S(2)            = 10.4;     % V/g
% SN #4787
S(3)            = 10.1;     % V/g
% Kistler 8786A5 204939
S_Kistler_39    = 1.002;    % V/g
% Kistler 8786A5 204940
S_Kistler_40    = 1.03;     % V/g

% Sensitivity Impulse Hammer 086E80
S_Hammer        = 0.02395;  % mV/N

% Sensitivity Force Sensor PCB208C01
S_Sensor    = 0.1134;

% Sensitivities Micromega accelerometer
% R(x) where x corresponds to MICROMEGA_ID
R(1)            = 0.898;     % V/g
R(2)            = 0.902;     % V/g
R(3)            = 0.901;     % V/g
R(4)            = 0.897;     % V/g
R(5)            = 0.901;     % V/g
R(6)            = 0.899;     % V/g

% Choose IMU type
TYPE = 'MF';

% Sensitivities ASC accelerometer
switch TYPE
    case 'MF'
        Sen_AX            = 0.5424;     % V/g
        Sen_AY            = 0.53845;    % V/g
        Sen_AZ            = 0.54161;    % V/g
    case 'LN'
        Sen_AX            = 2.0176;     % V/g
        Sen_AY            = 2.011;      % V/g
        Sen_AZ            = 2.0066;     % V/g
    otherwise
        error('Selected accelerometer type is not valid!')
end

% Sensitivity ASC gyroscope
switch TYPE
    case 'MF'
        Sen_GX          = 0.18811;      % V/rad/s
        Sen_GY          = 0.18991;      % mV/rad/s
        Sen_GZ          = 0.18764;      % mV/rad/s
    case 'LN'
        Sen_GX          = 0.75481;      % V/rad/s
        Sen_GY          = 0.75728;      % mV/rad/s
        Sen_GZ          = 0.74931;      % mV/rad/s
    otherwise
        error('Selected accelerometer type is not valid!')
end

% Generate PRBS excitation signal
amp     = 3;                        % V
N = 13;                             % Register length
Rep = 4;                            % Repetitions
P = 2^N-1;                          % Period
PRBS = genPRBS_freqDiv(N,Rep,Ts,1);   % Generate PRBS signal
%     signal = amp*[PRBS.u' PRBS.u' PRBS.u'];
time = 0:Ts:(PRBS.t(end)+20);
signal = amp*[zeros(1,10*Fs) PRBS.u' 10*zeros(1,10*Fs)];  % Add zeros in the beginning to account for DAQ time lag in ControlDesk
%     time = linspace(0, PRBS.t(end)+10, length(PRBS.t)+10*Fs); % Retrieve PRBS signal time and add time for zero signal in the beginning and end
ext_PRBS = timeseries(signal, time);
% ext_PRBS.signals.values = signal;
% ext_PRBS.time = [];
T_end = 20+PRBS.t(end);
% test signal
% [corr, lags] = xcorr(PRBS.u,PRBS.u);

% figure
% plot(time, signal)
% title('PRBS excitation signal')
%
%     figure
%     plot(lags, corr)
%     title('PRBS autocorrelation')

% FFT calculation
% [freq, Fz_fft] = FFT_Abs(signal, Fs);
% % FFT_db(Fz, Fs);
% figure
% plot(freq, Fz_fft)
% % title(['FFT of force, excitation frequency = ' filename(7:8) ' Hz'])
% xlim([1 500])
% xlabel('Frequency (Hz)')
% ylabel('Force (N)')

% Krob=ss(tf(0));   % robust controller: set below (Krob)
% Generate sinusoidal frequency sweep
f1 = 1;            % as in the Multivariable_Identification_OSIP_Vib build_model (no fade-in)
f2 = 500;
time = 0:Ts:f2/10;
f= f1+(f2-f1)/(2*time(end))*time;
signal = sin(2*pi*f.*time);
signal = amp*signal(:);

signal = [zeros(1,5*Fs) signal' zeros(1,5*Fs)];  % Add zeros in the beginning to account for DAQ time lag in ControlDesk
time = 0:Ts:f2/10+10;
%     
%     figure
%     plot(time, signal)
ext_SineSweep.signals.values = signal';
ext_SineSweep.time = [];
%     excitation = timeseries(signal,time);
% end

% Compensation filter
zeta = 0.1623;
omega_n = 24.44*2*pi;
zeta_c = 1.6;
omega_c = 15*2*pi;  % Alternatively 10, 15 Hz

Numerator = [1 2*zeta*omega_n omega_n^2];
Denominator = [1 2*zeta_c*omega_c omega_c^2];

C = tf(Numerator,Denominator);

Cz = c2d(C,Ts);
% Cz = tf2ss(Cz.Numerator{1}, Cz.Denominator{1});

options = bodeoptions;
options.FreqUnits = 'Hz';
% options.MagUnits = 'abs';
options.XLim = [1 500];
options.PhaseMatching = 'on';
options.PhaseMatchingFreq = 1;
% 
% figure
% bode(Cz, Gz, Cz*Gz, options)
% legend show
% title(['Compensation filter: zeta_c = ' num2str(zeta_critical) ', omega_c = ' num2str(omega_controller/2/pi) 'Hz'])

% Controller (feedback)
% addpath('Controller_LTI')
% load('K_mixsyn_CompFilt.mat')
% load('K_mixsyn_DistModel.mat')
% load('Kdd_G_10.mat')
% load('Kdd_FRF_3.mat')
% load('220816/Kdd_G_11.mat')
% load('Kdd_FRF_7.mat')
% load('Kdd_Gtesttt_mixsyn.mat')
% load('Kdd_G_order8_freq.mat')
% load('Kdd_G_freq.mat')
% load('Kdd_FRF_order8_freq.mat')
% load('DD_FRF_freq30_100_order5_unsure.mat');
% index_freq = 6;
% index_iter = 6;
% load('MM_Plate_Torque.mat')
% load('W2_Plate_Torque.mat')
% load('IQC_Payload_Torque_corrected.mat')
% load('230201_30dB.mat')
% load('Plate_Torque_2_comparison_6_7_8Nm.mat')
% load('Plate_Torque_2_comparison_6_7_8Nm_corrected.mat')
% load('Payload_Torque_comparison.mat')
% load('Plate_Torque_2_comparison_v2.mat')
% load('Plate_Torque_2_comparison_Vaibhav_final.mat')
% load('Plate_Torque_2_comparison_25dB.mat')
% load('K_IQC_LFR.mat')
% load('Controller_PlateTorque_30dB_v2.mat')
% load('K_IQC_LFR_RobustPerformance.mat')

% load('data.mat')
% K = K_hindi_nominal;
% K = K_hindi_robust;
% K = K_new_nominal;
% K = K_new_robust;

% K = Kdd{6};
% K = K_MM{3};
% K = K_W2{11};
% K = K_IQC{8};
% K_working = Kdd_freq{index_freq,index_iter};
% K = Kdd.*[1 0 0; 0 0 0; 0 0 0];
% K = K_IQC_V;
% K = K_IQC_V_disk;
% K = K_IQC_V;
% K = Kc;
% K = K_IQC_LFR;
% K = K_proposed;

% figure
% bodemag(K_working,options)
% title('Working controller')
% K = Kdd(1,1);
% K = [K 0 0; 0 0 0; 0 0 0];
% K = ss(1*K);

% load(fullfile('controller_data/','controller_sus_7nm_order10_72hz_-8db_nomperfrobperf_works_stbg0.5.mat'))
% K_old=K_itr{18};
% w1_old=W1_frd;
% load(fullfile('controller_data/','controller_sus_7nm_order10_72hz_-1db_nomperfrobperf.mat'))
% K_robperf=K_itr{20};
% w1_robperf=W1_frd;
% load(fullfile('controller_data/','controller_sus_7nm_order10_72hz_-2db_nomperf.mat'))
% K_nomperf=K_itr{15};
% w1_nomperf=W1_frd;
% 
% K=K_robperf;
% 
% W1_frd_current=w1_robperf;


% load(fullfile('controller_data/','controller_sus_7nm_order18_81hz_-26db_nomperfrobperf_eta2.515400e-01.mat'))
% K=K_itr{10}; %marche mais pas a vide (FRFmean /1.5 dans lidentificaiton)
% 
% load(fullfile('controller_data/','controller_ellips_sus_7nm_order21_81hz_-26db_nomperf.mat'))
% K=K_itr{end};% %marche mais perf nul

% load(fullfile('controller_data/','controller_sus_7nm_order16_81hz_-26db_nomperfrobperf_eta3.018480e-01.mat'))
% K=K_itr{5}; % itr 8 marche à vide mais pas avec 5kg itr5 marche pour les 2 extreme


% eta*1 but no tweaking on the frf mean
% 
% load(fullfile('controller_data/','controller_sus_7nm_order16_81hz_-26db_nomperfrobperf_eta2.515400e-01.mat'))
% K=K_itr{24}; marche et a besoin des rondelle ppur le disque

% load(fullfile('controller_data/','controller_2907_7nm_order18_82hz_-30db_nomperfrobperf_eta3.446890e-01.mat'))
% K=K_itr{11}; %nom perf works and has the best inf norm

% iqc opti qui marche en partant de lancien nom perf qui marchait 
% load(fullfile('controller_data/','controller_sus_7nm_order18_82hz_-30db_nperfhinfnperfoptiIQC_eta5.106693e-01.mat'))
% K=K_itr{20}; %20 focntio yay eta = 0.495194

% load(fullfile('controller_data/','controller_sus_7nm_order18_82hz_-34db_nperfhinfnperfoptiIQC_eta9.139390e-01.mat'))
% K=K_stage{3}; % eta initial de dm_max
% K=K_itr{26}; %work till end at 3.8kg work till 26 with 0kg

% load(fullfile('controller_data/','controller_sus_7nm_order18_82hz_-40db_nperfhinfnperfoptiIQC_eta6.511209e-01.mat'))
% K=K_itr{end}; %works with 3.8kg a gauche


% load(fullfile('controller_data/','controller_sus_7nm_order18_82hz_-25db_nperfhinfnperfoptiIQC_eta4.681766e-01.mat'))
% K=K_itr{end} work till end with 0kg but less perf thatn the -34 at itr 26

% load(fullfile("controller_data/",'controller_sus_7nm_order18_82hz_-30db_nperfhinfnperfoptiIQC_eta3.118336e-01.mat'))
% K=K_itr{11}; % de lamerde marche pas l'eta est jamais assez grand

% load(fullfile('controller_data/','controller_sus_7nm_order18_82hz_-32db_nperfhinfnperfoptiIQC_eta4.441903e-01.mat'))
% % K=K_stage{3};
% K=K_itr{22}; % denouveau full pas stable mme avec eta plus grand

% load(fullfile('controller_data/','controller_sus_7nm_order20_82hz_-32db_nperfhinf_eta7.568131e-01.mat'))
% K=K_stage{3}; %eta 0.2, stable avec masse de 2kg instable a vide donc ce quon attend 
% K=K_itr{18}; % denouvveau stable juste a cet iter a vide mais le eta est
% vraiment plus grand et genre a17 ca marche pas a 19 ca marche plus

% load(fullfile('controller_data/','controller_sus_7nm_order18_61hz_-34db_nperfhinfnperfoptiIQC_eta4.931591e-01.mat'))
% K=K_itr{end}; %59.94 hz jcrois la 2e decimal pas sur

%49.76hz
% load(fullfile('controller_data/','controller_sus_7nm_order18_50hz_-33db_nperfhinfnperfoptiIQC_eta5.851874e-01.mat'))
% K=K_itr{12}; %marche po

% load(fullfile('controller_data/','controller_sus_7nm_order18_50hz_-29db_nperfhinfnperfoptiIQC_eta5.421448e-01.mat'))
% K=K_itr{10}; %marche pour itr=10 % ORX WAS HERE ? 

% load(fullfile('controller_data','controller_ellips_sus_7nm_order20_82hz_-30db_nomperf.mat'))
% K=K_itr{5};

% load(fullfile('controller_data','controller_ellips_sus_7nm_order16_82hz_-30db_nomperf.mat'))
% K=K_itr{7};

% load(fullfile('LFT-ID-and-IQC-Control/','Data/','controller/','LFT_GFRF_param_n7_2907_controller_order18_82hz_-34db_nperfhinfnperfoptiIQC_lasthinfstabitrInf_eta1.02_multi_freq.mat'),'K_itr','W1_frd')
% K=K_itr{3};

fdname=fullfile('LFT-ID-and-IQC-Control/','Data/','controller/');
% load(fullfile(fdname,'LFT_GFRF_param_n7_1028_controller_order16_82hz_-34db_nperfhinfnperfoptiIQC_lasthinfstabitrInf_eta0.77_multi_freq.mat'),'K_itr','K_stage')
% K=K_itr{5};

% load(fullfile(fdname,'LFT_GFRF_param_n7_1028_controller_order18_82hz_-34db_nperfhinfnperfoptiIQC_lasthinfstabitr10_dminit0.41_etaf0.62_multi_freq.mat'),'K_itr','K_stage')
% K=K_itr{3};

% opensave=load(fullfile(fdname,'LFT_GFRF_GdmGLTIW2opt_1028_etfe_controller_order18_80hz_-34db_nperfoptiIQC_notconv_etai0.36_etaf0.82_multi_freq.mat'));
% K=opensave.K_stage{2};
% % K=opensave.K_stage{2};
% opensave=load(fullfile(fdname,'ELLI_1028_etfe_controller_order18_80hz_-34db_nperfhinf.mat'));
% K=opensave.K_itr{21};
% % K=opensave.K_stage{2};

% previous (gain-corrected id, 80 Hz):
% fn='LFT_GFRF_GdmGLTIW2opt_1110_etfe_80hz_fmin10_hyb_controller_order18_80hz_-34db_nperfoptiIQC_notconv_etai0.35_etaf0.36_multi_freq'
% modelsave=load('../../data/LFT_GFRF_GdmGLTIW2opt_1110gc_etfe_80hz_fmin10_hyb.mat');

%% Controllers of the new-Simulink id newsim38l (0 / 2.1 / 3.8 left / 7.6 kg, 40 Hz)
% Krob    : robust controller (W2 only), u_K = Krob*(Reference_x - Payload acc1), NO mass compensation
% Kparvar: EST (parameter-dependent) controller, u = (1 + dmhat*G_nom)*u_K, u_K = Kparvar*e
% x_command = (1/10)*u: the loops are S = 1/(1 + Krob*G) and S = 1/(1 + Kparvar*G*(1 + dmhat*G_nom)),
% G = 0.1*(x_command -> Payload_acc1), the convention of the identification and of the synthesis.
% The new id has the opposite sign of the gain-corrected one (sensor): do NOT use the
% gain-corrected controllers or their G_nom on the current setup without flipping their sign.
repo    = fullfile(fileparts(mfilename('fullpath')), '..', '..');   % LFT-ID-and-IQC-Control
datadir = fullfile(repo, 'Data');
% Run from a copy outside the repo (short build path, e.g. C:\Projects\OSIP-VIB\Simulink\Pierre_Controller_LPV):
% look for the clone next to it or in the Pierre_Controller_LTI folder.
cand = {datadir, fullfile('LFT-ID-and-IQC-Control', 'Data'), ...
        fullfile('..', 'LFT-ID-and-IQC-Control', 'Data'), ...
        fullfile('..', 'Pierre_Controller_LTI', 'LFT-ID-and-IQC-Control', 'Data')};
datadir = cand{find(cellfun(@(d) exist(d, 'dir') == 7, cand), 1)};
fprintf('Data folder: %s\n', datadir);
iddir   = datadir;
expname = 'newsim38l_etfe_nat';
lftname = 'LFT_GFRF_GdmGLTIW2opt_newsim38l_etfe_nat_40hz_fmin18_hyb_d40';   % b_lftID (G_dm, G_nom)
estname = [lftname, '_estfix0'];                                            % b_lftEst (dm_i)
fn_ro   = [lftname, '_controller_order16_40hz_-44db_nperfoptiIQC_notconv_etai1.00_etaf1.20_multi_freq'];
fn_pv   = ['EST_', estname, '_controller_order16_40hz_-50db_nperfoptiIQC_notconv_etai0.05_etaf0.41_multi_freq'];
% Experiments: name the folder after the controllers on the board, e.g.
% Data/Experiments/<date>_test<n>_<expname>_Krob-o16-44dB_Kparvar-o16-50dB-eta0.05_hp1Hz
% previous (test 1, 16.12.2026): Krob order 18 -40 dB (etaf1.02), Kparvar order 16 -54 dB eta0 0.10 (etaf0.48)
% previous EST controller on the setup (morning id, Data/old_sswp10hz):
% EST_LFT_GFRF_GdmGLTIW2opt_newsim_etfe_nat_40hz_fmin10_hyb_d40_estfix0_controller_order16_40hz_-50db_nperfoptiIQC_notconv_etai0.10_etaf0.27_multi_freq
f_design = 40;          % Hz, disturbance frequency of the controllers (TMS_freq1 below)

rosave = load(fullfile(iddir, 'controller', [fn_ro, '.mat']));
pvsave = load(fullfile(iddir, 'controller', [fn_pv, '.mat']));
% robust : order 16, W1 -44 dB, eta 1.20: worst |S(40 Hz)| -29.2 dB, min|1+L| 0.42
% EST    : order 16, W1 -50 dB, eta0 0.05, eta 0.41: worst |S(40 Hz)| -48.1 dB, min|1+L| 0.40
% test points (not in the id), on the measured FRFs (d_sweep): 3.8 kg right: robust |1+L| 0.30,
% EST 0.47; 5.9 kg left less tight: robust 0.50, EST 0.23; 5.9 kg left (tight screws): both UNSTABLE
Kname = ["Krob", "Kparvar"];   Klist = {rosave.K_final, pvsave.K_final};
Kttl  = ["robust (order " + rosave.orderK + ", eta " + compose("%.2f", rosave.eta) + ")", ...
         "EST (order " + pvsave.orderK + ", eta " + compose("%.2f", pvsave.eta) + ")"];
% High-pass in front of the controllers (implementation, not in the synthesis): the plant has no
% DC gain (accelerometer), so a slow controller mode (Kparvar: almost an integrator) integrates the
% sensor offset and pins the PMA at V_sat (test 16.12, 3.8 kg). hp_fc = 0: off. ~1 Hz: +1.4 deg
% of phase at 40 Hz, +3 deg at 18 Hz, gain unchanged; the |S| checks below include it
hp_fc = 1;              % Hz (0 = off), first-order high-pass s/(s + 2*pi*hp_fc)
hp_on = [true true];    % applied to [Krob, Kparvar]
if hp_fc > 0
    HP = c2d(tf([1 0], [1 2*pi*hp_fc]), Ts, 'tustin');
    for c = find(hp_on), Klist{c} = Klist{c}*HP; end
end
for c = 1:2   % slow modes (|z| close to 1 at low frequency) and DC gain
    pc = pole(Klist{c});   slow = pc(abs(pc) > 0.999 & abs(angle(pc))/(2*pi*Ts) < 5);
    fprintf('%s: DC gain %.3g, slow poles (|z| > 0.999, < 5 Hz): %s\n', Kname(c), ...
        abs(dcgain(Klist{c})), mat2str(slow.', 7));
end
for c = 1:2
    if Klist{c}.Ts ~= Ts, error('build_model: %s has Ts = %g, the model runs at %g', Kname(c), Klist{c}.Ts, Ts); end
    if isstable(Klist{c}), st = 'OL stable'; else, st = 'OL UNSTABLE'; end
    fprintf('%s: %s, %s\n', Kname(c), Kttl(c), st);
end

% Nominal second order model (block "Nominal 2nd Order Model", EST path only)
modelsave = load(fullfile(iddir, [lftname, '.mat']), 'Gdmnom');
[Gnomnum, Gnomden] = tfdata(modelsave.Gdmnom, 'v');

% Mass estimate (block "dmhat", EST path only), in the mass-offset units of the LFT: from the
% identified operating points, linear in the added mass. Allowed |dm - dmhat| <= eta*dm_bound
mass_kg  = 7.6;           % added mass on the platform (kg) -> dmhat
estsave  = load(fullfile(iddir, [estname, '.mat']), 'dm_i', 'realmass', 'dm_bound', 'GFRF', 'GFRF_raw');
dmhat    = interp1(estsave.realmass, estsave.dm_i, mass_kg, 'linear', 'extrap');
kg_per_dm = (max(estsave.realmass) - min(estsave.realmass))/(max(estsave.dm_i) - min(estsave.dm_i));
fprintf('dmhat = %.4f for %.2f kg (mass-estimate error allowed: +/- %.2f kg, eta %.2f)\n', ...
    dmhat, mass_kg, pvsave.eta*estsave.dm_bound*kg_per_dm, pvsave.eta);
disp(table(estsave.realmass(:), estsave.dm_i(:), 'VariableNames', {'mass_kg', 'dmhat'}))

figure
pzplot(Klist{:}); legend(Kttl)
figure
bode(Klist{:}, options); legend(Kttl)

% checking S at f_design on the measured FRFs of the id (robust: raw, EST: compensated with
% each operating point's dmhat, as in the synthesis) and on the test points kept out of the id
% (EST: dmhat of their mass). W1-weighted norm on the synthesis grid
w_d  = 2*pi*f_design;
Gn_d = squeeze(freqresp(modelsave.Gdmnom, w_d));
idsave = load(fullfile(iddir, ['GFRF_iddata_', expname, '.mat']), 'GFRF_test', 'realmass_test', 'label_test');
GFRFc  = {estsave.GFRF_raw, estsave.GFRF};   comp = [false true];
Wsave  = {rosave.W1_frd, pvsave.W1_frd};
for c = 1:2
    Kd = squeeze(freqresp(Klist{c}, w_d));
    fprintf('-- %s\n', Kttl(c));
    for i = 1:size(GFRFc{c}, 2)
        Gi = squeeze(interp(GFRFc{c}(i), w_d).ResponseData);
        fprintf('   |S(%g Hz)| %5.2f kg: %6.1f dB\n', f_design, estsave.realmass(i), mag2db(abs(1/(1 + Kd*Gi))));
    end
    for j = 1:numel(idsave.realmass_test)
        dm_j = comp(c)*interp1(estsave.realmass, estsave.dm_i, idsave.realmass_test(j), 'linear', 'extrap');
        Gj   = squeeze(interp(idsave.GFRF_test(j), w_d).ResponseData)*(1 + dm_j*Gn_d);
        fprintf('   |S(%g Hz)| test %s: %6.1f dB\n', f_design, idsave.label_test(j), mag2db(abs(1/(1 + Kd*Gj))));
    end
    W_g = Wsave{c}.Frequency;      % W1 grid, within the measured range
    W_g = W_g(W_g >= min(GFRFc{c}.Frequency) & W_g <= max(GFRFc{c}.Frequency));
    G_g = squeeze(interp(GFRFc{c}, W_g).ResponseData).';               % N x nOP
    fprintf('   ||W1 S||inf (worst operating point) = %.3g\n', max(abs(squeeze(interp(Wsave{c}, W_g).ResponseData)) ./ ...
        min(abs(1 + squeeze(freqresp(Klist{c}, W_g)).*G_g), [], 2)));
end

% 3 x 3 controllers of the model (x axis only)
Krob    = Klist{1};   Krob(2,2)    = c2d(tf(0), Ts);   Krob(3,3)    = c2d(tf(0), Ts);
Kparvar = Klist{2};   Kparvar(2,2) = c2d(tf(0), Ts);   Kparvar(3,3) = c2d(tf(0), Ts);

% % figure;hold on;bode(inv(W1_frd_current),options)
% for i =1:length(GFRF_dm)
%     GFRF = GFRF_dm{i}.FRF;
%     S = feedback(1, GFRF * K(1,1));
%     bode(S,options)
% end
% figure;hold on;
% for i =1:length(GFRF_dm)
%     GFRF = GFRF_dm{i}.FRF;
%     T = feedback(GFRF * K(1,1), 1);
%     bode(T,options)
% end    


%%
% Proportional gains for x,y,z-axes
Px = 1;
Py = 1;
Pz = 1;

% Butterworth lowpass filter desing for SDFT signal preconditioning
n = 6;
Wn = 200*Ts;
[A,B,C,D] = butter(n,Wn,'low');

BUTTER = ss(A,B,C,D,Ts);

% options = bodeoptions;
% options.FreqUnits = 'Hz';
% options.Xlim = [1 1000];
% figure
% bodemag(BUTTER,options)

% Parameter variables for commands in dSpace
TMS_amp=2;
% freq = 30:10:100;
% TMS_freq1=freq(index_freq);
TMS_freq1=f_design;   % disturbance at the controller's frequency (was 80)
TMS_freq2=0;
TMS_freq3=0;
Sweep_amp = 0.5;

currentswitch=2;

Switch_excit=4;


%% Check: controller variables used by the model's state-space blocks
mdl = 'Pierre_Controller_robustlti_paramvar';
load_system(mdl);
ssb = find_system(mdl, 'LookUnderMasks', 'all', 'FollowLinks', 'on', 'RegExp', 'on', 'BlockType', 'StateSpace|DiscreteStateSpace');
for b = 1:numel(ssb)
    Apar = get_param(ssb{b}, 'A');   vname = regexp(Apar, '^\s*(\w+)\.A\s*$', 'tokens', 'once');
    fprintf('state-space block %s: A = %s\n', ssb{b}, Apar);
    if ~isempty(vname) && (~exist(vname{1}, 'var') || ismember(vname{1}, {'K'}))
        error('build_model: %s uses %s, not one of the controllers set here (Krob, Kparvar)', ssb{b}, vname{1});
    end
end

%% Build 
rti_build2('Pierre_Controller_robustlti_paramvar')

