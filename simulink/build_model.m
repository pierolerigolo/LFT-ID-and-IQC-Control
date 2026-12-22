%% build_model  -  dSPACE model of the experiments (identification sweeps and both controllers)
%
%   Sets the workspace variables of Pierre_Controller_robustlti_paramvar.slx and builds it for the
%   dSPACE board (rti_build2). The same model was used for the identification sweeps
%   (Data/raw/identification) and for the closed-loop tests (Data/raw/experiments).
%   Controllers: Krob (robust) and Kparvar (parameter-dependent, with the compensation
%   u = (1 + dmhat*G_nom)*u_K), each behind a 1 Hz high-pass; selected in ControlDesk.
%   Excitation used in the paper (set in ControlDesk): identification sweep Sweep_amp 0.5
%   (1 -> 500 Hz linear, 50 s), 40 Hz disturbance TMS_amp 0.5, closed-loop sweeps Sweep_amp 0.1.
%   genPRBS_freqDiv (PRBS signal, not used in the paper) comes from the lab's PRBS toolbox.
addpath('C:\Projects\OSIP-VIB\Simulink\PRBS')   % genPRBS_freqDiv (lab toolbox, not in this repository)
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
time = 0:Ts:(PRBS.t(end)+20);
signal = amp*[zeros(1,10*Fs) PRBS.u' 10*zeros(1,10*Fs)];  % Add zeros in the beginning to account for DAQ time lag in ControlDesk
ext_PRBS = timeseries(signal, time);
T_end = 20+PRBS.t(end);

% Generate sinusoidal frequency sweep
f1 = 1;            % as in the Multivariable_Identification_OSIP_Vib build_model (no fade-in)
f2 = 500;
time = 0:Ts:f2/10;
f= f1+(f2-f1)/(2*time(end))*time;
signal = sin(2*pi*f.*time);
signal = amp*signal(:);

signal = [zeros(1,5*Fs) signal' zeros(1,5*Fs)];  % Add zeros in the beginning to account for DAQ time lag in ControlDesk
time = 0:Ts:f2/10+10;
ext_SineSweep.signals.values = signal';
ext_SineSweep.time = [];

% Compensation filter
zeta = 0.1623;
omega_n = 24.44*2*pi;
zeta_c = 1.6;
omega_c = 15*2*pi;  % Alternatively 10, 15 Hz

Numerator = [1 2*zeta*omega_n omega_n^2];
Denominator = [1 2*zeta_c*omega_c omega_c^2];

C = tf(Numerator,Denominator);

Cz = c2d(C,Ts);

options = bodeoptions;
options.FreqUnits = 'Hz';
options.XLim = [1 500];
options.PhaseMatching = 'on';
options.PhaseMatchingFreq = 1;

%% Controllers of the paper (identification newsim38l: 0 / 2.1 / 3.8 / 7.6 kg, 40 Hz)
% Krob   : robust controller, u_K = Krob*(Reference_x - Payload_acc1), no mass compensation
% Kparvar: parameter-dependent controller, u = (1 + dmhat*G_nom)*u_K, u_K = Kparvar*e
% x_command = (1/10)*u: the loops are S = 1/(1 + Krob*G) and S = 1/(1 + Kparvar*G*(1 + dmhat*G_nom)),
% G = 0.1*(x_command -> Payload_acc1), the convention of the identification and of the synthesis.
% datadir: Data/paper (the files of the paper) or Data (your own run of main.m)
repo    = fullfile(fileparts(mfilename('fullpath')), '..');
datadir = fullfile(repo, 'Data', 'paper');
fprintf('Data folder: %s\n', datadir);
iddir   = datadir;
expname = 'newsim38l_etfe_nat';
lftname = 'LFT_GFRF_GdmGLTIW2opt_newsim38l_etfe_nat_40hz_fmin18_hyb_d40';   % b_lftID (G_dm, G_nom)
estname = [lftname, '_estfix0'];                                            % b_lftEst (dm_i)
fn_ro   = [lftname, '_controller_order16_40hz_-44db_nperfoptiIQC_notconv_etai1.00_etaf1.20_multi_freq'];
fn_pv   = ['EST_', estname, '_controller_order16_40hz_-50db_nperfoptiIQC_notconv_etai0.05_etaf0.41_multi_freq'];
f_design = 40;          % Hz, disturbance frequency of the controllers (TMS_freq1 below)

rosave = load(fullfile(iddir, 'controller', [fn_ro, '.mat']));
pvsave = load(fullfile(iddir, 'controller', [fn_pv, '.mat']));
% robust : order 16, W1 -44 dB, eta 1.20: worst |S(40 Hz)| -29.2 dB, min|1+L| 0.42
% EST    : order 16, W1 -50 dB, eta0 0.05, eta 0.41: worst |S(40 Hz)| -48.1 dB, min|1+L| 0.40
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

% Parameter variables for commands in dSpace
TMS_amp=2;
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
