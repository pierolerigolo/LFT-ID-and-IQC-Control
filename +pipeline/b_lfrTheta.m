function out = b_lfrTheta(P)
%B_LFRTHETA  Step b: LFR G^theta seen by the parameter-dependent controller (paper Sec. 3.4, eq. (12)-(14))
%
%   out = pipeline.b_lfrTheta(P)
%
%   The parameter-dependent controller is K^theta(dtheta_hat) = P22 P^(dtheta_hat)^-1 K (eq. (12)),
%   i.e. u = C u_K with the compensation C = 1 + a P22 dtheta_hat, a = theta_r (eq. (20)).
%   With the LFR of b_lfrID, the plant seen by K is an LFR in the estimation error
%   eps = dtheta - dtheta_hat, Delta = diag(eps, Delta2) (eq. (14)). The real block is declared in
%   theta units (theta_r*eps in [-theta_r, theta_r]), so that eta in step c bounds
%   |theta - theta_hat| <= eta*theta_r. The synthesis uses dtheta_hat = 0 (dtheta_hat_design).
%   The measured FRFs are compensated with each operating point's own estimate dtheta_hat_i
%   = dtheta_i: GiCi = Gi (1 + a P22 dtheta_hat_i) (the loop of Fig. 7).
%
%   P.lfr      Data/<lfr>.mat from b_lfrID
%   P.redo     false: nothing is done when the output file exists
%
%   out.file   <lfr>_theta  (Data/, no .mat)
%   Saved: G (LFR G^theta, eq. (14)), G_unc, Delta, theta_r, a, dtheta_i (normalised: theta_i =
%          theta_bar + theta_r*dtheta_i), dtheta_hat_design, Gi (measured FRFs), GiCi (compensated),
%          m_a, theta_bar, theta_i, W2_frd, Ri, Rbar, P22 (tf), P22_frd, lfr_id

lfr = P.lfr;

%% Design parameters
dtheta_hat_design = 0;     % dtheta_hat of the synthesis (eq. (14) with dtheta_hat = 0 reduces to (11))

if dtheta_hat_design == 0, out.file = [lfr, '_theta'];
else,                      out.file = sprintf('%s_theta%g', lfr, dtheta_hat_design); end
outfile  = fullfile('Data', [out.file, '.mat']);
% P.use_existing = true: an existing file is used whatever the file dates (after a git pull
% the dates are those of the checkout)
if ~P.redo && ((isfield(P, 'use_existing') && P.use_existing && exist(outfile, 'file')) || utils.isuptodate(outfile, fullfile('Data', [lfr, '.mat'])))
    fprintf('b_lfrTheta: %s up to date, skipped\n', outfile);   return
end

%% Load the LFR of b_lfrID
L = load(fullfile('Data', [lfr, '.mat']));
w_s = L.G.Frequency;   Ts = L.G.Ts;   theta_r = L.theta_r;
a   = theta_r;                                           % eq. (20): P^-1 = P22^-1 + a dtheta
R_unc = lft(ultidyn('Delta2', 1), [frd(zeros(1, 1, numel(w_s)), w_s, Ts), L.W2_frd;
                                   L.Rbar,                              L.Rbar]);   % eq. (10)
P22 = L.P22;
P22_frd = frd(P22, w_s);   P22_frd.Ts = Ts;

%% Normalised parameter of each operating point: dtheta_i = (1/P^d(theta_i) - 1/P22)/a
nOP = size(L.Gi, 2);
dtheta_i = zeros(1, nOP);
for i = 1:nOP
    Pd_ii       = squeeze(interp(L.Gi(i), w_s).ResponseData)./squeeze(L.Ri(i).ResponseData);
    dtheta_i(i) = median(real(1./Pd_ii - 1./squeeze(P22_frd.ResponseData)))/a;
end
fprintf('theta_r = %.4g, dtheta_i = %s\n', theta_r, mat2str(dtheta_i, 3));

%% LFR G^theta in the estimation error eps (eq. (14); same realisation order as b_lfrID)
epsu  = ureal('eps', 0, 'PlusMinus', theta_r);               % theta_r*eps
Phat  = P22_frd/(1 + a*dtheta_hat_design*P22_frd);           % P^(dtheta_hat)
Gcomp = lft(epsu, [-Phat, Phat; -P22_frd, P22_frd]);         % P11 = -a P^, P12 = P^, P21 = -a P22
G_unc = Gcomp*R_unc;
[G, Delta, BlkStruct] = lftdata(G_unc);
fprintf('lftdata blocks: %s\n', strjoin(string({BlkStruct.Name}) + "(" + string([BlkStruct.Occurrences]) + ")", ', '));

%% Compensated measured FRFs G_i C_i, C_i = 1 + a P22 dtheta_hat_i (each with its own estimate)
Gi   = L.Gi;
GiCi = Gi;
P22_F = squeeze(freqresp(P22, Gi.Frequency));               % P22 exactly on the FRF grid
if any(~isfinite(P22_F))
    error('P22 is not finite on %d FRF frequencies', nnz(~isfinite(P22_F)));
end
for i = 1:nOP
    GiCi.ResponseData(1, i, :) = squeeze(Gi.ResponseData(1, i, :)).*(1 + a*dtheta_i(i)*P22_F);
end

figure; hold on
for i = 1:nOP
    utils.magplot(Gi(i), 'Color', [0.7 0.7 0.7], 'HandleVisibility', 'off');
    utils.magplot(GiCi(i), 'DisplayName', sprintf('G_%d C_%d', i, i));
end
utils.magplot(G_unc.NominalValue, 'Color', 'k', 'LineWidth', 2, 'DisplayName', 'P22 Rbar');
title('Measured FRFs G_i (grey) and compensated G_i C_i')

%% Save
m_a = L.m_a;   theta_bar = L.theta_bar;   theta_i = L.theta_i;   W2_frd = L.W2_frd;   Ri = L.Ri;   Rbar = L.Rbar; %#ok<NASGU>
lfr_id = char(datetime('now', 'Format', 'yyyyMMdd''T''HHmmss.SSS'));   % id of this LFR, stored in its controllers
save(outfile, 'G_unc', 'G', 'Delta', 'theta_r', 'a', 'dtheta_hat_design', 'dtheta_i', 'GiCi', 'Gi', 'm_a', ...
    'theta_bar', 'theta_i', 'W2_frd', 'Ri', 'Rbar', 'P22', 'P22_frd', 'lfr_id')
fprintf('b_lfrTheta: saved %s\n', outfile);
end
