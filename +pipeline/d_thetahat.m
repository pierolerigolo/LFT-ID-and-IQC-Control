function T = d_thetahat(P)
%D_THETAHAT  Choice of dtheta_hat at a point outside the identification (paper Sec. 5.2, "Choice of
%            dtheta_hat at 5.9 kg"): interpolation error and loss of performance
%
%   T = pipeline.d_thetahat(P)
%
%   On the board the parameter-dependent controller uses u = C u_K, C = 1 + a P22 dtheta_hat, with
%   dtheta_hat = dtheta_i at an identified mass, and dtheta_i interpolated linearly in the mass
%   elsewhere (5.9 kg). This step checks that choice on the measured FRFs:
%     1. fitted dtheta_hat of each FRF: the value for which G C is closest to the nominal plant
%        G0 = P22 Rbar over Omega_b (least squares on the relative error, on a fine grid). On the
%        identified points it is compared with dtheta_i (check of the method)
%     2. interpolation error dtheta_hat_interp - dtheta_hat_fit at the test points, in units of
%        theta_r (same as the certified eta: |theta - theta_hat| <= eta theta_r) and in kg (local
%        slope of dtheta_i vs mass)
%     3. performance: |S(f_dist)| and min |1+L| (measured FRF grid) of the parameter-dependent
%        controller with the interpolated, the fitted and the nearest identified dtheta_hat;
%        |S(f_dist)| vs dtheta_hat in a figure
%   No high-pass (as d_summary).
%
%   P.lfr_theta  LFR G^theta (Data/<lfr_theta>.mat, b_lfrTheta: Gi, m_a, dtheta_i, a, P22, Rbar)
%   P.frf        a_frfID file with the test points (Data/<frf>.mat: Gi_test, m_a_test, label_test)
%   P.file_Kpdep parameter-dependent controller (Data/controller/<file_Kpdep>.mat)
%   P.f_dist     attenuation frequency (Hz)
%   P.test       test points to check (labels), default all of the file
%   P.band       Omega_b (Hz), default [25 75] (fb_min, fb_max of b_lfrID)
%   P.tag        suffix of the outputs ('' default)
%   P.data_dir   folder of the LFRs, FRFs and controller/ (default 'Data'; 'Data/paper': files of the paper)
%   Outputs: results/thetahat_<f_dist>hz<tag>.txt, plots/thetahat_<f_dist>hz<tag>.pdf; T (one row per FRF)

if ~isfield(P, 'band'), P.band = [25 75]; end
if ~isfield(P, 'tag'),  P.tag  = '';      end
if ~isfield(P, 'data_dir'), P.data_dir = 'Data'; end
omega_d = 2*pi*P.f_dist;

E    = load(fullfile(P.data_dir, [P.lfr_theta, '.mat']), 'Gi', 'm_a', 'dtheta_i', 'a', 'P22', 'Rbar');
I    = load(fullfile(P.data_dir, [P.frf, '.mat']), 'Gi_test', 'm_a_test', 'label_test');
PDEP = load(fullfile(P.data_dir, 'controller', [P.file_Kpdep, '.mat']), 'K', 'eta');
if ~isfield(P, 'test'), P.test = string(I.label_test); end
jT = find(ismember(string(I.label_test), P.test));
a  = E.a;

% FRFs: identified points, then the test points
nOP  = numel(E.m_a);
G    = [arrayfun(@(i) E.Gi(1, i), 1:nOP, 'UniformOutput', false), ...
        arrayfun(@(j) I.Gi_test(1, j), jT(:).', 'UniformOutput', false)];
lab  = [compose("%g kg", E.m_a(:).'), reshape(string(I.label_test(jT)), 1, [])];
mass = [E.m_a(:).', reshape(I.m_a_test(jT), 1, [])];
isid = [true(1, nOP), false(1, numel(jT))];
dth_identified = [E.dtheta_i(:).', nan(1, numel(jT))];

% 1. fitted dtheta_hat: G C closest to G0 = P22 Rbar over Omega_b (synthesis grid)
wb   = E.Rbar.Frequency;   wb = wb(wb >= 2*pi*P.band(1) & wb <= 2*pi*P.band(2));
P22b = squeeze(freqresp(E.P22, wb));
G0b  = squeeze(interp(E.Rbar, wb).ResponseData).*P22b;
dthg = linspace(-2.5, 2.5, 5001);                       % dtheta_hat grid (0.001)
n = numel(G);   dth_fit = nan(1, n);   fitres = nan(1, n);
for q = 1:n
    Gq = squeeze(interp(G{q}, wb).ResponseData);
    J  = sum(abs((Gq.*(1 + a*dthg.*P22b))./G0b - 1).^2, 1);   % relative error, every dtheta_hat at once
    [Jmin, k] = min(J);   dth_fit(q) = dthg(k);
    fitres(q) = sqrt(Jmin/numel(wb));                   % rms relative error at the fitted value
end

% 2. interpolated dtheta_hat (as on the board) and its error
dth_interp = interp1(E.m_a(:), E.dtheta_i(:), mass, 'linear', 'extrap');
err        = dth_interp - dth_fit;                      % in units of theta_r (as eta)
slope      = gradient(E.dtheta_i(:).')./gradient(E.m_a(:).');   % dtheta per kg at the identified points
err_kg     = err./interp1(E.m_a(:), slope(:), mass, 'linear', 'extrap');
[~, inear] = min(abs(E.m_a(:) - mass), [], 1);
dth_near   = E.dtheta_i(inear);   dth_near = dth_near(:).';

% 3. performance with each dtheta_hat: |S(f_dist)| and min |1+L| on the measured FRF grid
K    = PDEP.K;
Kd   = squeeze(freqresp(K, omega_d));
C    = @(dth, w) 1 + a*dth*squeeze(freqresp(E.P22, w));   % compensation C = 1 + a P22 dtheta_hat
Sd   = @(Gq, dth) abs(1/(1 + Kd*squeeze(interp(Gq, omega_d).ResponseData)*C(dth, omega_d)));
m1pL = @(Gq, dth) min(abs(1 + squeeze(freqresp(K, Gq.Frequency)).*squeeze(Gq.ResponseData).*C(dth, Gq.Frequency)));
S_interp = nan(1, n);   S_fit = S_interp;   S_near = S_interp;   M_interp = S_interp;   M_fit = S_interp;
for q = 1:n
    S_interp(q) = mag2db(Sd(G{q}, dth_interp(q)));   M_interp(q) = m1pL(G{q}, dth_interp(q));
    S_fit(q)    = mag2db(Sd(G{q}, dth_fit(q)));      M_fit(q)    = m1pL(G{q}, dth_fit(q));
    S_near(q)   = mag2db(Sd(G{q}, dth_near(q)));
end

T = table(lab(:), mass(:), isid(:), dth_identified(:), dth_fit(:), fitres(:), dth_interp(:), err(:), ...
    err_kg(:), S_interp(:), S_fit(:), S_near(:), M_interp(:), M_fit(:), ...
    'VariableNames', {'point', 'm_a_kg', 'identified', 'dtheta_i', 'dtheta_hat_fit', 'fit_rms_rel', ...
    'dtheta_hat_interp', 'err_theta_r', 'err_kg', 'S_interp_dB', 'S_fit_dB', 'S_nearest_dB', ...
    'min1pL_interp', 'min1pL_fit'});

% text summary
if ~exist('results', 'dir'), mkdir('results'); end
fid = fopen(fullfile('results', sprintf('thetahat_%dhz%s.txt', P.f_dist, P.tag)), 'w');
pr = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
pr('dtheta_hat check (pipeline.d_thetahat), parameter-dependent controller certified eta = %.3f\n', PDEP.eta);
pr('fitted dtheta_hat: G C closest to G0 = P22 Rbar over %g-%g Hz; dtheta in units of theta_r\n\n', P.band);
pr('%-24s %6s %8s %8s %8s %8s %8s %10s %10s %9s %9s\n', 'point', 'kg', 'dtheta_i', 'fit', 'interp', ...
    'err', 'err kg', '|S| interp', '|S| fit', 'm interp', 'm fit');
for q = 1:n
    pr('%-24s %6.1f %8.3f %8.3f %8.3f %8.3f %8.2f %10.1f %10.1f %9.2f %9.2f\n', lab(q), mass(q), ...
        dth_identified(q), dth_fit(q), dth_interp(q), err(q), err_kg(q), S_interp(q), S_fit(q), ...
        M_interp(q), M_fit(q));
end
pr('\n(identified points: fit vs dtheta_i checks the method; |S| in dB at %g Hz, m = min |1+L|)\n', P.f_dist);
for q = find(~isid)
    pr('%s: interpolated dtheta_hat %.3f, fitted %.3f -> error %.2f theta_r (certified eta %.2f), %.2f kg; ', ...
        lab(q), dth_interp(q), dth_fit(q), err(q), PDEP.eta, err_kg(q));
    pr('|S(%g Hz)| %.1f dB (fitted dtheta_hat: %.1f dB, loss %.1f dB; nearest identified dtheta_i: %.1f dB)\n', ...
        P.f_dist, S_interp(q), S_fit(q), S_interp(q) - S_fit(q), S_near(q));
end
fclose(fid);

% figure: |S(f_dist)| vs dtheta_hat for the test points (and the identified points, thin)
dthf = linspace(-1.5, 1.5, 301);
figure('Name', 'dtheta_hat check', 'Position', [100 100 700 400]);   hold on;   grid on
color = orderedcolors("gem");
for q = 1:n
    Sq = arrayfun(@(d) mag2db(Sd(G{q}, d)), dthf);
    if isid(q)
        plot(dthf, Sq, 'Color', [color(mod(q - 1, 7) + 1, :) 0.5], 'LineWidth', 0.75, 'DisplayName', lab(q));
        xline(E.dtheta_i(q), ':', 'Color', color(mod(q - 1, 7) + 1, :), 'HandleVisibility', 'off');
    else
        plot(dthf, Sq, 'k', 'LineWidth', 1.25, 'DisplayName', strrep(lab(q), "_", " "));
        plot(dth_interp(q), S_interp(q), 'kx', 'MarkerSize', 9, 'LineWidth', 1.5, 'HandleVisibility', 'off');
        plot(dth_fit(q), S_fit(q), 'ko', 'MarkerSize', 6, 'HandleVisibility', 'off');
        xline(dth_fit(q) + PDEP.eta*[-1 1], '--', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
    end
end
xlabel('$\hat{\delta\theta}$', 'Interpreter', 'latex');
ylabel(sprintf('$|S(%g\\,\\mathrm{Hz})|$ (dB)', P.f_dist), 'Interpreter', 'latex');
title('x: interpolated $\hat{\delta\theta}$, o: fitted, dashed: fitted $\pm\,\eta$; dotted: $\delta\theta_i$', 'Interpreter', 'latex');
legend('Location', 'best', 'Interpreter', 'none');
exportgraphics(gcf, fullfile('plots', sprintf('thetahat_%dhz%s.pdf', P.f_dist, P.tag)), 'ContentType', 'vector')
end
