function T = d_dmhat(P)
%D_DMHAT  Choice of dmhat at a point outside the identification: interpolation error, loss of performance
%
%   T = pipeline.d_dmhat(P)
%
%   On the board the parameter-dependent controller uses u = (1 + dmhat*Gnom) u_K, with dmhat = the
%   identified dm_i at an identified mass, and dm_i linearly interpolated in the mass elsewhere
%   (5.9 kg). This step checks that choice on the measured FRFs:
%     1. best dmhat of each FRF: the value for which the compensated FRF G (1 + dmhat Gnom) is
%        closest to the nominal plant GLTImean*Gnom on the fit band of G_dm (fmin_dm..fmax_dm of
%        b_lftID), least squares on the relative error, dmhat on a fine grid. On the identified
%        points it is compared with dm_i (check of the method)
%     2. interpolation error dmhat_interp - dmhat_best at the test points, in dm units, as a fraction
%        of dm_bound (same units as the certified eta of the controller) and in kg (local slope of
%        dm_i vs mass)
%     3. performance: |S(f_dist)| and min |1+L| (measured FRF grid) of the EST controller with the
%        interpolated, the best and the nearest identified dmhat; |S(f_dist)| vs dmhat in a figure
%   No high-pass (as d_summary).
%
%   P.estname   EST LFT (Data/<estname>.mat, b_lftEst: GFRF_raw, realmass, dm_i, dm_bound)
%   P.idname    a_frfID file with the test points (Data/<idname>.mat: GFRF_test, realmass_test, label_test)
%   P.file_pd   EST controller (Data/controller/<file_pd>.mat)
%   P.f_dist    disturbance frequency (Hz)
%   P.test      test points to check (labels), default all of the file
%   P.band      fit band (Hz), default [25 75] (fmin_dm, fmax_dm of b_lftID)
%   P.tag       suffix of the outputs ('' default)
%   P.data_dir  folder of the LFTs, FRFs and controller/ (default 'Data'; 'Data/paper': files of the paper)
%   Outputs: results/dmhat_<f_dist>hz<tag>.txt, plots/dmhat_<f_dist>hz<tag>.pdf; T (one row per FRF)

if ~isfield(P, 'band'), P.band = [25 75]; end
if ~isfield(P, 'tag'),  P.tag  = '';      end
if ~isfield(P, 'data_dir'), P.data_dir = 'Data'; end
omega_d = 2*pi*P.f_dist;

E  = load(fullfile(P.data_dir, [P.estname, '.mat']), 'GFRF_raw', 'realmass', 'dm_i', 'dm_bound');
LR = load(fullfile(P.data_dir, [regexprep(P.estname, '_estfix[^_]*$', ''), '.mat']), 'Gdmnom', 'GLTImean');
I  = load(fullfile(P.data_dir, [P.idname, '.mat']), 'GFRF_test', 'realmass_test', 'label_test');
PD = load(fullfile(P.data_dir, 'controller', [P.file_pd, '.mat']), 'K_final', 'eta');
if ~isfield(P, 'test'), P.test = string(I.label_test); end
jT = find(ismember(string(I.label_test), P.test));

% FRFs: identified points, then the test points
nOP = numel(E.realmass);
G   = [arrayfun(@(i) E.GFRF_raw(1, i), 1:nOP, 'UniformOutput', false), ...
       arrayfun(@(j) I.GFRF_test(1, j), jT(:).', 'UniformOutput', false)];
lab  = [compose("%g kg", E.realmass(:).'), reshape(string(I.label_test(jT)), 1, [])];
mass = [E.realmass(:).', reshape(I.realmass_test(jT), 1, [])];
isid = [true(1, nOP), false(1, numel(jT))];
dm_identified = [E.dm_i(:).', nan(1, numel(jT))];

% 1. best dmhat: compensated FRF closest to the nominal plant on the fit band (synthesis grid)
wb   = LR.GLTImean.Frequency;   wb = wb(wb >= 2*pi*P.band(1) & wb <= 2*pi*P.band(2));
Gref = squeeze(interp(LR.GLTImean, wb).ResponseData).*squeeze(freqresp(LR.Gdmnom, wb));
Gnb  = squeeze(freqresp(LR.Gdmnom, wb));
dmg  = linspace(-2.5, 2.5, 5001)*E.dm_bound;   % dmhat grid (0.001 dm_bound)
n = numel(G);   dm_best = nan(1, n);   fitres = nan(1, n);
for q = 1:n
    Gq = squeeze(interp(G{q}, wb).ResponseData);
    J  = sum(abs((Gq.*(1 + dmg.*Gnb))./Gref - 1).^2, 1);   % relative error, every dmhat at once
    [Jmin, k] = min(J);   dm_best(q) = dmg(k);
    fitres(q) = sqrt(Jmin/numel(wb));                    % rms relative error at the best dmhat
end

% 2. interpolated dmhat (as on the board) and its error
dm_interp = interp1(E.realmass(:), E.dm_i(:), mass, 'linear', 'extrap');
err_dm    = dm_interp - dm_best;
err_eta   = err_dm/E.dm_bound;                           % same units as the certified eta
slope     = gradient(E.dm_i(:).')./gradient(E.realmass(:).');   % dm per kg at the identified points
err_kg    = err_dm./interp1(E.realmass(:), slope(:), mass, 'linear', 'extrap');
[~, inear] = min(abs(E.realmass(:) - mass), [], 1);
dm_near   = E.dm_i(inear);   dm_near = dm_near(:).';

% 3. performance with each dmhat: |S(f_dist)| and min |1+L| on the measured FRF grid
K = PD.K_final;
Kd = squeeze(freqresp(K, omega_d));
Sd   = @(Gq, dm) abs(1/(1 + Kd*squeeze(interp(Gq, omega_d).ResponseData)* ...
                                 (1 + dm*squeeze(freqresp(LR.Gdmnom, omega_d)))));
m1pL = @(Gq, dm) min(abs(1 + squeeze(freqresp(K, Gq.Frequency)).*squeeze(Gq.ResponseData).* ...
                                 (1 + dm*squeeze(freqresp(LR.Gdmnom, Gq.Frequency)))));
S_interp = nan(1, n);   S_best = S_interp;   S_near = S_interp;   M_interp = S_interp;   M_best = S_interp;
for q = 1:n
    S_interp(q) = mag2db(Sd(G{q}, dm_interp(q)));   M_interp(q) = m1pL(G{q}, dm_interp(q));
    S_best(q)   = mag2db(Sd(G{q}, dm_best(q)));     M_best(q)   = m1pL(G{q}, dm_best(q));
    S_near(q)   = mag2db(Sd(G{q}, dm_near(q)));
end

T = table(lab(:), mass(:), isid(:), dm_identified(:), dm_best(:), fitres(:), dm_interp(:), err_dm(:), ...
    err_eta(:), err_kg(:), S_interp(:), S_best(:), S_near(:), M_interp(:), M_best(:), ...
    'VariableNames', {'point', 'mass_kg', 'identified', 'dm_i', 'dmhat_best', 'fit_rms_rel', 'dmhat_interp', ...
    'err_dm', 'err_eta', 'err_kg', 'S_interp_dB', 'S_best_dB', 'S_nearest_dB', 'min1pL_interp', 'min1pL_best'});

% text summary
if ~exist('results', 'dir'), mkdir('results'); end
fid = fopen(fullfile('results', sprintf('dmhat_%dhz%s.txt', P.f_dist, P.tag)), 'w');
pr = @(varargin) [fprintf(varargin{:}), fprintf(fid, varargin{:})];
pr('dmhat check (pipeline.d_dmhat), EST controller certified eta = %.3f (|dm - dmhat| <= %.3f)\n', PD.eta, PD.eta*E.dm_bound);
pr('best dmhat: compensated FRF closest to the nominal plant on %g-%g Hz\n\n', P.band);
pr('%-24s %6s %8s %8s %8s %8s %8s %8s %10s %10s %9s %9s\n', 'point', 'kg', 'dm_i', 'best', 'interp', ...
    'err', 'err/bnd', 'err kg', '|S| interp', '|S| best', 'm interp', 'm best');
for q = 1:n
    pr('%-24s %6.1f %8.3f %8.3f %8.3f %8.3f %8.2f %8.2f %10.1f %10.1f %9.2f %9.2f\n', lab(q), mass(q), ...
        dm_identified(q), dm_best(q), dm_interp(q), err_dm(q), err_eta(q), err_kg(q), S_interp(q), S_best(q), ...
        M_interp(q), M_best(q));
end
pr('\n(identified points: best vs dm_i checks the method; |S| in dB at %g Hz, m = min |1+L|)\n', P.f_dist);
for q = find(~isid)
    pr('%s: interpolated dmhat %.3f, best %.3f -> error %.2f of the bound (certified %.2f), %.2f kg; ', ...
        lab(q), dm_interp(q), dm_best(q), err_eta(q), PD.eta, err_kg(q));
    pr('|S(%g Hz)| %.1f dB (best dmhat: %.1f dB, loss %.1f dB; nearest identified dm_i: %.1f dB)\n', ...
        P.f_dist, S_interp(q), S_best(q), S_interp(q) - S_best(q), S_near(q));
end
fclose(fid);

% figure: |S(f_dist)| vs dmhat for the test points (and the identified points, thin)
dmf = linspace(-1.5, 1.5, 301)*E.dm_bound;
figure('Name', 'dmhat check', 'Position', [100 100 700 400]);   hold on;   grid on
color = orderedcolors("gem");
for q = 1:n
    Sq = arrayfun(@(dm) mag2db(Sd(G{q}, dm)), dmf);
    if isid(q)
        plot(dmf/E.dm_bound, Sq, 'Color', [color(mod(q - 1, 7) + 1, :) 0.5], 'LineWidth', 0.75, 'DisplayName', lab(q));
        xline(E.dm_i(q)/E.dm_bound, ':', 'Color', color(mod(q - 1, 7) + 1, :), 'HandleVisibility', 'off');
    else
        plot(dmf/E.dm_bound, Sq, 'k', 'LineWidth', 1.25, 'DisplayName', strrep(lab(q), "_", " "));
        plot(dm_interp(q)/E.dm_bound, S_interp(q), 'kx', 'MarkerSize', 9, 'LineWidth', 1.5, 'HandleVisibility', 'off');
        plot(dm_best(q)/E.dm_bound, S_best(q), 'ko', 'MarkerSize', 6, 'HandleVisibility', 'off');
        xline(dm_best(q)/E.dm_bound + PD.eta*[-1 1], '--', 'Color', [0.5 0.5 0.5], 'HandleVisibility', 'off');
    end
end
xlabel('$\hat{\delta\theta}$ (fraction of the half-range)', 'Interpreter', 'latex');
ylabel(sprintf('$|S(%g\\,\\mathrm{Hz})|$ (dB)', P.f_dist), 'Interpreter', 'latex');
title('x: interpolated $\hat{\delta\theta}$, o: best fit, dashed: best $\pm\,\eta$; dotted: $\delta\theta_i$', 'Interpreter', 'latex');
legend('Location', 'best', 'Interpreter', 'none');
exportgraphics(gcf, fullfile('plots', sprintf('dmhat_%dhz%s.pdf', P.f_dist, P.tag)), 'ContentType', 'vector')
end
