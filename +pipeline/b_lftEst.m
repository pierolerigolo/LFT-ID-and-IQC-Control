function out = b_lftEst(P)
%B_LFTEST  Step 2b: LFT of the plant with the mass-estimate compensation (b_LFTdmhatEstimate)
%
%   out = pipeline.b_lftEst(P)
%
%   The controller output is multiplied by (1 + dmhat*G_nom) before the plant. With the LFT
%   of b_lftID the plant seen by K is
%       G_eff = G_LTI (1 + W2 Delta) * G_nom / (1 + eps G'),   G' = G_nom/(1 + G_nom dmhat)
%   with the estimation error eps = dm - dmhat as uncertain parameter, declared over
%   [-dm_bound, dm_bound] so that eta in the c step = |dm - dmhat|/dm_bound.
%   The measured FRFs are compensated with each operating point's own estimate
%   dmhat_i = dm_i + eps_test*dm_bound: GFRF = GFRF_raw (1 + dmhat_i G_nom).
%   See b_LFTdmhatEstimate for the details ("range" mode not usable in c yet).
%
%   P.lftname  Data/<lftname>.mat from b_lftID
%   P.redo     false: nothing is done when the output file exists
%
%   out.file   <lftname>_estfix<dmhat_design>  (Data/, no .mat)

lftname = P.lftname;

%% Design parameters
dmhat_mode   = "fixed";    % "fixed" | "range"
dmhat_design = 0;          % dmhat of the "fixed" LFT (identified-mass units)
eps_test     = 0;          % estimate error used to compensate the measured FRFs (fraction of dm_bound)

switch dmhat_mode
    case "fixed", tag = sprintf('estfix%g', dmhat_design);
    case "range", tag = 'estrange';
end
out.file = sprintf('%s_%s', lftname, tag);
outfile  = fullfile('Data', [out.file, '.mat']);
% P.use_existing = true: an existing file is used whatever the file dates (after a git pull
% the dates are those of the checkout)
if ~P.redo && ((isfield(P, 'use_existing') && P.use_existing && exist(outfile, 'file')) || utils.isuptodate(outfile, fullfile('Data', [lftname, '.mat'])))
    fprintf('b_lftEst: %s up to date, skipped\n', outfile);   return
end

%% Load b
L = load(fullfile('Data', [lftname, '.mat']));
w_lft = L.GLFT.Frequency;   Ts = L.GLFT.Ts;   dm_bound = L.dm_bound;
GLTIwW2 = lft(ultidyn('d', 1), [frd(zeros(1, 1, numel(w_lft)), w_lft, Ts), L.W2frd;
                                 L.GLTImean,                               L.GLTImean]);
Gn = frd(L.Gdmnom, w_lft);   Gn.Ts = Ts;

%% Mass offset of each operating point in the convention of b: dm_i = 1/G_dm(m_i) - 1/G_nom
nOP = size(L.GFRF, 2);
dm_i = zeros(1, nOP);
for i = 1:nOP
    Gdm_i  = squeeze(interp(L.GFRF(i), w_lft).ResponseData)./squeeze(L.GLTI(i).ResponseData);
    dm_i(i) = median(real(1./Gdm_i - 1./squeeze(Gn.ResponseData)));
end
fprintf('dm_bound = %.4g, mass offsets of the operating points dm_i = %s\n', dm_bound, mat2str(dm_i, 3));

%% Compensated LFT in the estimation error eps (same realisation order as b)
epsu    = ureal('eps', 0, 'PlusMinus', dm_bound);
switch dmhat_mode
    case "fixed"
        Gp    = Gn/(1 + Gn*dmhat_design);
        Gcomp = lft(epsu, [-Gp, Gp; -Gn, Gn]);
    case "range"
        dmh   = ureal('dmhat', 0, 'PlusMinus', dm_bound);
        Gcomp = Gn*(1 + Gn*dmh)/(1 + Gn*(dmh + epsu));     % exact compensated mass part
end
GLFT_delta = Gcomp*GLTIwW2;
[GLFT, Delta, BlkStruct] = lftdata(GLFT_delta);
fprintf('lftdata blocks: %s\n', strjoin(string({BlkStruct.Name}) + "(" + string([BlkStruct.Occurrences]) + ")", ', '));

%% Compensated measured FRFs (each with its own estimate)
GFRF_raw = L.GFRF;
GFRF     = GFRF_raw;
wF       = GFRF_raw.Frequency;
Gn_F     = squeeze(freqresp(L.Gdmnom, wF));         % G_nom exactly on the FRF grid
if any(~isfinite(Gn_F))
    error('G_nom is not finite on %d FRF frequencies', nnz(~isfinite(Gn_F)));
end
for i = 1:nOP
    dmhat_i = dm_i(i) + eps_test*dm_bound;
    GFRF.ResponseData(1, i, :) = squeeze(GFRF_raw.ResponseData(1, i, :)).*(1 + dmhat_i*Gn_F);
end

figure; hold on
for i = 1:nOP
    utils.magplot(GFRF_raw(i), 'Color', [0.7 0.7 0.7], 'HandleVisibility', 'off');
    utils.magplot(GFRF(i), 'DisplayName', sprintf('compensated OP%d', i));
end
utils.magplot(GLFT_delta.NominalValue, 'Color', 'k', 'LineWidth', 2, 'DisplayName', 'nominal');
title(sprintf('Measured FRFs (grey) and with the estimate compensation (eps\\_test = %g)', eps_test))

%% Save (names expected by the c step)
realmass = L.realmass;   m0 = L.m0;   m = L.m;   W2frd = L.W2frd;   GLTI = L.GLTI;   GLTImean = L.GLTImean; %#ok<NASGU>
lft_id = char(datetime('now', 'Format', 'yyyyMMdd''T''HHmmss.SSS'));   % id of this LFT, stored in its controllers
save(outfile, 'GLFT_delta', 'GLFT', 'Delta', 'dm_bound', ...
    'dmhat_mode', 'dmhat_design', 'dm_i', 'eps_test', 'GFRF', 'GFRF_raw', 'realmass', ...
    'm0', 'm', 'W2frd', 'GLTI', 'GLTImean', 'Gn', 'lft_id')
fprintf('b_lftEst: saved %s\n', outfile);
if dmhat_mode == "range"
    warning('b:range', ['"range" LFT has the blocks d, dmhat (x2) and eps: the c step treats all ' ...
        'real channels as ONE block with one eta, so it needs a block-diagonal multiplier first.']);
end
end
