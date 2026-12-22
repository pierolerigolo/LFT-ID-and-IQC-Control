function convert_saved_names(folder, keep_old)
%CONVERT_SAVED_NAMES  One-off conversion of saved results to the names of the paper notation
%
%   convert_saved_names                 % converts Data/paper (the backup of the paper)
%   convert_saved_names('Data')         % converts the results of an older run of main.m
%   convert_saved_names(folder, true)   % keeps the old files next to the new ones
%
%   Renames the files and the variables saved in them, from the names of the earlier code to those
%   of the paper (README.md, "Notation"). Run it once, from the repository root, on a folder that
%   holds old-format files; files already in the new format are left alone, so a second run does
%   nothing. Old files are deleted after their new version is saved (unless keep_old).
%
%   FRF file   GFRF_iddata_<exp>.mat                    -> FRF_<exp>.mat
%   LFR G      LFT_GFRF_GdmGLTIW2opt_<rest>.mat         -> LFR_<rest>.mat
%   LFR G^th   LFT_GFRF_GdmGLTIW2opt_<rest>_estfix0.mat -> LFR_<rest>_theta.mat
%   controller [EST_]<lfr>_controller_order<n>_<f>hz_<p>db[_zd<z>]_<stage>_etai<e0>_etaf<e>_multi_<m>.mat
%              -> Krob_<new lfr>_order<n>_<f>hz_<p>db[_zd<z>]_eta0_<e0>_eta_<e>.mat (EST_: Kpdep_)
%              (in <folder>/controller, and its diary in <folder>/diaries)
%   The parameter offsets are normalised as in the paper: dtheta_i = dm_i/theta_r (dm_i was in theta
%   units), and the LFR G^theta file gets a = theta_r and P22 (from the LFR G file).

if nargin < 1 || isempty(folder), folder = fullfile('Data', 'paper'); end
if nargin < 2, keep_old = false; end
need = {'iddata', 'frd', 'ufrd', 'uss', 'tf', 'ss'};   % classes stored in the files
miss = need(cellfun(@(c) ~exist(c, 'class') && ~exist(c, 'file'), need));
if ~isempty(miss)
    error('convert: classes %s not available (System Identification / Control / Robust Control toolboxes): the files would be saved without them', strjoin(miss, ', '));
end
lfrmap = containers.Map();   % old LFR name -> new LFR name

%% FRF files
for f = dirnames(folder, 'GFRF_iddata_*.mat'), f = f{1}; %#ok<FXSET>
    S = loadall(fullfile(folder, f));
    S = ren(S, {'GFRF', 'Gi'; 'GFRF_cell', 'Gi_cell'; 'realmass', 'm_a'; 'GFRF_test', 'Gi_test'; ...
                'GFRF_test_cell', 'Gi_test_cell'; 'realmass_test', 'm_a_test'});
    put(folder, f, regexprep(f, '^GFRF_iddata_', 'FRF_'), S, keep_old);
end

%% LFR G (b_lfrID) first: the LFR G^theta needs its P22
lfr_old = dirnames(folder, 'LFT_GFRF_GdmGLTIW2*.mat');
is_th   = contains(lfr_old, '_estfix');
for f = lfr_old(~is_th), f = f{1}; %#ok<FXSET>
    S = loadall(fullfile(folder, f));
    S = ren(S, {'GLFT_delta', 'G_unc'; 'GLFT', 'G'; 'dm_bound', 'theta_r'; 'm0', 'theta_bar'; 'm', 'theta_i'; ...
                'GFRF', 'Gi'; 'GFRF_cell', 'Gi_cell'; 'realmass', 'm_a'; 'W2frd', 'W2_frd'; 'GLTI', 'Ri'; ...
                'GLTImean', 'Rbar'; 'relerr', 'Ri_dev'; 'Gdm', 'Pd_i'; 'Gdmnom', 'P22'; 'lft_id', 'lfr_id'});
    new = newlfr(erase(f, '.mat'));   lfrmap(erase(f, '.mat')) = new;
    put(folder, f, [new, '.mat'], S, keep_old);
end

%% LFR G^theta (b_lfrTheta)
for f = lfr_old(is_th), f = f{1}; %#ok<FXSET>
    base = regexprep(erase(f, '.mat'), '_estfix[^_]*$', '');
    S = loadall(fullfile(folder, f));
    S = ren(S, {'GLFT_delta', 'G_unc'; 'GLFT', 'G'; 'dm_bound', 'theta_r'; 'm0', 'theta_bar'; 'm', 'theta_i'; ...
                'GFRF', 'GiCi'; 'GFRF_raw', 'Gi'; 'realmass', 'm_a'; 'W2frd', 'W2_frd'; 'GLTI', 'Ri'; ...
                'GLTImean', 'Rbar'; 'Gn', 'P22_frd'; 'lft_id', 'lfr_id'});
    S.a        = S.theta_r;                          % eq. (20): a = theta_r
    S.dtheta_i = S.dm_i/S.theta_r;                   % normalised
    S.dtheta_hat_design = S.dmhat_design/S.theta_r;
    S = rmfield(S, intersect(fieldnames(S), {'dm_i', 'dmhat_design', 'dmhat_mode', 'eps_test'}));
    newbase = newlfr(base);
    lf = fullfile(folder, [newbase, '.mat']);
    if ~exist(lf, 'file'), lf = fullfile(folder, [base, '.mat']); end
    L = loadall(lf);
    if isfield(L, 'P22'), S.P22 = L.P22; else, S.P22 = L.Gdmnom; end
    new = [newbase, '_theta'];   lfrmap(erase(f, '.mat')) = new;
    put(folder, f, [new, '.mat'], S, keep_old);
end

%% Controllers and their diaries
cdir = fullfile(folder, 'controller');   ddir = fullfile(folder, 'diaries');
pat  = '^(EST_)?(.+)_controller_order(\d+)_(\d+)hz_(-?\d+)db(_zd[^_]+)?_\w+?_etai([\d.]+)_etaf([\d.]+)_multi_(\w+)$';
for f = dirnames(cdir, '*_controller_*.mat'), f = f{1}; %#ok<FXSET>
    old = erase(f, '.mat');
    t = regexp(old, pat, 'tokens', 'once');
    if isempty(t), warning('convert: %s: name not recognised, skipped', f); continue, end
    if isKey(lfrmap, t{2}), lfr = lfrmap(t{2}); else, lfr = newlfr(t{2}); end
    prefix = 'Krob_';   if ~isempty(t{1}), prefix = 'Kpdep_'; end
    new = sprintf('%s%s_order%s_%shz_%sdb%s_eta0_%s_eta_%s', prefix, lfr, t{3}, t{4}, t{5}, t{6}, t{7}, t{8});
    S = loadall(fullfile(cdir, f));
    S = ren(S, {'K_final', 'K'; 'norminf_W1S', 'gamma'; 'dm_bound', 'theta_r'; 'idname', 'lfr_name'; ...
                'lft_id', 'lfr_id'});
    S.lfr_name = lfr;
    if ~isfield(S, 'multiplier_type')
        if startsWith(t{9}, 'freq'), S.multiplier_type = "frequency"; else, S.multiplier_type = "constant"; end
    end
    put(cdir, f, [new, '.mat'], S, keep_old);
    if exist(fullfile(ddir, [old, '.txt']), 'file')
        if keep_old, copyfile(fullfile(ddir, [old, '.txt']), fullfile(ddir, [new, '.txt']));
        else,        movefile(fullfile(ddir, [old, '.txt']), fullfile(ddir, [new, '.txt'])); end
        fprintf('  diary %s.txt -> %s.txt\n', old, new);
    end
end
fprintf('convert_saved_names: done (%s)\n', folder);
end

%% Local functions
function S = loadall(file)
% load every variable, and stop if one comes back damaged: a class whose toolbox is missing
% (e.g. iddata without the System Identification Toolbox) loads as [] and would be saved empty
    lastwarn('');
    S = load(file);
    [msg, id] = lastwarn;
    if ~isempty(msg)
        error('convert: loading %s gave the warning "%s" (%s). Nothing was converted for this file: run the converter where the toolbox is installed', ...
            file, msg, id);
    end
end

function names = dirnames(folder, pattern)
% file names matching pattern, 1 x n cell of char
    d = dir(fullfile(folder, pattern));
    names = reshape({d.name}, 1, []);
end

function S = ren(S, map)
% rename the fields of S (old, new), when present
    for r = 1:size(map, 1)
        if isfield(S, map{r, 1})
            S.(map{r, 2}) = S.(map{r, 1});
            S = rmfield(S, map{r, 1});
        end
    end
end

function new = newlfr(old)
% LFT_GFRF_GdmGLTIW2<W2tag>_<rest> -> LFR<W2tag>_<rest>, W2tag 'opt' (pointwise W2) -> ''
    new = regexprep(old, '^LFT_GFRF_GdmGLTIW2(opt)?', 'LFR');
end

function put(folder, oldname, newname, S, keep_old)
    save(fullfile(folder, newname), '-struct', 'S');
    fprintf('  %s -> %s\n', oldname, newname);
    if ~keep_old && ~strcmp(oldname, newname), delete(fullfile(folder, oldname)); end
end
