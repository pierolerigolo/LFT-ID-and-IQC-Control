function out = a_frfID(P)
%A_FRFID  Step a: non-parametric FRF of each operating point (one sine sweep per added mass)
%
%   out = pipeline.a_frfID(P)
%
%   Input u = x_command/g_block (Y(1)), output y = Payload_acc1 (Y(10), m/s^2), Ts = 1 ms; the FRF is
%   the etfe estimate (lag window 1000) on its own grid (0.25 Hz spacing) up to Nyquist.
%
%   P.outname   output file name, Data/<outname>.mat (no .mat)
%   P.labels    operating points to load, e.g. ["0kg" "2.1kg" "3.8kg_left" "7.6kg" "5.9kg_left_test2"]:
%               file Data/raw/identification/gfrf_<label>_xssweep_id.mat, mass = leading number
%   P.test      labels kept OUT of the identification (test points, e.g. "5.9kg_left_test2"): saved
%               apart as GFRF_test / realmass_test / label_test
%   P.f_add     extra frequencies (Hz) added to the grid when not already on it (e.g. f_dist)
%   P.frf_grid  "native" (default): the etfe grid; "interp": a log/linear grid
%   P.dir       folder of the sweeps (default Data/raw/identification)
%   P.redo      false: nothing is done when the output file exists with the same operating points
%
%   Output Data/<outname>.mat: GFRF (1 x nOP frd), GFRF_cell, d (iddata), realmass, label,
%                              GFRF_test, GFRF_test_cell, realmass_test, label_test, d_test
%   out.file = P.outname

if ~isfield(P, 'test'),     P.test     = strings(1, 0); end
if ~isfield(P, 'f_add'),    P.f_add    = []; end
if ~isfield(P, 'frf_grid'), P.frf_grid = "native"; end
if ~isfield(P, 'dir'),      P.dir      = fullfile('Data', 'raw', 'identification'); end
pattern  = "gfrf_<label>_xssweep_id.mat";
out.file = P.outname;
outfile  = fullfile('Data', [P.outname, '.mat']);

%% Experiments
label    = string(P.labels);
realmass = str2double(regexp(label, '^[\d.]+', 'match', 'once'));   % "5.9kg_left" -> 5.9
files    = cellstr(fullfile(P.dir, arrayfun(@(l) replace(pattern, "<label>", l), label)));
itmax    = repmat({[]}, 1, numel(files));
g_block  = 0.1;                      % x_command -> Command (V) gain of the model
figname  = ['frf_multimodel_', P.outname, '.pdf'];
here_f   = cellfun(@(f) exist(f, 'file') == 2, files);
if ~all(here_f)
    error('a_frfID: missing sweep file(s): %s', strjoin(files(~here_f), ', '));
end

if ~P.redo && exist(outfile, 'file')
    S_old = load(outfile, 'GFRF', 'realmass');   w_old = S_old.GFRF.Frequency;
    vars_old = who('-file', outfile);
    if ismember('label', vars_old),      S_old.label      = getfield(load(outfile, 'label'), 'label');           end %#ok<GFLD>
    if ismember('label_test', vars_old), S_old.label_test = getfield(load(outfile, 'label_test'), 'label_test'); end %#ok<GFLD>
    if ~isfield(S_old, 'label'),      S_old.label      = string(S_old.realmass) + "kg"; end   % files saved
    if ~isfield(S_old, 'label_test'), S_old.label_test = strings(1, 0);                  end   % before labels
    if ~isempty(setxor([S_old.label(:); S_old.label_test(:)], label(:))) || ...
            ~isempty(setxor(S_old.label_test(:), intersect(label(:), P.test(:))))
        fprintf('a_frfID: %s has other operating points: recomputed\n', outfile);
    elseif min(diff(w_old)) > 1e-6*max(w_old)
        fprintf('a_frfID: %s exists, skipped\n', outfile);   return
    else
        fprintf('a_frfID: %s has (nearly) duplicate frequencies: recomputed\n', outfile);
    end
end

%% Estimation settings
Ts      = 0.001;
f_lo    = 10;          % lowest frequency (Hz)
n_etfe  = 2000;        % etfe frequency points (0..Nyquist, 0.25 Hz)
lag     = 1000;        % etfe lag window; [] = record length (no smoothing), smaller = smoother
% "interp" grid: log spacing f_lo..f_split, linear above
f_split = 20;          % log below, linear above (Hz)
n_log   = 50;          % points f_lo..f_split
n_lin   = 1000;        % points f_split..Nyquist (~0.5 Hz spacing)
w_lin = linspace(2*pi*f_split, pi/Ts, n_lin + 1);
w     = [logspace(log10(2*pi*f_lo), log10(2*pi*f_split), n_log), w_lin(2:end)];

%% FRF of each operating point
nOP       = numel(files);
GFRF_cell = cell(1, nOP);
d         = cell(1, nOP);
for i = 1:nOP
    [y, ~, x] = utils.loadexp(files{i});
    if isempty(itmax{i}), itmax{i} = numel(y); end
    y = y(1:itmax{i});   u = x(1:itmax{i})/g_block;   % G = g_block * (x_command -> acc)

    d{i} = iddata(y(:), u(:), Ts, 'InputName', 'u'+string(i), 'OutputName', 'y');
    d{i} = detrend(d{i});                          % remove the operating-point offset

    if isempty(lag), lag_i = length(d{i}.OutputData); else, lag_i = lag; end
    G_etfe = etfe(d{i}, lag_i, n_etfe);
    if P.frf_grid == "native"
        wN  = G_etfe.Frequency(:);
        w_i = wN(wN >= 2*pi*f_lo*(1 - 1e-9));
        w_a = 2*pi*P.f_add(:);   % only the points not already on the etfe grid (up to rounding:
        w_a = w_a(min(abs(w_a - w_i.'), [], 2) > 1e-9*w_a & w_a <= max(wN));   % 2*pi*40 vs etfe's 40 Hz)
        w_i = sort([w_i; w_a]);
        GFRF_cell{i} = interp(G_etfe, w_i);   % exact on the etfe points
    else
        GFRF_cell{i} = interp(G_etfe, w);
    end
    GFRF_cell{i}.Name      = sprintf('OP%d', i);
    GFRF_cell{i}.InputName = sprintf('u%d', i);

    GFRF(1, i) = frd(GFRF_cell{i}.ResponseData, GFRF_cell{1}.Frequency, Ts); %#ok<AGROW>
end

%% Operating points kept out of the identification (test)
is_test = ismember(label, P.test);
for t = setdiff(P.test, label)
    warning('a_frfID: test point %s not among the files, ignored', t);
end
GFRF_test_cell = GFRF_cell(is_test);   GFRF_test = GFRF(1, is_test);
realmass_test  = realmass(is_test);    label_test = label(is_test);
d_test = d(is_test);
if numel(unique(realmass(~is_test))) < nnz(~is_test)
    error('a_frfID: two identification points with the same mass (%s), put one in P.test', ...
        strjoin(label(~is_test), ', '));
end
GFRF_cell = GFRF_cell(~is_test);   GFRF = GFRF(1, ~is_test);   d = d(~is_test);
realmass  = realmass(~is_test);    label = label(~is_test);
nOP = numel(GFRF_cell);
if any(is_test)
    fprintf('a_frfID: identification %s, test %s\n', strjoin(label, ', '), strjoin(label_test, ', '));
end

%% Figure
figure('position', [969, 593, 442, 211]);
fill([25 25 75 75], [-30 30 30 -30], 'k', 'FaceAlpha', 0.1, 'EdgeColor', 'none', 'HandleVisibility', 'off')
for i = 1:nOP
    utils.magplot(GFRF_cell{i}, 'DisplayName', sprintf('$G_%d(j\\omega)$', i)); grid on;
end
tsty = ["--" ":" "-."];   % line style per test point
for i = 1:numel(GFRF_test_cell)
    utils.magplot(GFRF_test_cell{i}, 'Color', 'k', 'LineStyle', tsty(mod(i - 1, numel(tsty)) + 1), ...
        'DisplayName', char("test " + strrep(label_test(i), "_", " ")));
end
xlim([10 500])
ylim([-25 25])
ax = gca;
ax.FontSize = 13;
ax.LabelFontSizeMultiplier = 16/13;
legend('Position', [0.331903945266931, 0.257081791774958, 0.1766898470227, 0.299052134509335], ...
       'Interpreter', 'latex', 'FontSize', 13)
fontname('CMU Serif')
exportgraphics(gcf, fullfile('plots', figname), 'ContentType', 'vector')

%% Save
save(outfile, 'GFRF_cell', 'GFRF', 'd', 'realmass', 'label', ...
    'GFRF_test_cell', 'GFRF_test', 'realmass_test', 'label_test', 'd_test')
fprintf('a_frfID: saved %s\n', outfile);
end
