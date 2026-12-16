function out = a_frfID(P)
%A_FRFID  Step 1: non-parametric multimodel FRF identification (a_MultimodelFRFID)
%
%   out = pipeline.a_frfID(P)
%
%   One sine-sweep experiment per operating point (added mass) -> one FRF per operating
%   point (etfe). The experiment files and the estimation settings are below.
%
%   P.outname   output file name, Data/<outname>.mat (no .mat)
%   P.frf_grid  "native": the etfe grid itself (k*0.25 Hz from f_lo, no interpolation)
%               plus P.f_add; "interp": interpolated on the previous log/linear grid
%   P.f_add     extra points (Hz), e.g. the disturbance frequencies (already on the native
%               grid when they are multiples of 1/(2*n_etfe*Ts) = 0.25 Hz)
%   P.source    "old" (default): 2026-10-28/11-10 sweeps, old Simulink, command Y(2) -> measurement Y(4)
%               (needs the gain correction a_gainCorrect afterwards);
%               "new": new Simulink sweeps (identification and control in one model), input
%               g_block*x_command (Y(1)), output Payload_acc1 (Y(10)): same scale as the gain-corrected
%               old id, no correction. Files missing on disk are skipped (warning)
%   P.dir       source "new": folder of the sweeps under Data (default 'MIVIDA 151226')
%   P.pattern   source "new": file name, <label> replaced by the operating point
%               (default "gfrf_<label>_xssweep_id.mat")
%   P.labels    source "new": operating points to load (labels of the files, mass = leading number
%               of the label, e.g. "5.9kg_left_screwlesstight" -> 5.9 kg). Default: 0kg, 2.1kg,
%               3.8kg_right, 3.8kg_left, 5.9kg_left, 5.9kg_left_screwlesstight, 7.6kg
%   P.test      labels of operating points kept OUT of the identification (source "new"), e.g.
%               "3.8kg_right": saved apart as GFRF_test / realmass_test / label_test to test the
%               controllers on a point the LFT has not seen. Default: none
%   P.redo      false: nothing is done when the output file exists, has the same masses and has no
%               duplicate frequencies
%
%   Output Data/<outname>.mat: GFRF (1 x nOP frd), GFRF_cell, d (iddata), realmass, label,
%                              GFRF_test, GFRF_test_cell, realmass_test, label_test, d_test
%   out.file = P.outname

if ~isfield(P, 'source'), P.source = "old"; end
if ~isfield(P, 'test'),   P.test   = strings(1, 0); end
if ~isfield(P, 'dir'),     P.dir     = 'MIVIDA 151226'; end
if ~isfield(P, 'pattern'), P.pattern = "gfrf_<label>_xssweep_id.mat"; end
out.file = P.outname;
outfile  = fullfile('Data', [P.outname, '.mat']);

%% Experiments
switch P.source
    case "old"      % old Simulink (0 kg re-identified on 2026-11-10)
        files    = {fullfile('Data', 'MIVIDA 261110', '261110_gfrf0kg_xsswp.mat'), ...
                    fullfile('Data', 'MIVIDA 261028', '261028_gfrf2.1kg_xsswp.mat'), ...
                    fullfile('Data', 'MIVIDA 261028', '261028_gfrf5.9kg_xsswp.mat'), ...
                    fullfile('Data', 'MIVIDA 261028', '261028_gfrf7.6kg_xsswp.mat')};
        realmass = [0 2.1 5.9 7.6];          % added mass of each file (kg)
        label    = string(realmass) + "kg";
        itmax    = {[], [], [], 65000};      % last sample kept per file ([] = whole record)
        figname  = 'frf_multimodel.pdf';
    case "new"      % new Simulink (identification + control model), no gain correction
        % all from the same campaign (2026-12-15): Payload_acc1 has the opposite sign of the old
        % sweeps and of the 261118 0 kg sweep (180 deg in a_compareID); kept as measured, the id
        % is the plant the controller sees on this setup. Do not mix with 261118 (other sign)
        % file Data/MIVIDA 151226/gfrf_<label>_xssweep_id.mat; "_right"/"_left": mass off-centre
        % 5.9 kg: the centred one (gfrf_5.9kg_xssweep_id.mat) changed above 100 Hz at each remount,
        % replaced by the off-centre one on the left. 5.9kg_left_screwlesstight: same mass, mounting
        % screw less tight (test point only: two 5.9 kg points must not both be in the identification)
        label    = ["0kg" "2.1kg" "3.8kg_right" "3.8kg_left" "5.9kg_left" "5.9kg_left_screwlesstight" "5.9kg_left_test2" "7.6kg"];
        if isfield(P, 'labels'), label = string(P.labels); end
        realmass = str2double(regexp(label, '^[\d.]+', 'match', 'once'));   % "5.9kg_left" -> 5.9
        files    = cellstr(fullfile('Data', P.dir, arrayfun(@(l) replace(string(P.pattern), "<label>", l), label)));
        itmax    = repmat({[]}, 1, numel(files));
        ysign    = ones(1, numel(files));    % sign of Payload_acc1 per file (sensor mounting)
        g_block  = 0.1;                      % x_command -> Command (V) gain of the old model
        figname  = ['frf_multimodel_', P.outname, '.pdf'];
        here_f   = cellfun(@(f) exist(f, 'file') == 2, files);
        for i = find(~here_f)
            warning('a_frfID: %s not found, %g kg skipped', files{i}, realmass(i));
        end
        files = files(here_f);   realmass = realmass(here_f);   itmax = itmax(here_f);   ysign = ysign(here_f);
        label = label(here_f);
    otherwise
        error('a_frfID: unknown source "%s" (old or new)', P.source);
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
    if P.source == "old"
        [u, y] = utils.openIOtemp(files{i}, 1, itmax{i});
    else
        [y, ~, x] = utils.loadexp(files{i});
        if isempty(itmax{i}), itmax{i} = numel(y); end
        y = ysign(i)*y(1:itmax{i});   u = x(1:itmax{i})/g_block;   % G = g_block * (x_command -> acc)
    end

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
