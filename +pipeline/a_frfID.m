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
%   P.redo      false: nothing is done when the output file exists (and has no duplicate frequencies)
%
%   Output Data/<outname>.mat: GFRF (1 x nOP frd), GFRF_cell, d (iddata), realmass
%   out.file = P.outname

out.file = P.outname;
outfile  = fullfile('Data', [P.outname, '.mat']);
if ~P.redo && exist(outfile, 'file')
    S_old = load(outfile, 'GFRF');   w_old = S_old.GFRF.Frequency;
    if min(diff(w_old)) > 1e-6*max(w_old)
        fprintf('a_frfID: %s exists, skipped\n', outfile);   return
    end
    fprintf('a_frfID: %s has (nearly) duplicate frequencies: recomputed\n', outfile);
end

%% Experiments (0 kg re-identified on 2026-11-10)
files    = {fullfile('Data', 'MIVIDA 261110', '261110_gfrf0kg_xsswp.mat'), ...
            fullfile('Data', 'MIVIDA 261028', '261028_gfrf2.1kg_xsswp.mat'), ...
            fullfile('Data', 'MIVIDA 261028', '261028_gfrf5.9kg_xsswp.mat'), ...
            fullfile('Data', 'MIVIDA 261028', '261028_gfrf7.6kg_xsswp.mat')};
realmass = [0 2.1 5.9 7.6];          % added mass of each file (kg)
itmax    = {[], [], [], 65000};      % last sample kept per file ([] = whole record)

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
    [u, y] = utils.openIOtemp(files{i}, 1, itmax{i});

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

%% Figure
figure('position', [969, 593, 442, 211]);
fill([25 25 75 75], [-30 30 30 -30], 'k', 'FaceAlpha', 0.1, 'EdgeColor', 'none', 'HandleVisibility', 'off')
for i = 1:nOP
    utils.magplot(GFRF_cell{i}, 'DisplayName', sprintf('$G_%d(j\\omega)$', i)); grid on;
end
xlim([10 500])
ylim([-25 25])
ax = gca;
ax.FontSize = 13;
ax.LabelFontSizeMultiplier = 16/13;
legend('Position', [0.331903945266931, 0.257081791774958, 0.1766898470227, 0.299052134509335], ...
       'Interpreter', 'latex', 'FontSize', 13)
fontname('CMU Serif')
exportgraphics(gcf, fullfile('plots', 'frf_multimodel.pdf'), 'ContentType', 'vector')

%% Save
save(outfile, 'GFRF_cell', 'GFRF', 'd', 'realmass')
fprintf('a_frfID: saved %s\n', outfile);
end
