%% a_MultimodelFRFID  -  Step 1: non-parametric multimodel FRF identification
%
%   One sine-sweep experiment per operating point (added mass) -> one FRF
%   per operating point, estimated with spa.
%
%   Output (when save_output = true): Data/GFRF_iddata_<date>_etfe.mat (outfile)
%     GFRF      1 x nOP frd (channel i = operating point i)
%     GFRF_cell 1 x nOP cell of idfrd (same FRFs)
%     d         1 x nOP cell of iddata (detrended time data)
%     realmass  added mass of each operating point (kg)
%
clear; close all; clc

%% Config
% one sine-sweep file per operating point (0 kg re-identified on 2026-11-10)
files    = {fullfile('Data', 'MIVIDA 261110', '261110_gfrf0kg_xsswp.mat'), ...
            fullfile('Data', 'MIVIDA 261028', '261028_gfrf2.1kg_xsswp.mat'), ...
            fullfile('Data', 'MIVIDA 261028', '261028_gfrf5.9kg_xsswp.mat'), ...
            fullfile('Data', 'MIVIDA 261028', '261028_gfrf7.6kg_xsswp.mat')};
realmass = [0 2.1 5.9 7.6];          % added mass of each file (kg)
itmax    = {[], [], [], 65000};      % last sample kept per file ([] = whole record)

Ts  = 0.001;
frf_grid = "native";   % "native": the etfe grid itself (k*0.25 Hz from f_lo, no interpolation)
                       %   plus the points f_add; "interp": interpolated on w below (previous files)
f_add    = [40 80];   % extra points (Hz), e.g. the disturbance frequencies (on the native grid
                       % already when they are multiples of 1/(2*n_etfe*Ts) = 0.25 Hz)
% FRF frequency vector (rad/s): log spacing f_lo..f_split, linear spacing above
% (fine enough to resolve the high-frequency modes)
f_lo    = 10;          % lowest frequency (Hz)
f_split = 20;          % log below, linear above (Hz)
n_log   = 50;          % points f_lo..f_split
n_lin   = 1000;        % points f_split..Nyquist (~0.5 Hz spacing)
n_etfe  = 2000;        % etfe frequency points (0..Nyquist, ~0.25 Hz)
f_ext   = [];          % extra log points f_ext..f_lo prepended (Hz; [] = none). The points from
n_ext   = 15;          % f_lo up are unchanged, so b with f_min = 10 gives the same LFT as before.
                       % Below 10 Hz the coherence is low (0 kg: ~0.3 at 5-7 Hz, ~0.5 at 8-12 Hz;
                       % < 0.2 below 4 Hz for most masses): do not go much lower than 5 Hz
w_lin = linspace(2*pi*f_split, pi/Ts, n_lin + 1);
w   = [logspace(log10(2*pi*f_lo), log10(2*pi*f_split), n_log), w_lin(2:end)];
if ~isempty(f_ext)
    w_ext = logspace(log10(2*pi*f_ext), log10(2*pi*f_lo), n_ext + 1);
    w     = [w_ext(1:end-1), w];          % f_lo only once
end
lag = 1000;      % spa lag window; [] = record length (no smoothing), smaller = smoother

save_output = true;   % true: (over)write the output file below
outfile     = fullfile('Data', 'GFRF_iddata_1110_etfe.mat');
if frf_grid == "native", outfile = fullfile('Data', 'GFRF_iddata_1110_etfe_nat.mat'); end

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
    if frf_grid == "native"
        wN  = G_etfe.Frequency(:);
        w_i = wN(wN >= 2*pi*f_lo*(1 - 1e-9));
        w_a = 2*pi*f_add(:);   % only the points not already on the etfe grid (up to rounding:
        w_a = w_a(min(abs(w_a - w_i.'), [], 2) > 1e-9*w_a & w_a <= max(wN));   % 2*pi*40 vs etfe's 40 Hz)
        w_i = sort([w_i; w_a]);
        GFRF_cell{i} = interp(G_etfe, w_i);   % exact on the etfe points
    else
        GFRF_cell{i} = interp(G_etfe, w);
    end
    GFRF_cell{i}.Name      = sprintf('OP%d', i);
    GFRF_cell{i}.InputName = sprintf('u%d', i);

    GFRF(1, i) = frd(GFRF_cell{i}.ResponseData, GFRF_cell{1}.Frequency, Ts); %#ok<SAGROW>
end
%%
close all
figure('position',[969,593,442,211]);
color=orderedcolors("gem");
fill([25 25 75 75],[-30 30 30 -30],'k','FaceAlpha',0.1,'EdgeColor','none','HandleVisibility','off')
for i=1:length(GFRF_cell)
    utils.magplot(GFRF_cell{i},'DisplayName',sprintf('$G_%d(j\\omega)$',i)); grid on;
end
xlim([10 500])
ylim([-25 25])
fontsize(16,'points')
ax = gca;
ax.FontSize = 13;                  % tick labels
ax.LabelFontSizeMultiplier = 16/13;    % axis labels = tick label size (default is 1.1x)
legend('Position',[0.331903945266931,0.257081791774958,0.1766898470227,0.299052134509335], ...
       'Interpreter','latex','FontSize',13)
fontname('CMU Serif')
exportgraphics(gcf,fullfile('plots','frf_multimodel.pdf'),'ContentType','vector')
%% Save
if save_output
    save(outfile, 'GFRF_cell', 'GFRF', 'd', 'realmass')
end
