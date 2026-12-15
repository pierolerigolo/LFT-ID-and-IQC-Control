function T = a_compareID(P)
%A_COMPAREID  New-Simulink identification vs the gain-corrected old one, mass by mass
%
%   T = pipeline.a_compareID(P)
%
%   P.name_ref  reference FRFs  (Data/<name_ref>.mat, e.g. GFRF_iddata_1110gc_etfe_nat)
%   P.name_new  new FRFs        (Data/<name_new>.mat, a_frfID with source "new")
%   P.band      band of the ratio statistics (Hz), default [20 200]
%   P.lab_ref, P.lab_new  legend entries (default 'gain-corrected old', 'new Simulink')
%
%   Bottom row: coherence of the input/output records (from the iddata d saved by a_frfID,
%   4 s Hann windows), where both files have them: low coherence = the FRF there is noise.
%   Test points (kept out of an identification, GFRF_test) are compared too.
%   One column per mass present in both files: magnitude (top) and phase (bottom) of
%   both FRFs. T: per mass, median |G_new/G_ref| (dB) and median phase difference (deg)
%   over P.band. A phase difference near +/-180 deg means the new record has the opposite
%   sign (check ysign in a_frfID).
%   Output: plots/id_compare_<name_new>.pdf

if ~isfield(P, 'band'),    P.band    = [20 200]; end
if ~isfield(P, 'lab_ref'), P.lab_ref = 'gain-corrected old'; end
if ~isfield(P, 'lab_new'), P.lab_new = 'new Simulink'; end
f_ref = fullfile('Data', [P.name_ref, '.mat']);   f_new = fullfile('Data', [P.name_new, '.mat']);
R = loadid(f_ref);   N = loadid(f_new);
has_d = iscell(R.d) && iscell(N.d);
nrow = 2 + has_d;

[m, i_ref, i_new] = intersect(R.realmass, N.realmass, 'stable');
nm = numel(m);
ratio_dB = zeros(nm, 1);   dphase_deg = zeros(nm, 1);

figure('position', [100, 100, 330*max(nm, 1), 210*nrow]);
tl = tiledlayout(nrow, max(nm, 1), 'TileSpacing', 'compact');
for k = 1:nm
    Gr = R.GFRF_cell{i_ref(k)};   Gn = N.GFRF_cell{i_new(k)};
    fr = Gr.Frequency/2/pi;       fn = Gn.Frequency/2/pi;
    hr = squeeze(Gr.ResponseData);   hn = squeeze(Gn.ResponseData);

    % ratio on the common band (new interpolated on the reference grid)
    sel = fr >= P.band(1) & fr <= P.band(2);
    hn_i = interp1(fn, hn, fr(sel));
    r = hn_i./hr(sel);
    ratio_dB(k)   = 20*log10(median(abs(r)));
    dphase_deg(k) = rad2deg(angle(median(exp(1j*angle(r)))));   % circular mean direction

    nexttile(k)
    semilogx(fr, 20*log10(abs(hr)), 'k', fn, 20*log10(abs(hn)), 'm'); grid on
    xlim([10 500]);   ylim([-40 30])
    title(sprintf('%g kg: %+.1f dB, %+.0f deg', m(k), ratio_dB(k), dphase_deg(k)))
    if k == 1, ylabel('|G| (dB)'); legend(P.lab_ref, P.lab_new, 'Location', 'southwest'); end

    nexttile(nm + k)
    semilogx(fr, rad2deg(angle(hr)), 'k.', fn, rad2deg(angle(hn)), 'm.', 'MarkerSize', 3); grid on
    xlim([10 500]);   ylim([-180 180]);   yticks(-180:90:180);
    if ~has_d, xlabel('Frequency (Hz)'); end
    if k == 1, ylabel('phase (deg)'); end

    if has_d
        nexttile(2*nm + k)
        hold on;   grid on;   set(gca, 'XScale', 'log')
        if ~isempty(R.d{i_ref(k)}), [Cr, fc]  = cohere(R.d{i_ref(k)});   plot(fc, Cr, 'k');  end
        if ~isempty(N.d{i_new(k)}), [Cn, fcn] = cohere(N.d{i_new(k)});   plot(fcn, Cn, 'm'); end
        xlim([1 500]);   ylim([0 1.05]);   xlabel('Frequency (Hz)')
        if k == 1, ylabel('coherence'); end
    end
end
title(tl, sprintf('%s vs %s (ratio: median over %g-%g Hz)', ...
    strrep(P.name_new, '_', '\_'), strrep(P.name_ref, '_', '\_'), P.band))
exportgraphics(gcf, fullfile('plots', ['id_compare_', P.name_new, '.pdf']), 'ContentType', 'vector')

T = table(m(:), ratio_dB, dphase_deg, 'VariableNames', {'mass_kg', 'ratio_dB', 'dphase_deg'});
if nm < numel(N.realmass) || nm < numel(R.realmass)
    fprintf('a_compareID: masses compared: %s kg\n', mat2str(m));
end
end

function [C, f] = cohere(d)
% input/output coherence of one record (4 s Hann windows, 50 % overlap)
    nw = min(4/d.Ts, floor(numel(d.OutputData)/2));
    [C, f] = mscohere(d.InputData, d.OutputData, hann(nw), [], [], 1/d.Ts);
end

function S = loadid(file)
% FRFs, masses and records of one identification, test points appended
    v = who('-file', file);
    S = load(file, 'GFRF_cell', 'realmass');
    S.d = [];
    if ismember('d', v), S.d = getfield(load(file, 'd'), 'd'); end %#ok<GFLD>
    if ismember('GFRF_test_cell', v)
        T = load(file, 'GFRF_test_cell', 'realmass_test');
        S.GFRF_cell = [S.GFRF_cell, T.GFRF_test_cell];
        S.realmass  = [S.realmass(:).', T.realmass_test(:).'];
        if iscell(S.d)
            if ismember('d_test', v), S.d = [S.d, getfield(load(file, 'd_test'), 'd_test')]; %#ok<GFLD>
            else, S.d = [S.d, cell(1, numel(T.GFRF_test_cell))];  % records not saved (older file)
            end
        end
    end
end
