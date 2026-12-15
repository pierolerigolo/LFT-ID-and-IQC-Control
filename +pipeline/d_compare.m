function T = d_compare(P)
%D_COMPARE  Sensitivity of a few controllers side by side on the measured FRFs
%
%   T = pipeline.d_compare(P)
%
%   P.files    cell of controller files (Data/controller, no .mat)
%   P.idname   LFT file used for a controller that does not store its own (Data/<idname>.mat;
%              est LFT: compensated GFRF). A controller saved by c_synthesis stores idname: it is
%              evaluated on the FRFs of ITS OWN LFT, so controllers of different identifications
%              (gain-corrected / new Simulink) can be compared, each on the plant it was made for
%   P.f_dist   disturbance frequency (Hz)
%   P.name     tag of the output file: plots/compare_<name>_<f_dist>hz.pdf
%
%   Top row: |S| on every measured FRF (colour = operating point) and on the nominal model
%   (black), 10-500 Hz, one tile per controller. Bottom row: zoom f_dist +/- 2 Hz, on a fine
%   grid (FRFs interpolated linearly, K exact). T: utils.ctrlmetrics of the controllers.

zoom_Hz = 2;             % half-width of the zoom (Hz)
omega_d = 2*pi*P.f_dist;
% A file is looked up in Data/controller, else as a path under Data (e.g. 'old_sswp10hz/controller/<name>':
% its LFT is then taken from the same archive folder). Missing files are skipped with a warning.
cfiles = strings(0, 1);   roots = strings(0, 1);   keep = false(numel(P.files), 1);
for k = 1:numel(P.files)
    c1 = fullfile('Data', 'controller', [P.files{k}, '.mat']);   c2 = fullfile('Data', [P.files{k}, '.mat']);
    if isfile(c1),     cfiles(end+1, 1) = c1; roots(end+1, 1) = 'Data';                       keep(k) = true; %#ok<AGROW>
    elseif isfile(c2), cfiles(end+1, 1) = c2; roots(end+1, 1) = fileparts(fileparts(c2));      keep(k) = true; %#ok<AGROW>
    else,              warning('d_compare: %s not found (Data/controller or Data/), skipped', P.files{k});
    end
end
P.files = P.files(keep);
n   = numel(P.files);
if n == 0, T = table(); return; end
col = orderedcolors("gem");
K = cell(n, 1);   lab = strings(n, 1);   W1 = cell(n, 1);   LL = cell(n, 1);
for k = 1:n
    cfile = char(cfiles(k));
    C = load(cfile, 'K_final', 'eta', 'orderK', 'W1_frd');
    K{k} = C.K_final;   W1{k} = C.W1_frd;
    idk = P.idname;
    if ismember('idname', who('-file', cfile)), idk = getfield(load(cfile, 'idname'), 'idname'); end %#ok<GFLD>
    L = load(fullfile(roots(k), [idk, '.mat']), 'GFRF', 'GLFT', 'Delta', 'realmass');
    [nq, np] = size(L.Delta);
    LL{k} = struct('GFRF', utils.addfreq(L.GFRF, omega_d), 'G_hat', L.GLFT(np+1:end, nq+1:end), ...
        'realmass', L.realmass);
    tok = regexp(P.files{k}, '_(-?\d+)db(_zd[\d.]+)?_', 'tokens', 'once');
    zd  = '0.001';   if numel(tok) > 1 && ~isempty(tok{2}), zd = erase(tok{2}, '_zd'); end
    idtag = regexp(idk, 'GdmGLTIW2\w*?_(.+?)_\d+hz', 'tokens', 'once');
    if isempty(idtag), idtag = {idk}; end
    if roots(k) ~= "Data", idtag{1} = [idtag{1}, ' (', char(erase(roots(k), ["Data/", "Data\"])), ')']; end
    lab(k) = sprintf('%s: order %d, W_1 %s dB, \\zeta_d %s, \\eta %.2f', ...
        strrep(idtag{1}, '_', '\_'), C.orderK, tok{1}, zd, C.eta);
end

figure('Position', [100 100 560*n 640]);
tl = tiledlayout(2, n, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = gobjects(2, n);
for k = 1:n
    GFRF = LL{k}.GFRF;   G_hat = LL{k}.G_hat;   nOP = size(GFRF, 2);
    wF    = GFRF.Frequency(:);
    wfull = unique([wF; omega_d + 2*pi*(-3:0.01:3).']);       % finer around f_dist
    wfull = wfull(wfull >= min(wF) & wfull <= max(wF));
    wzoom = omega_d + 2*pi*linspace(-zoom_Hz, zoom_Hz, 801).';
    wzoom = wzoom(wzoom >= min(wF) & wzoom <= max(wF));
    wnom  = G_hat.Frequency(:);
    for row = 1:2
        ax(row, k) = nexttile(tl, (row - 1)*n + k);  hold on;  grid on
        if row == 1, w = wfull; else, w = wzoom; end
        for i = 1:nOP
            Si = 1./(1 + squeeze(freqresp(K{k}, w)).*squeeze(interp(GFRF(i), w).ResponseData));
            plot(w/2/pi, mag2db(abs(Si)), 'Color', col(i, :), 'LineWidth', 1, ...
                'DisplayName', sprintf('%.1f kg', LL{k}.realmass(i)));
        end
        wn = wnom;   if row == 2, wn = wn(wn >= min(w) & wn <= max(w)); wn = unique([wn; w]); end
        Gn = squeeze(interp(G_hat, wn).ResponseData);   % nominal model: frd on the synthesis grid
        plot(wn/2/pi, mag2db(abs(1./(1 + squeeze(freqresp(K{k}, wn)).*Gn))), 'k', 'LineWidth', 1.2, ...
            'DisplayName', 'nominal');
        xline(P.f_dist, '--', 'Color', [0.6 0.6 0.6], 'HandleVisibility', 'off');
        if row == 1
            set(gca, 'XScale', 'log');   xlim([10 500]);   title(lab(k));
        else
            xlim(P.f_dist + [-zoom_Hz zoom_Hz]);   xlabel('Frequency (Hz)');
        end
        if k == 1, ylabel('|S| (dB)'); end
    end
end
linkaxes(ax(1, :), 'y');   linkaxes(ax(2, :), 'y');
for k = 1:n, legend(ax(1, k), 'Location', 'southeast'); end
exportgraphics(gcf, fullfile('plots', sprintf('compare_%s_%dhz.pdf', P.name, P.f_dist)), 'ContentType', 'vector')

%% Numbers (same metrics as the sweep table)
T = cell(n, 1);
for k = 1:n
    T{k} = utils.ctrlmetrics(K(k), lab(k), LL{k}.GFRF, W1{k}, omega_d, 'verbose', false);
end
T = vertcat(T{:});
end
