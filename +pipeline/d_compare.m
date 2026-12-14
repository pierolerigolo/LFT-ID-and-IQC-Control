function T = d_compare(P)
%D_COMPARE  Sensitivity of a few controllers side by side on the measured FRFs
%
%   T = pipeline.d_compare(P)
%
%   P.files    cell of controller files (Data/controller, no .mat)
%   P.idname   LFT file they were designed on (Data/<idname>.mat; est LFT: compensated GFRF)
%   P.f_dist   disturbance frequency (Hz)
%   P.name     tag of the output file: plots/compare_<name>_<f_dist>hz.pdf
%
%   Top row: |S| on every measured FRF (colour = operating point) and on the nominal model
%   (black), 10-500 Hz, one tile per controller. Bottom row: zoom f_dist +/- 2 Hz, on a fine
%   grid (FRFs interpolated linearly, K exact). T: utils.ctrlmetrics of the controllers.

zoom_Hz = 2;             % half-width of the zoom (Hz)
omega_d = 2*pi*P.f_dist;
L = load(fullfile('Data', [P.idname, '.mat']), 'GFRF', 'GLFT', 'Delta', 'realmass');
GFRF = utils.addfreq(L.GFRF, omega_d);
[nq, np] = size(L.Delta);
G_hat = L.GLFT(np+1:end, nq+1:end);
nOP = size(GFRF, 2);
n   = numel(P.files);

wF    = GFRF.Frequency(:);
wfull = unique([wF; omega_d + 2*pi*(-3:0.01:3).']);       % finer around f_dist
wfull = wfull(wfull >= min(wF) & wfull <= max(wF));
wzoom = omega_d + 2*pi*linspace(-zoom_Hz, zoom_Hz, 801).';
wzoom = wzoom(wzoom >= min(wF) & wzoom <= max(wF));
wnom  = G_hat.Frequency(:);

col = orderedcolors("gem");
K = cell(n, 1);   lab = strings(n, 1);   W1 = cell(n, 1);
for k = 1:n
    C = load(fullfile('Data', 'controller', [P.files{k}, '.mat']), 'K_final', 'eta', 'orderK', 'W1_frd');
    K{k} = C.K_final;   W1{k} = C.W1_frd;
    tok = regexp(P.files{k}, '_(-?\d+)db(_zd[\d.]+)?_', 'tokens', 'once');
    zd  = '0.001';   if numel(tok) > 1 && ~isempty(tok{2}), zd = erase(tok{2}, '_zd'); end
    lab(k) = sprintf('order %d, W_1 %s dB, \\zeta_d %s, \\eta %.2f', C.orderK, tok{1}, zd, C.eta);
end

figure('Position', [100 100 560*n 640]);
tl = tiledlayout(2, n, 'TileSpacing', 'compact', 'Padding', 'compact');
ax = gobjects(2, n);
for k = 1:n
    for row = 1:2
        ax(row, k) = nexttile(tl, (row - 1)*n + k);  hold on;  grid on
        if row == 1, w = wfull; else, w = wzoom; end
        for i = 1:nOP
            Si = 1./(1 + squeeze(freqresp(K{k}, w)).*squeeze(interp(GFRF(i), w).ResponseData));
            plot(w/2/pi, mag2db(abs(Si)), 'Color', col(i, :), 'LineWidth', 1, ...
                'DisplayName', sprintf('%.1f kg', L.realmass(i)));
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
legend(ax(1, end), 'Location', 'southeast');
exportgraphics(gcf, fullfile('plots', sprintf('compare_%s_%dhz.pdf', P.name, P.f_dist)), 'ContentType', 'vector')

%% Numbers (same metrics as the sweep table)
T = cell(n, 1);
for k = 1:n
    T{k} = utils.ctrlmetrics(K(k), lab(k), GFRF, W1{k}, omega_d);
end
T = vertcat(T{:});
disp(T(:, {'S80_worst_dB', 'S80_spread_dB', 'min_1pL', 'Speak_dB', 'notch_width_Hz', 'N_enc_total'}))
end
