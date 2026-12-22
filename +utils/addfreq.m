function G = addfreq(G, w)
%ADDFREQ Add frequency points to an frd (linear interpolation of the response)
%
%   G = utils.addfreq(G, w)   w in rad/s (same units as G.Frequency). Points that
%                             are already on the grid (relative tolerance 1e-9) are
%                             kept as they are; the others are interpolated linearly
%                             (interp of the frd) and inserted, the grid stays sorted.
%   Used by the c scripts to make sure the measured FRFs have a point exactly at
%   the disturbance frequency, so that |S(omega_d)| is evaluated there and not
%   at the neighbouring FRF points.
%
arguments
    G
    w (:, 1) double
end
f   = G.Frequency(:);
new = w(arrayfun(@(x) all(abs(f - x) > 1e-9*max(1, x)), w));
new = new(new >= min(f) & new <= max(f));     % no extrapolation
if isempty(new), return, end
Gi = interp(G, new);
R  = cat(3, G.ResponseData, Gi.ResponseData);
[fs, idx] = sort([f; new]);
G2 = frd(R(:, :, idx), fs, G.Ts);
G2.InputName = G.InputName;   G2.OutputName = G.OutputName;
G = G2;
end
