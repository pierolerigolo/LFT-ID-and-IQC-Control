function [xo, yo] = thinpath(x, y, xl, yl, tol)
%THINPATH Points of a curve needed to draw it inside a window (smaller vector figures)
%
%   [xo, yo] = utils.thinpath(x, y, xl, yl, tol)
%
%   Keeps the points inside the window xl x yl and their direct neighbours (segments leaving the
%   window are still drawn up to the clip), and drops, in each visible piece, the points closer than
%   tol to the last kept one (the drawn path moves by less than tol; the last point of each piece is
%   kept). Pieces are separated by NaN. Use tol well below one pixel in data units.

    x = x(:);   y = y(:);
    in   = x >= xl(1) & x <= xl(2) & y >= yl(1) & y <= yl(2);
    keep = in | [in(2:end); false] | [false; in(1:end-1)];
    k  = find(keep);
    br = [0; find(diff(k) > 1); numel(k)];
    xo = zeros(0, 1);   yo = zeros(0, 1);
    for r = 1:numel(br) - 1
        kk  = k(br(r) + 1:br(r + 1));
        sel = false(size(kk));   sel(1) = true;   last = kk(1);
        for j = 2:numel(kk)
            if j == numel(kk) || hypot(x(kk(j)) - x(last), y(kk(j)) - y(last)) >= tol
                sel(j) = true;   last = kk(j);
            end
        end
        xo = [xo; x(kk(sel)); NaN]; %#ok<AGROW>
        yo = [yo; y(kk(sel)); NaN]; %#ok<AGROW>
    end
end
