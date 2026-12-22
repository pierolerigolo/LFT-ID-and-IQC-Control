function [Pd_i, P22, sys_est, theta_r, theta_bar, theta_i, phasesgn] = Phat_greyest(Gi, freqmin, freqmax, options)
%PHAT_GREYEST  Grey-box fit of the second-order LFR P^(s, rho, theta) (paper eq. (7), (19))
%
%   [Pd_i, P22, sys_est, theta_r, theta_bar, theta_i] = utils.Phat_greyest(Gi, fmin, fmax)
%
%   Fits, over Omega_b = [fmin, fmax] Hz of the measured FRFs Gi (1 x M frd, one channel per
%   operating point), the models
%       P^(s, rho, theta_i) = s^2 / (theta_i s^2 + c s + k),   rho = (c, k)   (Tustin-discretised)
%   with one theta_i per operating point and common rho (grey-box model Phat.m), times the
%   sign -phasesgn (Gauss-Newton, greyest).
%
%   Option 'phasesgn': 1 (default), -1 (sensor of the other sign),
%   0 = automatic: both signs are fitted and the better fit (mean FitPercent) is kept.
%
%   Outputs
%     Pd_i      1 x M discrete tf: P^d(jw, rho, theta_i), one per operating point
%     P22       nominal model P^(theta_bar)
%     sys_est   idgrey estimate (parameters + covariance)
%     theta_r   half-range: theta_i in [theta_bar - theta_r, theta_bar + theta_r]
%     theta_bar centre of the identified range
%     theta_i   identified values
%
arguments
    Gi
    freqmin
    freqmax
    options.phasesgn = 1
end
    Ts   = Gi.Ts;
    freq = Gi.Frequency;
    freq = freq((freq <= 2*pi*freqmax) & (freq >= 2*pi*freqmin));
    Gi_crop = interp(Gi, freq);
    n = length(Gi);

    % Initial guess: 1 dB gain, damping ratio 1, resonance in the middle of the band
    m = 1/db2mag(1);
    w = 2*pi*(freqmax + freqmin)/2;
    c = 2*w*m;
    k = w^2*m;

    % Grey-box estimation
    Parameters = {'masses', ones(1, n)*m; 'damping', c; 'rigidity', k};
    opt  = greyestOptions('Display', 'on');
    opt.EnforceStability = true;
    if options.phasesgn == 0
        sgn_try = [1 -1];
    else
        sgn_try = options.phasesgn;
    end
    fit = -Inf(size(sgn_try));   sys_try = cell(size(sgn_try));
    for j = 1:numel(sgn_try)
        sys0 = idgrey(@Phat, Parameters, 'd', {sgn_try(j)}, Ts);
        sys_try{j} = greyest(Gi_crop, sys0, opt);
        fit(j) = mean(sys_try{j}.Report.Fit.FitPercent);
    end
    [~, jbest] = max(fit);
    sys_est  = sys_try{jbest};
    phasesgn = sgn_try(jbest);
    options.phasesgn = phasesgn;
    if numel(sgn_try) > 1
        fprintf('Phat_greyest: phasesgn %+d (mean fit %.1f %%; %+d: %.1f %%)\n', ...
            phasesgn, fit(jbest), sgn_try(3 - jbest), fit(3 - jbest));
    end

    estim_param = sys_est.Report.Parameters.ParVector;
    theta_i = estim_param(1:n)';
    c_est = estim_param(1+n);
    k_est = estim_param(2+n);

    % Centre/half-width of the identified range (NOT the mean: with the mean, theta_bar +/- theta_r
    % misses the extreme value on the far side when the theta_i are not symmetric about their mean)
    theta_bar = (max(theta_i) + min(theta_i))/2;
    theta_r   = (max(theta_i) - min(theta_i))/2;

    % Tustin is a linear fractional map s -> z, so P22/(1 + P22 (theta - theta_bar)) (the LFR built
    % in b_lfrID) is EXACTLY the discretised model at theta. Must match the discretisation in Phat.m.
    s   = tf('s');
    Pd_i = ones(size(theta_i))*s;
    for i = 1:n
        Pd_i(i) = s^2/(theta_i(i)*s^2 + c_est*s + k_est);
    end
    Pd_i = -options.phasesgn*c2d(Pd_i, Ts, 'tustin');
    P22  = -options.phasesgn*c2d(s^2/(theta_bar*s^2 + c_est*s + k_est), Ts, 'tustin');

    figure; compare(Pd_i, Gi_crop)
end
