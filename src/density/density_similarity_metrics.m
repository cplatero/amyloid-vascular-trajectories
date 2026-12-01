function M = density_similarity_metrics(x, y, xgrid, varargin)
% =========================================================================
% FILE:        density_similarity_metrics.m
% DESCRIPTION: Quantifies the similarity between two empirical
%              distributions (e.g. baseline Centiloids or log(WMH) in
%              ADNI vs NACC, within a given clinical group) using:
%                 - Overlapping Coefficient (OVL) of the two KDEs
%                 - 1-D Wasserstein (Earth Mover's) distance
%                 - Kolmogorov-Smirnov D statistic (max. CDF gap)
%              Bootstrap 95% CIs are provided for OVL and Wasserstein,
%              and a permutation test is provided for the OVL.
%
% USAGE:
%   M = density_similarity_metrics(x, y, xgrid)
%   M = density_similarity_metrics(x, y, xgrid, 'NBoot', 2000, ...
%           'NPerm', 2000, 'Seed', 0)
%
% OUTPUT (struct M):
%   N_x, N_y          - sample sizes
%   OVL               - overlap coefficient of the two KDEs (0-1)
%   OVL_CI            - bootstrap 95% CI of the OVL
%   Wasserstein        - 1-D Wasserstein distance, in the original units
%                         of x/y
%   Wasserstein_CI     - bootstrap 95% CI of the Wasserstein distance
%   KS_D               - Kolmogorov-Smirnov D statistic
%   OVL_perm_p          - one-sided permutation p-value for the OVL
%                         (H0: cohort label is exchangeable; a small
%                         p-value means the observed overlap is lower
%                         than expected under full exchangeability,
%                         i.e. evidence of a real between-cohort
%                         difference)
%
% NOTE ON INFERENCE:
%   With the sample sizes typical of ADNI/NACC (hundreds to thousands
%   of subjects per clinical group), a plain two-sample KS test will
%   reject H0 for essentially any non-zero difference. KS_D is
%   therefore reported here as an effect size (magnitude of the max.
%   CDF gap), not paired with its nominal p-value. Inference relies
%   instead on the permutation test on the OVL and on the bootstrap
%   confidence intervals.
%
% USED BY:     plot_amyloid_density_ADNI_vs_NACC.m, plot_WMH_density_ADNI_vs_NACC.m
%
% AUTHOR:      Carlos Platero (UPM), with the collaboration of Claude (Anthropic)
% AFFILIATION: Universidad Politecnica de Madrid (UPM)
% PROJECT:     Amyloid-vascular interaction across the AD continuum
%              (ADNI / NACC)
% DATE:        2026-09-03
% =========================================================================

    p = inputParser;
    addParameter(p, 'NBoot', 2000);
    addParameter(p, 'NPerm', 2000);
    addParameter(p, 'Seed', 0);
    parse(p, varargin{:});
    nBoot = p.Results.NBoot;
    nPerm = p.Results.NPerm;
    rng(p.Results.Seed);

    x = x(~isnan(x));
    y = y(~isnan(y));
    x = x(:);
    y = y(:);

    M.N_x = numel(x);
    M.N_y = numel(y);

    % --- Point estimates -----------------------------------------------
    M.OVL         = local_ovl(x, y, xgrid);
    M.Wasserstein = local_wasserstein(x, y);
    [~, ~, M.KS_D] = kstest2(x, y);

    % --- Bootstrap confidence intervals ----------------------------------
    ovl_boot  = nan(nBoot, 1);
    wass_boot = nan(nBoot, 1);
    for b = 1:nBoot
        xb = x(randi(numel(x), numel(x), 1));
        yb = y(randi(numel(y), numel(y), 1));
        ovl_boot(b)  = local_ovl(xb, yb, xgrid);
        wass_boot(b) = local_wasserstein(xb, yb);
    end
    M.OVL_CI         = prctile(ovl_boot, [2.5 97.5]);
    M.Wasserstein_CI = prctile(wass_boot, [2.5 97.5]);

    % --- Permutation test on the OVL -------------------------------------
    pooled = [x; y];
    nx = numel(x);
    n_total = numel(pooled);
    ovl_null = nan(nPerm, 1);
    for k = 1:nPerm
        idx = randperm(n_total);
        xp = pooled(idx(1:nx));
        yp = pooled(idx(nx+1:end));
        ovl_null(k) = local_ovl(xp, yp, xgrid);
    end
    % One-sided: is the observed overlap lower than expected by chance
    % under full exchangeability of the cohort label?
    M.OVL_perm_p = mean(ovl_null <= M.OVL);
end

function ovl = local_ovl(x, y, xgrid)
% Overlapping Coefficient: shared area under the two KDEs, evaluated on
% a common grid.
    fx = ksdensity(x, xgrid);
    fy = ksdensity(y, xgrid);
    ovl = trapz(xgrid, min(fx, fy));
end

function w = local_wasserstein(x, y)
% 1-D Wasserstein-1 distance = integral over t in [0,1] of
% |F_x^{-1}(t) - F_y^{-1}(t)| dt, approximated via matched quantiles.
% Reported in the original units of x/y (no grid/bandwidth dependence).
    q = linspace(0, 1, 1001);
    q = q(2:end-1); % avoid the undefined 0/1 quantiles
    qx = quantile(x, q);
    qy = quantile(y, q);
    w = trapz(q, abs(qx - qy));
end
