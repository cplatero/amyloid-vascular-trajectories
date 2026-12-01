function [pval, chi2stat] = logrank_KM_comparison(times1, events1, times2, events2, year_max, legend_groups)
% LOGRANK_KM_COMPARISON
%   Plots cumulative-incidence curves with 95% CI for two groups and
%   tests whether they differ with a log-rank test.
%
%   LOGRANK_KM_COMPARISON(times1, events1, times2, events2, year_max, legend_groups)
%   [pval, chi2stat] = LOGRANK_KM_COMPARISON(...)   also returns the log-rank test
%
%   INPUTS
%     timesX  : follow-up time vector for group X
%     eventsX : binary vector for group X (1 = event, 0 = censored)
%     year_max : upper limit of the x-axis
%     legend_groups : 1x4 string array with the legend labels, in the
%                      order [CI group1, group1, CI group2, group2]
%
%   Author: Carlos Platero (UPM), with the collaboration of Claude (Anthropic)

hold on;

% ======= Group 1 =======
[f1, T1, flo1, fup1] = ecdf(times1, 'censoring', ~events1, 'function', 'survivor');
inc1     = 1 - f1;
inc1_inf = max(0, 1 - fup1);
inc1_sup = min(1, 1 - flo1);

% Drop the first point at t=0 (an anchor point added by ecdf)
T1 = T1(2:end);
inc1 = inc1(2:end);
inc1_inf = inc1_inf(2:end);
inc1_sup = inc1_sup(2:end);

fill([T1; flipud(T1)], [inc1_inf; flipud(inc1_sup)], 'b', ...
    'EdgeColor', 'none', 'FaceAlpha', 0.3);
stairs(T1, inc1, 'b-', 'LineWidth', 1.8);

% ======= Group 2 =======
[f2, T2, flo2, fup2] = ecdf(times2, 'censoring', ~events2, 'function', 'survivor');
inc2     = 1 - f2;
inc2_inf = max(0, 1 - fup2);
inc2_sup = min(1, 1 - flo2);

T2 = T2(2:end);
inc2 = inc2(2:end);
inc2_inf = inc2_inf(2:end);
inc2_sup = inc2_sup(2:end);

fill([T2; flipud(T2)], [inc2_inf; flipud(inc2_sup)], 'r', ...
    'EdgeColor', 'none', 'FaceAlpha', 0.3);
stairs(T2, inc2, 'r-', 'LineWidth', 1.8);

% ======= Plot settings =======
xlabel('Time (years)');
ylabel('Cumulative event probability');
title('Cumulative incidence curves with 95% CI');
legend(legend_groups(1), legend_groups(2), legend_groups(3), legend_groups(4), 'Location', 'northwest');
grid on;
ylim([0,1]);
xlim([0,year_max]);

% ======= Log-rank test =======
[pval, chi2stat] = logrank_test(times1, events1, times2, events2);

fprintf('Log-rank test: Chi2 = %.3g, p = %.3g\n', chi2stat, pval);

yl = ylim;
text(year_max*0.7, yl(2)*0.9, ...
     ['p = ' num2str(pval,3)], ...
     'FontSize', 12, 'HorizontalAlignment','center');

hold off;

end


function [pval, chi2stat] = logrank_test(t1, e1, t2, e2)
% Simple two-group log-rank test implementation.

% Pool the data
times = [t1(:); t2(:)];
events = [e1(:); e2(:)];
group = [ones(size(t1(:))); 2*ones(size(t2(:)))];

% Sort by time
[times, idx] = sort(times);
events = events(idx);
group = group(idx); %#ok<NASGU> % pooled group label, unused below (kept from source)

O = [0 0]; % observed events
E = [0 0]; % expected events

for i = unique(times(events==1))' % only at event times
    % NOTE: risk sets and event counts below are computed from the
    % original per-group vectors t1/e1/t2/e2 (not the pooled "group"
    % vector), matching the reference implementation this was translated
    % from.
    at_risk1 = sum(t1 >= i);
    at_risk2 = sum(t2 >= i);
    at_risk  = at_risk1 + at_risk2;

    d1 = sum(t1 == i & e1 == 1);
    d2 = sum(t2 == i & e2 == 1);
    d  = d1 + d2;

    if at_risk > 0
        E1 = d * (at_risk1/at_risk);
        E2 = d * (at_risk2/at_risk);

        O(1) = O(1) + d1;  E(1) = E(1) + E1;
        O(2) = O(2) + d2;  E(2) = E(2) + E2;
    end
end

% Chi-squared (log-rank) statistic
num = (O(1)-E(1))^2 / (E(1)*(1 - (E(1)/(E(1)+E(2)))));
chi2stat = num;
pval = 1 - chi2cdf(chi2stat,1);

end
