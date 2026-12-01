function [conv, ci] = km_conversion(time, event, tmax, nBoot)
%KM_CONVERSION  Kaplan-Meier cumulative conversion at tmax, with bootstrap CI.
%
%   conv = km_conversion(time, event, tmax)
%   [conv, ci] = km_conversion(time, event, tmax, nBoot)
%
%   conv  1 - S(tmax), S the Kaplan-Meier survivor function (the last value
%         at or before tmax, as in plot_KM_core of the original scripts)
%   ci    percentile 95 % CI from nBoot resamples of participants with
%         replacement (the random stream must be seeded by the caller)
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

time = time(:);  event = event(:) == 1;
conv = 1 - km_surv(time, event, tmax);
ci = [NaN NaN];
if nargin > 3 && nBoot > 0 && numel(time) > 1
    n = numel(time);
    b = nan(nBoot, 1);
    for r = 1:nBoot
        i = randi(n, n, 1);
        b(r) = 1 - km_surv(time(i), event(i), tmax);
    end
    ci = prctile(b, [2.5 97.5]);
end
end


function S = km_surv(t, e, tmax)
% Product-limit estimate at tmax (ties: events and censorings at the same
% time share the risk set, as ecdf).
S = 1;
te = unique(t(e & t <= tmax));
for k = 1:numel(te)
    nr = sum(t >= te(k));
    d  = sum(t == te(k) & e);
    S  = S * (1 - d / nr);
end
end
