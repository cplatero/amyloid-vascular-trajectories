function idx = match_by_age(visitId, visitAge, recId, recAge, maxDiff)
%MATCH_BY_AGE  Assign each record (PET, MRI, cognition) to a visit.
%
%   idx = match_by_age(visitId, visitAge, recId, recAge, maxDiff)
%
%   For record k, idx(k) is the row of the visit of the same subject whose
%   age is closest to recAge(k), if the difference is <= maxDiff years;
%   otherwise NaN. This is the rule of convert_NACC_density_to_csv
%   (maxDiff = 0.6 years).
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

visitId = string(visitId(:));  recId = string(recId(:));
visitAge = double(visitAge(:));  recAge = double(recAge(:));
idx = nan(numel(recId), 1);
[uid, ~, gv] = unique(visitId);
rows = accumarray(gv, (1:numel(visitId))', [], @(r) {r});
[tf, loc] = ismember(recId, uid);
for k = find(tf & ~isnan(recAge))'
    r = rows{loc(k)};
    [d, b] = min(abs(visitAge(r) - recAge(k)));
    if d <= maxDiff
        idx(k) = r(b);
    end
end
end
