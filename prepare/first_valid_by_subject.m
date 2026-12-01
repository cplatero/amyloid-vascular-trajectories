function xb = first_valid_by_subject(id, order, x)
%FIRST_VALID_BY_SUBJECT  Synthetic-baseline value of a marker.
%
%   xb = first_valid_by_subject(id, order, x)
%
%   For each subject (id), the first non-NaN value of x when its rows are
%   sorted by order (visit month, visit number or age), copied to every
%   row of the subject. NaN if the subject has no valid value. It is a
%   vectorised version of getMarker_bl of the original scripts (same
%   result, including ties, because the sort is stable).
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

x = double(x(:));
[g, ~] = findgroups(id(:));
n = numel(x);
[~, ord] = sortrows([g, double(order(:)), (1:n)']);
gs = g(ord);  xs = x(ord);
ok = ~isnan(xs);
val = nan(max(g), 1);
gi = gs(ok);  xi = xs(ok);
[ug, first] = unique(gi, 'first');
val(ug) = xi(first);
xb = val(g);
end
