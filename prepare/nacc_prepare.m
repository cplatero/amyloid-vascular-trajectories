function nacc_prepare(P, outDir)
%NACC_PREPARE  Build the NACC tables of data/.
%
%   nacc_prepare(P, outDir)
%
%   Outputs (outDir)
%     NACC_amyloid_WMH.csv      one row per visit of every participant (no
%                               filter); the analyses select UDS-3, age
%                               >= 60, baseline diagnosis and follow-up
%     NACC_density_amyloid.csv  every participant with an ADSP-PHC
%                               Centiloid (first PET), diagnosis at the
%                               closest visit (<= 0.6 years)
%     NACC_density_wmh.csv      synthetic baseline WMH of the baseline
%                               cohorts (CU, MCI) and of dementia
%
%   Columns of NACC_amyloid_WMH.csv
%     NACCID, NACCVNUM, FORMVER, NACCAGE, NACCUDSD, NACCUDSD_bl, SEX,
%     NACCNE4S, EDUC, CDRSUM, PHC_MEM, PHC_EXF, PHC_LAN, AMYLPET,
%     AMYLPET_bl, PHC_CENTILOIDS, CENTILOIDS_bl, PHC_WMHVOL_Harmonized,
%     WMH_bl, CONVERT, ConvertTime, CensureTime
%   AMYLPET is the UDS variable "abnormally elevated amyloid on PET"
%   recoded 0/1 (other codes NaN). The _bl columns are synthetic
%   baselines (first valid value). CensureTime is the follow-up time and
%   ConvertTime the time to the first visit with the new diagnosis, both
%   in years from the first visit.
%
%   P.NACC.mode = 'author' reads the derived tables of the original
%   scripts (the published numbers). 'raw' rebuilds them from the UDS
%   table of all visits and the ADSP-PHC files (see prepare_config).
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

if ~exist(outDir, 'dir'), mkdir(outDir); end
switch lower(P.NACC.mode)
    case 'author'
        [N, Nd, PET] = author_tables(P);
    case 'raw'
        [N, PET] = raw_tables(P);
        Nd = N;
    otherwise
        error('nacc_prepare:mode', 'P.NACC.mode must be ''author'' or ''raw''.');
end

cols = {'NACCID', 'NACCVNUM', 'FORMVER', 'NACCAGE', 'NACCUDSD', 'NACCUDSD_bl', 'SEX', ...
        'NACCNE4S', 'EDUC', 'CDRSUM', 'PHC_MEM', 'PHC_EXF', 'PHC_LAN', 'AMYLPET', ...
        'AMYLPET_bl', 'PHC_CENTILOIDS', 'CENTILOIDS_bl', 'PHC_WMHVOL_Harmonized', ...
        'WMH_bl', 'CONVERT', 'ConvertTime', 'CensureTime'};
miss = setdiff(cols, N.Properties.VariableNames);
for k = 1:numel(miss)             % optional columns of the author tables
    if any(strcmp(miss{k}, {'PHC_CENTILOIDS', 'NACCUDSD'}))
        N.(miss{k}) = nan(height(N), 1);
    else
        error('nacc_prepare:columns', 'NACC visit table: missing column %s', miss{k});
    end
end
N = sortrows(N(:, cols), {'NACCID', 'NACCVNUM'});
write(N, fullfile(outDir, 'NACC_amyloid_WMH.csv'));
report_baseline(N);
write_density(N, Nd, PET, P, outDir);
end


%% ========================================================================
function [N, Nd, PET] = author_tables(P)
src = P.SRC;
N = read_source(src, P.NACC.author.visits, 'NACC');
N.NACCID = string(N.NACCID);
N = sortrows(N, {'NACCID', 'NACCVNUM'});
% Centiloids at the synthetic baseline (NACC_260324.mat), joined by NACCID
C = read_source(src, P.NACC.author.centiloids, 'NACC');
C.NACCID = string(C.NACCID);
C = sortrows(C(~isnan(C.Centiloids_bl), {'NACCID', 'NACCVNUM', 'Centiloids_bl'}), {'NACCID', 'NACCVNUM'});
[~, i1] = unique(C.NACCID, 'first');
N.CENTILOIDS_bl = lookup(N.NACCID, C.NACCID(i1), C.Centiloids_bl(i1));
if ~ismember('NACCUDSD', N.Properties.VariableNames) && ismember('NACCUDSD_bl', N.Properties.VariableNames)
    warning('nacc_prepare:udsd', 'NACCUDSD not in %s.', P.NACC.author.visits);
end
if ismember(P.NACC.author.visitsDensity, {'', P.NACC.author.visits})
    Nd = N;
else
    Nd = read_source(src, P.NACC.author.visitsDensity, 'NACC');
    Nd.NACCID = string(Nd.NACCID);
end
PET = read_source(src, P.NACC.author.pet);
PET.NACCID = string(PET.NACCID);
end


function [N, PET] = raw_tables(P)
src = P.SRC;  c = P.NACC.raw.cols;  tol = P.NACC.raw.maxAgeDiff;

%% UDS, all visits
U = read_source(src, P.NACC.raw.uds);
need = {c.id, c.visit, c.age, c.formver, c.udsd, c.sex, c.apoe, c.educ, c.cdrsum, c.amylpet};
check_cols(U, need, 'UDS table');
N = table(string(U.(c.id)), num(U.(c.visit)), num(U.(c.age)), num(U.(c.formver)), ...
    num(U.(c.udsd)), num(U.(c.sex)), num(U.(c.apoe)), num(U.(c.educ)), num(U.(c.cdrsum)), ...
    'VariableNames', {'NACCID', 'NACCVNUM', 'NACCAGE', 'FORMVER', 'NACCUDSD', 'SEX', 'NACCNE4S', 'EDUC', 'CDRSUM'});
N.NACCUDSD(~ismember(N.NACCUDSD, 1:4)) = NaN;
N.FORMVER = floor(N.FORMVER);                         % 3.0, 3.2 -> 3
N.CDRSUM(N.CDRSUM < 0) = NaN;
N.EDUC(N.EDUC < 0 | N.EDUC == 99) = NaN;
a = num(U.(c.amylpet));
N.AMYLPET = nan(height(N), 1);
N.AMYLPET(a == 0) = 0;  N.AMYLPET(a == 1) = 1;

% Decimal age and time from the first visit (visit and birth dates)
haveDates = all(ismember({c.visitYr, c.visitMo, c.visitDay}, U.Properties.VariableNames));
if haveDates
    vd = datetime(num(U.(c.visitYr)), num(U.(c.visitMo)), num(U.(c.visitDay)));
    if all(ismember({c.birthYr, c.birthMo}, U.Properties.VariableNames))
        bd = datetime(num(U.(c.birthYr)), num(U.(c.birthMo)), 15);
        N.AGEDEC = years(vd - bd);
    else
        N.AGEDEC = N.NACCAGE;
    end
    N.VDATE = vd;
else
    warning('nacc_prepare:dates', 'No visit dates: integer NACCAGE is used for time and age matching.');
    N.AGEDEC = N.NACCAGE;
    N.VDATE = NaT(height(N), 1);
end
N = sortrows(N, {'NACCID', 'NACCVNUM'});
[g, ~] = findgroups(N.NACCID);
if haveDates
    t0 = splitapply(@min, N.VDATE, g);
    N.TIME = years(N.VDATE - t0(g));
else
    a0 = splitapply(@min, N.AGEDEC, g);
    N.TIME = N.AGEDEC - a0(g);
end

%% Harmonized cognition (ADSP-PHC)
Cg = read_source(src, P.NACC.raw.cognition);
check_cols(Cg, {c.id, c.mem, c.exf, c.lan}, 'PHC cognition');
if ismember(c.visit, Cg.Properties.VariableNames)
    key = string(Cg.(c.id)) + "|" + string(num(Cg.(c.visit)));
    [tf, loc] = ismember(N.NACCID + "|" + string(N.NACCVNUM), key);
    idxN = find(tf);  idxC = loc(tf);
else
    check_cols(Cg, {c.cogAge}, 'PHC cognition');
    m = match_by_age(N.NACCID, N.AGEDEC, Cg.(c.id), num(Cg.(c.cogAge)), tol);
    idxC = find(~isnan(m));  idxN = m(idxC);
end
N.PHC_MEM = nan(height(N), 1);  N.PHC_EXF = N.PHC_MEM;  N.PHC_LAN = N.PHC_MEM;
N.PHC_MEM(idxN) = num(Cg.(c.mem)(idxC));
N.PHC_EXF(idxN) = num(Cg.(c.exf)(idxC));
N.PHC_LAN(idxN) = num(Cg.(c.lan)(idxC));

%% Amyloid PET, Centiloids (ADSP-PHC)
PET = read_source(src, P.NACC.raw.pet);
check_cols(PET, {c.id, c.petAge, c.cl}, 'PHC amyloid PET');
PET.NACCID = string(PET.(c.id));
PET.PHC_Age_PET = num(PET.(c.petAge));
PET.PHC_CENTILOIDS = num(PET.(c.cl));
N.PHC_CENTILOIDS = assign(N, PET.NACCID, PET.PHC_Age_PET, PET.PHC_CENTILOIDS, tol);
Ps = sortrows(PET(~isnan(PET.PHC_CENTILOIDS), :), {'NACCID', 'PHC_Age_PET'});
[~, i1] = unique(Ps.NACCID, 'first');
N.CENTILOIDS_bl = lookup(N.NACCID, Ps.NACCID(i1), Ps.PHC_CENTILOIDS(i1));

%% WMH (ADSP-PHC, harmonized volume in ml)
H = read_source(src, P.NACC.raw.wmh);
check_cols(H, {c.id, c.mriAge, c.wmh}, 'PHC WMH');
N.PHC_WMHVOL_Harmonized = assign(N, string(H.(c.id)), num(H.(c.mriAge)), num(H.(c.wmh)), tol);

%% Synthetic baselines, conversion and follow-up
N.NACCUDSD_bl = first_row(N.NACCID, N.NACCUDSD);
N.AMYLPET_bl  = first_valid_by_subject(N.NACCID, N.NACCVNUM, N.AMYLPET);
N.WMH_bl      = first_valid_by_subject(N.NACCID, N.NACCVNUM, N.PHC_WMHVOL_Harmonized);
N = conversion(N, P.NACC.raw.convertRule);
end


function N = conversion(N, rule)
% CONVERT, ConvertTime and CensureTime of each participant (years).
[g, ~] = findgroups(N.NACCID);
N.CONVERT = zeros(height(N), 1);
N.ConvertTime = nan(height(N), 1);
N.CensureTime = nan(height(N), 1);
drop = false(height(N), 1);
rows = accumarray(g, (1:height(N))', [], @(r) {sort(r)});
for s = 1:numel(rows)
    r = rows{s};                                   % sorted by NACCVNUM (N is sorted)
    dx = N.NACCUDSD(r);  t = N.TIME(r);
    N.CensureTime(r) = max(t);
    v = find(~isnan(dx));
    if isempty(v), continue; end
    first = dx(v(1));  last = dx(v(end));
    switch lower(rule)
        case 'transition'
            if first == 1
                tgt = [3 4];
            elseif first == 3
                tgt = 4;
                if last == 1, drop(r) = true; continue; end
            else
                continue;
            end
            if ismember(last, tgt)
                k = v(find(ismember(dx(v), tgt), 1));
                N.CONVERT(r) = 1;  N.ConvertTime(r) = t(k);
            end
        case 'firstlast'
            if first ~= last
                k = v(find(dx(v) ~= first, 1));
                N.CONVERT(r) = 1;  N.ConvertTime(r) = t(k);
            end
        otherwise
            error('nacc_prepare:rule', 'Unknown convertRule %s', rule);
    end
end
fprintf('[NACC] conversion rule ''%s'': %d participants removed (MCI reverting to CU)\n', ...
    rule, numel(unique(N.NACCID(drop))));
N = N(~drop, :);
end


function write_density(N, Nd, PET, P, outDir)
grp = ["CU", "MCI", "Dementia"];  codes = [1 3 4];
if strcmpi(P.NACC.mode, 'raw'), tol = P.NACC.raw.maxAgeDiff; else, tol = 0.6; end

%% Amyloid: every participant with an ADSP-PHC Centiloid (first PET)
Ps = sortrows(PET, {'NACCID', 'PHC_Age_PET'});
[~, i1] = unique(Ps.NACCID, 'first');
P1 = Ps(i1, :);
if ismember('AGEDEC', Nd.Properties.VariableNames), age = Nd.AGEDEC; else, age = Nd.NACCAGE; end
m = match_by_age(Nd.NACCID, age, P1.NACCID, P1.PHC_Age_PET, tol);
udsd = nan(height(P1), 1);
udsd(~isnan(m)) = Nd.NACCUDSD(m(~isnan(m)));
cl = P1.PHC_CENTILOIDS;
A = table();
for k = 1:3
    mk = ~isnan(cl) & udsd == codes(k);
    A = [A; table(P1.NACCID(mk), repmat(grp(k), sum(mk), 1), cl(mk), double(cl(mk) > 20), ...
        'VariableNames', {'ID', 'GROUP', 'CENTILOIDS', 'A_STATUS'})]; %#ok<AGROW>
end
write(A, fullfile(outDir, 'NACC_density_amyloid.csv'));

%% WMH: synthetic baseline of the baseline cohorts
W = table();
for k = 1:3
    T = N;
    if k <= 2, T = T(T.CensureTime > 0, :); end
    T = T(T.FORMVER == 3 & T.NACCAGE >= 60 & T.NACCUDSD_bl == codes(k), :);
    if k == 3
        [cnt, ids] = groupcounts(T.NACCID);
        T = T(ismember(T.NACCID, ids(cnt >= 2)), :);
    end
    T = T(T.NACCVNUM == 1 & ~isnan(T.WMH_bl), :);
    [~, iu] = unique(T.NACCID, 'stable');  T = T(iu, :);
    W = [W; table(T.NACCID, repmat(grp(k), height(T), 1), T.WMH_bl, double(T.WMH_bl >= 10), ...
        'VariableNames', {'ID', 'GROUP', 'WMH_ML', 'V_STATUS'})]; %#ok<AGROW>
end
write(W, fullfile(outDir, 'NACC_density_wmh.csv'));
fprintf('[NACC] density amyloid N = %s (paper 629/222/284)\n', count_groups(A.GROUP, grp));
fprintf('[NACC] density WMH     N = %s (paper 836/442/180)\n', count_groups(W.GROUP, grp));
end


function report_baseline(N)
gn = {'CU', 'MCI'};  code = [1 3];
for k = 1:2
    B = N(N.CensureTime > 0 & N.FORMVER == 3 & N.NACCAGE >= 60 & N.NACCUDSD_bl == code(k) & N.NACCVNUM == 1, :);
    vA = B.AMYLPET_bl == 0 | B.AMYLPET_bl == 1;  vV = ~isnan(B.WMH_bl);
    fprintf('[NACC] %s: TOTAL %d | PET %d | WMH %d | PET+WMH %d\n', gn{k}, height(B), sum(vA), sum(vV), sum(vA & vV));
end
fprintf('       paper: CU 5751 | 1217 | 836 | 311   MCI 3059 | 1152 | 442 | 198\n');
end


%% ---- small helpers -----------------------------------------------------
function y = assign(N, id, age, x, tol)
% Value of each record at its closest visit (<= tol years). If two records
% fall on the same visit, the first one is kept.
y = nan(height(N), 1);
m = match_by_age(N.NACCID, N.AGEDEC, id, age, tol);
for k = find(~isnan(m) & ~isnan(x))'
    if isnan(y(m(k))), y(m(k)) = x(k); end
end
end

function xb = first_row(id, x)
[g, ~] = findgroups(id);
[~, i1] = unique(g, 'first');
v = x(i1);
xb = v(g);
end

function y = lookup(idT, idS, xS)
y = nan(numel(idT), 1);
[tf, loc] = ismember(idT, idS);
y(tf) = xS(loc(tf));
end

function x = num(x)
if isnumeric(x) || islogical(x), x = double(x); return; end
x = str2double(string(x));
end

function check_cols(T, need, what)
miss = setdiff(need, T.Properties.VariableNames);
if ~isempty(miss)
    error('nacc_prepare:columns', '%s: missing column(s) %s', what, strjoin(miss, ', '));
end
end

function write(T, f)
writetable(T, f);
fprintf('[write] %s (%d rows)\n', f, height(T));
end

function s = count_groups(G, grp)
s = strjoin(arrayfun(@(g) sprintf('%d', sum(G == g)), grp, 'UniformOutput', false), '/');
end
