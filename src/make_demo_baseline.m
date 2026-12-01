function make_demo_baseline(dataDir, seed)
%MAKE_DEMO_BASELINE  Synthetic baseline tables with the layout of data/.
%
%   make_demo_baseline('data/demo')
%
%   Writes the tables read by experiments 1, 2 and 5-8:
%     ADNI_PET_amyloid.csv, ADNI_PET_amyloid_long.csv,
%     ADNI_WMH.csv, ADNI_WMH_long.csv, NACC_amyloid_WMH.csv,
%     ADNI_density_amyloid.csv, ADNI_density_wmh.csv,
%     NACC_density_amyloid.csv, NACC_density_wmh.csv
%   (the kinematic tables come from make_demo_data of the methodological
%   repository). They let anyone run the whole pipeline without access to
%   ADNI or NACC. The numbers have NO clinical meaning: only the structure
%   of the data is realistic.
%
%   Generative model (per participant)
%     group CU or MCI (and dementia for the densities); age ~ N(72, 7);
%     amyloid A+ with probability 0.3 (CU) or 0.55 (MCI), Centiloids
%     ~ N(70, 25) if A+ and N(5, 10) if A-; WMH lognormal, larger with age;
%     visits every 6-12 months; composite scores decline with time, lower
%     memory in A+ and lower executive function in V+;
%     conversion with an exponential hazard that increases with A+ and V+.
%
%   Authorship: Carlos Platero (UPM), with the collaboration of Claude
%   (Anthropic).

if nargin < 1 || isempty(dataDir), dataDir = fullfile('data', 'demo'); end
if nargin < 2 || isempty(seed), seed = 7; end
if ~exist(dataDir, 'dir'), mkdir(dataDir); end
rng(seed, 'twister');

%% ---- ADNI ----------------------------------------------------------------
[A, Ad] = simulate_adni([700 900], 190);
writetable(A, fullfile(dataDir, 'ADNI_PET_amyloid.csv'));
writetable(A, fullfile(dataDir, 'ADNI_WMH.csv'));
L = A(ismember(A.RID, long_ids(A)), :);
writetable(L, fullfile(dataDir, 'ADNI_PET_amyloid_long.csv'));
writetable(L, fullfile(dataDir, 'ADNI_WMH_long.csv'));
B = L(L.M == 0, :);
grp = ["CU", "MCI"];
DA = table();  DW = table();
for g = 1:2
    T = B(B.ExportGroup == g, :);
    m = T.AMYLOID_STATUS_bl == 0 | T.AMYLOID_STATUS_bl == 1;
    DA = [DA; table(T.RID(m), repmat(grp(g), sum(m), 1), T.CENTILOIDS_bl(m), T.AMYLOID_STATUS_bl(m), ...
        'VariableNames', {'ID', 'GROUP', 'CENTILOIDS', 'A_STATUS'})]; %#ok<AGROW>
    m = ~isnan(T.WMH_bl);
    DW = [DW; table(T.RID(m), repmat(grp(g), sum(m), 1), T.WMH_bl(m), double(T.WMH_bl(m) >= 10), ...
        'VariableNames', {'ID', 'GROUP', 'WMH_ML', 'V_STATUS'})]; %#ok<AGROW>
end
DA = [DA; Ad.A];  DW = [DW; Ad.W];
writetable(DA, fullfile(dataDir, 'ADNI_density_amyloid.csv'));
writetable(DW, fullfile(dataDir, 'ADNI_density_wmh.csv'));

%% ---- NACC ----------------------------------------------------------------
[N, Nd] = simulate_nacc([1500 900 400]);
writetable(N, fullfile(dataDir, 'NACC_amyloid_WMH.csv'));
writetable(Nd.A, fullfile(dataDir, 'NACC_density_amyloid.csv'));
writetable(Nd.W, fullfile(dataDir, 'NACC_density_wmh.csv'));
fprintf('[demo] baseline tables written to %s\n', dataDir);
end


%% ========================================================================
function [T, D] = simulate_adni(NG, nDem)
rows = {};  rid = 0;
for g = 1:2
    for s = 1:NG(g)
        rid = rid + 1;
        S = subject(g, 'ADNI');
        nv = S.nv;  Mall = [0 6 12 24 36 48 60 72 84 96];  M = Mall(1:nv)';
        dxbl = ternary(g == 1, ternary(rand < 0.8, "CN", "SMC"), ternary(rand < 0.5, "EMCI", "LMCI"));
        R = table(repmat(rid, nv, 1), M, repmat(dxbl, nv, 1), 'VariableNames', {'RID', 'M', 'DX_bl'});
        R.DX = repmat(ternary(g == 1, "CN", "MCI"), nv, 1);
        conv = S.convTime <= M(end) / 12 & nv > 1;
        if conv
            kc = find(M / 12 >= S.convTime, 1);
            R.DX(kc:end) = ternary(g == 1, "MCI", "Dementia");
            ct = M(kc);
            onset = M - (M(kc) + M(kc - 1)) / 2;               % months from the transition
        else
            ct = M(end);
            onset = M - M(end);                                % months from the last visit
        end
        R.AGE = repmat(S.age, nv, 1);
        R.PTGENDER = repmat(ternary(S.female, "Female", "Male"), nv, 1);
        R.APOE4 = repmat(S.apoe, nv, 1);
        R.PTEDUCAT = repmat(round(16 + 2.5 * randn), nv, 1);
        R.CDRSB_bl = repmat(max(0, round(2 * (g - 1 + 0.3 * randn)) / 2), nv, 1);
        t = M / 12;
        R.ADNI_MEM = S.mem0 - 0.05 * t - 0.03 * S.A * t + 0.25 * randn(nv, 1);
        R.ADNI_EF  = S.ef0  - 0.04 * t - 0.03 * S.V * t + 0.3 * randn(nv, 1);
        R.ADNI_EF2 = R.ADNI_EF + 0.2 * randn(nv, 1);
        R.ADNI_LAN = S.lan0 - 0.03 * t + 0.3 * randn(nv, 1);
        R.ADNI_VS  = 0.2 - 0.1 * (g - 1) + 0.5 * randn(nv, 1);
        st = nan(nv, 1);  cl = nan(nv, 1);
        if S.hasPET
            k = [1; find(rand(nv - 1, 1) < 0.45) + 1];
            st(k) = S.A;  cl(k) = S.cl + 2 * t(k) * S.A + 4 * randn(numel(k), 1);
            flip = rand(numel(k), 1) < 0.04;  st(k(flip)) = 1 - S.A;
        end
        R.AMYLOID_STATUS = st;  R.CENTILOIDS = cl;
        w = nan(nv, 1);
        if S.hasWMH
            k = [1; find(rand(nv - 1, 1) < 0.6) + 1];
            w(k) = S.wmh * exp(0.05 * t(k) + 0.08 * randn(numel(k), 1));
        end
        R.TOTAL_WMH = w;
        R.Convert = repmat(double(conv), nv, 1);
        R.ConvertTime = repmat(ct, nv, 1);
        R.onset = onset;
        R.stMCI = repmat(g - 1, nv, 1);
        R.ExportGroup = repmat(g, nv, 1);
        rows{end+1} = R; %#ok<AGROW>
    end
end
T = vertcat(rows{:});
T.AMYLOID_STATUS_bl = first_valid(T.RID, T.AMYLOID_STATUS);
T.CENTILOIDS_bl     = first_valid(T.RID, T.CENTILOIDS);
T.WMH_bl            = first_valid(T.RID, T.TOTAL_WMH);
T = T(:, {'RID', 'M', 'DX_bl', 'DX', 'AGE', 'PTGENDER', 'APOE4', 'PTEDUCAT', 'CDRSB_bl', ...
    'ADNI_MEM', 'ADNI_EF', 'ADNI_EF2', 'ADNI_LAN', 'ADNI_VS', 'AMYLOID_STATUS', 'AMYLOID_STATUS_bl', ...
    'CENTILOIDS', 'CENTILOIDS_bl', 'TOTAL_WMH', 'WMH_bl', 'Convert', 'ConvertTime', 'onset', 'stMCI', 'ExportGroup'});
% dementia (densities only)
id = (rid + (1:nDem))';
cl = 85 + 25 * randn(nDem, 1);  cl(rand(nDem, 1) < 0.12) = 5 + 10 * randn;
wmh = exp(log(9) + 0.9 * randn(nDem, 1));
D.A = table(id, repmat("Dementia", nDem, 1), cl, double(cl > 20), 'VariableNames', {'ID', 'GROUP', 'CENTILOIDS', 'A_STATUS'});
D.W = table(id, repmat("Dementia", nDem, 1), wmh, double(wmh >= 10), 'VariableNames', {'ID', 'GROUP', 'WMH_ML', 'V_STATUS'});
end


function [T, D] = simulate_nacc(NG)
% NG: participants with baseline CU, MCI and dementia
rows = {};  k = 0;  code = [1 3 4];
for g = 1:3
    for s = 1:NG(g)
        k = k + 1;
        S = subject(min(g, 2), 'NACC');
        nv = S.nv;  t = [0; cumsum(0.9 + 0.3 * rand(nv - 1, 1))];
        id = sprintf("NACC%06d", 100000 + k);
        R = table(repmat(id, nv, 1), (1:nv)', 'VariableNames', {'NACCID', 'NACCVNUM'});
        R.FORMVER = repmat(ternary(rand < 0.85, 3, 2), nv, 1);
        R.NACCAGE = floor(S.age - 4 + t);
        dx = repmat(code(g), nv, 1);
        conv = g < 3 && S.convTime <= t(end) && nv > 1;
        ct = NaN;
        if conv
            kc = find(t >= S.convTime, 1);
            dx(kc:end) = code(g + 1);  ct = t(kc);
        end
        R.NACCUDSD = dx;
        R.NACCUDSD_bl = repmat(code(g), nv, 1);
        R.SEX = repmat(1 + S.female, nv, 1);
        R.NACCNE4S = repmat(ternary(rand < 0.05, 9, S.apoe), nv, 1);
        R.EDUC = repmat(round(16 + 2.5 * randn), nv, 1);
        R.CDRSUM = max(0, round(2 * (min(g, 3) - 1 + 0.4 * randn(nv, 1))) / 2);
        R.PHC_MEM = S.mem0 - 0.05 * t - 0.03 * S.A * t + 0.25 * randn(nv, 1);
        R.PHC_EXF = S.ef0  - 0.04 * t - 0.03 * S.V * t + 0.3 * randn(nv, 1);
        R.PHC_LAN = S.lan0 - 0.03 * t + 0.3 * randn(nv, 1);
        am = nan(nv, 1);  cl = nan(nv, 1);  w = nan(nv, 1);
        if S.hasPET, kk = [1; find(rand(nv - 1, 1) < 0.35) + 1]; am(kk) = S.A; end
        if S.hasPET && rand < 0.35, cl(1) = S.cl; end
        if S.hasWMH && rand < 0.6, w(1) = S.wmh; if nv > 2 && rand < 0.15, w(3) = S.wmh * 1.1; end, end
        R.AMYLPET = am;  R.PHC_CENTILOIDS = cl;  R.PHC_WMHVOL_Harmonized = w;
        R.CONVERT = repmat(double(conv), nv, 1);
        R.ConvertTime = repmat(ct, nv, 1);
        R.CensureTime = repmat(t(end), nv, 1);
        rows{end+1} = R; %#ok<AGROW>
    end
end
T = vertcat(rows{:});
T.AMYLPET_bl    = first_valid(T.NACCID, T.AMYLPET);
T.CENTILOIDS_bl = first_valid(T.NACCID, T.PHC_CENTILOIDS);
T.WMH_bl        = first_valid(T.NACCID, T.PHC_WMHVOL_Harmonized);
T = T(:, {'NACCID', 'NACCVNUM', 'FORMVER', 'NACCAGE', 'NACCUDSD', 'NACCUDSD_bl', 'SEX', ...
    'NACCNE4S', 'EDUC', 'CDRSUM', 'PHC_MEM', 'PHC_EXF', 'PHC_LAN', 'AMYLPET', 'AMYLPET_bl', ...
    'PHC_CENTILOIDS', 'CENTILOIDS_bl', 'PHC_WMHVOL_Harmonized', 'WMH_bl', 'CONVERT', 'ConvertTime', 'CensureTime'});
% densities: amyloid from the first Centiloid (any visit filter), WMH from
% the baseline cohorts
grp = ["CU", "MCI", "Dementia"];
B = T(T.NACCVNUM == 1, :);
D.A = table();  D.W = table();
for g = 1:3
    m = B.NACCUDSD_bl == code(g) & ~isnan(B.CENTILOIDS_bl);
    D.A = [D.A; table(B.NACCID(m), repmat(grp(g), sum(m), 1), B.CENTILOIDS_bl(m), double(B.CENTILOIDS_bl(m) > 20), ...
        'VariableNames', {'ID', 'GROUP', 'CENTILOIDS', 'A_STATUS'})];
    m = B.NACCUDSD_bl == code(g) & B.FORMVER == 3 & B.NACCAGE >= 60 & ~isnan(B.WMH_bl) & (B.CensureTime > 0);
    D.W = [D.W; table(B.NACCID(m), repmat(grp(g), sum(m), 1), B.WMH_bl(m), double(B.WMH_bl(m) >= 10), ...
        'VariableNames', {'ID', 'GROUP', 'WMH_ML', 'V_STATUS'})];
end
end


function S = subject(g, cohort)
% Participant-level latent variables
S.age = 72 + 7 * randn;
S.female = rand < 0.55;
S.A = double(rand < ternary(g == 1, 0.30, 0.55));
S.apoe = double(rand < 0.25 + 0.35 * S.A) + double(rand < 0.05 + 0.1 * S.A);
S.cl = ternary(S.A == 1, 70 + 25 * randn, 5 + 10 * randn);
S.wmh = exp(log(4.5) + 0.04 * (S.age - 72) + 0.85 * randn);
S.V = double(S.wmh > 10);
S.mem0 = 1.0 - 0.6 * (g - 1) - 0.2 * S.A * (g - 1) - 0.1 * S.A + 0.5 * randn;
S.ef0  = 0.9 - 0.5 * (g - 1) - 0.25 * S.V - 0.02 * (S.age - 72) + 0.6 * randn;
S.lan0 = 0.9 - 0.5 * (g - 1) + 0.6 * randn;
rate = ternary(g == 1, 0.03, 0.10) * exp(0.9 * S.A + 0.4 * S.V);
S.convTime = -log(rand) / rate;
if strcmp(cohort, 'ADNI')
    S.nv = 1 + min(9, poissrnd(3));
    S.hasPET = rand < 0.85;  S.hasWMH = rand < 0.82;
else
    S.nv = 1 + min(9, poissrnd(2.5));
    S.hasPET = rand < 0.25;  S.hasWMH = rand < 0.18;
end
end


function xb = first_valid(id, x)
[g, ~] = findgroups(id);
xb = nan(size(x));
for k = 1:max(g)
    r = find(g == k);
    v = r(~isnan(x(r)));
    if ~isempty(v), xb(r) = x(v(1)); end
end
end


function rid = long_ids(A)
B = A(A.M == 0, :);
rid = B.RID(-B.onset / 12 > 0);
end


function out = ternary(c, a, b)
if c, out = a; else, out = b; end
end
