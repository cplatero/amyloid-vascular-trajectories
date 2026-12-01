function p = compare_pvalues(T, maskMinus, maskPlus)
% COMPARE_PVALUES
%   Two-group statistical comparison for a harmonized cross-sectional
%   table (see LOAD_ADNI_CROSS_TABLE / LOAD_NACC_CROSS_TABLE),
%   replicating COMPARE_FEATURES + COMPARE_FEATURES_WU from the original
%   cognitionWU_Amyloid_WMH_ADNI.m / _NACC.m scripts: continuous
%   variables are compared with a two-sided Wilcoxon rank-sum
%   (Mann-Whitney) test, binary variables with a chi-squared test on the
%   contingency table.
%
%   p = COMPARE_PVALUES(T, maskMinus, maskPlus)
%
%   INPUTS
%     T          : harmonized table
%     maskMinus  : logical row selector for the "negative"/reference group
%     maskPlus   : logical row selector for the "positive"/comparison group
%
%   OUTPUT
%     p : struct with fields Age, Educ, CDRSB, MEM, EF, EF2, LAN, VS
%         (rank-sum p-values) and APOE4, Sex (chi-squared p-values)
%
%   Author: Carlos Platero (UPM), with the collaboration of Claude (Anthropic)
% -------------------------------------------------------------------------

p.Age   = ranksum_safe(T.Age(maskMinus),   T.Age(maskPlus));
p.Educ  = ranksum_safe(T.Educ(maskMinus),  T.Educ(maskPlus));
p.CDRSB = ranksum_safe(T.CDRSB(maskMinus), T.CDRSB(maskPlus));
p.MEM   = ranksum_safe(T.MEM(maskMinus),   T.MEM(maskPlus));
p.EF    = ranksum_safe(T.EF(maskMinus),    T.EF(maskPlus));
p.EF2   = ranksum_safe(T.EF2(maskMinus),   T.EF2(maskPlus));
p.LAN   = ranksum_safe(T.LAN(maskMinus),   T.LAN(maskPlus));
p.VS    = ranksum_safe(T.VS(maskMinus),    T.VS(maskPlus));

p.APOE4 = chi2_safe(T.APOE4_pos(maskMinus), T.APOE4_pos(maskPlus));
p.Sex   = chi2_safe(double(T.Sex_Female(maskMinus)), double(T.Sex_Female(maskPlus)));

end

function pval = ranksum_safe(x, y)
x = x(~isnan(x));
y = y(~isnan(y));
if isempty(x) || isempty(y)
    pval = NaN;
else
    pval = ranksum(x, y);
end
end

function pval = chi2_safe(x, y)
x = x(~isnan(x));
y = y(~isnan(y));
if isempty(x) || isempty(y)
    pval = NaN;
    return;
end
group1 = zeros(length(x), 1);
group2 = ones(length(y), 1);
[~, ~, pval] = crosstab([group1; group2], [x; y]);
end
