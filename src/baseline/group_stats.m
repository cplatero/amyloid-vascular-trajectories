function s = group_stats(T, mask)
% GROUP_STATS
%   Descriptive statistics (mean/SD or %) for one subgroup of a
%   harmonized cross-sectional table (see LOAD_ADNI_CROSS_TABLE /
%   LOAD_NACC_CROSS_TABLE), replicating STAT_FLOAT + STAT_FLOAT_WU from
%   the original cognitionWU_Amyloid_WMH_ADNI.m / _NACC.m scripts.
%
%   s = GROUP_STATS(T, mask)
%
%   INPUTS
%     T    : harmonized table (see LOAD_ADNI_CROSS_TABLE / LOAD_NACC_CROSS_TABLE)
%     mask : logical row selector
%
%   OUTPUT
%     s : struct with fields N, Age_m/sd, Sex_pct, APOE4_pct, Educ_m/sd,
%         CDRSB_m/sd, MEM_m/sd, EF_m/sd, EF2_m/sd, LAN_m/sd, VS_m/sd,
%         WMH_m/sd. Percentages (Sex_pct, APOE4_pct) use only the
%         non-missing rows as the denominator (matches the NACC APOE4
%         validity convention; ADNI/NACC Sex has no missing coding).
%
%   Author: Carlos Platero (UPM), with the collaboration of Claude (Anthropic)
% -------------------------------------------------------------------------

Tm = T(mask, :);
s.N = height(Tm);

[s.Age_m, s.Age_sd]     = mean_sd(Tm.Age);
[s.Educ_m, s.Educ_sd]   = mean_sd(Tm.Educ);
[s.CDRSB_m, s.CDRSB_sd] = mean_sd(Tm.CDRSB);
[s.MEM_m, s.MEM_sd]     = mean_sd(Tm.MEM);
[s.EF_m, s.EF_sd]       = mean_sd(Tm.EF);
[s.EF2_m, s.EF2_sd]     = mean_sd(Tm.EF2);
[s.LAN_m, s.LAN_sd]     = mean_sd(Tm.LAN);
[s.VS_m, s.VS_sd]       = mean_sd(Tm.VS);
[s.WMH_m, s.WMH_sd]     = mean_sd(Tm.WMH);

s.Sex_pct   = 100 * mean(double(Tm.Sex_Female), 'omitnan');
s.APOE4_pct = 100 * mean(double(Tm.APOE4_pos), 'omitnan');

end

function [m, sd] = mean_sd(x)
m  = mean(x, 'omitnan');
sd = std(x, 'omitnan');
end
