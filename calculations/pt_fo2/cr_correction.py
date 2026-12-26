"""
cr_correction.py
----------------
Calibration correction of TA98 - WZ07 that depends on TA98 temperature (Eq. 4; no-Cr version, adopted 26 Dec 2026
for the revised manuscript and this public release). The module keeps its historical name and function signatures.

The correction
==============
For a sample with two-pyroxene temperature T_TA98 (deg C), the calibration part of the thermometer discrepancy is

    T_TA98 >= 1124 C:  C(T) = a + b*t,      t = min(T_TA98, 1394) - T_pivot
    T_TA98 <  1124 C:  C(T) = D_low        (flat, no slope)

    a      = -92.97 +- 2.92 deg C  (CR_A_FIT, the joint WLS intercept at the pivot; the level is folded into Eq. 4)
    b      = -0.3262 +- 0.0456 deg C/deg C
    T_pivot = 1207.02 deg C (median TA98 of the 23 screened Slave calibration samples, as in v7)
    D_low  = -113.24 deg C (CR_D_LOW: mean TA98 - T_WZ07(measured Fe3+) of the 8 screened Slave, Siberia and
             Kaapvaal samples with TA98 < 1124 C, outside the fit exclusions; scripts/fit_cr_correction.py)

i.e.  T_WZ07corr = T_WZ07 + C(T) = T_WZ07 - 92.97 - 0.326*t    (TA98 >= 1124 C)
      T_WZ07corr = T_WZ07 - 113.24                            (TA98 <  1124 C)

The correction does not depend on garnet Cr2O3. The optional ``cr2o3`` arguments of the functions below are
accepted for compatibility with earlier call signatures and are ignored.

Garnet Fe3+/SumFe is raised from the 0.01 starting value in 0.001 steps until

    T_TA98 - T_WZ07corr <= dT_match = +10 deg C

The pipeline subtracts -C(T) from WZ07 (fe3_correction.wz07_offset) and stops at dt_match_c = +10
(params.Fe3Params).

Where it is applied
===================
Downstream of the screens: pipeline.run_full_pipeline computes cations and P-T, then applies the analytical-quality
screen (Nimis and Grutter 2010), the four-phase requirement, T_TA98 > 900 deg C and the three equilibrium screens
(screening.py; all on uncorrected temperatures, so they do not depend on this correction), and only then iterates
garnet Fe3+/SumFe with this correction (fe3_correction.iterate_garnet_fe3). Pressures and TA98 temperatures are
unchanged; only the iterated garnet Fe3+/SumFe and fO2 change.

Validity range and clamping
===========================
The fit is constrained over T_TA98 1124-1394 deg C (natural samples 1124-1366 deg C; the two 1400 deg C
Matjuschkin runs 1394.1-1394.2 deg C). Above 1394 deg C the temperature is HELD AT THE LIMIT (never extrapolated):

    t  = min(T_TA98, 1394) - T_pivot   (below 1124 C the flat D_low applies instead)

and the sample is flagged (flags(); cr_correction_flags.csv written by scripts/paper_figures/make_paper_figures.py,
one row per flagged iterated sample with SampleID, Craton, screen_pass, T_TA98, garnet_Cr2O3 and the boolean
columns no_Cr, Cr_low, Cr_high, T_low, T_high). T_low marks the flat low-T level. The Cr_low, Cr_high and no_Cr
columns are kept for compatibility with earlier flag files; they no longer affect the correction. Of the 424 fully
screened xenoliths, 231 have T_TA98 < 1124 deg C and 6 have T_TA98 > 1394 deg C.

Derivation (scripts/fit_cr_correction.py reproduces every coefficient from the pipeline table)
==========================================================================================
1. Natural samples: the screened Slave calibration (23) and Siberia + Kaapvaal validation (26) xenoliths
   (after the analytical-quality, four-phase, T > 900 deg C and equilibrium screens) with
   D = T_TA98 - T_WZ07(measured garnet Fe3+), level_anchor.discrepancy_measured.
   Kept: T_TA98 >= 1120 deg C, excluding the four error-group samples (14-107, MX044, MX088, MX104) and the
   Udachnaya outlier Uv-50-04  ->  n = 37 (15 Slave, 13 Kaapvaal, 9 Siberia).
   Below ~1120 deg C the natural discrepancies bend below the trend and are not used.
2. Experiments: the 8 Matjuschkin et al. (2014) flank-method runs, each with its paper sigma_i
   (scripts/weighted_thermometer_regression.py).
3. Joint weighted least squares (statsmodels WLS, weights 1/sigma^2, fixed scale):
       y = a*nat + e*exp + b*t
   natural sigma = 17.43 deg C (residual SD of the natural-only fit); the experiments get their own level e
   (+38 +- 30 deg C), so they constrain only the slope. The WLS intercept a is -92.97 +- 2.92 deg C (CR_A_FIT);
   b is the slope above (chi2 = 52.3 for 45 points).
   The WLS intercept is the adopted level (folded into Eq. 4); dT_match = +10 C is unchanged.
4. Below 1124 C (the lower end of the fit range) the natural discrepancies bend below the trend, so a flat
   level D_low = mean D of the 8 screened natural samples with TA98 < 1124 C (outside FIT_EXCLUDED) is used.
   The natural samples alone give the same coefficients within error (a = -93.04, b = -0.320 +- 0.052).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

# Coefficients. b, the WLS intercept CR_A_FIT and the low-T level CR_D_LOW are from
# scripts/fit_cr_correction.py (joint natural n = 37 + 8 Matjuschkin runs, no Cr term; 8 low-T natural samples).
CR_A_FIT = -92.96712145334378       # deg C, joint WLS intercept at the pivot
CR_A_FIT_SE = 2.9158681622663685    # 1 sigma of the WLS intercept
CR_A = CR_A_FIT                     # deg C, adopted level at the pivot (folded into Eq. 4)
CR_A_SE = CR_A_FIT_SE
CR_B = -0.32621360800029425         # deg C per deg C
CR_B_SE = 0.04562874695675593
CR_PIVOT = 1207.0242233332644       # deg C
CR_MIN, CR_MAX = 1.3, 9.8           # wt%, kept for the compatibility flag columns only (not used by the correction)
T_MIN, T_MAX = 1124.0, 1394.0       # deg C, validity range (held at the limit above; flat D_low below)
CR_D_LOW = -113.24224691422943      # deg C, flat C(T) below T_LOW (mean of the 8 low-T natural samples)
T_LOW = 1124.0                      # deg C, flat level below this TA98
DT_MATCH = 10.0                     # deg C, adopted dT_match on the Eq. 4 scale (level folded in)
NATURAL_T_MIN_FIT = 1120.0          # deg C, natural samples used in the fit
FIT_EXCLUDED = ("14-107", "MX044", "MX088", "MX104", "Uv-50-04")


def _coef(fp=None):
    if fp is None:
        return CR_A, CR_B, CR_PIVOT, T_MIN, T_MAX
    return fp.cr_a, fp.cr_b, fp.cr_pivot_c, fp.cr_tmin_c, fp.cr_tmax_c


def _low(fp=None):
    """(D_low, T_low): the flat low-T level and the TA98 below which it applies (D_low None = no flat branch)."""
    if fp is None:
        return CR_D_LOW, T_LOW
    return getattr(fp, "cr_d_low_c", None), getattr(fp, "cr_low_t_c", T_LOW)


def cr_term(T_ta98, cr2o3=None, fp=None):
    """C(T) - a (deg C): b*t with T held at T_MAX above the validity range for TA98 >= T_low, and
    D_low - a (flat) below T_low.

    ``cr2o3`` is accepted for compatibility with earlier call signatures and is ignored."""
    a, b, piv, tlo, thi = _coef(fp)
    d_low, t_low = _low(fp)
    T = np.asarray(T_ta98, dtype=float)
    t = np.clip(T, tlo, thi) - piv
    out = b * t
    if d_low is not None:
        out = np.where(T < t_low, d_low - a, out)
    out = np.asarray(out, dtype=float)
    return out if out.ndim else float(out)


def predicted_discrepancy(T_ta98, cr2o3=None, fp=None):
    """C(T): TA98 - WZ07 expected from calibration alone (deg C); a + b*t, or D_low below T_low."""
    return _coef(fp)[0] + cr_term(T_ta98, cr2o3, fp)


def corrected_wz07(T_wz07, T_ta98, cr2o3=None, fp=None):
    """T_WZ07corr = T_WZ07 + C(T_TA98) (deg C); Fe3+ is raised until T_TA98 - T_WZ07corr <= dT_match."""
    return np.asarray(T_wz07, dtype=float) + predicted_discrepancy(T_ta98, cr2o3, fp)


def flags(df, fp=None):
    """Per-sample range flags (True = T held at the limit, flat low-T level, or a Cr column set for
    compatibility; only T_low and T_high affect the correction)."""
    tlo, thi = _coef(fp)[3:]
    clo, chi = (fp.cr_min_wt, fp.cr_max_wt) if fp is not None else (CR_MIN, CR_MAX)
    T = pd.to_numeric(df["T_TA98"], errors="coerce")
    cr = pd.to_numeric(df["garnet_Cr2O3"], errors="coerce") if "garnet_Cr2O3" in df else pd.Series(np.nan, index=df.index)
    f = pd.DataFrame({"SampleID": df["SampleID"] if "SampleID" in df else df.index,
                      "Craton": df["Craton"] if "Craton" in df else None,
                      "screen_pass": df["screen_pass"] if "screen_pass" in df else None,
                      "T_TA98": T, "garnet_Cr2O3": cr})
    f["no_Cr"] = cr.isna()
    f["Cr_low"] = cr < clo
    f["Cr_high"] = cr > chi
    f["T_low"] = T < tlo
    f["T_high"] = T > thi
    f["flag"] = f[["no_Cr", "Cr_low", "Cr_high", "T_low", "T_high"]].any(axis=1)
    return f


def write_flags(df, path, fp=None):
    """Write the flagged rows (iterated samples only) to ``path``; return the counts per flag."""
    it = df["XFe3_gt_iter"].notna() if "XFe3_gt_iter" in df else pd.to_numeric(df["T_TA98"], errors="coerce").notna()
    f = flags(df, fp)[it.values]
    f[f.flag].to_csv(path, index=False)
    return {k: int(f[k].sum()) for k in ["no_Cr", "Cr_low", "Cr_high", "T_low", "T_high", "flag"]} | {"n_iterated": int(len(f))}
