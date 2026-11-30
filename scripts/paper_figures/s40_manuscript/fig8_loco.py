#!/usr/bin/env python3
"""Leave-one-craton-out test of Eq. 4: held-out garnet Fe3+/SumFe estimates vs measured values (three panels).

(a) Slave samples estimated with Eq. 4 refitted on Siberia + Kaapvaal (+ the 8 experiments) only; (b) Siberian samples
with Eq. 4 refitted on Slave + Kaapvaal only; (c) Kaapvaal samples with Eq. 4 refitted on Slave + Siberia only
(dT_match = +10 C, low-T level recalculated in each fold). Filled = held-out fold, open = released full fit, joined by
tie-lines. The 4 Slave error-group samples (blue + red) are omitted (n = 19 Slave shown).
Input: loco_per_sample.csv (loco_estimates.py). House style: scripts/paper_figures/unified.py of Peridotite_p-T-fO2
(set REPO; read-only).    REPO=/path/to/Peridotite_p-T-fO2 python3 fig_loco.py
"""
import os, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent
REPO = Path(os.environ.get("REPO", "/tmp/loco_repo"))
os.environ.setdefault("PAPER_FIG_OUT", str(HERE))
sys.path.insert(0, str(REPO / "scripts" / "paper_figures"))
from unified import *                      # noqa: E402,F401  house style (fonts, colours, sizes)
from matplotlib.ticker import FormatStrFormatter  # noqa: E402
from matplotlib.transforms import offset_copy     # noqa: E402

d = pd.read_csv(HERE / "loco_per_sample.csv")
d = d[~d.error_group].reset_index(drop=True)          # Slave error groups omitted (19 of 23 Slave shown)
XM = r'Garnet Fe$^{3{+}}$/$\Sigma$Fe, measured'
YE = r'Garnet Fe$^{3{+}}$/$\Sigma$Fe, estimated'
PANELS = [("a", "Slave", "o", SLAVE, MS_KEY), ("b", "Siberia", "s", SIB, MS_KEY), ("c", "Kaapvaal", "^", KAA, 5.3)]
TITLE = {"Slave": "Slave held out", "Siberia": "Siberia held out", "Kaapvaal": "Kaapvaal held out"}
FS_STAT = 7.0


def pct(s, col, tol):
    return round(100 * float(((s[col] - s.measured).abs() <= tol + 1e-9).mean()))


def sgn(x):
    return M(f"{x:+.3f}") if abs(x) >= 0.0005 else "0.000"


W, H = COL2, 65.5                      # CMP double column, one row
L, B, AW, GAP = 14.0, 10.5, 50.0, 4.5
lim = 0.18
for k, (let, cr, mk, col, ms) in enumerate(PANELS):
    if k == 0:
        fig = newfig(W, H); ax = axmm(fig, W, H, L, B, AW, AW)
    else:
        ax = axmm(fig, W, H, L + k * (AW + GAP), B, AW, AW)
    s = d[d.craton == cr]
    ax.fill_between([0, lim], [-0.05, lim - 0.05], [0.05, lim + 0.05], color=GREEN_OUTER, lw=0, zorder=0)
    ax.fill_between([0, lim], [-0.02, lim - 0.02], [0.02, lim + 0.02], color=GREEN_INNER, lw=0, zorder=0)
    ax.plot([0, lim], [0, lim], color='0.35', lw=LW_ONE, zorder=1)
    for _, r in s.iterrows():           # tie-line: released full fit -> held-out fold
        ax.plot([r.measured, r.measured], [r.est_released, r.est_heldout], color='0.25', lw=LW_THIN, zorder=2)
    ax.scatter(s.measured, s.est_released, s=S_STD, marker=mk, facecolors='white', edgecolors=col, linewidths=0.8, zorder=2.5)
    ax.scatter(s.measured, s.est_heldout, s=S_STD, marker=mk, c=col, edgecolors='k', linewidths=EW_STD, zorder=3)
    ax.set_xlim(0, lim); ax.set_ylim(0, lim)
    ax.set_xticks(np.arange(0, lim + 1e-9, 0.05)); ax.set_yticks(np.arange(0, lim + 1e-9, 0.05))
    ax.xaxis.set_major_formatter(FormatStrFormatter('%.2f')); ax.yaxis.set_major_formatter(FormatStrFormatter('%.2f'))
    minor(ax)
    if k == 0:
        ax.set_ylabel(YE)
    else:
        ax.set_yticklabels([])
    if k == 1:
        ax.set_xlabel(XM)
    letter(ax, let, dx_mm=0.0)
    ax.text(0.075, 1, f"{TITLE[cr]} (n = {len(s)})", transform=offset_copy(ax.transAxes, fig=fig, y=1.2 / 25.4 * 72,
            units='points'), ha='left', va='bottom', fontsize=FS_LABEL, clip_on=False)
    # statistics: held out (full fit), lower right (empty in every panel)
    bias_h = (s.est_heldout - s.measured).mean(); bias_r = (s.est_released - s.measured).mean()
    lines = [(r"$\pm$0.02", f"{pct(s,'est_heldout',.02)} ({pct(s,'est_released',.02)}) %"),
             (r"$\pm$0.05", f"{pct(s,'est_heldout',.05)} ({pct(s,'est_released',.05)}) %"),
             ("mean", f"{sgn(bias_h)} ({sgn(bias_r)})")]
    ax.text(0.97, 0.03, "\n".join(f"{lab}  {val}" for lab, val in lines), transform=ax.transAxes, ha='right',
            va='bottom', multialignment='right', fontsize=FS_STAT, linespacing=1.35, zorder=20)
    # s40: semi-transparent white box removed (it left a pale rectangle over the 0.05 band and hid markers)
    if k == 0:                          # compact key, panel a only
        h = [Line2D([], [], marker='o', ls='', mfc='0.35', mec='k', mew=EW_STD, ms=MS_KEY, label='held out'),
             Line2D([], [], marker='o', ls='', mfc='white', mec='0.35', mew=0.8, ms=MS_KEY, label='full fit')]
        ax.legend(handles=h, loc='upper left', fontsize=FS_STAT, borderaxespad=0.5, handletextpad=0.2,
                  labelspacing=0.3, frameon=False)
fig.savefig(HERE / 'Fig_LOCO.png', dpi=600)   # s40: 600 dpi like the other figures
fig.savefig(HERE / 'Fig_LOCO.pdf')
print('wrote', HERE / 'Fig_LOCO.png', HERE / 'Fig_LOCO.pdf')
