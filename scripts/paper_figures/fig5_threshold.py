"""Manuscript Fig. 5 (s35_lowT onwards): sweep of the dT_match threshold on the Eq. 4 scale (v2 method: fitted
level folded into Eq. 4, flat level below 1124 C), scored on the 19 Slave calibration samples outside the error
groups. Ported from figures_v8_lowT/code/fig5_threshold_v8.py (same sweep, same 0.25 C step); on this branch
the pipeline already carries the level, so dt_match_c is the Eq. 4-scale threshold itself.

Window: -25 to +50 C (Stephanie, 30 Nov 2026, manuscript s39; was -25 to +75 C). The window only sets the
plotted/scored range; the adopted dT_match (+10 C, params.fe3.dt_match_c) is unchanged.

Usage:  python3 scripts/paper_figures/fig5_threshold.py   (output: $PAPER_FIG_OUT, default scripts/paper_figures/out)
"""
from common import *

DT_LO, DT_HI, DT_STEP = -25.0, 50.0, 0.25


def draw_fig5_threshold(df, adopted=None):
    """Fig. 5 from the pipeline table df: dT_match sweep, adopted value marked."""
    adopted = float(PARAMS.fe3.dt_match_c if adopted is None else adopted)
    keep = PARAMS.fe3.dt_match_c
    base, meas, blue, red, rem = mf._error_groups(df)
    xs = np.round(np.arange(DT_LO, DT_HI + 0.001, DT_STEP), 2)
    s = calib.dt_sweep(df, 0.0, 0.0, dts=list(xs), mask=rem); s['dmatch'] = xs
    sa = calib.dt_sweep(df, 0.0, 0.0, dts=[adopted], mask=rem).iloc[0]
    PARAMS.fe3.dt_match_c = keep
    s.drop(columns=['dt']).to_csv(os.path.join(OUTD, 'Fig5_threshold_sweep.csv'), index=False)
    W, H = COL1, 84; fig = newfig(W, H)
    ax = axmm(fig, W, H, 15.5, 11.0, 55.0, 58.0); ax2 = ax.twinx()
    ax.set_zorder(ax2.get_zorder() + 1); ax.patch.set_visible(False)
    ax.axhline(0, color='0.55', lw=LW_THIN, zorder=1)
    ax.axvline(adopted, ymax=105/130, color='0.35', lw=LW_THIN, ls=(0, (3, 2)), zorder=1)
    ax.plot(s.dmatch, s['mean'], color='k', lw=LW_MAIN, zorder=5)
    ax2.plot(s.dmatch, 100 * s.p05, color=G05, lw=LW_MAIN, ls=(0, (4, 1.6)), zorder=3)
    ax2.plot(s.dmatch, 100 * s.p02, color=G02, lw=LW_MAIN, zorder=4)
    ax.set_xlim(DT_LO, DT_HI); ax.set_ylim(-0.05, 0.075)
    ax.set_xlabel('\u0394T$_\\mathrm{match}$ threshold (\u00b0C)')
    ax.set_ylabel('Mean Fe$^{3{+}}$/\u03a3Fe, estimated \u2212 measured', labelpad=3)
    yt = [-0.04, -0.02, 0, 0.02, 0.04]; ax.set_yticks(yt); ax.set_yticklabels([M(f'{v:.2f}') for v in yt])
    ax.xaxis.set_major_locator(MultipleLocator(25)); ax.xaxis.set_minor_locator(MultipleLocator(5)); ax.yaxis.set_minor_locator(MultipleLocator(0.01))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: M(f'{v:.0f}')))
    ax2.set_ylim(-5, 125); ax2.set_yticks(range(0, 101, 20)); ax2.set_ylabel('Success rate (%)', labelpad=3)
    ax.tick_params(axis='y', right=False, which='both')
    ax2.plot([adopted], [100 * sa.p02], marker='o', ms=4.5, mfc='white', mec=G02_T, mew=LW_RING, zorder=8)
    ax.text(adopted + 1.5, 0.073, M(f'{adopted:.0f} \u00b0C: {100*sa.p02:.0f} % \u00b10.02,\n{100*sa.p05:.0f} % \u00b10.05'),
            fontsize=FS_ANNOT, color=G02_T, ha='left', va='top', zorder=9, linespacing=1.15)
    hs = [Line2D([], [], color='k', lw=LW_MAIN, label='mean (estimated \u2212 measured)'),
          Line2D([], [], color=G02, lw=LW_MAIN, label='% within \u00b10.02'),
          Line2D([], [], color=G05, lw=LW_MAIN, ls=(0, (4, 1.6)), label='% within \u00b10.05'),
          Line2D([], [], color='0.35', lw=LW_THIN, ls=(0, (3, 2)), label=M(f'adopted \u0394T$_\\mathrm{{match}}$ ({adopted:.0f} \u00b0C)'))]
    ax.legend(handles=[hs[0], hs[3], hs[1], hs[2]], loc='lower center', bbox_to_anchor=((W/2-15.5)/55.0, 1.01), ncol=2, fontsize=FS_KEY, columnspacing=1.0, handlelength=1.8)
    top = s.p02.max(); at_top = s.dmatch[s.p02 == top]
    zero = s.iloc[s['mean'].abs().argsort().iloc[0]]
    st = dict(window=[DT_LO, DT_HI], step=DT_STEP, adopted=adopted, n=int(sa.n), p02=float(sa.p02), p05=float(sa.p05),
              mean=float(sa['mean']), p02_max=float(top), p02_max_range=[float(at_top.min()), float(at_top.max())],
              p05_max=float(s.p05.max()), mean_zero_at=float(zero.dmatch))
    log('fig5_threshold', st); print('Fig5 threshold', st)
    return fig, pxsize(W, H)


if __name__ == '__main__':
    import make_paper_figures as m
    from pathlib import Path
    fp = PARAMS.fe3
    assert fp.wz07_correction == "cr2o3", "v2 method (Eq. 4 with the Cr2O3 term) expected"
    level, pivot = fp.cr_a + fp.dt_match_c, fp.cr_pivot_c
    table = m.calculate_at_match_level(level, pivot, Path(OUTD))
    f, px = draw_fig5_threshold(table); f.savefig(os.path.join(OUTD, 'Fig5_threshold.pdf')); save(f, 'Fig5_threshold.png', px)
