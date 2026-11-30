# Manuscript s40 figure scripts (30 Nov 2026)

Layout-only redraws of Figs 1, 4 and 8 for manuscript version s40_polish. They use the same data as v1.0-manuscript. Fig. 9 uses the unchanged `scripts/paper_figures/fig9_fo2_measured.py`.

- `fig1.py`: copy of `paper_figures/fig1.py` with the "Siberian" label offset changed from (4, -8) to (9, -8), so it no longer covers a locality symbol. Run it with `PYTHONPATH=<repo>/scripts`.
- `fig4_experiments_cr.py` + `run_fig4.py`: the Fig. 4 script used for manuscript s38/s39 (natural_T_cut 1110 °C), with its support modules (`unified.py`, `load.py`, `common.py`, `make_fig05_weightcircles.py`). Changes:
  - the right-hand off-scale run label (−228) is moved down beside its arrow;
  - "high-Cr xenoliths" now sits below the dotted line;
  - the weight key is spaced wider;
  - `unified.letter_title` draws bold letters without parentheses.
- `fig8_loco.py` + `loco_per_sample.csv`: the leave-one-craton-out figure, now at 600 dpi with no semi-transparent box behind the statistics.

Set `PAPER_FIG_REPO` (or `REPO` for fig8) to a v1.0-manuscript checkout and `PAPER_FIG_OUT` to an output folder.
