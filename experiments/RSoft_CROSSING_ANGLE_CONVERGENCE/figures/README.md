# Crossing study figures

Each numbered stem has a 300 dpi PNG, path-based SVG, vector PDF with embedded TrueType fonts, and CSV. The CSV keeps the source table and its physical row number where a point can be traced to a single source row. Multiple configurations may share the same angle. Angle axes use numeric degrees. Figures 6, 9, 13 and 14 also use native mesh spacing, port distance or named board categories where appropriate.

| Figure | Subject and evidence |
| --- | --- |
| 01 | Fundamental, full positive-angle observations from the P2 nominal and supplemental pairs, P1 0.18 µm, and P0 0.10 µm |
| 02 | The same coverage for BeamPROP three-scalar-mode sums and FullWAVE six-vector-overlap readouts |
| 03 | 0.25°–5° BeamPROP nominal, supplemental and configuration-control results |
| 04 | The 5°–90° candidate engineering models and native observations. BeamPROP and FullWAVE retain distinct solver segments |
| 05 | P0 and final P1 mesh-specific observations. The two dense-grid traces join adjacent observed samples as a visual guide |
| 06 | P0 mesh response at 45°, 60°, 75° and 90°. The 0.30/0.32 µm rows remain incident-quality failures. The 0.12→0.10 µm adjacent-grid screen is distinct from full numerical convergence. The P3 port audit supplies the 45° readout span |
| 07 | Final P1 comparison with the frozen v1.0 curve. Historical native nodes and v1.0 engineering interpolation have distinct symbols |
| 08 | P2 local guided-mode observations and four grid/step controls near 7.5°–7.75°. The control configurations change the order of the two samples |
| 09 | P4 representative solver observations and 40° FullWAVE port-distance comparison, including the final 0.12 µm paired result. P4 treats the 45° BeamPROP result as historical context. The common calibrated modal comparison remains unavailable |
| 10 | Native within-solver fundamental-minus-guided differences |
| 11 | Directional crosstalk from the P2 nominal sweep and P1 0.18 µm center readouts. Open inverted triangles show configuration-specific resolution thresholds. BeamPROP P4 remains unavailable |
| 12 | Eight model forms and leave-angle-out residuals for the primary solver segments. The CSV also includes secondary segments, blocked validation, edge stress and training metrics |
| 13 | Mean, median, P95, P99 and maximum of the five archived board budgets. A cross in the margin marks a missing v2.0 full-board hybrid. The CSV keeps the straight-angle partial scenario and the unknown absolute budget |
| 14 | Contribution means, available sensitivity ranges, and directional candidate lookup coverage. A stress bar requires finite ordered bounds that bracket the mean for the full reported budget population. The CSV records the eligibility of each interval and preserves the source bounds |

## Regenerate

Run from the repository root with Python 3 and Matplotlib, NumPy and pandas installed.

    python -B experiments/RSoft_CROSSING_ANGLE_CONVERGENCE/figures/scripts/plot_closeout.py

Use `--only 8 12` to select figures. Before integration, repeat `--stage-root stage=path` to point at separate experiment directories for `p0`, `p1`, `p2`, `p3`, `p4`, `p6` and `board`. The root is the experiment directory containing the numbered phases in each worktree.

Source limitations, including candidate-only FullWAVE normalization and the lack of calibrated board crosstalk, are retained when plotting. A numerical zero in figure 14 is observed coverage of zero events with a candidate. Missing dB values stay blank.

To verify the formats and refresh the checksum inventory, install Pillow and PyMuPDF and run from the repository root.

    python -B experiments/RSoft_CROSSING_ANGLE_CONVERGENCE/figures/scripts/verify_closeout_figures.py --manifest experiments/RSoft_CROSSING_ANGLE_CONVERGENCE/figures/figure_checksums.csv
