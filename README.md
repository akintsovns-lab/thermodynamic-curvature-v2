# Code and data for NPB-D-26-02640 (revision 1)

*Thermodynamic curvature of relativistic ideal gases: flatness, the second virial
coefficient and deformed statistics* — N. S. Akintsov, A. P. Nevecheria, S. N. Andreev,
Qing-Hua Qin. Submitted to Nuclear Physics B.

This package recomputes the numbers, tables and figures of the revised manuscript
(`figure_table_manifest.csv` lists each item with its script), runs the numerical
statements classified as [N] in its status table (Table C.3) and the symbolic checks
behind several [A] statements, and records how well each value agrees with the printed
one. Version 2.0.0. **It accompanies the submission and has not been deposited or
published anywhere; it has no DOI.** Public deposition and the licence are subject to
the authors' approval (see `LICENSE_PROPOSAL.md`).

The manuscript itself (clean, highlighted and latexdiff versions, LaTeX sources, Response
to Reviewer 1) is in the companion archive
`NPB-D-26-02640_Revised_Manuscript_Submission_Package.zip`; it is not repeated here.
Equation, figure, table and section numbers in this package are those of the FINAL
revised manuscript. `MANIFEST.csv` lists every file with its size, SHA-256 and category.

The code of the original submission (v1.0.x) is a separate, independently written
package: https://github.com/NewArtY/thermodynamic-curvature, Zenodo concept DOI
10.5281/zenodo.23746821 (MIT licence; releases v1.0.0, doi:10.5281/zenodo.23746822, and
v1.0.1, doi:10.5281/zenodo.23772747). No code from it is used here;
`validation/compare_with_v1_values.py` compares the two outputs, using
`data/figures_numbers.json` of release v1.0.1 (set `V1_DATA` to that file).

## Installation

```bash
python3 -m venv .venv && . .venv/bin/activate
pip install -r requirements.txt          # or: conda env create -f environment.yml
```
Tested with Python 3.13.18 on Linux x86_64 (numpy 2.5.3, mpmath 1.3.0, sympy 1.14.0,
matplotlib 3.11.2, pytest 9.1.1). The long-double back end needs an x86-64 build of numpy
in which `np.longdouble` is 80-bit extended precision; on platforms where it is not, use
the mpmath back end (`back="mp"`).

## Running

```bash
python3 run_all.py --quick        # tests + coarse grids (~ a few minutes)
python3 run_all.py --full         # everything, as used for the manuscript
python3 run_all.py --figures      # Figures 1-4 only
python3 run_all.py --tables       # Tables 1-2 only
python3 run_all.py --validation   # numbers, numerical statements, precision, symbolic, discrepancies
python3 -m pytest -q              # unit tests only
```
Each run writes a time-stamped log to `logs/`. The log of the run that produced the data
in this package is included.

## Conventions

* Units: T = 1 in all reduced quantities; c = ħ = k_B = 1. Physical curvatures in fm³ use
  ħc = 197.3269804 MeV fm.
* Coordinates: (β, γ) with γ = −βμ, y = βε + γ; for a single species the code works by
  default in the affine coordinates (β, α), α = γ + βm = (m − μ)/T, which avoid infrared
  cancellation near condensation. The change is affine with unit Jacobian, so R is
  unchanged.
* Curvature sign: R is the Ricci scalar of differential geometry (unit sphere: R = +2);
  Ruppeiner's convention is R_Rup = −R. In this convention FD < 0, BE > 0.
* Reduced curvature: R = (2π²/(g_s T³)) R̂(ζ, z̃), ζ = m/T, z̃ = e^{(μ−m)/T}.
* Notation of the revision: R̂^FR for Boltzmann–Gibbs gases (Fisher–Rao/Ruppeiner metric),
  R̂^χ for Tsallis and Kaniadakis gases (susceptibility metric). The code computes the same
  Hessian curvature in both cases; the distinction is one of interpretation.

## Package layout

| Path | Content |
|---|---|
| `npbgeom/occupations.py` | master occupation (3), deformed exponentials (4), derivatives up to n''' |
| `npbgeom/domain_checks.py` | existence window (8), normal-phase and Tsallis-bracket checks |
| `npbgeom/moments.py` | double-exponential quadrature of φ and its derivatives (long double / mpmath) |
| `npbgeom/metric_curvature.py` | Eq. (9) (method A), Christoffel→Ricci (method B), cancellation-free determinant |
| `npbgeom/curvature.py` | `R_hat(...)`, the reduced curvature for all statistics |
| `npbgeom/flatness_rigidity.py` | symbolic checks of Prop. 1–2, Cor. 1 and the convention |
| `npbgeom/virial.py` | Prop. 3, Ξ, r₀, B₂, Υ, dilute van der Waals curvature |
| `npbgeom/bec.py` | condensation amplitude Γ_B, limits, thresholds, ground state |
| `npbgeom/antiparticles.py` | pair gases, μ*, hadron-gas examples |
| `npbgeom/deformed.py` | C(q), C_e(q), K(κ), z̃*, crossover |
| `validation/` | scripts writing `data/*.csv` |
| `figures/`, `tables/` | one script per figure (`make_fig01.py`…`make_fig04.py`); `make_tables.py` for Tables 1–2 |
| `tests/` | pytest suite |

`equation_code_mapping.csv` maps each equation and statement to its function and check;
`figure_table_manifest.csv` maps scripts to outputs.

## Data layout

* **Input data:** none. The package reads no external data file; every parameter grid,
  precision and tolerance is set in the scripts (and recorded in the outputs). The only
  optional input is the v1 output `figures_numbers.json` for
  `validation/compare_with_v1_values.py` (not shipped; set `V1_DATA`).
* **Generated numerical results:** `figures/out/*.csv` (data of every plotted curve),
  `tables/out/*.csv` (Tables 1–2, printed and unrounded values), `data/numbers_recomputed.csv`.
* **Validation results:** `data/numerical_verification.csv`, `data/symbolic_checks.csv`,
  `data/precision_study.csv`, `data/reference_convergence.csv`,
  `data/methods_AB_agreement.csv`, `data/table2_entry_check.csv`,
  `data/compare_with_v1_values.csv`, `data/discrepancy_report.csv`, test results in `logs/`.
* **Final figures and tables:** `figures/out/fig*.pdf|png` (the files used in the
  manuscript render identically), `tables/out/*.tex` (cell values identical to the
  printed Tables 1 and 2).
* **Logs:** `logs/` holds the logs of the runs actually performed (see Runtime).

## Results files

* `data/numbers_recomputed.csv` — the numbers quoted in the manuscript (104 entries), printed vs
  recomputed value.
* `data/numerical_verification.csv` — the [N] statements: method, precision, grid, number
  of points, run time, PASS/FAIL.
* `data/symbolic_checks.csv` — sympy checks.
* `data/precision_study.csv` — digits achieved at each working precision, against
  references at 100 working digits (Δt = 1/256).
* `data/reference_convergence.csv` — convergence of those references: Δt doubled, all
  t-ranges extended by one unit, 120 working digits (largest relative change 8e-92).
* `data/methods_AB_agreement.csv` — methods A and B at six points, 40 digits: absolute
  differences, relative differences where R_A ≠ 0, and the mixed tolerance
  1e-25·max(1, |R_A|) used by the unit test.
* `data/discrepancy_report.csv` — every difference between printed and recomputed values,
  with explanation and whether a correction is required.

## Known discrepancies

See also `docs/TABLE2_CORRECTION.md`.

One printed value of the original submission was corrected: Table 2, z̃* at ζ = 1,
κ = 0.10, printed as 0.0920. `validation/table2_entry_check.py` re-determines it by
bisection in ln z̃ (stopping criterion |b − a| < 1e-20) at 30 and 50 working digits, with
the default DE step h and h/2, and with curvature methods A (Eq. (9)) and B
(Christoffel → Ricci): all six roots are 0.0919495802481281218, the residual is
R̂ = 1.0e-22 with both methods, and the root lies 4.2e-7 below the rounding boundary
0.09195; rounded half-up to four decimals it is 0.0919. **The revised manuscript prints
0.0919 (numerical correction, AC).** The cause of the printed 0.0920 is not established:
the code of the original submission stores the same root and a six-decimal reference
value 0.091950, whose four-decimal rounding is 0.0920, which is consistent with a double
rounding, but how the table was typeset could not be verified.
`data/numbers_recomputed.csv` keeps the value of the original submission in its
`manuscript_value` column, so this entry is still listed there as not agreeing; all other
differences are explained in `data/discrepancy_report.csv` (definitions of thresholds and
fit windows that the text leaves open).

* `data/table2_entry_check.csv` — the six root determinations.
* `data/compare_with_v1_values.csv` — comparison with the values stored by the v1 code
  (20 common quantities, worst relative difference 3.2e-10; the revised CSV stores ten
  significant digits).

## Not included

* The thermofractal test proposed in Sec. 6.2 (curvature of q-Bose/q-Fermi gases with a
  hierarchy-dependent q(N)) was not performed; there is no thermofractal module.
* A licence file: the licence is to be chosen by the authors (see `LICENSE_PROPOSAL.md`).

## Runtime and logs of the runs performed

* `logs/run_all_full_20261214-000637.log` — full run of the final package (14 Dec 2026, after
  the final limited corrections), started in a directory from which all earlier logs had been
  removed: 14 steps, all exit status 0, about 25 min in total (sum of step times) on one core of
  an x86-64 Linux machine. All data files in `data/`, `figures/out/` and `tables/out/` are the
  outputs of this run, except `data/compare_with_v1_values.csv`, which needs the v1 output file
  and is not part of `run_all.py`; it was produced by a separate run logged in
  `logs/compare_with_v1_values_20261214-002330.log` (V1_DATA = `data/figures_numbers.json`
  of release v1.0.1; 20 common quantities, largest relative difference 3.18e-10).
* `logs/pytest_20261214-002319.log` and `logs/pytest_results_20261214-002319.xml` — the
  unit-test run (verbose output and JUnit XML) on the same directory: 115 passed.
* `logs/table2_step_control_20261214-002330.log` — `validation/table2_step_control.py`
  (not part of `run_all.py`): R̂ at z̃ = 0.0919 with coarse and default quadrature steps and
  both curvature methods, a control for the Table 2 entry check.
* The outputs of this run equal those of the previous full run of the revision (13 Dec 2026) apart from the run-time columns.
  The four figures render identically (100 dpi) to the figure files of the revised
  manuscript. Earlier logs are not included.
* The environment lines that pytest prints (its rootdir and interpreter, in the pytest log and
  in step 1 of the full-run log, and the path of the written XML file at the end of the pytest
  log) contain directories of the machine on which the run was made. This is environment information only; the package uses no absolute paths and no
  file outside the package (except the optional V1_DATA file named above).

Most of the run time is spent in the multiple-precision scans.
