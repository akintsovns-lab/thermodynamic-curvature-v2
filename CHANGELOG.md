# Changelog

## v2.0.0 (2026-12, revision 1 of NPB-D-26-02640) — not yet deposited

New package, written from scratch for the revision.

* Written independently of the code of the original submission (releases v1.0.0 and
  v1.0.1; public at https://github.com/NewArtY/thermodynamic-curvature, Zenodo concept
  doi:10.5281/zenodo.23746821). No code from v1 is used. The archive first supplied as
  "existing code" (relativistic-statistic v1.0.1) belongs to a different paper (an Annals
  of Physics review; Zenodo doi:10.5281/zenodo.21383735) and was not used.
* The numbers quoted in the manuscript (104 entries) were recomputed and compared with the
  printed values (`data/numbers_recomputed.csv`, `data/discrepancy_report.csv`).
  `validation/compare_with_v1_values.py` compares the 20 quantities that v1 also stores
  (`data/figures_numbers.json` of release v1.0.1); the largest relative difference is 3.2e-10.
* Table 2, zt*(zeta=1, kappa=0.10): converged recomputation gives 0.091949580248...;
  corrected 0.0920 -> 0.0919 in the revised manuscript (numerical correction;
  `validation/table2_entry_check.py`). The cause of the printed value is not established.
* Added `validation/reference_convergence.py` (convergence of the 100-digit references)
  and `validation/methods_AB_table.py` (per-point A/B differences);
  `npbgeom/moments.py` gained the test hook `T_EXTRA` (0 in production).
* Two independent curvature methods (Eq. (R) determinant, method A; Christoffel →
  Riemann → Ricci, method B) and a cancellation-free determinant; absolute differences are
  reported.
* Numerical statements of the paper ("Numerical results" 1–5 and the status table) are
  re-run by `validation/numerical_statements.py`, with method, precision, grid and run time.
* Symbolic checks (sympy) of the convention, the virial identity, the flat examples, the
  rigidity statement, the second-order Tsallis cancellation and the dilute van der Waals
  curvature (new in the revision).
* Precision study (long double; mpmath at 30, 50, 80 digits).
* Figures 1–4 regenerated (PDF, PNG and the plotted data as CSV); Tables 1–2 regenerated
  as LaTeX.
* Axis labels distinguish the Fisher–Rao curvature (R̂^FR, Figs. 1–2) from the
  susceptibility curvature (R̂^χ, Figs. 3–4), as in the revised text.
* No thermofractal module: the q(N) test proposed in Sec. 6.2 of the revised paper was not
  performed.
* Packaging for submission (13 Dec 2026): `tables/make_tables.py` also writes
  machine-readable tables (`tables/out/*.csv`, printed and unrounded values), and formats
  values below 0.01 with five decimals, so that all cells of the generated Tables 1–2 equal
  the printed tables (before, z̃*(ζ = 10, κ = 0.01) was written as 0.000656 instead of the
  printed 0.00066; the value itself is unchanged). Added `docs/TABLE2_CORRECTION.md`,
  `MANIFEST.csv`, the data-layout section of the README and pytest result files in `logs/`.
* Final targeted corrections (13 Dec 2026, no change of any computed value): the descriptions of
  the deep-dilute checks in `validation/reproduce_numbers.py` and the docstring of
  `npbgeom.deformed.tsallis_dilute_check` now state that the checks are made for the FD branch
  (a = +1) of -a R_hat gbar^4 (escort: gbar^3); `equation_code_mapping.csv` says the same and
  writes the density of Eq. (33) as rho_0 = z A_1; the docstring of
  `tests/test_curvature.py::test_flat_cases` now matches the dimensions it tests (D = 3);
  manuscript page numbers in `figure_table_manifest.csv` updated to the final layout. The whole
  package was re-run from a fresh extraction (logs below); earlier logs were removed from the
  package because they predate these changes.
  Added `validation/table2_step_control.py` (stored control of the quadrature step for the
  Table 2 entry check; its output was previously quoted without a stored log).
* Final limited corrections (14 Dec 2026, no change of any computed value): the docstring of
  `npbgeom.deformed.crossover_ratio` states that the density in the crossover condition,
  Eq. (35), is rho_* = rho_0(beta, gamma_*) = z A_1, the Maxwell-Juettner reference density at
  the crossover (gamma_* = alpha_* - zeta); `equation_code_mapping.csv` says the same, and its
  Eq. (30) row names the coefficient linear in the formal exchange parameter a. The validation
  scripts print paths relative to the package root, and `run_all.py` echoes commands as
  `python3 ...`, so the logs no longer contain absolute paths of the machine (the pytest header
  still prints its rootdir and interpreter; see the README). The whole package was re-run
  (logs below); the round-4 logs were removed.
