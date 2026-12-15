# Table 2 correction: z̃*(ζ = 1, κ = 0.10), printed 0.0920, corrected to 0.0919 (numerical correction, AC)

**Calculation.**
- Conventions: Kaniadakis Bose occupation, Eq. (3) with σ = κ = 0.10 and a = −1; ζ = m/T = 1; z̃ = e^((μ−m)/T); z̃* is the activity at which R̂ of Eqs. (9)–(10) changes sign.
- Script: `validation/table2_entry_check.py`. Log: the full run `logs/run_all_full_20261214-000637.log` (step "table2 entry").
- It uses Eqs. (3), (9) and (10) of the paper.
- The root R̂(z̃) = 0 was found by bisection in ln z̃ until |b − a| < 10⁻²⁰ (60 steps).
- Six configurations were run: 30 and 50 working digits × DE step h and h/2, with curvature method A (Eq. (9)), plus method B (Christoffel/Ricci) at 30 and 50 digits.

**Result.**
- All six configurations give z̃* = 0.09194958024812812180. The spread is 0 to 22 digits, and the residual is R̂ = 1.0 × 10⁻²² at the root.
- The root lies 4.2 × 10⁻⁷ below the rounding boundary 0.09195, so the four-decimal value is **0.0919**.
- Two controls show that the step size really enters the calculation (`validation/table2_step_control.py`, log `logs/table2_step_control_20261214-002330.log`, 30 digits). At z̃ = 0.0919 the default step gives R̂ = −1.3634 × 10⁻⁵; the coarse steps h = 1/2 and 1/4 change it by 4.8 × 10⁻³ and 1.6 × 10⁻⁶. At the default step, methods A and B agree to 1.5 × 10⁻³⁰. (Round 3 quoted this agreement as 10⁻³²; that run was not stored, so the control was re-run and the stored value is given here.)

**Cause of the printed value: not established.**
- The original code (github.com/NewArtY/thermodynamic-curvature, release v1.0.1) stores the same root, 0.09194958024812813, in `data/figures_numbers.json`, next to a "report" value 0.09195.
- Its `make_figures.py` holds a dictionary of "reference values from an independent verification run" with the six-decimal value 0.091950. Rounded half-up to four decimals, that value gives 0.0920; the 15 Table 2 entries that this dictionary covers all round to the printed values.
- This is consistent with a double rounding (0.0919496 → 0.091950 → 0.0920), but how the table was actually typeset could not be verified. The code of an earlier, longer version of the manuscript (Annals review, compared by `compare_old_code.py` of v1) gives 0.0919516 for this entry, but its values for κ = 0.15 and 0.2 do not match the printed table, so it is not the source either.
- The change is therefore described as a **numerical correction**, not as a demonstrated rounding error. The corrected value was not chosen to match any earlier run; it is the four-decimal half-up rounding of the converged root.

**Correction.**
- Table 2 of the revised manuscript prints 0.0919, highlighted and tagged AC (p. 28). Appendix B (p. 37) and the Guide describe it as a correction following a converged recomputation. The same value is in the regenerated `tables/out/table2_zstar.tex` and in `data/table2_entry_check.csv`.
- The Response to Reviewer 1 explains the change in its AC section, with the evidence above. `changes_list.csv`, `data/discrepancy_report.csv`, the README and the CHANGELOG use the same wording.
- `data/numbers_recomputed.csv` keeps 0.0920 as the *original* manuscript value, by design, so that the discrepancy stays documented.

**Scope.** The other 17 entries of Table 2 agree with the recomputation. No other number, equation or statement depends on this entry.

Generated outputs: `data/table2_entry_check.csv`, `tables/out/table2_zstar.csv`, `tables/out/table2_zstar.tex`.
