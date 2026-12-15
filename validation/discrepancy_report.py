"""Build data/discrepancy_report.csv from data/numbers_recomputed.csv.

Every value that does not agree with the manuscript to the printed digits is
listed with an explanation; the explanations were written after inspecting each
case (see README, section 'Discrepancies').
"""
import csv
import os

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXPLAIN = {
    "T2-1-0.1": ("Table 2 entry zt*(zeta=1, kappa=0.10). Converged recomputation: root 0.0919495802481281218 "
                 "(validation/table2_entry_check.py: bisection in ln zt to |b-a| < 1e-20; 30 and 50 digits; DE step h "
                 "and h/2; curvature methods A and B; all six roots identical to 22 digits; residual R_hat = 1.0e-22). "
                 "The value lies 4.2e-7 below the rounding boundary 0.09195, so the value rounded half-up to four "
                 "decimals is 0.0919. Cause of the printed 0.0920 not established: the code of the original submission "
                 "stores the same root (0.09194958024812813) and a six-decimal reference value 0.091950, whose "
                 "four-decimal rounding is 0.0920 (consistent with double rounding, and with the other 17 entries); "
                 "the process by which the table was typeset could not be verified.",
                 "Corrected 0.0920 -> 0.0919 in Table 2 of the revised manuscript (numerical correction, AC)."),
    "BEC-10pct-0.1": ("The manuscript says the law holds to 10% only for alpha <~ 5e-6 at zeta = 0.1; the "
                      "recomputed threshold (largest alpha below the first point of a 1201-point log grid where the deviation "
                      "exceeds 10%) is 4.0e-6, consistent with the approximate statement.", "None."),
    "pion-1.4MeV": ("1.45 MeV from the 10% threshold alpha = 0.0105 at zeta = 1 (criterion |law/R - 1| < 0.1); "
                    "consistent with '1.4 MeV'. With the alternative criterion |R/law - 1| < 0.1 one would get 1.9 MeV.",
                    "Optional: state the criterion ('the law overestimates R by less than 10%')."),
    "Rkappa-dev": ("alpha is not specified in App. B; the deviation is 1.5e-7, 1.8e-7, 2.5e-7, 4.5e-7 at "
                   "alpha = 0.25, 0.5, 1, 2 and grows with gamma as stated.", "Optional: state alpha (e.g. alpha = 0.5)."),
    "local-exp": ("The fitted exponent depends on the alpha window; 0.50000015 for alpha in [1e-14, 1e-13].",
                  "None."),
}
rows = list(csv.DictReader(open(os.path.join(ROOT, "data", "numbers_recomputed.csv"))))
out = []
for r in rows:
    if r["agrees_to_printed_digits"] == "Y" and r["id"] not in EXPLAIN:
        continue
    ex, corr = EXPLAIN.get(r["id"], ("Not yet explained - inspect.", "To be decided."))
    out.append({"Item": f'{r["id"]} ({r["location"]}): {r["quantity"]}', "Original value": r["manuscript_value"],
                "Recomputed value": r["recomputed_value"], "Abs. difference": r["abs_diff"],
                "Rel. difference": r["rel_diff"], "Uncertainty": "< 1e-12 relative (quadrature, see precision_study.csv)",
                "Agrees to printed digits": r["agrees_to_printed_digits"], "Explanation": ex,
                "Required manuscript correction": corr})
with open(os.path.join(ROOT, "data", "discrepancy_report.csv"), "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
    w.writeheader(); w.writerows(out)
print(f"{len(out)} entries in data/discrepancy_report.csv "
      f"({sum(1 for o in out if o['Agrees to printed digits'] == 'N')} not agreeing to printed digits)")
