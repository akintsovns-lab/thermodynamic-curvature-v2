"""Test cases shared by precision_study.py and reference_convergence.py."""
import mpmath as mp

from npbgeom.occupations import Statistics as S

mp.mp.dps = 110  # exact rationals (q = 6/5, ...) at the precision of the references

CASES = [("FD, zeta=1, alpha=1", S("bg", 1), 1, 1),
         ("BE, zeta=1, alpha=1e-8", S("bg", -1), 1, mp.mpf("1e-8")),
         ("Tsallis-BE q=6/5, zeta=1, alpha=3", S("tsallis", -1, q=mp.mpf(6) / 5), 1, 3),
         ("Kaniadakis-BE kappa=3/20, zeta=1, alpha=1/2", S("kaniadakis", -1, kappa=mp.mpf(3) / 20), 1, mp.mpf(1) / 2),
         ("Tsallis-FD q=6/5, m=0, gamma=1e4 (deep dilute)", S("tsallis", 1, q=mp.mpf(6) / 5), 0, 10 ** 4)]
