#!/usr/bin/env python3
"""Equatorial column of a run log: water vapour partial pressure against the IAPWS liquid and ice saturation curves, per level.
python3 icecheck.py LOG ITER [LOG ITER ...]"""
import re, sys, numpy as np
TC, PC, TT, PT = 647.096, 220.64, 273.16, 6.11657e-3
def pl(T):
    tau = 1 - T / TC; a = (-7.85951783, 1.84408259, -11.7866497, 22.6807411, -15.9618719, 1.80122502)
    return PC * np.exp(TC / T * (a[0]*tau + a[1]*tau**1.5 + a[2]*tau**3 + a[3]*tau**3.5 + a[4]*tau**4 + a[5]*tau**7.5))
def pi(T):
    th = T / TT; a = (-0.212144006e2, 0.273203819e2, -0.610598130e1); b = (0.333333333e-2, 0.120666667e1, 0.170333333e1)
    return PT * np.exp(sum(x * th**y for x, y in zip(a, b)) / th)
args = sys.argv[1:]
for path, it in zip(args[::2], args[1::2]):
    L = open(path, errors="replace").read().splitlines()
    h = [n for n, l in enumerate(L) if re.search(r"Column profile .* equator, iter %s\b" % it, l)][-1]
    print("==", path, "iter", it)
    print("   i   z[km]     T[K]     p[bar]   q_H2O    q_cld    q_ice   e/p_liq  e/p_ice   phase")
    for l in L[h + 2:]:
        f = l.split()
        if len(f) < 11 or not f[0].isdigit(): break
        T, p, R, q = float(f[2]), float(f[3]), float(f[5]), float(f[6])
        e = q * 8314.46 / (18.015 * R) * p
        if T < 300:
            ice = "%8.3f" % (e / pi(T)) if T < TT else "       -"   # ice saturation only below the triple point
            print("%4s %7.2f %8.1f %10.5f %8.4f %8.4f %8.4f %8.3f %s   %s" % (f[0], float(f[1]), T, p, q, float(f[8]), float(f[9]),
                  e / pl(T), ice, f[10]))
