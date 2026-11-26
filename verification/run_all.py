"""Run every verification script.  Requires only Python 3.8+ (no packages)."""

import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import check_certificates, check_modular, check_power_series, check_numerics

STEPS = [
    ("Algebraic certificates (Section 3, Appendix C)", check_certificates.main),
    ("Modular equations and multipliers (Section 4, Appendix A)",
     check_modular.main),
    ("Independent power-series checks (Sections 2-4)", check_power_series.main),
    ("High-precision numerical cross-checks", check_numerics.main),
]

if __name__ == '__main__':
    start = time.time()
    for title, fn in STEPS:
        print(f"\n== {title} ==")
        fn()
    print(f"\nAll checks passed in {time.time() - start:.1f} s.")
