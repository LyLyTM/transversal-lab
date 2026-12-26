"""Benchmark tables for transversal-lab (exact Fractions unless noted)."""
import math
import time
from fractions import Fraction

from transversal.core import (
    bip_split, circulant_steps, clique_split, expected_count,
    hamilton_by_missing, matching_by_missing, matching_moments,
    mc_hamilton_clique, min_degree, p_hamilton_bip_indep,
    p_hamilton_bip_shared, p_hamilton_clique_indep,
    p_hamilton_clique_shared, p_matching_bip, p_matching_clique,
    p_pattern_clique_indep, rotating_bip, threshold,
)


def table1():
    print("== 1. Families: min degree and base transversal counts ==")
    for n in (6, 8, 10, 12):
        for name, fn in (("clique-split", clique_split), ("bip-split", bip_split),
                         ("rotating-bip", rotating_bip),
                         ("circulant", circulant_steps)):
            gm, gh = fn(n, n // 2), fn(n, n)
            cm = matching_by_missing(gm, n)
            line = (f"n={n:2d} {name:13s} delta={min_degree(gm, n):2d} "
                    f"base matchings={cm[0]:8d}")
            if n <= 8 or fn in (clique_split, bip_split):
                ch = hamilton_by_missing(gh, n)
                line += f" base Hamilton={ch[0]:10d}"
            print(line)


def table2():
    print("\n== 2. Structures by #missing edges, clique-split n=8 ==")
    print("matching:", matching_by_missing(clique_split(8, 4), 8))
    print("hamilton:", hamilton_by_missing(clique_split(8, 8), 8))
    print("matching bip-split:", matching_by_missing(bip_split(8, 4), 8))
    print("hamilton bip-split:", hamilton_by_missing(bip_split(8, 8), 8))


def table3():
    print("\n== 3. Exact P(exists), clique-split n=8 ==")
    print("p      match-shared match-indep  ham-shared  ham-indep")
    for p in (Fraction(1, 200), Fraction(1, 100), Fraction(1, 50),
              Fraction(1, 20), Fraction(1, 10), Fraction(1, 5)):
        print(f"{float(p):.3f}  {float(p_matching_clique(8, p, 'shared')):.4f}"
              f"       {float(p_matching_clique(8, p, 'indep')):.4f}"
              f"      {float(p_hamilton_clique_shared(8, p)):.4f}"
              f"     {float(p_hamilton_clique_indep(8, p)):.4f}")


def table4():
    print("\n== 4. p_half scaling (bisection on exact P) ==")
    print("matching clique: n, shared, indep, ratio, n^2*shared, n^3*indep")
    for n in (8, 12, 16, 20):
        s = threshold(lambda p, n=n: p_matching_clique(n, p, "shared"))
        i = threshold(lambda p, n=n: p_matching_clique(n, p, "indep"))
        print(f"n={n:2d} {s:.5f} {i:.5f} ratio={s/i:.2f} "
              f"n^2 s={n*n*s:.2f} n^3 i={n**3*i:.2f}")
    print("hamilton clique: n, shared, indep, ratio, n^2*shared, n^3*indep")
    for n in (6, 8, 10, 12):
        s = threshold(lambda p, n=n: p_hamilton_clique_shared(n, p))
        i = threshold(lambda p, n=n: p_hamilton_clique_indep(n, p))
        print(f"n={n:2d} {s:.5f} {i:.5f} ratio={s/i:.2f} "
              f"n^2 s={n*n*s:.2f} n^3 i={n**3*i:.2f}")


def table5():
    print("\n== 5. Threshold sharpness n=8: p10 / p50 / p90 ==")
    for name, fn in (("match clique shared",
                      lambda p: p_matching_clique(8, p, "shared")),
                     ("match clique indep",
                      lambda p: p_matching_clique(8, p, "indep")),
                     ("ham clique shared",
                      lambda p: p_hamilton_clique_shared(8, p)),
                     ("ham clique indep",
                      lambda p: p_hamilton_clique_indep(8, p))):
        vals = [threshold(fn, t) for t in (0.1, 0.5, 0.9)]
        print(f"{name:20s} {vals[0]:.5f} {vals[1]:.5f} {vals[2]:.5f} "
              f"p90/p10={vals[2]/vals[0]:.1f}")


def table6():
    print("\n== 6. Clique-split vs bip-split p_half ==")
    for n in (8, 12, 16):
        print(f"n={n:2d} match shared clique="
              f"{threshold(lambda p, n=n: p_matching_clique(n, p, 'shared')):.5f} "
              f"bip={threshold(lambda p, n=n: p_matching_bip(n, p, 'shared')):.5f} "
              f"ham shared clique="
              f"{threshold(lambda p, n=n: p_hamilton_clique_shared(n, p)):.5f} "
              f"bip={threshold(lambda p, n=n: p_hamilton_bip_shared(n, p)):.5f} "
              f"ham indep bip="
              f"{threshold(lambda p, n=n: p_hamilton_bip_indep(n, p)):.5f}")


def table7():
    print("\n== 7. Expected #structures vs P(exists), clique n=8 ==")
    cm = matching_by_missing(clique_split(8, 4), 8)
    ch = hamilton_by_missing(clique_split(8, 8), 8)
    for p in (Fraction(1, 100), Fraction(1, 50), Fraction(1, 20),
              Fraction(1, 10)):
        print(f"p={float(p):.3f} E[match]={float(expected_count(cm, p)):10.2f} "
              f"P={float(p_matching_clique(8, p, 'shared')):.4f}  "
              f"E[ham]={float(expected_count(ch, p)):12.1f} "
              f"P={float(p_hamilton_clique_shared(8, p)):.4f}")


def table8():
    print("\n== 8. Second moment / Paley-Zygmund, matching clique n=8 ==")
    for model in ("shared", "indep"):
        for p in (Fraction(1, 100), Fraction(1, 50), Fraction(1, 20)):
            ex, ex2 = matching_moments(clique_split(8, 4), 8, p, model)
            print(f"{model:6s} p={float(p):.3f} E={float(ex):8.3f} "
                  f"PZ bound={float(ex*ex/ex2):.4f} "
                  f"P exact={float(p_matching_clique(8, p, model)):.4f}")


def table9():
    print("\n== 9. Prescribed colour patterns, clique indep n=8, p=1/50 ==")
    p = Fraction(1, 50)
    for name, seq in (("permutation 01234567", list(range(8))),
                      ("half 00001111", [0, 0, 0, 0, 1, 1, 1, 1]),
                      ("alternating 01010101", [0, 1] * 4),
                      ("constant 00000000", [0] * 8)):
        print(f"{name:22s} P(realised)="
              f"{float(p_pattern_clique_indep(8, p, seq)):.4f}")
    print(f"{'mere existence':22s} P="
          f"{float(p_hamilton_clique_indep(8, p)):.4f}")


def table10():
    print("\n== 10. Monte Carlo cross-check + count exponent ==")
    print("MC shared p=0.14:", mc_hamilton_clique(8, 0.14, "shared"),
          "exact", round(float(p_hamilton_clique_shared(8, Fraction(14, 100))), 4))
    print("MC indep p=0.02:", mc_hamilton_clique(8, 0.02, "indep", trials=2000),
          "exact", round(float(p_hamilton_clique_indep(8, Fraction(2, 100))), 4))
    # log E[#Hamilton] / (n log n) at scaled p, clique-split
    for n in (6, 8, 10):
        ch = hamilton_by_missing(clique_split(n, n), n)
        for label, p in (("p=1/n", Fraction(1, n)),
                         ("p=1/n^2", Fraction(1, n * n))):
            e = float(expected_count(ch, p))
            print(f"n={n:2d} {label:7s} E={e:14.1f} "
                  f"logE/(n log n)={math.log(e)/(n*math.log(n)):.3f}")


if __name__ == "__main__":
    t0 = time.time()
    for fn in (table1, table2, table3, table4, table5, table6, table7,
               table8, table9, table10):
        fn()
    print(f"\ntotal {time.time()-t0:.1f}s")
