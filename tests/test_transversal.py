import unittest
from fractions import Fraction
from itertools import combinations, permutations

from transversal.core import (
    bip_split, circulant_steps, clique_split, expected_count,
    hamilton_by_missing, matching_by_missing, matching_moments,
    mc_hamilton_clique, min_degree, p_hamilton_bip_indep,
    p_hamilton_bip_shared, p_hamilton_clique_indep,
    p_hamilton_clique_shared, p_matching_bip, p_matching_clique,
    p_pattern_clique_indep, rotating_bip, threshold,
)


def brute_matching_by_missing(graphs, n):
    m = n // 2
    counts = [0] * (m + 1)

    def rec(vs, edges):
        if not vs:
            for perm in permutations(range(m)):
                miss = sum(1 for e, c in zip(edges, perm) if e not in graphs[c])
                counts[miss] += 1
            return
        v = vs[0]
        for i in range(1, len(vs)):
            rec(vs[1:i] + vs[i + 1:], edges + [(v, vs[i])])

    rec(list(range(n)), [])
    return counts


def brute_hamilton_by_missing(graphs, n):
    counts = [0] * (n + 1)
    for tail in permutations(range(1, n)):
        seq = (0,) + tail
        edges = [(min(seq[i], seq[(i + 1) % n]),
                  max(seq[i], seq[(i + 1) % n])) for i in range(n)]
        for perm in permutations(range(n)):
            miss = sum(1 for e, c in zip(edges, perm) if e not in graphs[c])
            counts[miss] += 1
    return counts


class TestFamilies(unittest.TestCase):
    def test_min_degrees(self):
        self.assertEqual(min_degree(clique_split(8, 4), 8), 2)
        self.assertEqual(min_degree(bip_split(8, 4), 8), 3)
        self.assertEqual(min_degree(rotating_bip(8, 4), 8), 4)
        self.assertEqual(min_degree(clique_split(12, 6), 12), 4)

    def test_base_obstruction_parity(self):
        # n divisible by 4: both parts odd, no base transversal matching
        self.assertEqual(matching_by_missing(clique_split(8, 4), 8)[0], 0)
        self.assertEqual(matching_by_missing(bip_split(8, 4), 8)[0], 0)
        # n = 6: parts even, base matching exists inside the cliques
        self.assertGreater(matching_by_missing(clique_split(6, 3), 6)[0], 0)
        # Hamilton obstruction holds for every even n
        self.assertEqual(hamilton_by_missing(clique_split(6, 6), 6)[:2], [0, 0])
        self.assertEqual(hamilton_by_missing(bip_split(8, 8), 8)[:2], [0, 0])

    def test_rotating_base_already_transversal(self):
        self.assertGreater(matching_by_missing(rotating_bip(8, 4), 8)[0], 0)
        self.assertGreater(hamilton_by_missing(rotating_bip(6, 6), 6)[0], 0)

    def test_circulant_n6_no_transversal_matching(self):
        self.assertEqual(matching_by_missing(circulant_steps(6, 3), 6)[0], 0)


class TestCountingDP(unittest.TestCase):
    def test_matching_dp_vs_brute(self):
        for fn in (clique_split, bip_split, rotating_bip, circulant_steps):
            self.assertEqual(matching_by_missing(fn(6, 3), 6),
                             brute_matching_by_missing(fn(6, 3), 6))

    def test_hamilton_dp_vs_brute(self):
        for fn in (clique_split, rotating_bip):
            self.assertEqual(hamilton_by_missing(fn(6, 6), 6),
                             brute_hamilton_by_missing(fn(6, 6), 6))

    def test_missing_parity(self):
        cm = matching_by_missing(clique_split(8, 4), 8)
        self.assertEqual([cm[k] for k in (0, 2, 4)], [0, 0, 0])  # odd only
        ch = hamilton_by_missing(clique_split(8, 8), 8)
        self.assertTrue(all(ch[k] == 0 for k in range(9) if k % 2))
        cb = matching_by_missing(bip_split(8, 4), 8)
        self.assertEqual([cb[k] for k in (0, 2, 4)], [0, 0, 0])

    def test_total_counts(self):
        # all matchings x colour bijections: 105 * 24 for n = 8
        self.assertEqual(sum(matching_by_missing(clique_split(8, 4), 8)), 2520)
        # directed cycles from 0: 7! ; colour bijections 8!
        self.assertEqual(sum(hamilton_by_missing(clique_split(8, 8), 8)),
                         5040 * 40320)

    def test_expected_count_at_p1(self):
        cm = matching_by_missing(rotating_bip(8, 4), 8)
        self.assertEqual(expected_count(cm, Fraction(1)), 2520)
        self.assertEqual(expected_count(cm, Fraction(0)), cm[0])


class TestExactProbabilities(unittest.TestCase):
    def test_matching_formulas_vs_enumeration(self):
        # shared clique n=8: enumerate all 2^15 cross-edge subsets
        a, b, p = 5, 3, Fraction(1, 10)
        edges = [(x, y) for x in range(a) for y in range(b)]
        total = Fraction(0)
        for mask in range(1 << len(edges)):
            k = bin(mask).count("1")
            if k >= 1:
                total += p ** k * (1 - p) ** (len(edges) - k)
        self.assertEqual(total, p_matching_clique(8, p, "shared"))

    def test_hamilton_shared_vs_enumeration(self):
        a, b, p = 5, 3, Fraction(1, 5)
        edges = [(x, y) for x in range(a) for y in range(b)]
        total = Fraction(0)
        for mask in range(1 << len(edges)):
            present = [edges[i] for i in range(len(edges)) if mask >> i & 1]
            ok = any(x1 != x2 and y1 != y2
                     for (x1, y1), (x2, y2) in combinations(present, 2))
            if ok:
                k = len(present)
                total += p ** k * (1 - p) ** (len(edges) - k)
        self.assertEqual(total, p_hamilton_clique_shared(8, p))

    def test_probability_endpoints(self):
        for fn in (lambda p: p_matching_clique(8, p, "indep"),
                   lambda p: p_hamilton_clique_shared(8, p),
                   lambda p: p_hamilton_bip_indep(8, p),
                   lambda p: p_hamilton_clique_indep(8, p)):
            self.assertEqual(fn(Fraction(0)), 0)
            self.assertEqual(fn(Fraction(1)), 1)

    def test_indep_beats_shared(self):
        p = Fraction(1, 20)
        self.assertGreater(p_matching_clique(8, p, "indep"),
                           p_matching_clique(8, p, "shared"))
        self.assertGreater(p_hamilton_clique_indep(8, p),
                           p_hamilton_clique_shared(8, p))
        self.assertGreater(p_hamilton_bip_indep(8, p),
                           p_hamilton_bip_shared(8, p))

    def test_matching_formula_guard(self):
        with self.assertRaises(ValueError):
            p_matching_clique(6, Fraction(1, 2), "shared")

    def test_threshold_ratio_about_colour_count(self):
        # matching: 4 colours, shared/indep p_half ratio near 4
        ratio = (threshold(lambda p: p_matching_clique(8, p, "shared")) /
                 threshold(lambda p: p_matching_clique(8, p, "indep")))
        self.assertTrue(3.5 < ratio < 4.0)
        # Hamilton: 8 colours, ratio near 8 but below it
        ratio_h = (threshold(lambda p: p_hamilton_clique_shared(8, p)) /
                   threshold(lambda p: p_hamilton_clique_indep(8, p)))
        self.assertTrue(6.5 < ratio_h < 8.0)

    def test_threshold_scaling_n_squared_shared(self):
        # parity family: n^2 * p_half roughly constant (shared Hamilton)
        vals = [n * n * threshold(lambda p, n=n: p_hamilton_clique_shared(n, p))
                for n in (8, 12)]
        self.assertTrue(all(7.5 < v < 9.5 for v in vals))


class TestMomentsAndPatterns(unittest.TestCase):
    def test_moments_match_expected_count(self):
        p = Fraction(1, 20)
        cm = matching_by_missing(clique_split(8, 4), 8)
        for model in ("indep", "shared"):
            ex, ex2 = matching_moments(clique_split(8, 4), 8, p, model)
            self.assertEqual(ex, expected_count(cm, p))
            # Paley-Zygmund lower bound below the exact probability
            self.assertLessEqual(ex * ex / ex2, p_matching_clique(8, p, model))

    def test_second_moment_shared_larger(self):
        # same mean, shared model has larger variance (positive correlation)
        p = Fraction(1, 20)
        _, ex2_i = matching_moments(clique_split(8, 4), 8, p, "indep")
        _, ex2_s = matching_moments(clique_split(8, 4), 8, p, "shared")
        self.assertGreater(ex2_s, ex2_i)

    def test_pattern_ordering(self):
        p = Fraction(1, 50)
        perm = p_pattern_clique_indep(8, p, list(range(8)))
        half = p_pattern_clique_indep(8, p, [0, 0, 0, 0, 1, 1, 1, 1])
        same = p_pattern_clique_indep(8, p, [0] * 8)
        self.assertGreater(perm, half)
        self.assertGreater(half, same)
        # a prescribed permutation is harder than mere existence
        self.assertLess(perm, p_hamilton_clique_indep(8, p))

    def test_mc_cross_check(self):
        exact = float(p_hamilton_clique_shared(8, Fraction(14, 100)))
        self.assertAlmostEqual(mc_hamilton_clique(8, 0.14, "shared"),
                               exact, delta=0.03)


if __name__ == "__main__":
    unittest.main()
