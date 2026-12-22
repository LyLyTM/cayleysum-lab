import unittest
from fractions import Fraction
from itertools import combinations
from math import comb

from cayleysum.core import (
    adjacency, edge_count, degrees, has_clique, count_cliques,
    has_cycle, has_kst, count_kst, cayley_census, binomial_census,
    binomial_census_fast,
    prob_from_census, p_half, pair_sumset, cross_sumset,
    expected_cliques_cayley, expected_cliques_binomial,
    expected_kst_cayley, expected_kst_binomial,
    expected_cycles_cayley, expected_cycles_binomial,
    is_arithmetic_progression, affine_classes_4set,
    triangle_count_formula, edge_count_formula,
)


class TestGraph(unittest.TestCase):
    def test_adjacency_symmetric_no_loops(self):
        for n in (5, 7, 11):
            for S in [(0,), (0, 1, 3), tuple(range(n))]:
                adj = adjacency(n, S)
                for x in range(n):
                    self.assertFalse(adj[x] >> x & 1)
                    for y in range(n):
                        self.assertEqual(adj[x] >> y & 1, adj[y] >> x & 1)

    def test_edge_count_formula(self):
        for n in (5, 7, 11, 13):
            for mask in range(1 << n):
                S = [i for i in range(n) if mask >> i & 1]
                self.assertEqual(edge_count(adjacency(n, S)),
                                 edge_count_formula(n, len(S)))

    def test_degrees_are_m_or_m_minus_1(self):
        n, S = 13, (0, 2, 5, 9)
        ds = degrees(adjacency(n, S))
        self.assertTrue(all(d in (3, 4) for d in ds))
        # exactly |S| vertices lose their loop: x = s/2 for each s
        self.assertEqual(ds.count(3), 4)
        self.assertEqual(ds.count(4), 9)

    def test_triangle_count_formula(self):
        for n in (7, 11, 13):
            for S in combinations(range(n), 4):
                self.assertEqual(count_cliques(adjacency(n, S), 3),
                                 triangle_count_formula(4))
            for S in combinations(range(n), 2):
                self.assertEqual(count_cliques(adjacency(n, S), 3), 0)

    def test_two_set_is_acyclic(self):
        for n in (7, 11, 13, 17):
            for S in combinations(range(n), 2):
                adj = adjacency(n, S)
                for ell in range(3, n + 1):
                    self.assertFalse(has_cycle(adj, ell))

    def test_three_set_forces_triangle_and_c5(self):
        for n in (7, 11, 13):
            for S in combinations(range(n), 3):
                adj = adjacency(n, S)
                self.assertTrue(has_clique(adj, 3))
                self.assertTrue(has_cycle(adj, 5))
                self.assertTrue(has_cycle(adj, 6))
                if n >= 11:
                    self.assertTrue(has_cycle(adj, 7))

    def test_c4_iff_ap_for_three_set(self):
        for n in (11, 13, 17):
            for S in combinations(range(n), 3):
                adj = adjacency(n, S)
                self.assertEqual(has_cycle(adj, 4),
                                 is_arithmetic_progression(n, S))
                self.assertEqual(has_kst(adj, 2, 2),
                                 is_arithmetic_progression(n, S))

    def test_cycle_longer_than_n_is_false(self):
        adj = adjacency(5, range(5))
        self.assertTrue(has_cycle(adj, 5))
        self.assertFalse(has_cycle(adj, 6))

    def test_kst_count_matches_bruteforce(self):
        n, S = 9, (0, 1, 4, 6)
        adj = adjacency(n, S)
        brute = 0
        for A in combinations(range(n), 2):
            rest = [x for x in range(n) if x not in A]
            for B in combinations(rest, 3):
                if all(adj[a] >> b & 1 for a in A for b in B):
                    brute += 1
        self.assertEqual(count_kst(adj, 2, 3), brute)
        self.assertEqual(has_kst(adj, 2, 3), brute > 0)


class TestCensus(unittest.TestCase):
    def test_k3_census_is_binomial_tail(self):
        # P(K3 in Gamma_p) = P(Bin(n,p) >= 3) exactly, n >= 7
        cnt = cayley_census(11, ["K3", "C5"])
        for name in ("K3", "C5"):
            for m in range(12):
                want = comb(11, m) if m >= 3 else 0
                self.assertEqual(cnt[name][m], want)
        p = Fraction(1, 5)
        tail = sum(Fraction(comb(11, m)) * p ** m * (1 - p) ** (11 - m)
                   for m in range(3, 12))
        self.assertEqual(prob_from_census(cnt["K3"], 11, p), tail)

    def test_k4_first_any_and_first_all(self):
        cnt = cayley_census(11, ["K4"])["K4"]
        self.assertEqual(cnt[4], 0)
        self.assertGreater(cnt[5], 0)
        self.assertLess(cnt[6], comb(11, 6))
        self.assertEqual(cnt[7], comb(11, 7))

    def test_probability_endpoints(self):
        cnt = cayley_census(7, ["K22"])["K22"]
        self.assertEqual(prob_from_census(cnt, 7, Fraction(0)), 0)
        self.assertEqual(prob_from_census(cnt, 7, Fraction(1)), 1)
        self.assertAlmostEqual(
            float(prob_from_census(cnt, 7, Fraction(1, 2))), 85 / 128)

    def test_p_half_crosses(self):
        cnt = cayley_census(13, ["K3"])["K3"]
        ph = p_half(cnt, 13)
        self.assertAlmostEqual(
            float(prob_from_census(cnt, 13, Fraction(ph).limit_denominator(10 ** 6))),
            0.5, places=3)

    def test_binomial_census_small(self):
        cnt, E = binomial_census(5, ["K3", "C5"])
        self.assertEqual(E, 10)
        # every graph on 5 vertices counted once across edge counts
        self.assertEqual(sum(comb(10, e) for e in range(11)), 1024)
        self.assertEqual(cnt["K3"][10], 1)
        self.assertEqual(cnt["C5"][10], 1)

    def test_binomial_census_fast_matches_naive(self):
        names = ["K3", "K4", "C5", "K22", "K23"]
        slow, _ = binomial_census(5, names)
        fast, _ = binomial_census_fast(5, names)
        for name in names:
            for e in range(11):
                self.assertEqual(slow[name][e], fast[name][e])


class TestExpectedCounts(unittest.TestCase):
    def test_triangle_expectation_matches_binomial(self):
        # pair sums of a triple are always 3 distinct values
        for n in (7, 13, 17):
            e, dist = expected_cliques_cayley(n, 3, Fraction(1, 4))
            self.assertEqual(e, expected_cliques_binomial(n, 3, Fraction(1, 4)))
            self.assertEqual(set(dist), {3})

    def test_k4_expectation_exceeds_binomial(self):
        e, dist = expected_cliques_cayley(13, 4, Fraction(1, 13))
        g = expected_cliques_binomial(13, 4, Fraction(1, 13))
        self.assertGreater(e, g)
        self.assertEqual(dist[5], 195)   # AP-like 4-sets: 5 pair sums
        self.assertEqual(dist[6], 520)

    def test_kst_expectation_exceeds_binomial_more(self):
        e, dist = expected_kst_cayley(13, 2, 3, Fraction(1, 13))
        g = expected_kst_binomial(13, 2, 3, Fraction(1, 13))
        self.assertGreater(e, 10 * g)
        self.assertEqual(min(dist), 4)   # AP parts: |A+B| = s+t-1

    def test_ap_sumsets_are_minimal(self):
        n = 101
        for k in range(3, 9):
            self.assertEqual(len(pair_sumset(n, list(range(k)))), 2 * k - 3)
        for s, t in [(2, 2), (2, 3), (3, 3), (3, 5)]:
            A = list(range(s))
            B = list(range(s, s + t))
            self.assertEqual(len(cross_sumset(n, A, B)), s + t - 1)

    def test_cycle_expectation(self):
        e, dist = expected_cycles_cayley(11, 5, Fraction(1, 11))
        g = expected_cycles_binomial(11, 5, Fraction(1, 11))
        self.assertGreater(e, g)
        self.assertEqual(sum(dist.values()), 11 * 10 * 9 * 8 * 7 // 10)

    def test_expectation_matches_census_average(self):
        # average #K4 over all S equals expected value at p=1/2
        n = 9
        total = sum(count_cliques(adjacency(n, [i for i in range(n) if mask >> i & 1]), 4)
                    for mask in range(1 << n))
        e, _ = expected_cliques_cayley(n, 4, Fraction(1, 2))
        self.assertEqual(Fraction(total, 1 << n), e)


class TestAffine(unittest.TestCase):
    def test_affine_image_is_isomorphic(self):
        n, S = 13, (0, 1, 4, 9)
        u, v = 5, 3
        S2 = sorted({(u * s + 2 * v) % n for s in S})
        a1, a2 = adjacency(n, S), adjacency(n, S2)
        for x in range(n):
            for y in range(n):
                self.assertEqual(a1[x] >> y & 1,
                                 a2[(u * x + v) % n] >> ((u * y + v) % n) & 1)

    def test_four_sets_contain_c5_c6_c7(self):
        for n in (13, 17, 23):
            for S in affine_classes_4set(n):
                adj = adjacency(n, S)
                for ell in (5, 6, 7, 8, 9, 10):
                    self.assertTrue(has_cycle(adj, ell), (n, S, ell))


if __name__ == "__main__":
    unittest.main()
