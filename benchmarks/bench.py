"""Eight exact tables for cayleysum-lab.  Run: python3 -m benchmarks.bench"""
import random
import time
from fractions import Fraction
from itertools import combinations
from math import comb

from cayleysum.core import (
    adjacency, has_cycle, count_kst, cayley_census, binomial_census_fast,
    prob_from_census, p_half, pair_sumset, cross_sumset,
    expected_cliques_cayley, expected_cliques_binomial,
    expected_kst_cayley, expected_kst_binomial,
    expected_cycles_cayley, expected_cycles_binomial,
    affine_classes_4set, triangle_count_formula,
)

PROPS = ["K3", "K4", "K5", "C5", "K22", "K23", "K33"]


def count_k4_fast(adj):
    """K4s via edges: a K4 containing edge ab needs an edge inside the
    common neighbourhood of a, b; each K4 is counted 6 times."""
    n = len(adj)
    total = 0
    for a, b in combinations(range(n), 2):
        if adj[a] >> b & 1:
            common = adj[a] & adj[b]
            c = a
            mm = common
            while mm:
                bit = mm & -mm
                c = bit.bit_length() - 1
                mm ^= bit
                total += bin(adj[c] & common & ~((1 << (c + 1)) - 1)).count("1")
    return total // 6


def table1():
    print("== 1. Forcing by |S|=m: first m with some / every S containing H ==")
    for n in (11, 13):
        cnt = cayley_census(n, PROPS)
        for name in PROPS:
            first_any = min(m for m in range(n + 1) if cnt[name][m] > 0)
            first_all = min(m for m in range(n + 1)
                            if cnt[name][m] == comb(n, m))
            print(f"n={n} {name}: first_any m={first_any} "
                  f"({cnt[name][first_any]}/{comb(n, first_any)}), "
                  f"first_all m={first_all}")


def table2():
    print("\n== 2. Exact p_1/2: Cayley Gamma_p vs binomial G_{n,p} ==")
    names = ["K3", "K4", "C5", "K22", "K23"]
    g = {}
    for n in (5, 7):
        g[n] = binomial_census_fast(n, names)
    for n in (5, 7, 11, 13):
        cnt = cayley_census(n, names)
        for name in names:
            ph = p_half(cnt[name], n)
            line = f"n={n} {name}: Cayley p50={ph:.4f} (n*p50={n*ph:.2f})"
            if n in g:
                gc, E = g[n]
                gh = p_half(gc[name], E)
                line += f" | G p50={gh:.4f} (n*p50={n*gh:.2f})"
            print(line)


def table3():
    print("\n== 3. Exact P(H) at p=c/n, Cayley vs G (n=7 exact both) ==")
    names = ["K3", "K4", "C5", "K22", "K23"]
    cnt = cayley_census(7, names)
    gc, E = binomial_census_fast(7, names)
    for c in (1, 2, 3):
        p = Fraction(c, 7)
        for name in names:
            print(f"c={c} {name}: Cayley "
                  f"{float(prob_from_census(cnt[name], 7, p)):.4f} | G "
                  f"{float(prob_from_census(gc[name], E, p)):.4f}")
    cnt13 = cayley_census(13, names)
    for c in (1, 2, 3):
        p = Fraction(c, 13)
        print(f"n=13 c={c}: " + ", ".join(
            f"{name} {float(prob_from_census(cnt13[name], 13, p)):.4f}"
            for name in names))


def table4():
    print("\n== 4. Expected #copies: Cayley / G ratio (sumset collisions) ==")
    for n, k in [(13, 3), (13, 4), (17, 5)]:
        for p in (Fraction(1, n), Fraction(2, n), Fraction(1, 4)):
            e, dist = expected_cliques_cayley(n, k, p)
            g = expected_cliques_binomial(n, k, p)
            print(f"K{k} n={n} p={float(p):.3f}: E_cay={float(e):.4f} "
                  f"E_G={float(g):.4f} ratio={float(e/g):.2f} "
                  f"|pair sums| dist={dict(sorted(dist.items()))}")
    for n, ell in [(13, 5), (13, 6)]:
        for p in (Fraction(1, n), Fraction(2, n)):
            e, dist = expected_cycles_cayley(n, ell, p)
            g = expected_cycles_binomial(n, ell, p)
            print(f"C{ell} n={n} p={float(p):.3f}: E_cay={float(e):.4f} "
                  f"E_G={float(g):.4f} ratio={float(e/g):.2f} "
                  f"|edge sums| dist={dict(sorted(dist.items()))}")
    for n, s, t in [(13, 2, 2), (13, 2, 3), (17, 3, 3), (17, 2, 5)]:
        for p in (Fraction(1, n), Fraction(2, n), Fraction(1, 4)):
            e, dist = expected_kst_cayley(n, s, t, p)
            g = expected_kst_binomial(n, s, t, p)
            print(f"K{s},{t} n={n} p={float(p):.3f}: E_cay={float(e):.4f} "
                  f"E_G={float(g):.4f} ratio={float(e/g):.2f} "
                  f"|A+B| dist={dict(sorted(dist.items()))}")


def table5():
    print("\n== 5. AP parts minimise sumsets (the K_{s,t} mechanism) ==")
    n = 101
    for k in range(3, 9):
        print(f"K{k}: AP pair sums={len(pair_sumset(n, list(range(k))))} "
              f"vs generic {comb(k, 2)}")
    for s, t in [(2, 2), (2, 3), (3, 3), (2, 5), (3, 5), (4, 4), (5, 5)]:
        A, B = list(range(s)), list(range(s, s + t))
        print(f"K{s},{t}: AP |A+B|={len(cross_sumset(n, A, B))} "
              f"vs generic {s*t}; distinct sumsets A+B number at most "
              f"n^{s+t-1} (A+t, B-t give the same sumset), so the "
              f"union bound over distinct events scales like "
              f"n^{s+t-1} p^{s*t} vs G first moment n^{s+t} p^{s*t}")


def table6():
    print("\n== 6. Cycle spectrum for fixed |S|=m (all S enumerated) ==")
    for n in (13, 17, 19):
        for m in (2, 3, 4):
            tot = 0
            cnt = {ell: 0 for ell in range(3, n + 1)}
            for S in combinations(range(n), m):
                adj = adjacency(n, S)
                tot += 1
                for ell in range(3, n + 1):
                    if has_cycle(adj, ell):
                        cnt[ell] += 1
            all_ell = [e for e in cnt if cnt[e] == tot]
            some = {e: f"{cnt[e]}/{tot}" for e in cnt if 0 < cnt[e] < tot}
            none = [e for e in cnt if cnt[e] == 0]
            print(f"n={n} m={m}: all ell={all_ell} some={some} none={none}")


def table7():
    print("\n== 7. Every 4-set S contains C_ell (affine representatives) ==")
    for n in (13, 23, 43, 61, 83, 101):
        classes = affine_classes_4set(n)
        res = {ell: 0 for ell in range(5, 11)}
        for S in classes:
            adj = adjacency(n, S)
            for ell in res:
                if has_cycle(adj, ell):
                    res[ell] += 1
        print(f"n={n}: {len(classes)} classes, " +
              ", ".join(f"C{ell} {res[ell]}/{len(classes)}" for ell in res))


def table8():
    print("\n== 8. Structured vs random S, same |S| (n=101) ==")
    rng = random.Random(20261223)
    for m in (10, 20):
        adj = adjacency(101, list(range(m)))
        print(f"m={m} interval: tri={triangle_count_formula(m)} "
              f"K4={count_k4_fast(adj)} K22={count_kst(adj, 2, 2)} "
              f"K23={count_kst(adj, 2, 3)}")
        trials = 10
        agg = [0, 0, 0]
        for _ in range(trials):
            adj = adjacency(101, rng.sample(range(101), m))
            agg[0] += count_k4_fast(adj)
            agg[1] += count_kst(adj, 2, 2)
            agg[2] += count_kst(adj, 2, 3)
        print(f"m={m} random avg of {trials}: tri={triangle_count_formula(m)} "
              f"K4={agg[0]/trials:.1f} K22={agg[1]/trials:.1f} "
              f"K23={agg[2]/trials:.1f}")
    print("edges: Cayley exactly m(n-1)/2 given |S|=m, degrees in "
          "{m-1,m}; G_{n,p} edge count is Bin(C(n,2),p), "
          "sd at n=101,p=0.1 is "
          f"{(comb(101,2)*0.1*0.9)**0.5:.1f} around mean {comb(101,2)*0.1:.0f}")


if __name__ == "__main__":
    t0 = time.time()
    for fn in (table1, table2, table3, table4, table5, table6, table7, table8):
        fn()
    print(f"\ntotal {time.time()-t0:.1f}s")
