"""Exact small-scale simulation of random Cayley sum graphs.

For a prime n and S subset of Z_n, the Cayley sum graph Gamma_S has
vertex set Z_n and distinct x, y adjacent iff x + y in S.  The random
model Gamma_p picks each element of Z_n into S independently with
probability p (a Fraction), so every probability below is exact.

Only the abstract of arXiv:2612.35498 was read; this is an explicit
reconstruction, not a reproduction of the paper.  Standard library
only; adjacency is stored as integer bitmasks.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from math import comb


# ---------------------------------------------------------------- graph

def adjacency(n, S):
    """Adjacency bitmasks of Gamma_S (loops x+x in S are dropped)."""
    adj = [0] * n
    for x in range(n):
        mask = 0
        for s in S:
            y = (s - x) % n
            if y != x:
                mask |= 1 << y
        adj[x] = mask
    return adj


def edge_count(adj):
    return sum(bin(a).count("1") for a in adj) // 2


def degrees(adj):
    return [bin(a).count("1") for a in adj]


def has_clique(adj, k):
    n = len(adj)
    if k > n:
        return False
    for A in combinations(range(n), k):
        ok = True
        for a in A:
            need = 0
            for b in A:
                if b != a:
                    need |= 1 << b
            if adj[a] & need != need:
                ok = False
                break
        if ok:
            return True
    return False


def count_cliques(adj, k):
    n = len(adj)
    total = 0
    for A in combinations(range(n), k):
        if all(adj[a] >> b & 1 for i, a in enumerate(A) for b in A[i + 1:]):
            total += 1
    return total


def has_cycle(adj, ell):
    """True iff some (not necessarily induced) cycle of length ell."""
    n = len(adj)
    if ell < 3 or ell > n:
        return False
    for start in range(n - ell + 1):
        stack = [(start, 1 << start, 1)]
        while stack:
            v, mask, ln = stack.pop()
            if ln == ell:
                if adj[v] >> start & 1:
                    return True
                continue
            nb = adj[v] & ~mask
            while nb:
                b = nb & -nb
                w = b.bit_length() - 1
                nb ^= b
                if w > start:  # start is the smallest vertex of the cycle
                    stack.append((w, mask | b, ln + 1))
    return False


def has_kst(adj, s, t):
    """True iff some disjoint A, B with |A|=s, |B|=t span a K_{s,t}."""
    n = len(adj)
    if s + t > n:
        return False
    full = (1 << n) - 1
    for A in combinations(range(n), s):
        common = full
        for a in A:
            common &= adj[a]
        for a in A:
            common &= ~(1 << a)
        if bin(common).count("1") >= t:
            return True
    return False


def count_kst(adj, s, t):
    """Number of (A, B) with |A|=s, |B|=t, disjoint, all cross edges."""
    n = len(adj)
    full = (1 << n) - 1
    total = 0
    for A in combinations(range(n), s):
        common = full
        for a in A:
            common &= adj[a]
        for a in A:
            common &= ~(1 << a)
        c = bin(common).count("1")
        if c >= t:
            total += comb(c, t)
    return total


PROPERTIES = {
    "K3": lambda adj: has_clique(adj, 3),
    "K4": lambda adj: has_clique(adj, 4),
    "K5": lambda adj: has_clique(adj, 5),
    "C4": lambda adj: has_cycle(adj, 4),
    "C5": lambda adj: has_cycle(adj, 5),
    "C6": lambda adj: has_cycle(adj, 6),
    "C7": lambda adj: has_cycle(adj, 7),
    "K22": lambda adj: has_kst(adj, 2, 2),
    "K23": lambda adj: has_kst(adj, 2, 3),
    "K33": lambda adj: has_kst(adj, 3, 3),
}


# ---------------------------------------------------------------- census

def cayley_census(n, names):
    """For each property, Counter m -> #S with |S|=m whose graph has it."""
    cnt = {name: Counter() for name in names}
    for mask in range(1 << n):
        S = [i for i in range(n) if mask >> i & 1]
        adj = adjacency(n, S)
        for name in names:
            if PROPERTIES[name](adj):
                cnt[name][len(S)] += 1
    return cnt


def binomial_census(n, names):
    """Same census for G_{n,p}: Counter e -> #graphs with e edges.

    Only feasible for n <= 7 (2^21 graphs); used as the exact oracle
    the Cayley model is compared against.
    """
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
    cnt = {name: Counter() for name in names}
    for mask in range(1 << len(edges)):
        adj = [0] * n
        m = 0
        mm = mask
        while mm:
            b = mm & -mm
            i, j = edges[b.bit_length() - 1]
            mm ^= b
            m += 1
            adj[i] |= 1 << j
            adj[j] |= 1 << i
        for name in names:
            if PROPERTIES[name](adj):
                cnt[name][m] += 1
    return cnt, len(edges)


def _copy_edge_sets(n, name):
    """All copies of the named subgraph as tuples of vertex pairs."""
    if name.startswith("K") and len(name) == 2:
        k = int(name[1])
        for A in combinations(range(n), k):
            yield [(a, b) for i, a in enumerate(A) for b in A[i + 1:]]
    elif name.startswith("K"):
        s, t = int(name[1]), int(name[2])
        for A in combinations(range(n), s):
            rest = [x for x in range(n) if x not in A]
            for B in combinations(rest, t):
                yield [(a, b) for a in A for b in B]
    elif name.startswith("C"):
        from itertools import permutations
        ell = int(name[1:])
        for verts in combinations(range(n), ell):
            first, rest = verts[0], verts[1:]
            for tail in permutations(rest):
                if tail[0] > tail[-1]:
                    continue
                cyc = (first,) + tail
                yield [(cyc[i], cyc[(i + 1) % ell]) for i in range(ell)]
    else:
        raise ValueError(name)


def binomial_census_fast(n, names):
    """binomial_census via bit-parallelism over all 2^E graphs.

    Each graph is one bit of a Python big int; a property bitset is
    the OR over copies of the AND of their edge-presence bitsets,
    intersected with edge-count bitsets.  Exact, and fast at n=7
    where the naive census walks 2^21 graphs in Python.
    """
    edges = [(i, j) for i in range(n) for j in range(i + 1, n)]
    index = {e: i for i, e in enumerate(edges)}
    E = len(edges)
    total = 1 << E
    presence = []
    for i in range(E):
        block = 1 << i
        pat = ((1 << block) - 1) << block
        size = block << 1
        while size < total:
            pat |= pat << size
            size <<= 1
        presence.append(pat)
    all_ones = (1 << total) - 1
    edge_count_bits = [0] * (E + 1)
    edge_count_bits[0] = all_ones
    for i in range(E):
        p = presence[i]
        for e in range(i + 1, 0, -1):
            edge_count_bits[e] = (edge_count_bits[e] & ~p) | \
                (edge_count_bits[e - 1] & p)
        edge_count_bits[0] &= ~p
    cnt = {}
    for name in names:
        prop = 0
        for copy in _copy_edge_sets(n, name):
            bits = all_ones
            for a, b in copy:
                bits &= presence[index[(min(a, b), max(a, b))]]
            prop |= bits
        cnt[name] = Counter({e: (prop & edge_count_bits[e]).bit_count()
                             for e in range(E + 1)})
    return cnt, E


def prob_from_census(counter, trials, p):
    """Exact P(property) when each of `trials` choices is kept w.p. p."""
    return sum(c * p ** m * (1 - p) ** (trials - m)
               for m, c in counter.items())


def p_half(counter, trials):
    """Float p where the exact probability crosses 1/2 (bisection)."""
    lo, hi = Fraction(0), Fraction(1)
    for _ in range(50):
        mid = (lo + hi) / 2
        if prob_from_census(counter, trials, mid) < Fraction(1, 2):
            lo = mid
        else:
            hi = mid
    return float((lo + hi) / 2)


# ------------------------------------------------------- expected counts

def pair_sumset(n, A):
    return {(a + b) % n for i, a in enumerate(A) for b in A[i + 1:]}


def cross_sumset(n, A, B):
    return {(a + b) % n for a in A for b in B}


def expected_cliques_cayley(n, k, p):
    """E[#K_k in Gamma_p] exactly, plus Counter of |pair sums|.

    A fixed k-set A is a clique iff every pairwise sum lies in S,
    which happens with probability p^|pair sums of A| -- collisions
    among the sums make this larger than the G_{n,p} value p^C(k,2).
    """
    total = Fraction(0)
    dist = Counter()
    for A in combinations(range(n), k):
        d = len(pair_sumset(n, A))
        dist[d] += 1
        total += p ** d
    return total, dist


def expected_cliques_binomial(n, k, p):
    return Fraction(comb(n, k)) * p ** comb(k, 2)


def expected_kst_cayley(n, s, t, p):
    """E[#K_{s,t} copies (A,B) in Gamma_p] exactly, plus |A+B| dist."""
    total = Fraction(0)
    dist = Counter()
    for A in combinations(range(n), s):
        rest = [x for x in range(n) if x not in A]
        for B in combinations(rest, t):
            d = len(cross_sumset(n, A, B))
            dist[d] += 1
            total += p ** d
    return total, dist


def expected_kst_binomial(n, s, t, p):
    return Fraction(comb(n, s) * comb(n - s, t)) * p ** (s * t)


def expected_cycles_cayley(n, ell, p):
    """E[#C_ell in Gamma_p]: sum over cyclic orderings of p^|edge sums|.

    Each undirected cycle is counted once by fixing the smallest
    vertex first and requiring the second vertex < the last.
    """
    total = Fraction(0)
    dist = Counter()
    from itertools import permutations
    for verts in combinations(range(n), ell):
        first, rest = verts[0], verts[1:]
        for tail in permutations(rest):
            if tail[0] > tail[-1]:
                continue
            cyc = (first,) + tail
            sums = {(cyc[i] + cyc[(i + 1) % ell]) % n for i in range(ell)}
            dist[len(sums)] += 1
            total += p ** len(sums)
    return total, dist


def expected_cycles_binomial(n, ell, p):
    # number of undirected cycles on labelled vertices: (n)_ell / (2 ell)
    return Fraction(_falling(n, ell), 2 * ell) * p ** ell


def _falling(n, ell):
    out = 1
    for i in range(ell):
        out *= n - i
    return out


# ------------------------------------------------------------ structure

def is_arithmetic_progression(n, S):
    """True iff S is a 3-term AP in Z_n (used for |S| = 3)."""
    a, b, c = sorted(S)
    return (2 * b - a - c) % n == 0 or (2 * a - b - c) % n == 0 \
        or (2 * c - a - b) % n == 0


def affine_classes_4set(n):
    """Representatives {0,1,a,b} of 4-sets up to x -> ux+v (u != 0).

    Under x -> ux + v the set S maps to uS + 2v, an affine image, and
    Gamma_S is carried isomorphically; every 4-set has an affine
    image containing 0 and 1, so checking these representatives
    checks every 4-set.
    """
    return [(0, 1, a, b) for a in range(2, n) for b in range(a + 1, n)]


def triangle_count_formula(m):
    """#triangles of Gamma_S depends only on m = |S|: exactly C(m,3).

    A triangle x,y,z has three distinct pairwise sums in S, and each
    3-subset {s1,s2,s3} of S gives back one triangle via
    x=(s1+s2-s3)/2 etc. (n odd, so division by 2 is legal).
    """
    return comb(m, 3) if m >= 3 else 0


def edge_count_formula(n, m):
    """#edges of Gamma_S is exactly m(n-1)/2 (each s in S contributes
    the (n-1)/2 pairs {x, s-x} with x != s-x)."""
    return m * (n - 1) // 2
