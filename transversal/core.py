"""Exact rational-arithmetic lab for transversal structures in randomly
perturbed graph systems (abstract of arXiv:2612.40893 only).

Formalisation of the lab (not the paper's proof): a graph system is a family
of m graphs (colours) on vertices [n].  A transversal perfect matching
(m = n/2) / Hamilton cycle (m = n) is a structure whose edges can be
bijected to colours so that each edge lies in its colour's graph.  Each
colour graph is augmented by random perturbation edges: independently per
colour (independent model) or by one common random graph (shared model);
each missing edge is present with probability p.

Two extremal identical-colour families have minimum degree ~ n/2 yet no
transversal structure at p = 0, so the perturbation threshold is visible
exactly at finite n:

* clique-split: every colour is two cliques A (|A| = n/2+1) and B
  (|B| = n/2-1), no cross edges.  A perfect matching needs >= 1 cross
  edge, a Hamilton cycle >= 2 disjoint cross edges.
* bipartite-split: every colour is K_{A,B} with the same part sizes.
  A perfect matching needs >= 1 within-A edge, a Hamilton cycle >= 2
  within-A edges (any two, sharing a vertex or not).

A rotating interval-bipartite family (minimum degree n/2, base already
transversal) serves as contrast.  All probabilities are exact Fractions
or exact polynomials in p; Monte Carlo is only a seeded cross-check.
"""
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
import math
import random


# ---------------------------------------------------------------- families
def _edge(a, b):
    return (a, b) if a < b else (b, a)


def clique_split(n, m):
    """m identical copies of clique(A) + clique(B), |A|=n/2+1, |B|=n/2-1."""
    a = n // 2 + 1
    A, B = range(a), range(a, n)
    g = {_edge(x, y) for x, y in combinations(A, 2)}
    g |= {_edge(x, y) for x, y in combinations(B, 2)}
    return [set(g) for _ in range(m)]


def bip_split(n, m):
    """m identical copies of K_{A,B}, |A|=n/2+1, |B|=n/2-1."""
    a = n // 2 + 1
    g = {_edge(x, y) for x in range(a) for y in range(a, n)}
    return [set(g) for _ in range(m)]


def rotating_bip(n, m):
    """Colour i is K_{A_i, complement}, A_i a cyclic interval of length n/2."""
    k = n // 2
    gs = []
    for i in range(m):
        A = {(i + t) % n for t in range(k)}
        gs.append({_edge(x, y) for x in A for y in range(n) if y not in A})
    return gs


def circulant_steps(n, m):
    """Colour i is the circulant graph with jump 1 + (i mod n/2)."""
    gs = []
    for i in range(m):
        j = 1 + (i % (n // 2))
        gs.append({_edge(x, (x + j) % n) for x in range(n)})
    return gs


def min_degree(graphs, n):
    return min(sum(1 for e in g if v in e) for g in graphs for v in range(n))


def _adj(graphs, n):
    A = []
    for g in graphs:
        a = [0] * n
        for x, y in g:
            a[x] |= 1 << y
            a[y] |= 1 << x
        A.append(a)
    return A


# ------------------------------------------------- counting by missing edges
def matching_by_missing(graphs, n):
    """counts[k] = #transversal perfect matchings (structure + colour
    bijection) using exactly k edges missing from their colour graph.
    DP over vertex mask x colour mask; the smallest uncovered vertex is
    matched next, so each structure is counted once."""
    m = n // 2
    A = _adj(graphs, n)
    full = (1 << n) - 1
    if all(g == graphs[0] for g in graphs):
        # identical colours: count matchings, multiply by m! bijections
        @lru_cache(maxsize=None)
        def dp_same(mask):
            if mask == full:
                return (1,)
            v = next(i for i in range(n) if not mask >> i & 1)
            out = [0] * (m + 1)
            for u in range(v + 1, n):
                if mask >> u & 1:
                    continue
                miss = 0 if (A[0][v] >> u) & 1 else 1
                sub = dp_same(mask | (1 << v) | (1 << u))
                for k, val in enumerate(sub):
                    if val:
                        out[k + miss] += val
            return tuple(out)

        return [math.factorial(m) * c for c in dp_same(0)]

    @lru_cache(maxsize=None)
    def dp(mask, cmask):
        if mask == full:
            return (1,)
        v = next(i for i in range(n) if not mask >> i & 1)
        out = [0] * (m + 1)
        for c in range(m):
            if cmask >> c & 1:
                continue
            for u in range(v + 1, n):
                if mask >> u & 1:
                    continue
                miss = 0 if (A[c][v] >> u) & 1 else 1
                sub = dp(mask | (1 << v) | (1 << u), cmask | (1 << c))
                for k, val in enumerate(sub):
                    if val:
                        out[k + miss] += val
        return tuple(out)

    return list(dp(0, 0))


def hamilton_by_missing(graphs, n):
    """counts[k] = #directed transversal Hamilton cycles (start fixed at 0,
    colour bijection included) using exactly k missing edges.
    DP over vertex mask x last vertex x colour mask."""
    A = _adj(graphs, n)
    full = (1 << n) - 1
    if all(g == graphs[0] for g in graphs):
        # identical colours: count directed cycles, multiply by n!
        @lru_cache(maxsize=None)
        def dp_same(mask, last):
            if mask == full:
                miss = 0 if (A[0][last] >> 0) & 1 else 1
                out = [0] * (n + 1)
                out[miss] = 1
                return tuple(out)
            out = [0] * (n + 1)
            for u in range(n):
                if mask >> u & 1:
                    continue
                miss = 0 if (A[0][last] >> u) & 1 else 1
                sub = dp_same(mask | (1 << u), u)
                for k, val in enumerate(sub):
                    if val:
                        out[k + miss] += val
            return tuple(out)

        return [math.factorial(n) * c for c in dp_same(1, 0)]

    @lru_cache(maxsize=None)
    def dp(mask, last, cmask):
        if mask == full:
            c = next(i for i in range(n) if not cmask >> i & 1)
            miss = 0 if (A[c][last] >> 0) & 1 else 1
            out = [0] * (n + 1)
            out[miss] = 1
            return tuple(out)
        out = [0] * (n + 1)
        for c in range(n):
            if cmask >> c & 1:
                continue
            for u in range(n):
                if mask >> u & 1:
                    continue
                miss = 0 if (A[c][last] >> u) & 1 else 1
                sub = dp(mask | (1 << u), u, cmask | (1 << c))
                for k, val in enumerate(sub):
                    if val:
                        out[k + miss] += val
        return tuple(out)

    return list(dp(1, 0, 0))


def expected_count(counts, p):
    """E[#structures present] = sum_k counts[k] p^k.  Identical in the
    independent and shared models: a single structure needs its k missing
    edges present, probability p^k either way."""
    return sum(Fraction(c) * p ** k for k, c in enumerate(counts))


# ------------------------------------------- exact existence probabilities
# Each returns an exact Fraction at rational p.  a = n/2+1, b = n/2-1.

def _parts(n):
    return n // 2 + 1, n // 2 - 1


def p_matching_clique(n, p, model):
    """At least one cross edge present (in some colour if independent).
    Needs n divisible by 4 so both parts are odd (else a base matching
    already exists inside the cliques)."""
    if n % 4:
        raise ValueError("matching formulas need n divisible by 4")
    a, b = _parts(n)
    req = a * b if model == "shared" else (n // 2) * a * b
    return 1 - (1 - p) ** req


def p_matching_bip(n, p, model):
    """At least one within-A edge present (n divisible by 4, as above)."""
    if n % 4:
        raise ValueError("matching formulas need n divisible by 4")
    a, _ = _parts(n)
    e = a * (a - 1) // 2
    req = e if model == "shared" else (n // 2) * e
    return 1 - (1 - p) ** req


def p_hamilton_clique_shared(n, p):
    """Cross graph (K_{a,b} edges present w.p. p) has matching number >= 2.
    Failure subsets are stars: contained in one row or one column."""
    a, b = _parts(n)
    fail = Fraction(0)
    for k in range(a * b + 1):
        if k == 0:
            stars = 1
        elif k == 1:
            stars = a * b
        else:
            stars = a * math.comb(b, k) + b * math.comb(a, k)
        fail += stars * p ** k * (1 - p) ** (a * b - k)
    return 1 - fail


def p_hamilton_bip_shared(n, p):
    """At least two within-A edges present."""
    a, _ = _parts(n)
    e = a * (a - 1) // 2
    return 1 - (1 - p) ** e - e * p * (1 - p) ** (e - 1)


def p_hamilton_bip_indep(n, p):
    """At least two within-A requirements present with distinct colours.
    Failure: all present requirements share one colour (or none)."""
    a, _ = _parts(n)
    e = a * (a - 1) // 2
    # one fixed colour carries >= 2 present, all other colours carry none
    one = (1 - (1 - p) ** e - e * p * (1 - p) ** (e - 1)) * (1 - p) ** ((n - 1) * e)
    empty = (1 - p) ** (n * e)
    single = n * e * p * (1 - p) ** (n * e - 1)
    return 1 - empty - single - n * one


def _indep_set_counts(adj):
    """counts[k] = #independent sets of size k in graph with adjacency
    bitmasks adj.  Branch on a maximum-degree vertex, memoised on masks."""
    memo = {}

    def rec(mask):
        if mask == 0:
            return (1,)
        if mask in memo:
            return memo[mask]
        best, bestd, m, i = -1, -1, mask, 0
        while m:
            if m & 1:
                d = bin(adj[i] & mask).count("1")
                if d > bestd:
                    best, bestd = i, d
            m >>= 1
            i += 1
        v = best
        excl = rec(mask & ~(1 << v))
        incl = rec(mask & ~(1 << v) & ~adj[v])
        out = [0] * max(len(excl), len(incl) + 1)
        for k, c in enumerate(excl):
            out[k] += c
        for k, c in enumerate(incl):
            out[k + 1] += c
        out = tuple(out)
        memo[mask] = out
        return out

    return list(rec((1 << len(adj)) - 1))


def _clique_req_conflict(n, forbidden_colour_pairs=()):
    """Requirements (colour, cross edge) for Hamilton/clique-split.
    Two requirements form a success pair iff colours differ, cross edges
    are disjoint, and the colour pair is not forbidden (pattern use).
    Returns (reqs, adjacency bitmasks of the success-pair graph)."""
    a, b = _parts(n)
    reqs = [(c, x, y) for c in range(n) for x in range(a) for y in range(b)]
    forb = {frozenset(pr) for pr in forbidden_colour_pairs}
    adj = [0] * len(reqs)
    for i, (c, x, y) in enumerate(reqs):
        bits = 0
        for j, (d, u, v) in enumerate(reqs):
            if c != d and x != u and y != v and frozenset((c, d)) not in forb:
                bits |= 1 << j
        adj[i] = bits
    return reqs, adj


@lru_cache(maxsize=None)
def _clique_indep_counts(n, forbidden):
    reqs, adj = _clique_req_conflict(n, [tuple(pr) for pr in forbidden])
    return len(reqs), tuple(_indep_set_counts(adj))


def p_hamilton_clique_indep(n, p, forbidden_colour_pairs=()):
    """Exact P(two disjoint cross requirements with distinct colours).
    Failure = present requirement set is an independent set in the
    success-pair graph; counted by size, evaluated at p."""
    forbidden = tuple(sorted(tuple(sorted(pr))
                             for pr in forbidden_colour_pairs))
    N, counts = _clique_indep_counts(n, forbidden)
    fail = sum(Fraction(c) * p ** k * (1 - p) ** (N - k)
               for k, c in enumerate(counts))
    return 1 - fail


def p_pattern_clique_indep(n, p, sequence):
    """P(a prescribed cyclic colour sequence is realised by some Hamilton
    cycle) in the clique-split family, independent model.  The two cross
    edges sit at non-adjacent positions of the sequence, so colour pairs
    that occur only at adjacent positions are forbidden; a colour used
    twice can still supply both cross edges if its positions are
    non-adjacent -- handled by restricting to the relevant requirements
    when the sequence is constant."""
    if len(set(sequence)) == 1:
        # both cross edges must be present in that single colour, disjoint
        a, b = _parts(n)
        edges = [(x, y) for x in range(a) for y in range(b)]
        adj = [0] * len(edges)
        for i, (x, y) in enumerate(edges):
            for j, (u, v) in enumerate(edges):
                if x != u and y != v:
                    adj[i] |= 1 << j
        counts = _indep_set_counts(adj)
        N = len(edges)
        fail = sum(Fraction(c) * p ** k * (1 - p) ** (N - k)
                   for k, c in enumerate(counts))
        return 1 - fail
    # colour pairs allowed iff some non-adjacent positions carry them
    allowed = set()
    for i in range(n):
        for j in range(n):
            if i == j or (i - j) % n in (1, n - 1):
                continue
            if sequence[i] != sequence[j]:
                allowed.add(frozenset((sequence[i], sequence[j])))
    all_pairs = [frozenset(pr) for pr in combinations(range(n), 2)]
    forbidden = [pr for pr in all_pairs if pr not in allowed]
    return p_hamilton_clique_indep(n, p, forbidden)


def threshold(prob_fn, target=0.5):
    """Float p with prob_fn(Fraction) ~= target, by bisection."""
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = (lo + hi) / 2
        if float(prob_fn(Fraction(mid).limit_denominator(10 ** 9))) < target:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


# ------------------------------------------------------- second moment
def _matching_structures(graphs, n):
    """All transversal matchings as (missing requirement frozensets):
    independent req = (colour, edge); shared req = edge.  Only missing
    edges appear.  Returns dict reqset -> count for each model."""
    m = n // 2
    indep, shared = {}, {}

    def rec(vs, colours, req_i, req_s):
        if not vs:
            indep[req_i] = indep.get(req_i, 0) + 1
            shared[req_s] = shared.get(req_s, 0) + 1
            return
        v = vs[0]
        for idx in range(1, len(vs)):
            u = vs[idx]
            rest = vs[1:idx] + vs[idx + 1:]
            e = _edge(v, u)
            for c in colours:
                if e in graphs[c]:
                    rec(rest, colours - {c}, req_i, req_s)
                else:
                    rec(rest, colours - {c},
                        req_i | {(c, e)}, req_s | {e})

    rec(list(range(n)), set(range(m)), frozenset(), frozenset())
    return indep, shared


def matching_moments(graphs, n, p, model):
    """Exact (E X, E X^2) for X = #transversal perfect matchings present."""
    indep, shared = _matching_structures(graphs, n)
    groups = indep if model == "indep" else shared
    items = list(groups.items())
    ex = sum(Fraction(cnt) * p ** len(req) for req, cnt in items)
    ex2 = Fraction(0)
    for req1, cnt1 in items:
        for req2, cnt2 in items:
            ex2 += cnt1 * cnt2 * p ** len(req1 | req2)
    return ex, ex2


# ------------------------------------------------------------- Monte Carlo
def mc_hamilton_clique(n, p, model, trials=4000, seed=20261226):
    """Seeded MC cross-check of the exact Hamilton/clique probabilities."""
    a, b = _parts(n)
    rng = random.Random(seed)
    hits = 0
    for _ in range(trials):
        if model == "shared":
            present = [(x, y) for x in range(a) for y in range(b)
                       if rng.random() < p]
            ok = any(x1 != x2 and y1 != y2
                     for (x1, y1), (x2, y2) in combinations(present, 2))
        else:
            present = [(c, x, y) for c in range(n)
                       for x in range(a) for y in range(b)
                       if rng.random() < p]
            ok = any(c1 != c2 and x1 != x2 and y1 != y2
                     for (c1, x1, y1), (c2, x2, y2) in combinations(present, 2))
        hits += ok
    return hits / trials
