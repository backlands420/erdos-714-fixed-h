"""Sanity checks for RESEARCH.md (n = 2r+h). Standard library only."""
import random
from itertools import combinations
from fractions import Fraction
def cubic(n, rnd):
    """random loopless cubic multigraph as a list of edges"""
    while True:
        p = [v for v in range(n) for _ in range(3)]; rnd.shuffle(p)
        E = [(p[i], p[i+1]) for i in range(0, 3*n, 2)]
        if all(a != b for a, b in E): return E
rnd = random.Random(714); rep = walks = 0
for trial in range(150):
    n = rnd.choice([2, 4, 6, 8, 10, 14]); E = cubic(n, rnd); m = len(E); t0 = n//2
    w = [rnd.randrange(50) for _ in E]; N = sum(w)
    at = [[i for i in range(m) if v in E[i]] for v in range(n)]
    W = [sum(w[i] for i in at[v]) for v in range(n)]
    other = lambda i, v: E[i][0]+E[i][1]-v
    cur = [((v,), ()) for v in range(n)]
    for k in range(1, 8):
        tot = 0
        for V, D in cur:
            phi = sum(W[v] for v in V)-sum(w[i] for i in D); tot += phi; walks += 1
            b = 1
            while b < k and V[b] not in V[:b]: b += 1
            A = set(V[:b]); inside = [i for i in range(m) if E[i][0] in A and E[i][1] in A]
            chords = [i for i in inside if i not in D[:b-1]]; c = len(chords)
            assert len(inside) == b-1+c
            value = sum(w[i] for i in range(m) if E[i][0] in A or E[i][1] in A)
            cost = len({other(i, v) for v in A for i in at[v]}-A); assert cost <= b+2-2*c
            if b == k: assert phi == value+sum(w[i] for i in chords)
            else:
                rep += 1; assert V[b] in A and D[b-1] in chords
                u = sum(W[v] for v in V[b:])-sum(w[i] for i in D[b:])
                assert phi == value+sum(w[i] for i in chords)-w[D[b-1]]+u
        assert Fraction(tot, len(cur)) == Fraction((2*k+1)*N, 3*t0)
        cur = [(V+(other(i, V[-1]),), D+(i,)) for V, D in cur for i in at[V[-1]] if not D or i != D[-1]]
print("walks tested:", walks, "with a repeated vertex:", rep)
hea = [(i, (i+1) % 14) for i in range(14)]+[(i, (i+5) % 14) for i in range(0, 14, 2)]
tc = [(i, (i+1) % 30) for i in range(30)]+[(i, (i+[-13, -9, 7, -7, 9, 13][i % 6]) % 30) for i in range(30)]
tc = sorted({tuple(sorted(e)) for e in tc}); assert len(tc) == 45   # Tutte-Coxeter graph, girth 8
def loss(h, s, E, n):
    adj = [0]*(n+len(E)*s); k = n
    for a, b in E:
        for _ in range(s): adj[a] |= 1 << k; adj[k] |= 1 << a; a = k; k += 1
        adj[a] |= 1 << b; adj[b] |= 1 << a
    best = 0
    for D in combinations(range(k), h):
        left = (1 << k)-1
        for d in D: left ^= 1 << d
        big = 0
        while left:
            c = f = left & -left
            while f:
                v = (f & -f).bit_length()-1; f &= f-1
                q = adj[v] & left & ~c; c |= q; f |= q
            left &= ~c; big = max(big, bin(c).count('1'))
            if 2*big > k: break
        best = max(best, k-big)
    return best
for h, s in ((2, 1), (2, 3), (3, 1), (3, 2), (4, 1), (4, 2)):
    print("Heawood h =", h, "s =", s, "largest loss", loss(h, s, hea, 14), "bound", (2*h-3)*s+2*h-2, flush=True)
print("Tutte-Coxeter h = 5 s = 0 largest loss", loss(5, 0, tc, 30), "bound 8")
