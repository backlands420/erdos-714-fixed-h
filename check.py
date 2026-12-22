"""Sanity checks for RESEARCH.md (n = 2r+h). Standard library only."""
import random
from itertools import combinations
def cubic(n, rnd):
    while True:
        p = [v for v in range(n) for _ in range(3)]; rnd.shuffle(p)
        E = {tuple(sorted(p[i:i+2])) for i in range(0, 3*n, 2)}
        if len(E) == 3*n//2 and all(a != b for a, b in E): return sorted(E)
rnd = random.Random(714); tri = 0
for _ in range(400):
    n = rnd.choice([4, 6, 8, 10, 14, 20]); E = cubic(n, rnd)
    A = [set() for _ in range(n)]
    for a, b in E: A[a].add(b); A[b].add(a)
    w = {e: rnd.randrange(50) for e in E}; g = lambda a, b: w[min(a, b), max(a, b)]
    W = [sum(g(v, u) for u in A[v]) for v in range(n)]; N = sum(w.values())
    def out(X): return len(set().union(*(A[v] for v in X))-set(X))
    def touch(X): return sum(z for (a, b), z in w.items() if a in X or b in X)
    S4 = S5 = S6 = 0
    for a, b in E:
        f = W[a]+W[b]-g(a, b); S4 += f; assert out((a, b)) <= 4 and f == touch((a, b))
    for v in range(n):
        for a, b in combinations(A[v], 2):
            f = W[a]+W[v]+W[b]-g(v, a)-g(v, b); S5 += f; k = b in A[a]; tri += k
            assert out((a, v, b)) <= 5-2*k and f == touch((a, v, b))+(g(a, b) if k else 0)
        f = sum(W[a] for a in A[v]); S6 += f; X = (v, *A[v])
        D = [(a, b) for a, b in combinations(A[v], 2) if b in A[a]]
        assert out(X) <= 6-2*len(D) and f == touch(X)+sum(g(a, b) for a, b in D)
    assert (S4, S5, S6) == (5*N, 14*N, 6*N)
print("Step 4 sums and counts ok; triangles met:", tri)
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
