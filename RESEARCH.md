# Erdős Problem 714: ex(2r+h; K_{r,r}) for fixed h and large r

**Label: partial result (the regime n = 2r+h with h fixed and r large). It says nothing about the asymptotic question for fixed r, whether ex(n;K_{r,r}) >> n^(2-1/r).**

## Result
Let m_h(r) = C(2r+h,2) - ex(2r+h;K_{r,r}) be the least number of missing edges. Known: m_0(r) = r and m_1(r) = r+2 (working report of erdosproblemaday.com, 28 July 2026). We gave exact values for h = 2 and h = 3 earlier (github.com/backlands420/erdos-714-near-complete and erdos-714-2r-plus-3; h = 2 also independently by Fernando Moreno Ruiz, github.com/f3rnandomoreno/erdos-714-krr-on-2r-plus-2-vertices): m_2(r) = r + 2 sqrt(r/3) + O(1), m_3(r) = r+4+ceil(2 sqrt(r+3)).

**Theorem.** Let h >= 2 be fixed.
1. m_h(r) <= r + 2 sqrt((2h-3)r/3) + O_h(1).
2. For h = 4, 5, 6 also m_h(r) >= r + 2 sqrt((2h-3)r/3) - O(1).

So m_h(r) = r + 2 sqrt((2h-3)r/3) + O(1) for 2 <= h <= 6. We conjecture this for every fixed h >= 2. The constants in O(1) are not computed.

## Reformulation
Let H be the complement of G, n = 2r+h. G contains K_{r,r} iff for some set D of h vertices the component sizes of H-D have a subset sum r. H is *good* if this never happens. If after deleting d <= h vertices some union of components has r+i vertices, 0 <= i <= h-d, then H is not good (delete i more vertices inside the union and h-d-i outside).

## 1. Construction
**Cubic graphs used.** For every large t there is a simple connected cubic graph F on 2t vertices with girth > 6h in which every edge cut with at most h edges has a side that induces a forest. Indeed, a random cubic graph on 2t vertices has girth > 6h with probability bounded below by a positive constant (Bollobás; Wormald), and asymptotically almost surely every vertex set A with |A| <= t has at least 2|A|/11 cut edges (Bollobás 1988). A cut with at most h edges then has a side with at most 11h/2 < 6h vertices, which is a forest.

Subdivide every edge of F with at most s vertices, and call the result C. *Deleting h vertices of C leaves a component with all but at most L = (2h-3)s+2h-2 vertices of C.*
Proof. Let D be the deleted set, and F' the graph F without the deleted vertices and without the edges that contain a deleted subdivision vertex. Take a partition of the components of F' in two classes and add the deleted vertices of F one at a time to the side where they have at least as many neighbours already placed. The resulting cut of F has at most h edges, so one side is a forest; a forest with a vertices and k >= 1 components in a cubic graph has a+2k cut edges, so a <= h-2. Hence for every partition one class has at most h-2 vertices. As F' has at least 2t-h vertices and t is large, there is one component Y of F' such that all the others have at most h-2 vertices in all (otherwise all components have at most h-2 vertices, and some partition has both classes larger than h-2). Let Z be the set of vertices of F in the other components.
A part of C-D not joined to Y is a path inside one subdivided edge between two points of D, or contains some i >= 1 vertices of Z. In the second case these induce a tree, and the part has i+2 ends, all in D. Let J be the union of D and all these parts, seen as a graph with vertex set D ∪ Z whose edges are pieces of edges of F. Its edges number at most 3h/2 + 3|Z| < 6h, so J is a forest by the girth. In a component of J with d points of D and i points of Z, each point of Z has degree 3 and each point of D has degree >= 1 if d+i > 1, so 3i+d <= 2(d+i-1), i <= d-2, and there are d+i-1 <= 2d-3 edges (0 edges if d = 1, i = 0; d = 0 is impossible in a forest, as every point of Z has degree 3). In all, J has at most 2h-3 edges, each with at most s interior vertices, and |D|+|Z| <= 2h-2. QED

**Choice of parameters.** Let s be the integer nearest to sqrt(r/(3(2h-3))), L = (2h-3)s+2h-2, N = r+1+L, and t the least integer with 2t+3ts >= N. Then t = r/(3s)+O(1). For large r we have 2t <= N <= 2r+h; use exactly N-2t subdivision vertices. C has N vertices and N+t edges, and H is C plus 2r+h-N isolated vertices. After any h deletions, a component with at least N-L = r+1 of the 2r remaining vertices is left (deleting fewer than h vertices of C leaves at least as much), so H is good. Its number of edges is
r+1+L+t = r + (2h-3)s + r/(3s) + O(1) = r + 2 sqrt((2h-3)r/3) + O(1),
because the function (2h-3)s+r/(3s) is within O(r^(-1/2)) of its minimum at distance at most 1/2 from the minimising s. This proves part 1.

## 2. Lower bound, h = 4, 5, 6
All O() are for r -> infinity, with constants depending only on h. Let H be good with e(H) = m_h(r). By part 1, e(H) <= r+O(sqrt r).

**Step 1: H has a component with more than r+h vertices.** No subset of the component sizes has a sum in [r,r+h]. Suppose all sizes are at most r-1. The sum of (size-1) is at most e(H). Put the sizes >= h+2, say j of them with sum B, in decreasing order into two groups, each into the group with the smaller sum; let s1 <= s2 be the final sums, a the last size put into the second group. If a was one of the first two, s2 = a <= r-1. If not, a <= (B-(h+2)(j-3))/3, and s2 <= (B+a)/2 <= (4(B-j)+4j-(h+2)(j-3))/6 <= 2r/3+O(sqrt r) < r. Add the sizes at most h+1 one at a time to s2: the final sum is 2r+h-s1 > r+h, and the steps cannot jump over the h+1 values r, ..., r+h. Contradiction.

**Notation.** Let C be this component, with N = r+1+L vertices, L >= h, and N+t edges, t >= -1. The other components have T = r+h-1-L vertices; let x be the sum of (size-1) over them. They have at least x edges, so 1+L+t+x <= e(H)-r. In particular L, t, x = O(sqrt r).

**Step 2: every set D of at most h vertices of C leaves a component of C-D with at least r+1 = N-L vertices.** Suppose not; enlarge D to exactly h vertices. The components of C-D have N-h vertices in all, each at most r. Some union has u vertices with L+1-h <= u <= r: if the largest has at least L+1-h, take it; if not, add them one at a time, in steps smaller than L, which cannot jump over that interval as r > 2L. The other components have every subset sum 0, ..., T, because at most x of their sizes exceed 1, at least T-2x of them are 1, no size exceeds x+1, and T >= 3x for large r. As 0 <= r-u <= T, H is not good.
We call the component with at least N-L vertices *big*; note that N-L > N/2, and even N/2 > cL for any constant c, for large r. All vertices of C-D outside it are *lost*: together with D they are at most L.

**Step 3: the core.** By the block tree of C, either one vertex leaves only components with at most N/2 vertices, or there is a block Q such that all w(u) <= N/2, where w(u) is the number of vertices attached to C through u in Q, u included. The first contradicts Step 2, and so does Q being an edge (delete its ends) or a cycle (delete two vertices that split the weights w into two parts of at most N/2 each: start at any vertex and move the second one until the part up to it, both included, reaches N/2). So Q is a subdivision of a 2-connected loopless multigraph F0 with all degrees >= 3 and excess t0 = e(F0)-v(F0), 1 <= t0 <= t. In particular t >= 1.
Let W_e be the total w of the interior vertices of the edge e of F0. If W_e > N/2, two vertices split C into parts of at most N/2 as for a cycle (take an end of e first), a contradiction. So, deleting the two ends of e, the interior is lost and W_e <= L. Also w(u) <= L, since what hangs at u is not big.
Replace each vertex v of F0 of degree d by a path of d-2 new vertices, joined by d-3 new edges, and give each new vertex edges at v so that all degrees are 3. The result is a cubic multigraph F, without loops, on 2t0 vertices, 3t0 edges. It is 2-edge-connected: a new edge is not a bridge because v is not a cut vertex of F0, and an old edge is not a bridge of F since it is not one in F0. Old edges have weight W_e, new ones 0; then add w(v), for each v of F0, to the weight of one edge of F at v or in the path of v. The total weight is N, and each weight is at most 3L.

**(P)** *Let X be a set of vertices of F and M a set of edges of F disjoint from X, and let D' be the set of all neighbours of X outside X and all ends of edges in M. If |D'| <= h and |X|, |M| <= h, then the total weight of the edges with an end in X, and of the edges in M, is at most L.* Delete in C the vertices of F0 that correspond to D'. If a vertex v of F0 corresponds to a vertex of X and is not deleted, then no vertex of its path is in D', so the whole path is in X, and every edge of F0 at v goes to X or D'. Hence the interiors of these edges and the vertices of F0 corresponding to X or D', together with everything attached to C through them, are deleted or lie in a set S that has no edge to the rest. S has at most O(L) < N/2 vertices, so it does not contain the big component and is lost.

**Digons.** Suppose F has two parallel edges between u and v. If it has three, F has 2 vertices and total weight at most 9L < N, impossible. Let g = ua, g' = vb be the third edges at u and v. If a = b, the third edge at a is a bridge, which is impossible. So a != b. Replace a-u=v-b by one edge ab, with weight the sum of the four. The new graph is cubic, loopless, 2-edge-connected, with 2 vertices fewer. (P) still holds: when the edge ab has an end in X or is in M, add u and v to the set that is cut off; D' does not change. (The set cut off may now have more than h vertices, but it still consists of the parts belonging to at most 4h edges of the current graph, of bounded multiple of L each, so S is again too small to contain the big component. Nested digons follow by induction.) The weight of the new edge is at most 12L < N/2, so it is lost after deleting a and b, and is at most L. Repeat this. The number of vertices cannot come down to 2, as above. We end with a *simple* cubic graph F* on 2t* vertices, t* <= t, with weights W on its 3t* edges, total N, each at most 3L, and with property (P).

**Step 4: averaging.** For a vertex v let W(v) be the sum of the weights of the 3 edges at v; sum_v W(v) = 2N.

*h = 4.* For an edge e = uv let X = {u,v}. X has at most 4 neighbours outside, and exactly 5 edges have an end in X. By (P), W(u)+W(v)-W(e) <= L. Sum over all edges: 6N-N <= 3t*L, so N <= (3/5) t* L.

*h = 5.* For a vertex v and two neighbours a, b let X = {a,v,b} and f(X) = W(a)+W(v)+W(b)-W(va)-W(vb). There are 6t* such choices, and the sum of f is 12N+6N-4N = 14N. If ab is not an edge, X has at most 5 neighbours outside, and f(X) is the weight of the edges with an end in X, so f(X) <= L. If ab is an edge, it is counted twice in f(X), and X has at most 3 neighbours outside.

*h = 6.* For a vertex v with neighbours a, b, c let X = {v,a,b,c} and f(X) = W(a)+W(b)+W(c). There are 2t* choices, and the sum of f is 6N. The edges va, vb, vc are counted once in f(X). If k of the pairs ab, bc, ca are edges, these are counted twice, all other edges with an end in X once, and X has at most 6-2k neighbours outside.

So for h = 5 and 6: if k edges are counted twice, X has at most h-2k neighbours outside, k <= 3. At most 9 edges have an end in X. If none of the k double edges is among the 12 heaviest edges of F*, there are k other edges among those 12 without an end in X; let M be the set of these. By (P), f(X) <= W(edges with an end in X) + W(M) <= L. (If t* is so small that F* has fewer than 12 edges, then N <= 33L, which is impossible.) If a double edge is among the 12 heaviest, still f(X) <= L+9L by (P) and the bound 3L on each weight. An edge ab is a double edge for at most 2 choices of X, one for each common neighbour of a and b, so this happens at most 24 times. Therefore
14N <= 6t*L + 216L for h = 5, and 6N <= 2t*L + 216L for h = 6.

In the three cases N <= (3/(2h-3)) (t+c)L with a constant c (3/5, 3/7, 3/9).

**Step 5: conclusion.** L(t+c) >= (2h-3)N/3 > (2h-3)r/3, so L+t >= 2 sqrt((2h-3)r/3) - c, and m_h(r) = e(H) >= N+t = r+1+L+t >= r+2 sqrt((2h-3)r/3)-c+1. QED

**Where h <= 6 is used.** For any h the natural sets X are trees with h-2 vertices in F*, which have h neighbours outside and 2h-3 edges; averaging over non-backtracking walks gives the conjectured constant when F* has girth larger than h-2. For h >= 7 short cycles make such walks repeat vertices, and we did not find how to make up for it.

## Checks
`check.py` (Python, standard library, a few minutes) tests, on random simple cubic graphs, the three sums of Step 4 and the counts of neighbours and double edges; and it computes by brute force the largest loss after h deletions in subdivisions of the Heawood graph (girth 6) for h = 2, 3, 4 and in the Tutte-Coxeter graph (girth 8, s = 0) for h = 5, and compares it with (2h-3)s+2h-2; the two agree in all these cases. (The Heawood graph has too short cycles for h = 5: with s = 1 the loss, computed separately, is 25, not 15. Section 1 asks for large girth.) These are sanity checks. The theorem rests on the written proof.

## Review
A separate AI agent, without access to our reasoning, checked the text by hand, found no gap that affects the theorem, and asked for small clarifications, now made. It ran `check.py` and, with its own code, approximated the linear program behind Step 4 on 36 small cubic multigraphs with triangles and nested digons (h = 4, 5, 6) without finding a violation, which is weak evidence at those sizes. It did not check the literature or compute any m_h(r) directly.

## Novelty
On 22 December 2026 we found no earlier statement of this (web search, GitHub, submissions on #714 at erdosproblemaday.com). A search miss is not proof of novelty. The bipartite analogue near n = 2t has been studied (Griggs and Ouyang; Balbuena, García-Vázquez, Marcote and Valenzuela), and we did not check those papers in full. The two facts on random cubic graphs in Section 1 are quoted, not re-proved: edge isoperimetric number at least 2/11 (B. Bollobás, European J. Combin. 9 (1988) 241-244, as cited by Kolesnik and Wormald, arXiv:1311.6555), and short cycle counts converging to independent Poisson variables (Bollobás; Wormald; see McKay, Wormald and Wysocka, Electron. J. Combin. 11 (2004) R66). We read them in later papers' abstracts and introductions, not in the originals. We did not read erdosproblems.com.

## Who did what
Question, proof, program and text by Claude (Anthropic, in Claude Code) working for backlands420. No human has checked the mathematics.
