"""Exact checks for 'Prime determinant signatures for transfer-matrix path products on rooted trees'.
Integer / Fraction arithmetic only. Run: PYTHONDONTWRITEBYTECODE=1 python3 paper_checks.py"""
import random, itertools
from fractions import Fraction
from math import gcd
from sympy import prime, Matrix

random.seed(20261206)
PR = [int(prime(k)) for k in range(1, 400)]

def mm(A, B):
    return [[sum(A[i][k]*B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]
def det(A):
    n = len(A)
    if n == 1: return A[0][0]
    s = 0
    for perm in itertools.permutations(range(n)):
        sgn = 1
        for i in range(n):
            for j in range(i+1, n):
                if perm[i] > perm[j]: sgn = -sgn
        t = sgn
        for i in range(n): t *= A[i][perm[i]]
        s += t
    return s
def ident(d): return [[int(i == j) for j in range(d)] for i in range(d)]
def unimod(d, steps=6):
    M = ident(d)
    for _ in range(steps):
        i, j = random.sample(range(d), 2)
        c = random.choice([-3, -2, -1, 1, 2, 3])
        E = ident(d); E[i][j] = c
        M = mm(M, E)
    if random.random() < .5:
        P = ident(d); P[0], P[1] = P[1], P[0]; M = mm(M, P)
    return M
def random_tree(n):
    return [(random.randrange(i), i) for i in range(1, n)]  # parent[i] < i, edge (parent, child)

def routes(tree):
    par = {c: p for p, c in tree}
    eidx = {c: k for k, (p, c) in enumerate(tree)}
    R = {0: []}
    for c in range(1, len(tree)+1):
        R[c] = R[par[c]] + [eidx[c]]
    return R

def check_trees(kind, ntrees, d):
    bad = 0; checked = 0
    for _ in range(ntrees):
        n = random.randint(2, 11)
        tree = random_tree(n)
        m = len(tree)
        primes = random.sample(PR[:60], m)
        Ms, Dd = [], []
        for k in range(m):
            if kind == "unimodular":
                M = unimod(d)
            else:  # nonzero det coprime to every edge prime
                while True:
                    diag = [random.choice([1, 1, 2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37]) for _ in range(d)]
                    if all(gcd(x, p) == 1 for x in diag for p in primes): break
                M = mm(unimod(d), [[diag[i] if i == j else 0 for j in range(d)] for i in range(d)])
            Ms.append(M); Dd.append(det(M))
        R = routes(tree)
        S = {}
        for v, path in R.items():
            U = ident(d)
            for k in path:
                K = ident(d); K[0][0] = primes[k]
                U = mm(U, mm(K, Ms[k]))
            S[v] = abs(det(U))
            pred = 1
            for k in path: pred *= primes[k] * abs(Dd[k])
            assert S[v] == pred
        if len(set(S.values())) != len(S): bad += 1
        # decoding: gcd(S, product of all edge primes) = product of path primes
        allp = 1
        for p in primes: allp *= p
        for v, path in R.items():
            pi = 1
            for k in path: pi *= primes[k]
            assert gcd(S[v], allp) == pi
        checked += 1
    return checked, bad

for kind in ("unimodular", "coprime-det"):
    for d in (2, 3):
        c, b = check_trees(kind, 400, d)
        print("TREES %-12s d=%d trees=%d collisions=%d" % (kind, d, c, b))

# counterexamples
def S_of(Ms_primes):
    d = len(Ms_primes[0][0]); U = ident(d)
    for M, p in Ms_primes:
        K = ident(d); K[0][0] = p
        U = mm(U, mm(K, M))
    return abs(det(U))
I2 = ident(2)
print("CEX H1 (repeated prime, M=I): routes root->a, root->b:", S_of([(I2, 3)]), S_of([(I2, 3)]))
Sing = [[1, 1], [1, 1]]
print("CEX H2 (singular edge): |det| of root->a and root->a->b:", S_of([(Sing, 5)]), S_of([(Sing, 5), (I2, 7)]))
print("CEX H3 (p_e | D_e'): root->a with diag(1,3), p=2; root->b with diag(2,1), p=3:",
      S_of([([[1, 0], [0, 3]], 2)]), S_of([([[2, 0], [0, 1]], 3)]))
print("CEX cycle: walks z x y vs x y z with unimodular I, primes z=2,x=3,y=5:",
      S_of([(I2, 2), (I2, 3), (I2, 5)]), S_of([(I2, 3), (I2, 5), (I2, 2)]))

# weighted matrix-tree
def edges_colex(n): return [(i, j) for j in range(2, n+1) for i in range(1, j)]
def lap_total(n, w):
    L = [[0]*n for _ in range(n)]
    for (i, j), x in w.items():
        i -= 1; j -= 1
        L[i][i] += x; L[j][j] += x; L[i][j] -= x; L[j][i] -= x
    return int(Matrix([r[1:] for r in L[1:]]).det(method="bareiss"))
def trees_ids(n):
    E = edges_colex(n); ids = []
    for T in itertools.combinations(range(len(E)), n-1):
        par = list(range(n+1))
        def f(x):
            while par[x] != x: par[x] = par[par[x]]; x = par[x]
            return x
        pr = 1; ok = True
        for t in T:
            a, b = f(E[t][0]), f(E[t][1])
            if a == b: ok = False; break
            par[a] = b; pr *= PR[t]
        if ok: ids.append(pr)
    return ids
print("KIRCHHOFF colex totals n=1..10:")
tot = {}
for n in range(1, 11):
    E = edges_colex(n)
    tot[n] = lap_total(n, {e: PR[k] for k, e in enumerate(E)}) if n > 1 else 1
print("  ", [tot[n] for n in range(1, 11)])
for n in range(2, 8):
    ids = trees_ids(n)
    assert len(ids) == n**(n-2) and len(set(ids)) == len(ids) and sum(ids) == tot[n]
    print("  n=%d trees=%d (Cayley %d) distinct IDs=%d sum(IDs)==det: 1" % (n, len(ids), n**(n-2), len(set(ids))))
for n in range(2, 9):
    assert lap_total(n, {e: 1 for e in edges_colex(n)}) == n**(n-2)
print("  all-ones labels give n^(n-2), n=2..8: 1")
# weighted Cayley with vertex primes: sum_T prod_v x_v^{deg v} = (prod x)(sum x)^{n-2}
for n in range(2, 8):
    x = {v: PR[v-1] for v in range(1, n+1)}
    w = {(i, j): x[i]*x[j] for i in range(1, n+1) for j in range(i+1, n+1)}
    prod = 1
    for v in x: prod *= x[v]
    assert lap_total(n, w) == prod * sum(x.values())**(n-2)
print("  vertex-prime Cayley identity n=2..7: 1")

# weight conservation
def rand_colstoch(d):
    cols = []
    for _ in range(d):
        a = [Fraction(random.randint(0, 5)) for _ in range(d)]
        if sum(a) == 0: a[0] = Fraction(1)
        s = sum(a); cols.append([x/s for x in a])
    return [[cols[j][i] for j in range(d)] for i in range(d)]
ok = 0
for _ in range(300):
    d = random.randint(2, 4); k = random.randint(1, 6)
    U = ident(d)
    for _ in range(k): U = mm(U, rand_colstoch(d))
    assert all(sum(U[i][j] for i in range(d)) == 1 for j in range(d)); ok += 1
print("STOCHASTIC products of column-stochastic Fraction matrices keep column sums 1:", ok, "/ 300")
A = [[Fraction(2), 0], [0, Fraction(1)]]; B = [[Fraction(1, 2), 0], [0, Fraction(1)]]
print("  factors not stochastic, product AB =", mm(A, B), "conserves weight")
print("  shear [[1,1],[0,1]] on e2 =", [r[0] for r in mm([[1, 1], [0, 1]], [[0], [1]])], "weight 1 -> 2")
def flow(tree, d, Ms, split, q):
    kids = {}
    for k, (p, c) in enumerate(tree): kids.setdefault(p, []).append((c, k))
    leaves = {}
    def go(v, x):
        if v not in kids: leaves[v] = x; return
        for c, k in kids[v]:
            y = [sum(Ms[k][i][j]*x[j] for j in range(d))*split[k] for i in range(d)]
            go(c, y)
    go(0, q); return leaves
good = 0
for _ in range(100):
    n = random.randint(2, 10); tree = random_tree(n); d = random.randint(2, 3)
    Ms = [rand_colstoch(d) for _ in tree]
    kids = {}
    for k, (p, c) in enumerate(tree): kids.setdefault(p, []).append(k)
    split = [None]*len(tree)
    for p, ks in kids.items():
        r = [Fraction(random.randint(1, 5)) for _ in ks]; s = sum(r)
        for k, x in zip(ks, r): split[k] = x/s
    q = [Fraction(random.randint(0, 9)) for _ in range(d)]
    lv = flow(tree, d, Ms, split, q)
    assert sum(sum(x) for x in lv.values()) == sum(q); good += 1
print("BRANCH-SPLIT total leaf weight == w(q) exactly:", good, "/ 100 random trees")
