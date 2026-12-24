"""Conjecture 1 (coefficients of D(s) = prod_fermions (s+m^2) - prod_bosons (s+m^2) are >= 0) at random points with rational masses squared.
Exact integers; no statement between the points. usage: exact_points.py [number of points of each kind, default 1000]"""
import random, sys
from fractions import Fraction as Q
from itertools import product
from math import lcm
from collections import Counter
def signs(C):
    """C: mass^2 -> number of states, bosons positive. None if there is a tachyon, else the number of negative coefficients, -1 if D = 0.
    Factors that occur in both products are cancelled; if D without them has coefficients >= 0, then so has D."""
    C = {a: w for a, w in C.items() if w}; q = lcm(*[Q(a).denominator for a in C]); C = {int(a*q): w for a, w in C.items()}
    if min(C) < 0: return None
    assert all(sum(w*a**k for a, w in C.items()) == 0 for k in range(4)); P = []
    for sg in (-1, 1):
        c = [1]
        for a, w in C.items():
            for _ in range(max(0, sg*w)):
                c = [0] + c
                for i in range(len(c)-1): c[i] += a*c[i+1]
        P.append(c)
    assert len(P[0]) == len(P[1]); D = [x - y for x, y in zip(*P)]; assert D[-4:] == [0]*4
    return sum(x < 0 for x in D) if any(D) else -1
EPS = [(e, (-1)**sum(map(abs, e))) for e in product((0, 0, 1, -1), repeat=4)]
def gram(G):
    C = Counter()
    for e, w in EPS: C[sum(G[i][j]*e[i]*e[j] for i in range(4) if e[i] for j in range(4) if e[j])] += w
    return C
def vectors(q): return gram([[sum(x*y for x, y in zip(u, v)) for v in q] for u in q])
def second(a, sides):
    x, y, z = sides; cA, cB, cC = Q(y*y+z*z-x*x, 2*y*z), Q(x*x+z*z-y*y, 2*x*z), Q(x*x+y*y-z*z, 2*x*y); r = [[Q(1)]*4 for _ in range(4)]
    for (i, j), c in {(0, 1): cA, (2, 3): cA, (0, 2): cB, (1, 3): cB, (0, 3): cC, (1, 2): cC}.items(): r[i][j] = r[j][i] = -c
    return gram([[r[i][j]*a[i]*a[j] for j in range(4)] for i in range(4)])
def lmul(a, b):
    r = Counter()
    for (k, u), x in a.items():
        for (l, v), y in b.items(): r[k+l, tuple(p+q for p, q in zip(u, v))] += x*y
    return r
def X(i): e = [0, 0, 0]; e[i] = 1; return Counter({(0, tuple(e)): 1, (0, tuple(-t for t in e)): 1})
def lin(*L):
    r = Counter()
    for c, k, p in L:
        for (l, u), x in p.items(): r[l+k, u] += c*x
    return r
one = Counter({(0, (0, 0, 0)): 1}); x0, x1, x2 = X(0), X(1), X(2); dif = lin((1, 0, x0), (-1, 0, x1))     # Section 7 of quantavane-n8-vacuum-energy, charges in units of 1/2
CH = lmul(lmul(dif, dif), lin((1, 0, one), (1, 0, lmul(x2, x2)), (-2, 3, lmul(x0, x2)), (1, 8, lmul(x0, x0)), (-1, 8, one)))
def family(Ch, Sh, c, s, y, b):
    r = Counter()
    for (k, (g0, g1, g2)), w in CH.items(): r[k + (Ch*g1 - Sh*(c*g0 - y*s*g2))**2 + y*y*g2*g2 + b*b*g0*g0] += w
    return r
HALF = Q(1, 2); FAC = ((Q(0), Q(0), 2), (Q(1), Q(0), 1), (Q(0), Q(1), 1), (HALF, HALF, -2))
def rng(j): return [j - i for i in range(int(2*j)+1)]
def two(d, y):
    q = y*d*d; a, b = 1+d, 1-d; C = Counter()
    for k, r, w in FAC:
        for k2, l, w2 in FAC:
            for m1, m2, m3, m4 in product(rng(k), rng(r), rng(k2), rng(l)):
                T1, T2 = m1+m4, m3+m2; C[(a*T1+b*T2)**2 + 2*q*(2*a*a*k*(k+1) + 2*b*b*k2*(k2+1) - a*a*T1*T1 - b*b*T2*T2) + q*q*(a*T1-b*T2)**2] += w*w2
    return C
def vec(n, m=9):
    while True:
        v = [random.randint(-m, m) for _ in range(n)]
        if any(v): return v
def draw(kind):
    if kind == 'four charges in a plane': return vectors([vec(2) for _ in range(4)])
    if kind == 'charges q1, q2, q3, q3 in space': a, b, c = vec(3), vec(3), vec(3); return vectors([a, b, c, c])
    if kind == 'second type of Gram matrix':
        while True:
            sd = [random.randint(1, 12) for _ in range(3)]
            if 2*max(sd) < sum(sd): return second([random.randint(1, 20) for _ in range(4)], sd)
    if kind == 'two SU(2) factors': return two(Q(random.randint(1, 267), 1000), Q(random.randint(1, 100), 100))
    p = Q(random.randint(1, 40), random.randint(1, 40)); Ch, Sh = (p*p+1)/(2*p), (p*p-1)/(2*p); q = Q(random.randint(-20, 20), random.randint(1, 20)); c, s = (1-q*q)/(1+q*q), 2*q/(1+q*q)
    if kind == 'family of Section 7 of quantavane-n8-vacuum-energy, y != 0': return family(Ch, Sh, c, s, Q(random.randint(1, 40), random.choice((1, 5, 10, 20))), Q(0))
    b = Q(random.randint(1, 40), random.choice((1, 5, 10, 20))); return family(Ch, Sh, c, Q(0), Q(0), b)       # y = 0: s does not enter, |c| <= 1
KINDS = ('four charges in a plane', 'charges q1, q2, q3, q3 in space', 'second type of Gram matrix', 'family of Section 7 of quantavane-n8-vacuum-energy, y != 0', 'family of Section 7 of quantavane-n8-vacuum-energy, y = 0, b != 0', 'two SU(2) factors')
if __name__ == '__main__':
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 1000; random.seed(20261226); ok = True
    for kind in KINDS:
        st = Counter()
        while st['>= 0'] + st['negative'] < n:
            r = signs(draw(kind)); st['tachyon' if r is None else 'zero' if r == -1 else 'negative' if r else '>= 0'] += 1
        print(kind + ':', dict(st), flush=True); ok = ok and st['negative'] == 0
    r = signs(gram([[Q(x) for x in r] for r in ((8, 3, Q(5, 2), Q(-5, 2)), (3, 7, Q(5, 2), 2), (Q(5, 2), Q(5, 2), 1, 0), (Q(-5, 2), 2, 0, 1))]))
    print('control, the list of masses of Section 8.3 of quantavane-n8-vacuum-energy, where V_1 > 0:', r, 'negative coefficients'); ok = ok and r and r > 0
    print('RESULT ALL CHECKS PASSED' if ok else 'RESULT OPEN'); sys.exit(not ok)
