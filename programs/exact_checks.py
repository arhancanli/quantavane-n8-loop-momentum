"""Exact checks in rational arithmetic (Python standard library only). About one second.
A. Theorem 1: prod_bosons/prod_fermions (k^2+m^2) = F^2 with F the squared overlap of two states of eight fermions; also with coinciding positions.
B. Section 2.3: at a vacuum with c1 = 16, c2 = 9 at the end of the tachyons Str (M^2+s)^-1 is negative for one s and positive for another,
   while all coefficients of D(s) = prod_fermions (s+m^2) - prod_bosons (s+m^2) are >= 0 at the same vacuum.
C. Section 5: three points and three points on a line for which the inequality holds and the inequality of the coefficients fails.
D. Section 4.1: vacua with SU(2) x SU(2) symmetry, m^2 = c1 K(K+1) + c2 K'(K'+1): all coefficients of D as a polynomial in s, c1, c2 are >= 0."""
import sys
from fractions import Fraction as Q
from itertools import product, combinations
from math import factorial, lcm
from collections import Counter
ok = True
def check(name, good):
    global ok; ok = ok and bool(good); print('  ' + name + ': ' + ('yes' if good else 'FAILED'))
# ---- Gaussian rationals as pairs
def mul(a, b): return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])
def inv(a): n = a[0]*a[0] + a[1]*a[1]; return (a[0]/n, -a[1]/n)
def det(M):
    M = [r[:] for r in M]; n = len(M); d = (Q(1), Q(0))
    for i in range(n):
        p = next((r for r in range(i, n) if M[r][i] != (0, 0)), None)
        if p is None: return (Q(0), Q(0))
        if p != i: M[i], M[p] = M[p], M[i]; d = (-d[0], -d[1])
        d = mul(d, M[i][i]); w = inv(M[i][i])
        for r in range(i+1, n):
            if M[r][i] != (0, 0):
                f = mul(M[r][i], w); M[r] = [M[r][c] if c < i else (M[r][c][0] - mul(f, M[i][c])[0], M[r][c][1] - mul(f, M[i][c])[1]) for c in range(n)]
    return d
def gram(X, Y, k):   # orbitals p^i exp(-k p/2 - i x p) on p > 0; X, Y lists of (x, i)
    out = []
    for x, i in X:
        row = []
        for y, j in Y:
            z = inv((Q(k), Q(x - y))); w = (Q(factorial(i + j)), Q(0))
            for _ in range(i + j + 1): w = mul(w, z)
            row.append(w)
        out.append(row)
    return out
def orbitals(P): c = Counter(P); return [(x, i) for x in sorted(c) for i in range(c[x])]
def polys(C):        # C: mass^2 -> weight, bosons positive; integer coefficients of both products after a common rescaling
    C = {a: w for a, w in C.items() if w}; q = lcm(*[Q(a).denominator for a in C]); r = []
    for sign in (-1, 1):
        c = [1]
        for a, w in C.items():
            for _ in range(max(0, sign*w)):
                a1 = int(a*q); c = [0] + c
                for i in range(len(c)-1): c[i] += a1*c[i+1]
        r.append(c)
    return r
print('A. overlap')
for m in ((1, 2, 4, 9), (3, 5, 6, 11), (1, 1, 1, 1), (2, 2, 3, 3), (1, 1, 2, 3), (0, 2, 3, 7)):
    pos = {0: [], 1: []}
    for A in product((0, 1), repeat=4): pos[sum(A) % 2].append(sum(a*x for a, x in zip(A, m)))
    masses = Counter()
    for e in product((0, 0, 1, -1), repeat=4): masses[sum(a*x for a, x in zip(e, m))**2] += (-1)**sum(map(abs, e))
    # the same list from the positions
    twice = Counter()
    for a in (0, 1):
        for b in (0, 1):
            for x in pos[a]:
                for y in pos[b]: twice[(x - y)**2] += (-1)**(a + b)
    same = all(masses[x] == twice[x] for x in set(masses) | set(twice))
    E, O = orbitals(pos[0]), orbitals(pos[1]); good = True; val = []
    for k in (Q(1), Q(5, 2)):
        a = det(gram(E, O, k)); e = det(gram(E, E, k)); o = det(gram(O, O, k)); F = (a[0]**2 + a[1]**2)/(e[0]*o[0]); R = Q(1)
        for x, w in masses.items(): R *= (k*k + x)**w
        good = good and e[1] == o[1] == 0 and F*F == R and (F == 1 if 0 in m else 0 < F < 1); val.append(float(F))
    check('masses %s, different positions %d + %d, F(1) = %.6g, F(5/2) = %.6g' % (m, len(set(pos[0])), len(set(pos[1])), *val), same and good)
print('B. a vacuum with two SU(2) factors, c1 = 16, c2 = 9, sinh = 24/7, cosh = 25/7')
half = Q(1, 2); mult = ((Q(0), Q(0), 2), (Q(1), Q(0), 1), (Q(0), Q(1), 1), (half, half, -2)); C = Counter(); rng = lambda j: [j - i for i in range(int(2*j) + 1)]
for k, r, w in mult:
    for k2, l, w2 in mult:
        for a, b, c, d in product(rng(k), rng(r), rng(k2), rng(l)):
            T1, T2 = a + d, c + b; C[16*k*(k+1) + 9*k2*(k2+1) + Q(576, 49)*(16*T1*T1 + 9*T2*T2) + 2*12*Q(600, 49)*T1*T2] += w*w2
C = {a: w for a, w in C.items() if w}
check('128 + 128 states, no tachyon', sum(w for w in C.values() if w > 0) == 128 == -sum(w for w in C.values() if w < 0) and min(C) >= 0)
check('Str M^(2k) = 0 for k = 0, 1, 2, 3 and Str M^8 > 0', all(sum(w*a**k for a, w in C.items()) == 0 for k in range(4)) and sum(w*a**4 for a, w in C.items()) > 0)
res = lambda s: sum(w/(a + s) for a, w in C.items()); neg = [s for s in range(1, 1000) if res(Q(s)) < 0]; print('  integers s below 1000 with Str (M^2+s)^-1 < 0:', (neg[0], neg[-1], len(neg)) if neg else None)
s0 = min(neg, key=lambda s: res(Q(s))) if neg else 1; print('  Str (M^2+%d)^-1 = %.6e, Str (M^2+1/10)^-1 = %.6e, largest mass^2 = %s' % (s0, float(res(Q(s0))), float(res(Q(1, 10))), max(C)))
check('both signs occur', bool(neg) and res(Q(1, 10)) > 0)
f, b = polys(C); D = [x - y for x, y in zip(f, b)]; check('coefficients of D: s^0 to s^124 positive, s^125 to s^128 zero', all(x > 0 for x in D[:125]) and D[125:] == [0]*4)
print('C. points x = (-4, 0, 2), y = (-2, -2, 3)')
X, Y = (-4, 0, 2), (-2, -2, 3); C = Counter()
for x in X:
    for y in Y: C[(x - y)**2] -= 1
for P in (X, Y):
    for u, v in combinations(P, 2): C[(u - v)**2] += 1
C[0] += 3; f, b = [1], [1]
def times(c, a): c = [0] + c; return [x + a*(c[i+1] if i + 1 < len(c) else 0) for i, x in enumerate(c)]
for x in X:
    for y in Y: f = times(f, (x - y)**2)
for a in [0, 0, 0] + [(u - v)**2 for P in (X, Y) for u, v in combinations(P, 2)]: b = times(b, a)
D = [x - y for x, y in zip(f, b)]; print('  difference, coefficients of s^9, ..., s^0:', D[::-1]); check('the coefficient of s^7 is -14 and the difference is positive at s = 1/10, 1, 7, 10, 100', D[7] == -14 and all(sum(c*s**i for i, c in enumerate(D)) > 0 for s in (Q(1, 10), 1, 7, 10, 100)))
print('D. m^2 = c1 K(K+1) + c2 K\'(K\'+1), with c1 = 4x, c2 = 4y')
part = {0: 5, 3: -8, 8: 3}; F, B = [], []        # 4 K(K+1) -> number of states with sign, for one of the two factors of Lambda(C^8)
for a, w in part.items():
    for b, w2 in part.items(): (B if w*w2 > 0 else F).append((a, b, abs(w*w2)))
def packed(L, x, y):
    r = 1
    for a, b, n in L: r *= (1 + a*x + b*y)**n
    return r
W = max(packed(F, 1, 1).bit_length(), packed(B, 1, 1).bit_length()) + 1; N = 129; f = packed(F, 1 << W, 1 << (W*N)); b = packed(B, 1 << W, 1 << (W*N)); mask = (1 << W) - 1; pos = neg = 0; low = [N, N]; top = (1 << (W*N)) - 1
for j in range(N):
    fr = (f >> (W*N*j)) & top; br = (b >> (W*N*j)) & top
    for i in range(N):
        d = ((fr >> (W*i)) & mask) - ((br >> (W*i)) & mask); pos += d > 0; neg += d < 0
        if d: low = [min(low[0], i), min(low[1], j)]
check('%d + %d states; %d positive and %d negative coefficients; smallest powers of c1 and c2: %s' % (sum(n for *_, n in F), sum(n for *_, n in B), pos, neg, low), pos > 0 and neg == 0 and low == [2, 2])
print('RESULT ALL CHECKS PASSED' if ok else 'RESULT OPEN'); sys.exit(not ok)
