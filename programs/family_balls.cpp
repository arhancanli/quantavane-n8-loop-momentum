// Theorem 4, program with radii (family_margins.cpp is the other one). Vacua with two SU(2) factors and phi != 0: 0 < d <= 0.268, 0 < y <= 1.
// Statement: every coefficient of s^j, j = 0, ..., 124, in D(s) = prod_fermions (s+N) - prod_bosons (s+N) is positive.
// N = (a T1 + b T2)^2 + 2 q (2 a^2 C + 2 b^2 C' - a^2 T1^2 - b^2 T2^2) + q^2 (a T1 - b T2)^2,  a = 1+d, b = 1-d, q = y d^2.
// Arithmetic: every number carries a radius (midpoint and radius in double precision, rounding to nearest, u = 2^-53).
// On a box d = dc + rd x, y = yc + ry z, |x|,|z| <= 1, all products are polynomials in (x,z), cut at total order p; T bounds the sum of
// the absolute values of all coefficients of order >= p. The bounds of all radii are computed along the way, nothing is estimated in advance.
//   part 1: 1/64 <= d <= 0.268, all 128 + 128 factors at once.
//   part 2: 0 <= d <= 1/64. States with T1+T2 = 0 ("light", 48 + 48) have N = d^2 nu, the others ("heavy") 80 + 80.
//           F_l - B_l = sum delta_i d^(96-2i) s^i with delta_47 = delta_48 = 0, F_h - B_h = d^4 E (both proved in the paper), and
//           D = (F_l - B_l) F_h + B_l d^4 E is divided by d^(96-2j) for j <= 46 and by d^4 for j >= 46.
// usage: family_balls [0 | 1 | 2]   0 the theorem, 1 and 2 controls that must stay open
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <map>
#include <array>
#include <algorithm>
#include <ctime>
using namespace std; typedef vector<double> V;
const double U = 1.1102230246251565e-16, UP = 1 + 1e-14, TINY = 1e-280;
struct State { int w; double m, n, P, Q; };            // w > 0 bosons, w < 0 fermions; m = T1+T2, n = T1-T2; all numbers are multiples of 1/4
vector<State> S;
int p, NB, off_[64];                                    // coefficient of x^i z^k at off_[i]+k, i+k < p
void basis(int q) { p = q; NB = 0; for (int i = 0; i < p; i++) { off_[i] = NB; NB += p - i; } }
struct TP { V m, r; double T; };                        // midpoints, radii, bound for the orders >= p
void states(int control) {
  // Lambda(C^2 x C^2) = 2 (0,0) + (1,0) + (0,1) - 2 (1/2,1/2) as a graded representation of SU(2) x SU(2); one copy for (K,R), one for (K',L)
  struct M { double j, l; int w; } f[4] = {{0, 0, 2}, {1, 0, 1}, {0, 1, 1}, {.5, .5, -2}}; map<array<double, 4>, int> c;
  for (auto &u : f) for (auto &v : f) for (double k = -u.j; k <= u.j; k++) for (double r = -u.l; r <= u.l; r++) for (double k2 = -v.j; k2 <= v.j; k2++) for (double l = -v.l; l <= v.l; l++) {
    double T1 = k + l, T2 = k2 + r, m = T1 + T2, n = T1 - T2, C = u.j * (u.j + 1), C2 = v.j * (v.j + 1); if (m < 0 || (m == 0 && n < 0)) { m = -m; n = -n; }
    c[{m, n, 2 * C + 2 * C2 - T1 * T1 - T2 * T2, 2 * C - 2 * C2 - T1 * T1 + T2 * T2}] += u.w * v.w; }
  int F = 0, B = 0; for (auto &x : c) if (x.second) { S.push_back({x.second, x.first[0], x.first[1], x.first[2], x.first[3]}); (x.second > 0 ? B : F) += abs(x.second); }
  printf("states: %d bosonic, %d fermionic\n", B, F); if (B != 128 || F != 128) { puts("FAILED states"); exit(1); }
  if (control == 1) for (auto &s : S) if (s.m == 0 && s.n == 0 && s.P == 3 && s.w > 0) { s.P = 3.5; printf("control 1: %d light states with nu = 6y at d = 0 get nu = 7y\n", s.w); break; }
}
// product of (s+N) over the bosons (par=1) or fermions (par=-1); which = 0 all, 1 light with N replaced by nu, 2 heavy
vector<TP> product(int which, int par, double dc, double rd, double yc, double ry) {
  int n = 0; auto in = [&](const State &s) { return (which == 0 || (which == 1) == (s.m == 0)) && (s.w > 0) == (par > 0); };
  for (auto &s : S) if (in(s)) n += abs(s.w);
  vector<TP> c(n + 1); for (auto &x : c) { x.m.assign(NB, 0); x.r.assign(NB, 0); x.T = 0; } c[0].m[0] = 1; int cur = 0; TP t; t.m.resize(NB); t.r.resize(NB);
  double pd[7], py[3], qd[7], qy[3]; pd[0] = py[0] = qd[0] = qy[0] = 1; for (int i = 1; i < 7; i++) { pd[i] = pd[i - 1] * dc; qd[i] = qd[i - 1] * rd; } for (int i = 1; i < 3; i++) { py[i] = py[i - 1] * yc; qy[i] = qy[i - 1] * ry; }
  static const double bin[7][7] = {{1}, {1, 1}, {1, 2, 1}, {1, 3, 3, 1}, {1, 4, 6, 4, 1}, {1, 5, 10, 10, 5, 1}, {1, 6, 15, 20, 15, 6, 1}};
  for (auto &s : S) { if (!in(s)) continue; double a[7][3] = {}; int e = which == 1 ? 2 : 0;       // N = sum a[i][k] d^i y^k, for light states divided by d^2
    if (!e) { a[0][0] = s.m * s.m; a[1][0] = 2 * s.m * s.n; a[5][2] = 2 * s.m * s.n; a[6][2] = s.m * s.m; }
    a[2 - e][0] = s.n * s.n; a[2 - e][1] = 2 * s.P; a[3 - e][1] = 4 * s.Q; a[4 - e][1] = 2 * s.P; a[4 - e][2] = s.n * s.n;
    struct Te { int i, k; double v, rv; }; vector<Te> te; V H(p, 0.0); double Ht = 0;
    for (int i = 0; i < 7; i++) for (int k = 0; k < 3; k++) { double v = 0, av = 0; for (int g = i; g < 7; g++) for (int h = k; h < 3; h++) if (a[g][h] != 0) { double x = bin[g][i] * bin[h][k] * pd[g - i] * py[h - k] * qd[i] * qy[k]; v += a[g][h] * x; av += fabs(a[g][h]) * x; }
      if (av == 0) continue; double rv = 60 * U * av * UP; te.push_back({i, k, v, rv}); if (i + k < p) H[i + k] += (fabs(v) + rv) * UP; Ht += (fabs(v) + rv) * UP; }   // at most 34 roundings on every path
    Ht *= UP;
    for (int z = 0; z < abs(s.w); z++) { cur++; for (int j = cur; j >= 0; j--) { fill(t.m.begin(), t.m.end(), 0.0); fill(t.r.begin(), t.r.end(), 0.0); double T = 0;
        if (j < cur) { const TP &o = c[j]; for (auto &x : te) { double v = x.v, av = fabs(v) + x.rv, w = x.rv + 20 * U * fabs(v);            // at most 21 products and 21 sums for each coefficient, 22 roundings on a path; the two that 20 u does not cover are in rv: 60 u times the absolute sum, of which N needs 34
            for (int i = 0; i + x.i + x.k < p; i++) { int L = p - x.i - x.k - i; const double *om = &o.m[off_[i]], *orr = &o.r[off_[i]]; double *tm = &t.m[off_[i + x.i] + x.k], *tr = &t.r[off_[i + x.i] + x.k]; for (int k = 0; k < L; k++) { tm[k] += v * om[k]; tr[k] += av * orr[k] + w * fabs(om[k]); } } }
          double h[64] = {}; for (int i = 0; i < p; i++) { const double *om = &o.m[off_[i]], *orr = &o.r[off_[i]]; for (int k = 0; k < p - i; k++) h[i + k] += fabs(om[k]) + orr[k]; }
          T = Ht * o.T; for (int g = 1; g < p; g++) if (H[g] > 0) for (int l = p - g; l < p; l++) T += H[g] * h[l]; }
        if (j > 0) { const TP &o = c[j - 1]; for (int b = 0; b < NB; b++) { t.m[b] += o.m[b]; t.r[b] += o.r[b] + 20 * U * fabs(o.m[b]); } T += o.T; }
        for (int b = 0; b < NB; b++) t.r[b] = t.r[b] * UP + TINY; t.T = T * (1 + 1e-13) + TINY; swap(c[j].m, t.m); swap(c[j].r, t.r); c[j].T = t.T; } } }   // T: fewer than 500 additions of non-negative numbers
  return c; }
// lower bound on x in [x0,1], z in [-1,1] for all polynomials in the ball; q = order; layout with order p. Taylor shifts to mx*mz cells.
double low(const TP &c, int q, double x0, int mx, int mz) {
  double ab = 0, R = c.T; for (int i = 0; i < q; i++) for (int k = 0; k < q - i; k++) { ab += fabs(c.m[off_[i] + k]); R += c.r[off_[i] + k]; }
  double best = 1e300, hx = (1 - x0) / (2 * mx), hz = 1.0 / mz; static double a[64][64], e[64];
  for (int u = 0; u < mx; u++) { double xc = x0 + hx * (2 * u + 1); for (int i = 0; i < q; i++) for (int k = 0; k < q; k++) a[i][k] = k < q - i ? c.m[off_[i] + k] : 0;
    for (int i = 0; i < q - 1; i++) for (int j = q - 2; j >= i; j--) for (int k = 0; k < q; k++) a[j][k] += xc * a[j + 1][k];
    double f = 1; for (int i = 0; i < q; i++) { for (int k = 0; k < q; k++) a[i][k] *= f; f *= hx; }
    for (int w = 0; w < mz; w++) { double zc = -1 + hz * (2 * w + 1), lo = 0; for (int i = 0; i < q; i++) { for (int k = 0; k < q; k++) e[k] = a[i][k]; for (int k = 0; k < q - 1; k++) for (int j = q - 2; j >= k; j--) e[j] += zc * e[j + 1];
        double g = 1; for (int k = 0; k < q; k++) { double v = e[k] * g; g *= hz; if (i == 0 && k == 0) lo += v; else if (i % 2 == 0 && k % 2 == 0) lo += min(0.0, v); else lo -= fabs(v); } } best = min(best, lo); } }
  return best - (R + 3e-13 * ab) * (1 + 1e-12); }                                                    // fewer than 1100 roundings on every path: at most 81 in each of the two shifts (all centres and widths are exact) and 784 sums; weights with sum <= ab
TP diff(const TP &a, const TP &b) { TP d = a; for (int i = 0; i < NB; i++) { d.m[i] = a.m[i] - b.m[i]; d.r[i] = (a.r[i] + b.r[i] + 2 * U * (fabs(a.m[i]) + fabs(b.m[i]))) * UP + TINY; } d.T = (a.T + b.T) * UP; return d; }
double size1(const TP &a, int q) { double t = a.T; for (int i = 0; i < p; i++) for (int k = 0; k < p - i; k++) if (i + k < q) t += fabs(a.m[off_[i] + k]) + a.r[off_[i] + k]; return t * (1 + 1e-12); }
// dst += f x^e a b, everything of order >= q goes to the tail; A collects absolute values, cnt the number of additions
struct Acc { V m, r, A; double T; long cnt; Acc() : m(NB, 0), r(NB, 0), A(NB, 0), T(0), cnt(0) {}
  void add(const TP &a, const TP &b, int e, double f, int q) { double ha[64] = {}, hb[64] = {}, sa, sb; for (int i = 0; i < p; i++) for (int k = 0; k < p - i; k++) { ha[i + k] += fabs(a.m[off_[i] + k]) + a.r[off_[i] + k]; hb[i + k] += fabs(b.m[off_[i] + k]) + b.r[off_[i] + k]; }
    sa = a.T; sb = b.T; for (int g = 0; g < p; g++) { sa += ha[g]; sb += hb[g]; } double t = a.T * sb + sa * b.T; for (int g = 0; g < p; g++) for (int h = 0; h < p; h++) if (g + h + e >= q) t += ha[g] * hb[h]; T = (T + f * t) * (1 + 1e-12);
    for (int i = 0; i + e < q; i++) for (int k = 0; i + k + e < q; k++) { double x = a.m[off_[i] + k] * f, rx = (a.r[off_[i] + k] + 4 * U * fabs(a.m[off_[i] + k])) * f * UP + TINY; if (x == 0 && rx <= 2 * TINY) continue;
      for (int g = 0; i + k + e + g < q; g++) for (int h = 0; i + k + e + g + h < q; h++) { double y = b.m[off_[g] + h], ry = b.r[off_[g] + h]; int o = off_[i + g + e] + k + h; m[o] += x * y; A[o] += fabs(x * y); r[o] += fabs(x) * ry + rx * (fabs(y) + ry); } } cnt += NB; }
  TP out() { TP o; o.m = m; o.r = r; o.T = T; for (int i = 0; i < NB; i++) o.r[i] = (r[i] + (cnt + 10) * U * 1.01 * A[i]) * (1 + 1e-11) + TINY; return o; } };
struct Cell { double a, b, c, d; };
int main(int ac, char **av) { int control = ac > 1 ? atoi(av[1]) : 0; states(control); const double D1 = 1.0 / 64, DMAX = 0.268; double ymax = control == 2 ? 1.2 : 1; if (control == 2) puts("control 2: y up to 1.2, where there are tachyons");
  if (!(DMAX * DMAX - 4 * DMAX + 1 < 0)) { puts("FAILED range"); return 1; }                           // 0.268 > 2 - sqrt 3, the smaller root of x^2 - 4 x + 1
  bool ok = true; clock_t t0 = clock(); double worst = 1e300; int wj = -1; long total = 0;
  for (int part = 2; part >= 1 && ok; part--) { basis(part == 1 ? 16 : 28); vector<Cell> st; double end = part == 1 ? D1 : 0; double start = end; long n = 0; double area = 0, whole = 0;
    if (part == 2) { st.push_back({0, D1, 0, ymax}); end = D1; } else while (end < DMAX) { double b = min(DMAX, end * 1.09); st.push_back({end, b, 0, ymax}); end = b; }
    for (auto &x : st) whole += (x.b - x.a) * (x.d - x.c);
    while (!st.empty() && ok) { Cell c = st.back(); st.pop_back(); double ym = (c.c + c.d) / 2; if (c.d - c.c > 0.31) { st.push_back({c.a, c.b, c.c, ym}); st.push_back({c.a, c.b, ym, c.d}); continue; }
      n++; double yc = ym, ry = (c.d - c.c) / 2 * (1 + 1e-12) + 4e-16; int fail = -1; double w = 1e300, fr = 0; int wjj = -1;
      auto judge = [&](int j, const TP &d, int q, double x0, double ref) { double l = low(d, q, x0, 4, 2); if (!(l > 0)) l = low(d, q, x0, 16, 8); if (!(l > 0)) { fail = j; fr = l / ref; } else if (l / ref < w) { w = l / ref; wjj = j; } };
      if (part == 1) { double dc = (c.a + c.b) / 2, rd = (c.b - c.a) / 2 * (1 + 1e-12) + 4e-16; auto F = product(0, -1, dc, rd, yc, ry), B = product(0, 1, dc, rd, yc, ry); if (F.size() != 129 || B.size() != 129) { puts("FAILED degree"); return 1; }
        for (int j = 0; j <= 124 && fail < 0; j++) judge(j, diff(F[j], B[j]), p, -1, F[j].m[0]); }
      else { double rd = c.b; if (rd != 0.015625) { puts("FAILED box"); return 1; } auto Fl = product(1, -1, 0, rd, yc, ry), Bl = product(1, 1, 0, rd, yc, ry), Fh = product(2, -1, 0, rd, yc, ry), Bh = product(2, 1, 0, rd, yc, ry); if (Fl.size() != 49 || Bl.size() != 49 || Fh.size() != 81 || Bh.size() != 81) { puts("FAILED degree"); return 1; }
        vector<TP> dl(49), dh(81), E(81); for (int i = 0; i <= 48; i++) dl[i] = diff(Fl[i], Bl[i]); for (int i = 0; i <= 80; i++) dh[i] = diff(Fh[i], Bh[i]);
        bool zero = true; for (int i = 47; i <= 48; i++) for (int b = 0; b < NB; b++) zero = zero && fabs(dl[i].m[b]) <= dl[i].r[b]; for (int i = 0; i <= 80; i++) for (int a = 0; a < 4; a++) for (int k = 0; k < p - a; k++) zero = zero && fabs(dh[i].m[off_[a] + k]) <= dh[i].r[off_[a] + k];
        if (!zero) { printf("the coefficients that must vanish do not: y in [%g,%g]\n", c.c, c.d); if (!control) { puts("FAILED identity"); return 1; } ok = false; break; }
        double d4 = rd * rd * rd * rd; for (int i = 0; i <= 80; i++) { E[i].m.assign(NB, 0); E[i].r.assign(NB, 0); E[i].T = dh[i].T / d4 * UP; for (int a = 0; a < 4; a++) for (int k = 0; k < p - a; k++) dh[i].m[off_[a] + k] = dh[i].r[off_[a] + k] = 0;
          for (int a = 4; a < p; a++) for (int k = 0; k < p - a; k++) { E[i].m[off_[a - 4] + k] = dh[i].m[off_[a] + k] / d4; E[i].r[off_[a - 4] + k] = (dh[i].r[off_[a] + k] / d4 + 8 * U * fabs(E[i].m[off_[a - 4] + k])) * UP + TINY; } }
        double pw[128]; pw[0] = 1; for (int i = 1; i < 128; i++) pw[i] = pw[i - 1] * rd;                 // rd = 2^-6 exactly, so all powers are exact
        for (int j = 0; j <= 124 && fail < 0; j++) { bool top = j >= 46; int q = top ? p - 4 : p; Acc s; for (int i = max(0, j - 80); i <= min(48, j); i++) { int m = j - i, e1 = top ? 92 - 2 * i : 2 * m, e2 = top ? 96 - 2 * i : 2 * m; if (i <= 46) s.add(dl[i], Fh[m], e1, pw[e1], q); s.add(Bl[i], top ? E[m] : dh[m], e2, pw[e2], q); }
          TP d = s.out(); judge(j, d, q, 0, fabs(d.m[0]) + TINY); } }
      if (fail >= 0) { if (c.d - c.c < 2e-3 || (part == 1 && c.b / c.a < 1.003)) { printf("OPEN: d in [%.6g,%.6g], y in [%.6g,%.6g], power s^%d, bound %.3g\n", c.a, c.b, c.c, c.d, fail, fr); ok = false; break; }
        if (part == 1 && (c.b / c.a - 1) > 0.35 * (c.d - c.c)) { double x = sqrt(c.a * c.b); st.push_back({c.a, x, c.c, c.d}); st.push_back({x, c.b, c.c, c.d}); } else { st.push_back({c.a, c.b, c.c, ym}); st.push_back({c.a, c.b, ym, c.d}); } continue; }
      area += (c.b - c.a) * (c.d - c.c); if (w < worst) { worst = w; wj = wjj; } }
    total += n; if (ok && fabs(area / whole - 1) > 1e-9) { puts("FAILED cover"); return 1; }
    printf("part %d: d in [%g,%g], y in [0,%g]: %s, %ld boxes, smallest lower bound (relative to the constant term) %.3e at s^%d, %.0f s\n", part, start, end, ymax, ok ? "closed" : "open", n, worst, wj, (double)(clock() - t0) / CLOCKS_PER_SEC); fflush(stdout); }
  if (control) { puts(ok ? "FAILED: the control closed" : "the control stays open, as it must"); puts(ok ? "RESULT OPEN" : "RESULT ALL CHECKS PASSED"); return ok; }
  puts(ok ? "RESULT ALL CHECKS PASSED" : "RESULT OPEN"); return !ok; }
