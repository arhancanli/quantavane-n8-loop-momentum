// Theorems 2 and 3: D(s) = prod_fermions (s+m^2) - prod_bosons (s+m^2) has only coefficients >= 0. Integers only, no floating point in the proof.
// Every mass^2 is a sum of squares of linear forms f (times integers >= 0). The parameter region is a union of simplicial cones with integer rays
// on which no form changes its sign (the program cuts until this is true). With q = sum t_i r_i, t_i >= 0, every factor s+m^2 has coefficients >= 0 in (s,t).
// The masses occur in pairs, prod_F = A_F^2, prod_B = A_B^2, and D = (A_F-A_B)(A_F+A_B). The program finds the sign of every coefficient of A_F-A_B:
// it computes A_F and A_B modulo K primes below 2^31 and turns the residues of the difference into mixed radix digits. With M = product of the primes,
// |coefficient| < 2^B and M > 2^(B+33), the last digit is 0 for a number >= 0 and p-1 for a number < 0; any other value would show an error.
// usage: cones CASE [control]   CASE = 4 | 3+1 | 2+2 | 2+1+1 | 1+1+1+1 (four charges, numbers on orthogonal axes) | family (Section 7 of quantavane-n8-vacuum-energy, y = b = 0)
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <vector>
#include <array>
#include <string>
#include <map>
#include <algorithm>
#include <numeric>
#include <ctime>
using namespace std; typedef uint32_t W; typedef uint64_t L; typedef array<long, 4> R; typedef array<R, 4> Cone;
struct State { vector<R> f; vector<long> w; int mult, par; };          // mass^2 = sum w_a f_a(q)^2; mult = half the number of states; par 1 fermions, 0 bosons
const int DEG = 64; static int row_[DEG + 1][2 * DEG + 1][2 * DEG + 1];  // monomial s^(64-h) t^e, |e| = 2h: index row_[h][e0][e1] + e2, e3 = 2h-e0-e1-e2
long ev(const R &f, const R &r) { long x = 0; for (int i = 0; i < 4; i++) x += f[i] * r[i]; return x; }
vector<State> charges(const vector<int> &axes) { vector<State> S; for (int x0 = 0; x0 < 81; x0++) { int x = x0, e[4], nz = 0, first = 0; for (int i = 0; i < 4; i++) { e[i] = x % 3 == 2 ? -1 : x % 3; x /= 3; if (e[i]) { nz++; if (!first) first = e[i]; } }
    if (first < 0) continue; State s; s.par = nz % 2; s.mult = nz ? 1 << (4 - nz) : 8; int at = 0; for (int n : axes) { R f{0, 0, 0, 0}; for (int i = at; i < at + n; i++) f[i] = e[i]; at += n; s.f.push_back(f); s.w.push_back(1); } S.push_back(s); } return S; }
vector<State> family() { // graded character (x0-x1)^2 [5 - 4 l^3 x0 + l^8 (x0^2-1)], x_i = z_i + 1/z_i; coordinates of q: (k, u, v, 0), mass^2 = kappa k^2 + (g1 u - g0 v)^2
  typedef map<array<int, 3>, int> P; auto mul = [](const P &a, const P &b) { P c; for (auto &x : a) for (auto &y : b) c[{x.first[0] + y.first[0], x.first[1] + y.first[1], x.first[2] + y.first[2]}] += x.second * y.second; return c; };
  P d{{{0, 1, 0}, 1}, {{0, -1, 0}, 1}, {{0, 0, 1}, -1}, {{0, 0, -1}, -1}}, x0{{{0, 1, 0}, 1}, {{0, -1, 0}, 1}}, l3{{{3, 0, 0}, -4}}, l8{{{8, 0, 0}, 1}}, br{{{0, 0, 0}, 5}};
  for (auto &t : mul(l3, x0)) br[t.first] += t.second; P sq = mul(x0, x0); sq[{0, 0, 0}] -= 1; for (auto &t : mul(l8, sq)) br[t.first] += t.second; P c = mul(mul(d, d), br);
  vector<State> S; int F = 0, B = 0; for (auto &t : c) { if (!t.second) continue; int k = t.first[0], g0 = t.first[1], g1 = t.first[2], n = t.second; (n > 0 ? B : F) += abs(n); bool zero = !g0 && !g1; if (c.at({k, -g0, -g1}) != n || (zero && n % 2)) { puts("FAILED symmetry"); exit(1); }
    if (!zero && (g1 < 0 || (g1 == 0 && g0 < 0))) continue; State s; s.par = n < 0; s.mult = zero ? abs(n) / 2 : abs(n); s.f = {R{0, g1, -g0, 0}, R{1, 0, 0, 0}}; s.w = {1, k}; S.push_back(s); }
  if (F != 128 || B != 128) { puts("FAILED number of states"); exit(1); } return S; }
struct Fac { long c[4][4]; int mult, par; };
void multiply(vector<W> &a, const long c[4][4], int m, L p) { // degree m -> m+1, factor s + sum c_ij t_i t_j; terms c*y < 2^12 * 2^31, at most 11 of them
  static L acc[2 * DEG + 2]; for (int h = m + 1; h >= 1; h--) { int d = 2 * h; for (int e0 = 0; e0 <= d; e0++) for (int e1 = 0; e0 + e1 <= d; e1++) { int n = d - e0 - e1 + 1; W *o = &a[row_[h][e0][e1]]; bool any = false;
      for (int i = 0; i < 4; i++) for (int j = i; j < 4; j++) { long k0 = c[i][j] * (i == j ? 1 : 2); if (!k0) continue; int e[4] = {0, 0, 0, 0}; e[i]++; e[j]++; if (e0 < e[0] || e1 < e[1]) continue; int lo = e[2], hi = n - 1 - e[3]; if (hi < lo) continue;
          if (!any) { any = true; for (int k = 0; k < n; k++) acc[k] = h <= m ? o[k] : 0; } const W *q = &a[row_[h - 1][e0 - e[0]][e1 - e[1]]]; int len = hi - lo + 1; L *ac = acc + lo; L kk = k0; for (int k = 0; k < len; k++) ac[k] += kk * q[k]; }
      if (any) for (int k = 0; k < n; k++) o[k] = (W)(acc[k] % p); else if (h > m) memset(o, 0, n * sizeof(W)); } } }
L power(L a, L e, L p) { L r = 1; for (a %= p; e; e >>= 1, a = a * a % p) if (e & 1) r = r * a % p; return r; }
int main(int ac, char **av) { if (ac < 2) return 2; string name = av[1]; bool control = ac > 2; vector<State> S; vector<Cone> todo, done; clock_t t0 = clock();
  int N = 0; for (int h = 0; h <= DEG; h++) for (int a = 0; a <= 2 * h; a++) for (int b = 0; a + b <= 2 * h; b++) { row_[h][a][b] = N; N += 2 * h - a - b + 1; }
  if (name == "family") { S = family(); // u >= k >= 0, 0 <= v <= u: the square with corners (k,v) = (0,0), (1,0), (0,1), (1,1) at u = 1, cut along a diagonal
    todo = {Cone{R{0, 1, 0, 0}, R{1, 1, 0, 0}, R{1, 1, 1, 0}, R{0, 0, 0, 0}}, Cone{R{0, 1, 0, 0}, R{0, 1, 1, 0}, R{1, 1, 1, 0}, R{0, 0, 0, 0}}}; }
  else { vector<int> axes; for (char ch : name) if (ch >= '1' && ch <= '4') axes.push_back(ch - '0'); if (accumulate(axes.begin(), axes.end(), 0) != 4) return 2; S = charges(axes);
    Cone c; int at = 0; for (int n : axes) { for (int i = 0; i < n; i++) { R r{0, 0, 0, 0}; for (int k = 0; k <= i; k++) r[at + k] = 1; c[at + i] = r; } at += n; } todo = {c}; }   // on every axis q_1 >= q_2 >= ... >= 0
  if (control) { for (auto &s : S) if (s.par == 0 && s.mult == 1) { for (auto &w : s.w) w *= 4; puts("control: the mass of one pair of bosonic states is doubled"); break; } }
  int cnt[2] = {0, 0}; for (auto &s : S) cnt[s.par] += s.mult; if (cnt[0] != DEG || cnt[1] != DEG) { puts("FAILED degree"); return 1; }
  while (!todo.empty()) { Cone c = todo.back(); todo.pop_back(); bool cut = false; for (auto &s : S) { for (size_t a = 0; a < s.f.size() && !cut; a++) { int p = -1, q = -1; for (int i = 0; i < 4; i++) { long v = ev(s.f[a], c[i]); if (v > 0 && p < 0) p = i; if (v < 0 && q < 0) q = i; }
        if (p >= 0 && q >= 0) { long vp = ev(s.f[a], c[p]), vq = -ev(s.f[a], c[q]), g = 0; R r; for (int k = 0; k < 4; k++) { r[k] = vq * c[p][k] + vp * c[q][k]; g = gcd(g, r[k]); } for (auto &x : r) x /= g; Cone c1 = c, c2 = c; c1[p] = r; c2[q] = r; todo.push_back(c1); todo.push_back(c2); cut = true; } } if (cut) break; }
    if (!cut) done.push_back(c); }
  printf("case %s: %d + %d factors, %d monomials, %zu cones\n", name.c_str(), cnt[1], cnt[0], N, done.size()); long bad = 0; vector<W> A[2]; A[0].resize(N); A[1].resize(N);
  for (size_t ci = 0; ci < done.size(); ci++) { Cone c = done[ci]; vector<Fac> F; double bits[2] = {0, 0}; long cmax = 0;
    for (auto &s : S) { Fac f; f.mult = s.mult; f.par = s.par; memset(f.c, 0, sizeof f.c); long sum = 0; for (size_t a = 0; a < s.f.size(); a++) { long v[4]; bool pos = false, neg = false; for (int i = 0; i < 4; i++) { v[i] = ev(s.f[a], c[i]); pos |= v[i] > 0; neg |= v[i] < 0; } if (pos && neg) { puts("FAILED sign of a form"); return 1; }
        for (int i = 0; i < 4; i++) for (int j = 0; j < 4; j++) f.c[i][j] += s.w[a] * v[i] * v[j]; }
      for (auto &x : f.c) for (long y : x) { sum += y; cmax = max(cmax, y); if (y < 0) { puts("FAILED negative coefficient"); return 1; } } bits[s.par] += s.mult * log2(1.0 + sum); F.push_back(f); }
    if (cmax >= 2048) { puts("FAILED size of a coefficient"); return 1; }                         // 2*cmax*2^31*11 < 2^64
    double B = ceil(max(bits[0], bits[1]) + 0.01); vector<L> P; double have = 0; for (L p = (1ull << 31) - 1; have < B + 33; p -= 2) { bool pr = true; for (L t = 3; t * t <= p; t += 2) if (p % t == 0) { pr = false; break; } if (pr) { P.push_back(p); have += log2((double)p) - 1e-9; } }
    int K = P.size(); vector<vector<W>> D(K, vector<W>(N));
    for (int k = 0; k < K; k++) { L p = P[k]; for (int par = 0; par < 2; par++) { A[par][0] = 1; int m = 0; for (auto &f : F) if (f.par == par) for (int z = 0; z < f.mult; z++) multiply(A[par], f.c, m++, p); if (m != DEG) { puts("FAILED degree"); return 1; } } for (int i = 0; i < N; i++) D[k][i] = (W)((A[1][i] + p - A[0][i]) % p); }
    vector<vector<L>> inv(K, vector<L>(K)); for (int i = 0; i < K; i++) for (int j = 0; j < i; j++) inv[i][j] = power(P[j], P[i] - 2, P[i]);
    long pos = 0, neg = 0, zero = 0, err = 0; L x[64]; for (int i = 0; i < N; i++) { bool z = true; for (int k = 0; k < K; k++) { L v = D[k][i], p = P[k]; for (int j = 0; j < k; j++) v = (v + p - x[j] % p) % p * inv[k][j] % p; x[k] = v; z = z && v == 0; } if (z) zero++; else if (x[K - 1] == 0) pos++; else if (x[K - 1] == P[K - 1] - 1) neg++; else err++; }
    printf("cone %zu rays", ci); for (auto &r : c) if (r[0] || r[1] || r[2] || r[3]) printf(" (%ld,%ld,%ld,%ld)", r[0], r[1], r[2], r[3]); printf(": coefficients below 2^%.0f, %d primes; positive %ld, zero %ld, negative %ld, impossible %ld, %.0f s\n", B, K, pos, zero, neg, err, (double)(clock() - t0) / CLOCKS_PER_SEC); fflush(stdout); if (err) { puts("FAILED digits"); return 1; } bad += neg; if (control && neg) break; }
  if (control) { puts(bad ? "negative coefficients occur, as they must" : "FAILED: the control has no negative coefficient"); puts(bad ? "RESULT ALL CHECKS PASSED" : "RESULT OPEN"); return !bad; }
  puts(bad ? "RESULT OPEN" : "RESULT ALL CHECKS PASSED"); return bad != 0; }
