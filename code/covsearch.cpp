// Search for good coverings of S^2 by N equal caps (minimise the largest
// circumradius of the spherical Delaunay triangulation).
// Local optimiser: L-BFGS on a smooth maximum (log-sum-exp, beta raised in
// stages) of q_T = 1-cos R_T, with the triangulation kept Delaunay by flips.
// Modes: fresh (random starts), hop (basin hopping from a file or a fresh
// start), sym (random starts inside a random finite symmetry group).
// Output is only a candidate: polish.py finishes it, the verifiers judge it.
// build: clang++ -O3 -march=native -std=c++17 -o covsearch covsearch.cpp
// usage: covsearch MODE N TARGETDEG SECONDS SEED OUTPREFIX [startfile]
#include <algorithm>
#include <array>
#include <ctime>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <random>
#include <string>
#include <vector>
using namespace std;
typedef vector<double> V;
struct D3 { double x, y, z; };
static inline D3 operator+(D3 a, D3 b) { return {a.x+b.x, a.y+b.y, a.z+b.z}; }
static inline D3 operator-(D3 a, D3 b) { return {a.x-b.x, a.y-b.y, a.z-b.z}; }
static inline D3 operator*(double s, D3 a) { return {s*a.x, s*a.y, s*a.z}; }
static inline double dot(D3 a, D3 b) { return a.x*b.x + a.y*b.y + a.z*b.z; }
static inline D3 cross(D3 a, D3 b) { return {a.y*b.z-a.z*b.y, a.z*b.x-a.x*b.z, a.x*b.y-a.y*b.x}; }
static inline D3 unit(D3 a) { return (1/sqrt(dot(a, a)))*a; }
typedef vector<D3> Pts;
mt19937_64 rng;
double U() { return uniform_real_distribution<double>(0, 1)(rng); }
double G() { static normal_distribution<double> d; return d(rng); }
D3 rnd() { return unit({G(), G(), G()}); }

struct Tri { int v[3], nb[3]; };              // nb[i] is opposite v[i]
struct Mesh {
  vector<Tri> t; bool ok = false;
  // simple O(N^2) incremental hull, then adjacency
  bool build(const Pts& P) {
    int n = P.size(); ok = false;
    vector<array<int,3>> f; 
    int i1 = 1, i2 = -1, i3 = -1; double best = 0;
    for (int i = 1; i < n; i++) { double d = dot(P[i]-P[0], P[i]-P[0]); if (d > best) best = d, i1 = i; }
    best = 0; for (int i = 0; i < n; i++) { D3 c = cross(P[i1]-P[0], P[i]-P[0]); double d = dot(c, c); if (d > best) best = d, i2 = i; }
    if (i2 < 0) return false;
    D3 nn = cross(P[i1]-P[0], P[i2]-P[0]); best = 0;
    for (int i = 0; i < n; i++) { double d = fabs(dot(nn, P[i]-P[0])); if (d > best) best = d, i3 = i; }
    if (i3 < 0 || best < 1e-9) return false;
    int a = 0, b = i1, c = i2, d = i3;
    if (dot(nn, P[d]-P[0]) > 0) swap(b, c);
    f = {{a,b,c},{a,c,d},{c,b,d},{b,a,d}};
    vector<int> mark(n*n, 0); int stamp = 0; vector<array<int,3>> g;
    for (int p = 0; p < n; p++) {
      if (p == a || p == b || p == c || p == d) continue;
      g.clear(); stamp++; static vector<array<int,2>> ed; ed.clear();
      for (auto& q : f) {
        D3 m = cross(P[q[1]]-P[q[0]], P[q[2]]-P[q[0]]);
        if (dot(m, P[p]-P[q[0]]) > 1e-15) for (int k = 0; k < 3; k++) { int u = q[k], w = q[(k+1)%3]; mark[u*n+w] = stamp; ed.push_back({u, w}); }
        else g.push_back(q);
      }
      if (ed.empty()) return false;
      for (auto& e : ed) if (mark[e[1]*n+e[0]] != stamp) g.push_back({e[0], e[1], p});
      f.swap(g);
    }
    if ((int)f.size() != 2*n-4) return false;
    vector<int> em(n*n, -1); t.resize(f.size());
    for (int i = 0; i < (int)f.size(); i++) for (int k = 0; k < 3; k++) { t[i].v[k] = f[i][k]; em[f[i][k]*n+f[i][(k+1)%3]] = i; }
    for (auto& q : t) for (int k = 0; k < 3; k++) { int r = em[q.v[(k+2)%3]*n+q.v[(k+1)%3]]; if (r < 0) return false; q.nb[k] = r; }
    return ok = true;
  }
  bool update(const Pts& P) {                 // restore Delaunay after a move
    if (!ok) return build(P);
    for (auto& q : t) if (dot(P[q.v[0]], cross(P[q.v[1]], P[q.v[2]])) <= 1e-12) return build(P);
    static vector<int> st; st.clear(); for (int i = 0; i < (int)t.size(); i++) st.push_back(i);
    int fl = 0;
    while (!st.empty()) {
      int i = st.back(); st.pop_back();
      for (int k = 0; k < 3; k++) {
        int j = t[i].nb[k], a = t[i].v[k], b = t[i].v[(k+1)%3], c = t[i].v[(k+2)%3];
        int m = 0; while (m < 3 && t[j].nb[m] != i) m++; if (m == 3) return build(P);
        int d = t[j].v[m];
        if (t[j].v[(m+1)%3] != c) return build(P);
        D3 nrm = cross(P[b]-P[a], P[c]-P[a]);
        if (dot(nrm, P[d]-P[a]) > 1e-13) {
          if (++fl > 2000) return build(P);
          int nab = t[i].nb[(k+2)%3], nca = t[i].nb[(k+1)%3], ncd = t[j].nb[(m+2)%3], ndb = t[j].nb[(m+1)%3];
          // ncd is across edge (d,c), ndb across edge (b,d)
          t[i] = {{a, b, d}, {ndb, j, nab}}; t[j] = {{a, d, c}, {ncd, nca, i}};
          for (int q = 0; q < 3; q++) { if (t[ndb].nb[q] == j) { t[ndb].nb[q] = i; break; } }
          for (int q = 0; q < 3; q++) { if (t[nca].nb[q] == i) { t[nca].nb[q] = j; break; } }
          st.push_back(i); st.push_back(j); break;
        }
      }
    }
    return true;
  }
};

struct Sym {                                   // orbit structure of a point set
  bool on = false; vector<array<D3,3>> g;      // rows
  struct Orb { int start; vector<int> el; vector<int> stab; }; vector<Orb> orb;
};
static inline D3 app(const array<D3,3>& m, D3 p) { return {dot(m[0], p), dot(m[1], p), dot(m[2], p)}; }
static inline D3 appT(const array<D3,3>& m, D3 p) { return p.x*m[0] + p.y*m[1] + p.z*m[2]; }
void symmetrise(const Sym& S, Pts& X) {
  for (auto& o : S.orb) {
    D3 s{0,0,0}; for (int k = 0; k < (int)o.el.size(); k++) s = s + appT(S.g[o.el[k]], X[o.start+k]);
    D3 r{0,0,0}; for (int h : o.stab) r = r + app(S.g[h], s);
    r = (1.0/(o.stab.size()*o.el.size()))*r;
    for (int k = 0; k < (int)o.el.size(); k++) X[o.start+k] = app(S.g[o.el[k]], r);
  }
}

struct Opt {
  Mesh M; const Sym* S = nullptr; double qref = 1, beta = 100;
  double qmax(const Pts& P) {
    if (!M.update(P)) return 9;
    double m = 0;
    for (auto& t : M.t) { D3 a = P[t.v[0]], b = P[t.v[1]], c = P[t.v[2]]; D3 bc = cross(b, c), n = cross(a, b)+bc+cross(c, a); m = max(m, 1-dot(a, bc)/sqrt(dot(n, n))); }
    return m;
  }
  double f(const Pts& P, Pts& g) {
    int N = P.size(); g.assign(N, {0,0,0});
    if (!M.update(P)) return 1e9;
    static V q, L; static Pts nh; int m = M.t.size(); q.resize(m); L.resize(m); nh.resize(m); double mx = 0;
    for (int i = 0; i < m; i++) { auto& t = M.t[i]; D3 a = P[t.v[0]], b = P[t.v[1]], c = P[t.v[2]]; D3 bc = cross(b, c), n = cross(a, b)+bc+cross(c, a); double l = sqrt(dot(n, n)); L[i] = l; nh[i] = (1/l)*n; q[i] = 1-dot(a, bc)/l; mx = max(mx, q[i]); }
    double s = 0, k = beta/qref;
    for (int i = 0; i < m; i++) s += exp(k*(q[i]-mx));
    for (int i = 0; i < m; i++) {
      double e = k*(q[i]-mx); if (e < -40) continue; double w = exp(e)/s/qref;
      auto& t = M.t[i]; double cR = 1-q[i];
      for (int j = 0; j < 3; j++) { D3 b = P[t.v[(j+1)%3]], c = P[t.v[(j+2)%3]]; D3 d = (1/L[i])*(cross(b, c) - cR*cross(b-c, nh[i])); g[t.v[j]] = g[t.v[j]] - w*d; }
    }
    for (int i = 0; i < N; i++) g[i] = g[i] - dot(g[i], P[i])*P[i];
    if (S && S->on) symmetrise(*S, g);
    return mx/qref + log(s)/beta;
  }
  void lbfgs(Pts& P, int iters, double tol) {
    int N = P.size(); const int H = 12; vector<Pts> s(H), y(H); V rho(H); int cnt = 0;
    Pts g, gn, Q(N), d(N); double fx = f(P, g);
    for (int it = 0; it < iters; it++) {
      d = g; V al(H);
      for (int k = cnt-1; k >= max(0, cnt-H); k--) { int j = k%H; double a = 0; for (int i = 0; i < N; i++) a += dot(s[j][i], d[i]); a *= rho[j]; al[j] = a; for (int i = 0; i < N; i++) d[i] = d[i] - a*y[j][i]; }
      if (cnt) { int j = (cnt-1)%H; double yy = 0; for (int i = 0; i < N; i++) yy += dot(y[j][i], y[j][i]); double sc = 1/(rho[j]*yy); for (auto& v : d) v = sc*v; }
      for (int k = max(0, cnt-H); k < cnt; k++) { int j = k%H; double b = 0; for (int i = 0; i < N; i++) b += dot(y[j][i], d[i]); b *= rho[j]; for (int i = 0; i < N; i++) d[i] = d[i] + (al[j]-b)*s[j][i]; }
      double gd = 0, mxd = 0; for (int i = 0; i < N; i++) { gd += dot(g[i], d[i]); mxd = max(mxd, dot(d[i], d[i])); } mxd = sqrt(mxd);
      if (gd <= 0) { if (!cnt) break; cnt = 0; continue; }
      double cap = 0.3*sqrt(2*qref), st = (cnt ? 1 : 0.05*cap/mxd); st = min(st, cap/mxd);
      double fn = 0; int bt = 0;
      for (; bt < 25; bt++) { for (int i = 0; i < N; i++) Q[i] = unit(P[i] - st*d[i]); fn = f(Q, gn); if (fn <= fx - 1e-4*st*gd) break; st *= bt < 3 ? 0.5 : 0.2; }
      if (bt == 25) { if (!cnt) break; cnt = 0; fx = f(P, g); continue; }
      int j = cnt%H; s[j].resize(N); y[j].resize(N); double sy = 0;
      for (int i = 0; i < N; i++) { s[j][i] = Q[i]-P[i]; y[j][i] = gn[i]-g[i]; sy += dot(s[j][i], y[j][i]); }
      double dec = fx-fn; P = Q; g = gn; fx = fn;
      if (sy > 1e-18) { rho[j] = 1/sy; cnt++; if (cnt == 1<<30) cnt = H; } else cnt = 0;
      if (dec < tol) break;
    }
  }
  // returns max q; stops early if clearly worse than cut
  double run(Pts& P, double q0, double cut, int lo, int hi) {
    static const double B[] = {20, 60, 200, 700, 2500, 9000, 30000, 100000};
    static const double keep[] = {9, 9, 9, .03, .012, .005, .002, 9};
    qref = q0; M.ok = false; double q = 9;
    for (int k = lo; k < hi; k++) { beta = B[k]; lbfgs(P, k < 2 ? 80 : 250, 0.02/beta); q = qmax(P); if (q > cut*(1+keep[k]) + 0) return q; }
    return q;
  }
};

typedef array<D3,3> Mat;
Mat mul(const Mat& a, const Mat& b) { Mat r; for (int i = 0; i < 3; i++) { r[i] = a[i].x*b[0] + a[i].y*b[1] + a[i].z*b[2]; } return r; }
Mat rot(D3 u, double t) { u = unit(u); double c = cos(t), s = sin(t), C = 1-c; return {{{c+u.x*u.x*C, u.x*u.y*C-u.z*s, u.x*u.z*C+u.y*s}, {u.y*u.x*C+u.z*s, c+u.y*u.y*C, u.y*u.z*C-u.x*s}, {u.z*u.x*C-u.y*s, u.z*u.y*C+u.x*s, c+u.z*u.z*C}}}; }
Mat neg(Mat m) { for (auto& r : m) r = -1.0*r; return m; }
bool same(const Mat& a, const Mat& b) { double s = 0; for (int i = 0; i < 3; i++) { D3 d = a[i]-b[i]; s += dot(d, d); } return s < 1e-9; }
vector<Mat> close(vector<Mat> gen) {
  vector<Mat> G{{{{1,0,0},{0,1,0},{0,0,1}}}};
  for (size_t i = 0; i < G.size() && G.size() < 200; i++) for (auto& h : gen) { Mat m = mul(G[i], h); bool f = false; for (auto& x : G) if (same(x, m)) { f = true; break; } if (!f) G.push_back(m); }
  return G;
}
vector<Mat> randGroup(string& name) {
  const double PI = M_PI; D3 z{0,0,1}, x{1,0,0}; Mat I{{{1,0,0},{0,1,0},{0,0,1}}}; vector<Mat> g;
  Mat mh = neg(rot(z, PI)), mv = neg(rot(x, PI)); double ph = (1+sqrt(5.0))/2;
  double r = U(); int n = 2 + (int)(5*U()*U()*1.3); if (n > 7) n = 7; char b[32]; 
  if (r < .30) { g = {rot(z, 2*PI/n)}; sprintf(b, "C%d", n); }
  else if (r < .55) { g = {rot(z, 2*PI/n), rot(x, PI)}; sprintf(b, "D%d", n); }
  else if (r < .60) { g = {neg(I)}; sprintf(b, "Ci"); }
  else if (r < .65) { g = {mh}; sprintf(b, "Cs"); }
  else if (r < .71) { g = {neg(rot(z, PI/n))}; sprintf(b, "S%d", 2*n); }
  else if (r < .76) { g = {rot(z, 2*PI/n), mv}; sprintf(b, "C%dv", n); }
  else if (r < .80) { g = {rot(z, 2*PI/n), mh}; sprintf(b, "C%dh", n); }
  else if (r < .84) { g = {rot(z, 2*PI/n), rot(x, PI), mh}; sprintf(b, "D%dh", n); }
  else if (r < .88) { g = {neg(rot(z, PI/n)), rot(x, PI)}; sprintf(b, "D%dd", n); }
  else if (r < .93) { g = {rot(z, PI), rot({1,1,1}, 2*PI/3)}; sprintf(b, "T"); }
  else if (r < .95) { g = {rot(z, PI), rot({1,1,1}, 2*PI/3), neg(I)}; sprintf(b, "Th"); }
  else if (r < .96) { g = {rot(z, PI), rot({1,1,1}, 2*PI/3), neg(rot(z, PI/2))}; sprintf(b, "Td"); }
  else if (r < .98) { g = {rot(z, PI/2), rot({1,1,1}, 2*PI/3)}; sprintf(b, "O"); }
  else { g = {rot({0,1,ph}, 2*PI/5), rot({1,1,1}, 2*PI/3)}; sprintf(b, "I"); }
  name = b; return close(g);
}
bool symStart(int N, Pts& P, Sym& S, string& name) {
  S = Sym(); S.on = true; S.g = randGroup(name); int o = S.g.size(); if (o > N || o > 60) return false;
  // special positions: axes of rotations (used at most once) and mirror planes
  struct Sp { D3 u; int size; }; vector<Sp> ax; vector<D3> mir;
  for (auto& m : S.g) {
    double tr = m[0].x+m[1].y+m[2].z, det = dot(m[0], cross(m[1], m[2]));
    if (det > 0 && tr < 2.999) {
      D3 u{m[2].y-m[1].z, m[0].z-m[2].x, m[1].x-m[0].y};
      if (dot(u, u) < 1e-9) { D3 v = rnd(); u = v + app(m, v); }
      u = unit(u);
      for (int sg = -1; sg <= 1; sg += 2) { D3 w = sg*u; bool f = false; for (auto& a : ax) for (auto& h : S.g) { D3 e = app(h, a.u)-w; if (dot(e, e) < 1e-9) { f = true; break; } } if (!f) { int st = 0; for (auto& h : S.g) { D3 e = app(h, w)-w; if (dot(e, e) < 1e-9) st++; } ax.push_back({w, o/st}); } }
    }
    if (det < 0 && fabs(tr-1) < 1e-9) { D3 v = rnd(); D3 u = v - app(m, v); if (dot(u, u) > 1e-9) mir.push_back(unit(u)); }
  }
  for (int tries = 0; tries < 60; tries++) {
    Pts gen; int left = N; for (auto& a : ax) if (U() < .5 && a.size <= left) { gen.push_back(a.u); left -= a.size; }
    while (!mir.empty() && left >= o/2 && (left%o || U() < .35)) { D3 u = mir[rng()%mir.size()], v = rnd(); v = unit(v - dot(v, u)*u); gen.push_back(v); left -= o/2; }
    if (left%o) continue;
    for (; left; left -= o) gen.push_back(rnd());
    P.clear(); S.orb.clear(); bool bad = false;
    for (D3 p : gen) {
      Sym::Orb ob; ob.start = P.size();
      for (int h = 0; h < o; h++) { D3 e = app(S.g[h], p)-p; if (dot(e, e) < 1e-9) ob.stab.push_back(h); }
      for (int h = 0; h < o; h++) { D3 w = app(S.g[h], p); bool f = false; for (int k = ob.start; k < (int)P.size(); k++) { D3 e = P[k]-w; if (dot(e, e) < 1e-9) { f = true; break; } } if (!f) { P.push_back(w); ob.el.push_back(h); } }
      S.orb.push_back(ob);
    }
    if ((int)P.size() == N && !bad) return true;
  }
  return false;
}
// push points apart so that starts are roughly uniform (keeps symmetry)
void spread(Pts& P, const Sym* S, int it) {
  int N = P.size(); double r0 = sqrt(4*M_PI/N);
  for (int k = 0; k < it; k++) {
    Pts F(N, {0,0,0});
    for (int i = 0; i < N; i++) for (int j = i+1; j < N; j++) { D3 d = P[i]-P[j]; double r2 = dot(d, d)/(r0*r0)+1e-6; if (r2 > 6) continue; double w = 1/(r2*r2); if (w > 50) w = 50; F[i] = F[i]+w*d; F[j] = F[j]-w*d; }
    for (int i = 0; i < N; i++) { double l = sqrt(dot(F[i], F[i])); double st = 0.15; if (st*l > 0.15*r0) st = 0.15*r0/l; F[i] = P[i]+st*F[i]; }
    if (S && S->on) symmetrise(*S, F);
    for (int i = 0; i < N; i++) P[i] = unit(F[i]);
  }
}
double deg(double q) { return acos(1-q)*180/M_PI; }
void save(const Pts& P, const string& f) { FILE* o = fopen(f.c_str(), "w"); for (auto& p : P) fprintf(o, "%.17g,%.17g,%.17g\n", p.x, p.y, p.z); fclose(o); }
bool loadP(const char* f, Pts& P) { FILE* i = fopen(f, "r"); if (!i) return false; double a, b, c; P.clear(); while (fscanf(i, "%lf,%lf,%lf", &a, &b, &c) == 3) P.push_back(unit({a, b, c})); fclose(i); return true; }
void kick(Pts& P, Mesh& M) {
  int N = P.size(); double r0 = sqrt(4*M_PI/N), r = U();
  M.ok = false; M.build(P); 
  if (r < .5) {                               // move 1-2 points into other triangles
    int k = U() < .75 ? 1 : 2;
    while (k--) { int i = rng()%N; auto& t = M.t[rng()%M.t.size()]; if (t.v[0] == i || t.v[1] == i || t.v[2] == i) continue; P[i] = unit(P[t.v[0]]+P[t.v[1]]+P[t.v[2]]); M.ok = false; if (!M.build(P)) return; }
  } else if (r < .85) {                       // scramble a patch
    D3 c = rnd(); double rad = (1.2+2.0*U())*r0, am = (0.25+0.5*U())*r0; for (auto& p : P) if (acos(max(-1.0, min(1.0, dot(p, c)))) < rad) p = unit(p + am*rnd());
  } else if (r < .93) {                       // rotate a cap
    D3 c = rnd(); double ca = 1-2*(0.1+0.4*U()); Mat m = rot(c, r0*(0.3+U())); for (auto& p : P) if (dot(p, c) > ca) p = app(m, p);
  } else { double am = (0.05+0.25*U())*r0; for (auto& p : P) p = unit(p + am*rnd()); }
}
int main(int c, char** v) {
  if (c < 7) { fprintf(stderr, "usage: covsearch fresh|hop|sym N targetdeg seconds seed outprefix [start]\n"); return 1; }
  string mode = v[1], out = v[6]; int N = atoi(v[2]); double tgt = atof(v[3]), sec = atof(v[4]); rng.seed(atoll(v[5]));
  double qt = 1-cos(tgt*M_PI/180), best = 9; auto el = [] { return clock()/(double)CLOCKS_PER_SEC; };   // CPU time, so budgets do not depend on machine load
  Opt O; long runs = 0, hits = 0; string name = "-"; Pts B;
  vector<pair<double, Pts>> top;               // best 10 distinct candidates
  auto offer = [&](const Pts& P, double q, const char* tag) {
    if (q < 8 && (top.size() < 10 || q < top.back().first)) {
      bool dup = false; for (auto& t : top) if (fabs(t.first-q) < 1e-7*qt) dup = true;
      if (!dup) { top.push_back({q, P}); sort(top.begin(), top.end(), [](auto& a, auto& b) { return a.first < b.first; }); if (top.size() > 10) top.pop_back(); }
    }
    if (q < best) { best = q; B = P; char b[256]; sprintf(b, "%s-%d-%s.txt", out.c_str(), N, v[5]); save(P, b); printf("N=%d %s t=%.0f run=%ld R=%.7f gap=%+.7f %s\n", N, mode.c_str(), el(), runs, deg(q), deg(q)-tgt, tag); fflush(stdout); }
  };
  auto fresh = [&](Pts& P) { P.resize(N); for (auto& p : P) p = rnd(); spread(P, nullptr, 30); O.S = nullptr; };
  if (mode == "fresh") while (el() < sec) { Pts P; fresh(P); runs++; double q = O.run(P, qt, qt, 0, 8); if (q < qt*(1+1e-4)) hits++; offer(P, q, "-"); }
  else if (mode == "sym") while (el() < sec) {
    Pts P; Sym S; if (!symStart(N, P, S, name)) continue; spread(P, &S, 30); O.S = &S; runs++;
    double q = O.run(P, qt, qt, 0, 8); O.S = nullptr; if (q > qt*1.006) continue;
    Pts Q = P; for (auto& p : Q) p = unit(p + 1e-3*sqrt(4*M_PI/N)*rnd()); double q2 = O.run(Q, qt, qt*1.01, 3, 8);
    if (q2 < q) q = q2, P = Q; if (q < qt*(1+1e-4)) hits++; offer(P, q, name.c_str());
  } else {
    Pts cur; double qc = 9; int stall = 0;
    // start file may have a few points too many or too few: drop random points
    // or add points at random triangle centres (new random choice each restart)
    auto start = [&]() {
      if (!loadP(v[7], cur)) return false;
      while ((int)cur.size() > N) { cur[rng()%cur.size()] = cur.back(); cur.pop_back(); }
      while ((int)cur.size() < N) { if (!O.M.build(cur)) return false; auto& t = O.M.t[rng()%O.M.t.size()]; cur.push_back(unit(cur[t.v[0]]+cur[t.v[1]]+cur[t.v[2]])); }
      return true;
    };
    bool given = c > 7 && start();
    if (given) { O.S = nullptr; qc = O.run(cur, qt, 9, 5, 8); offer(cur, qc, "start"); }
    while (el() < sec) {
      if (qc > 8) { double qb = 9; for (int k = 0; k < 20; k++) { Pts P; fresh(P); double q = O.run(P, qt, qt, 0, 6); if (q < qb) qb = q, cur = P; } qc = qb; stall = 0; }
      Pts P = cur; kick(P, O.M); runs++; double q = O.run(P, qt, min(qc, qt*1.05), 1, 8);
      double T = qt*1e-3; if (q < qc || U() < exp(-(q-qc)/T)) { if (q < qc-1e-7*qt) stall = 0; else stall++; cur = P; qc = q; } else stall++;
      if (q < qt*(1+1e-4)) hits++; offer(P, q, "-");
      if (stall > 1500) { stall = 0; if (given) start(), qc = O.run(cur, qt, 9, 5, 8); else qc = 9; }
    }
  }
  for (size_t i = 0; i < top.size(); i++) { char b[256]; sprintf(b, "%s-%d-%s.top%zu", out.c_str(), N, v[5], i); save(top[i].second, b); }
  printf("DONE N=%d %s seed=%s runs=%ld hits=%ld t=%.0f best=%.7f gap=%+.7f\n", N, mode.c_str(), v[5], runs, hits, el(), deg(best), deg(best)-tgt);
}
