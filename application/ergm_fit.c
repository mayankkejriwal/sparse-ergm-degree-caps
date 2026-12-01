/*
 * Metropolis-Hastings sampler for sparse ERGMs with closure terms.
 *
 *   P(G) ∝ (p/(1-p))^{E(G)} * exp( gamma * S(G) ),   p = lam/n,
 *   S(G) = sum over edges e of phi(cn(e)),  cn(e) = # common neighbours of the endpoints.
 *
 * phi options (-m):
 *   te   : phi(m) = min(m,1)                (transitive edges)
 *   lin  : phi(m) = m                       (S = 3 * #triangles)
 *   gw   : phi(m) = L*(1-(1-1/L)^m)         (GWESP / alternating k-triangle, L = -L value)
 * gamma = c*log(n) + theta  (c given by -c, default 1/3; use -c 0 for an n-independent weight)
 *
 * Proposals (mixture, exact MH accounting):
 *   a: remove a uniformly chosen edge
 *   b: add a uniformly chosen pair (null move if already an edge)
 *   c: add the closing pair of a uniformly chosen 2-path (null move if already an edge)
 *   q(G -> G+uv) = b/N + c*cn(u,v)/P2(G),  q(G+uv -> G) = a/(E+1)
 *
 * Output: one line per sample with E, T, TE, D = sum_e C(cn_e,2), K4, max degree.
 *
 * ergm_fit.c (memo 10) = ergm_sim.c plus: -init FILE (start from an edge list "u v" per line, 0-based),
 * -dump FILE (append the edge list of every recorded post-burn sample, each preceded by "# sample <sweep>").
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

/* ---------- RNG: xoshiro256** ---------- */
static uint64_t s[4];
static inline uint64_t rotl(const uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static uint64_t next(void) {
  const uint64_t r = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
  s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45);
  return r;
}
static void seed(uint64_t x) { for (int i = 0; i < 4; i++) { x += 0x9e3779b97f4a7c15ULL; uint64_t z = x;
  z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL; z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL; s[i] = z ^ (z >> 31); } }
static inline double unif(void) { return (next() >> 11) * 0x1.0p-53; }
static inline long rint_(long m) { return (long)(unif() * m); }

/* ---------- graph ---------- */
static int n;
static int **adj, *deg, *cap;
static long E = 0;
static double P2 = 0;           /* sum_v C(d_v, 2) */
/* edge list + hash map (u<v) -> index */
static int *eu, *ev; static long ecap = 0;
static uint64_t *hkey; static long *hval; static long hsize;
static inline uint64_t key(int u, int v) { if (u > v) { int t = u; u = v; v = t; } return ((uint64_t)u << 32) | (uint64_t)v; }
static inline uint64_t hh(uint64_t k) { k ^= k >> 33; k *= 0xff51afd7ed558ccdULL; k ^= k >> 33; return k; }
static long hfind(uint64_t k) { long i = hh(k) & (hsize - 1); while (hkey[i] != UINT64_MAX) { if (hkey[i] == k) return i; i = (i + 1) & (hsize - 1); } return -1 - i; }
static void hdel(long i) { /* backward-shift deletion for linear probing */
  long j = i; hkey[i] = UINT64_MAX;
  for (;;) { j = (j + 1) & (hsize - 1); if (hkey[j] == UINT64_MAX) return;
    long h = hh(hkey[j]) & (hsize - 1);
    if ((j > i && (h <= i || h > j)) || (j < i && (h <= i && h > j))) { hkey[i] = hkey[j]; hval[i] = hval[j]; hkey[j] = UINT64_MAX; i = j; } }
}
/* Fenwick tree over w_v = C(d_v,2) for sampling 2-path centres */
static double *fw;
static void fw_add(int i, double d) { for (i++; i <= n; i += i & -i) fw[i] += d; }
static int fw_find(double x) { int pos = 0, LOG = 1; while ((LOG << 1) <= n) LOG <<= 1;
  for (int k = LOG; k; k >>= 1) if (pos + k <= n && fw[pos + k] <= x) { pos += k; x -= fw[pos]; } return pos; }
static inline double c2(int d) { return 0.5 * d * (d - 1.0); }

static int is_edge(int u, int v) { return hfind(key(u, v)) >= 0; }
static void add_edge(int u, int v) {
  int x[2] = {u, v};
  for (int t = 0; t < 2; t++) { int a = x[t], b = x[1 - t];
    if (deg[a] == cap[a]) { cap[a] = cap[a] ? 2 * cap[a] : 4; adj[a] = realloc(adj[a], cap[a] * sizeof(int)); }
    fw_add(a, c2(deg[a] + 1) - c2(deg[a])); P2 += c2(deg[a] + 1) - c2(deg[a]);
    adj[a][deg[a]++] = b; }
  if (E == ecap) { ecap = ecap ? 2 * ecap : 1024; eu = realloc(eu, ecap * sizeof(int)); ev = realloc(ev, ecap * sizeof(int)); }
  eu[E] = u; ev[E] = v; long i = hfind(key(u, v)); i = -1 - i; hkey[i] = key(u, v); hval[i] = E; E++;
}
static void rem_from(int a, int b) { for (int i = 0; i < deg[a]; i++) if (adj[a][i] == b) { adj[a][i] = adj[a][--deg[a]]; return; } }
static void del_edge(int u, int v) {
  fw_add(u, c2(deg[u] - 1) - c2(deg[u])); P2 += c2(deg[u] - 1) - c2(deg[u]);
  fw_add(v, c2(deg[v] - 1) - c2(deg[v])); P2 += c2(deg[v] - 1) - c2(deg[v]);
  rem_from(u, v); rem_from(v, u);
  long i = hfind(key(u, v)); long idx = hval[i]; hdel(i);
  long last = E - 1;
  if (idx != last) { eu[idx] = eu[last]; ev[idx] = ev[last]; long j = hfind(key(eu[idx], ev[idx])); hval[j] = idx; }
  E--;
}
/* common neighbours via stamp marks */
static int *mark; static int stamp = 0;
static int common(int u, int v, int *out) {
  stamp++; int c = 0;
  for (int i = 0; i < deg[u]; i++) mark[adj[u][i]] = stamp;
  for (int i = 0; i < deg[v]; i++) { int w = adj[v][i]; if (mark[w] == stamp && w != u) { if (out) out[c] = w; c++; } }
  return c;
}
static int cn_count(int u, int v) { return common(u, v, NULL); }

/* ---------- model ---------- */
static int dcap = 1 << 30; /* degree cap D (-dcap); default none */
static int model = 0; /* 0 te, 1 lin, 2 gw, 3 none */
static double L = 2.0;
static inline double phi(int m) {
  if (m <= 0) return 0.0;
  if (model == 0) return 1.0;
  if (model == 1) return (double)m;
  if (model == 3) return 0.0;
  return L * (1.0 - pow(1.0 - 1.0 / L, m));
}
static int *buf;
/* change in S when toggling uv; adding = 1 if uv absent */
static double dS(int u, int v, int adding) {
  int c = common(u, v, buf);
  double d = phi(c);
  for (int k = 0; k < c; k++) { int w = buf[k];
    int cuw = cn_count(u, w), cvw = cn_count(v, w);   /* computed in current G */
    if (adding) d += phi(cuw + 1) - phi(cuw) + phi(cvw + 1) - phi(cvw);
    else        d += phi(cuw) - phi(cuw - 1) + phi(cvw) - phi(cvw - 1);
  }
  return adding ? d : -d;
}

static void stats(long *T, long *TE, double *D, long *K4, int *dmax) {
  double t = 0, te = 0, dd = 0; long k4 = 0; int dm = 0;
  int *tmp = malloc(sizeof(int) * (n + 1));
  for (long e = 0; e < E; e++) { int u = eu[e], v = ev[e]; int c = common(u, v, tmp);
    t += c; if (c > 0) te++; dd += 0.5 * c * (c - 1.0);
    for (int i = 0; i < c; i++) for (int j = i + 1; j < c; j++) if (is_edge(tmp[i], tmp[j])) k4++; }
  for (int v = 0; v < n; v++) if (deg[v] > dm) dm = deg[v];
  *T = (long)(t / 3 + 0.5); *TE = (long)te; *D = dd; *K4 = k4 / 6; *dmax = dm; free(tmp);
}

int main(int argc, char **argv) {
  double lam = 1.0, theta = 0.0, cc = 1.0 / 3.0; long sweeps = 400, burn = 200; int every = 10;
  uint64_t sd = 1; char m[8] = "te"; double stopE = 50.0; int init_tri = 0; int init_hub = 0; int init_clique = 0; double qa = 0.4, qb = 0.3; char *initf = 0, *dumpf = 0;
  n = 1000;
  for (int i = 1; i < argc; i++) {
    if (!strcmp(argv[i], "-n")) n = atoi(argv[++i]);
    else if (!strcmp(argv[i], "-lam")) lam = atof(argv[++i]);
    else if (!strcmp(argv[i], "-theta")) theta = atof(argv[++i]);
    else if (!strcmp(argv[i], "-c")) cc = atof(argv[++i]);
    else if (!strcmp(argv[i], "-m")) strncpy(m, argv[++i], 7);
    else if (!strcmp(argv[i], "-L")) L = atof(argv[++i]);
    else if (!strcmp(argv[i], "-sweeps")) sweeps = atol(argv[++i]);
    else if (!strcmp(argv[i], "-burn")) burn = atol(argv[++i]);
    else if (!strcmp(argv[i], "-every")) every = atoi(argv[++i]);
    else if (!strcmp(argv[i], "-seed")) sd = strtoull(argv[++i], 0, 10);
    else if (!strcmp(argv[i], "-stopE")) stopE = atof(argv[++i]);
    else if (!strcmp(argv[i], "-inittri")) init_tri = atoi(argv[++i]);
    else if (!strcmp(argv[i], "-inithub")) init_hub = 1;
    else if (!strcmp(argv[i], "-dcap")) dcap = atoi(argv[++i]);
    else if (!strcmp(argv[i], "-initclique")) init_clique = 1;
    else if (!strcmp(argv[i], "-qa")) qa = atof(argv[++i]);
    else if (!strcmp(argv[i], "-qb")) qb = atof(argv[++i]);
    else if (!strcmp(argv[i], "-init")) initf = argv[++i];
    else if (!strcmp(argv[i], "-dump")) dumpf = argv[++i];
  }
  model = !strcmp(m, "te") ? 0 : !strcmp(m, "lin") ? 1 : !strcmp(m, "none") ? 3 : 2;
  seed(sd);
  adj = calloc(n, sizeof(int *)); deg = calloc(n, sizeof(int)); cap = calloc(n, sizeof(int));
  mark = calloc(n, sizeof(int)); buf = malloc(sizeof(int) * (n + 1)); fw = calloc(n + 1, sizeof(double));
  hsize = 1; while (hsize < 64L * n) hsize <<= 1;
  hkey = malloc(hsize * sizeof(uint64_t)); hval = malloc(hsize * sizeof(long)); memset(hkey, 0xff, hsize * sizeof(uint64_t));
  double p = lam / n, eta = log(p / (1 - p)), gam = cc * log((double)n) + theta;
  double N = 0.5 * (double)n * (n - 1);
  /* init: ER(lam/n) */
  long m0 = initf ? 0 : (long)(lam * n / 2);
  if (initf) { FILE *fi = fopen(initf, "r"); int u, v; while (fscanf(fi, "%d %d", &u, &v) == 2) if (u != v && u < n && v < n && !is_edge(u, v)) add_edge(u, v); fclose(fi); }
  for (long k = 0; k < m0; k++) { int u = rint_(n), v = rint_(n); if (u != v && !is_edge(u, v)) add_edge(u, v); }
  for (int k = 0; k < init_tri; k++) { int u = rint_(n), v = rint_(n), w = rint_(n);
    if (u == v || v == w || u == w) continue;
    if (!is_edge(u, v)) add_edge(u, v); if (!is_edge(v, w)) add_edge(v, w); if (!is_edge(u, w)) add_edge(u, w); }
  if (init_hub) for (int v = 1; v < n; v++) if (!is_edge(0, v)) add_edge(0, v);  /* vertex 0 joined to all */
  if (init_clique) { /* disjoint K_{D+1} blocks on vertices 0..: the configuration with the most transitive edges under the cap */
    int b = dcap + 1; for (int s0 = 0; s0 + b <= n; s0 += b) for (int i = s0; i < s0 + b; i++) for (int j = i + 1; j < s0 + b; j++) if (!is_edge(i, j)) add_edge(i, j); }
  /* enforce the cap on the initial graph: delete edges at over-cap vertices */
  for (int v = 0; v < n; v++) while (deg[v] > dcap) del_edge(v, adj[v][deg[v] - 1]);
  printf("# n=%d lam=%g theta=%g c=%g model=%s L=%g gamma=%g seed=%llu dcap=%d\n", n, lam, theta, cc, m, L, gam, (unsigned long long)sd, dcap);
  printf("# sweep E T TE D K4 dmax acc\n");
  long steps_per_sweep = (long)(10.0 * lam * n) + 10; long acc = 0, prop = 0;
  for (long sw = 0; sw < burn + sweeps; sw++) {
    for (long st = 0; st < steps_per_sweep; st++) {
      double r = unif(); int u, v; prop++;
      if (r < qa) { /* remove */
        if (E == 0) continue;
        long idx = rint_(E); u = eu[idx]; v = ev[idx];
        int c = cn_count(u, v);
        double P2after = P2 - (deg[u] - 1) - (deg[v] - 1);
        double qrev = qb * 2.0 / ((double)n * n) + ((P2after > 0) ? (1 - qa - qb) * c / P2after : 0.0);
        double qfwd = qa / E;
        double la = -eta + gam * dS(u, v, 0) + log(qrev) - log(qfwd);
        if (la >= 0 || unif() < exp(la)) { del_edge(u, v); acc++; }
      } else {
        if (r < qa + qb) { u = rint_(n); v = rint_(n); if (u == v) continue; }
        else { if (P2 <= 0) continue; double x = unif() * P2; int w = fw_find(x); if (w >= n) w = n - 1; if (deg[w] < 2) continue;
          int i = rint_(deg[w]), j = rint_(deg[w] - 1); if (j >= i) j++; u = adj[w][i]; v = adj[w][j]; }
        if (is_edge(u, v)) continue;
        if (deg[u] >= dcap || deg[v] >= dcap) continue;  /* outside the support: reject */
        int c = cn_count(u, v);
        double qfwd = qb * 2.0 / ((double)n * n) + ((P2 > 0) ? (1 - qa - qb) * c / P2 : 0.0);
        double qrev = qa / (E + 1);
        double la = eta + gam * dS(u, v, 1) + log(qrev) - log(qfwd);
        if (la >= 0 || unif() < exp(la)) { add_edge(u, v); acc++; }
      }
    }
    if (E > stopE * n) { printf("STOP sweep=%ld E=%ld (E/n=%.2f exceeds stopE)\n", sw, E, (double)E / n); return 0; }
    if ((sw + 1) % every == 0) { long T, TE, K4; double D; int dm; stats(&T, &TE, &D, &K4, &dm);
      printf("%s%ld %ld %ld %ld %.0f %ld %d %.4f\n", sw < burn ? "b " : "s ", sw, E, T, TE, D, K4, dm, (double)acc / prop); fflush(stdout);
      if (dumpf && sw >= burn) { FILE *fo = fopen(dumpf, "a"); fprintf(fo, "# sample %ld\n", sw); for (long k = 0; k < E; k++) fprintf(fo, "%d %d\n", eu[k], ev[k]); fclose(fo); } }
  }
  return 0;
}
