/* Discrete-time fluctuating LES shell model (DT-LES) of Mailybaev, arXiv 2510.01204v2, Sec. III and Appendix VIII A-B.
 *
 * Model (paper's conventions): k_n = 2^n, shells n = 1..N, boundary values u_0 = b0, u_{-1} = bm1 (constant), u_n = 0 for n > N.
 *   B_n^- = i(-k_n u_{n+1} u*_{n-1} + (1/2) k_{n-1} u_{n-1} u_{n-2}),  B_n^+ = i(k_{n+1} u_{n+2} u*_{n+1} + (1/2) k_n u_{n+1} u*_{n-1})   (Eq. 14)
 * One algorithm step (Appendix VIII B):
 *   (a) n = smallest index attaining min(tau_1..tau_N). The lattice keeps tau_1 >= tau_2 >= ... >= tau_N, so min = tau_N.
 *   (b) if n == 1 (all times equal, t < T): u_1 += B_1^-[u] dtau_1, dtau_1 from Eq. 19 on the current state      (Eq. 25)
 *   (c) dtau_n = min(eps T_n, T - tau_1) (n = 1) or min(eps T_n, tau_{n-1} - tau_n) (n >= 2),
 *       T_n = (1/k_n) (sum_{m >= n-2} |u_m|^2)^(-1/2), boundary values included; tau_n += dtau_n                  (Eqs. 19-21)
 *   (d) implicit midpoint step on shells n, n+1 (Eq. 22), solved analytically (Eq. 57); the n+1 relation is omitted at n = N
 *   (e) u_n = u'_n exp(-nu dt) + sigma ((1 - exp(-2 nu dt))/nu)^(1/2) z on the last `nreg` shells only, with
 *       nu = D k_n |u'_n|, sigma = C k_n^(1/2) |u'_n|^(3/2) (Eq. 26; nreg = 2 is the paper's DT-LES, nreg = 3 the DT form of Eq. 52);
 *       z standard complex Gaussian (E|z|^2 = 1), independent at every step; u_{n+1} = u'_{n+1}                     (Eq. 24)
 *   (f) stop when every tau_n == T.
 * Reading of an ambiguity: in (c) after (b), dtau_1 is recomputed from the updated state (the flow kernel Phi depends only on the
 * post-(b) state, Sec. IV). Set recompute_dt1 = 0 to reuse the dtau_1 of step (b) instead.
 * Exact lattice times: when a step is capped, tau_n is assigned tau_{n-1} (or T) exactly, so equality tests are exact.
 * Written 2026-12-24 for the canonical-damping study; independent of the frozen solver trees. */
#include <complex.h>
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

typedef double complex cplx;

typedef struct {
    int N;            /* cutoff shell */
    int nreg;         /* number of last shells with dissipation and noise (2: Eq. 26; 3: Eq. 52); 0 = ideal (no OU step) */
    int recompute_dt1;
    double eps, T, D, C;
    double bm1_re, bm1_im, b0_re, b0_im;
    double blowup_energy;  /* status 1 if the energy exceeds this */
    int64_t max_steps;     /* status 2 if exceeded */
} dtles_params;

/* xoshiro256** seeded by splitmix64: one independent stream per (seed, member) */
static uint64_t splitmix64(uint64_t *x) {
    uint64_t z = (*x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL; return z ^ (z >> 31);
}
typedef struct { uint64_t s[4]; int have; double spare; } rng_t;
static inline uint64_t rotl(uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
static inline uint64_t next_u64(rng_t *r) {
    uint64_t *s = r->s, res = rotl(s[1] * 5, 7) * 9, t = s[1] << 17;
    s[2] ^= s[0]; s[3] ^= s[1]; s[1] ^= s[2]; s[0] ^= s[3]; s[2] ^= t; s[3] = rotl(s[3], 45); return res;
}
static inline double unif(rng_t *r) { return ((next_u64(r) >> 11) + 0.5) * 0x1.0p-53; }  /* in (0, 1) */
static void rng_seed(rng_t *r, uint64_t seed, uint64_t member) {
    uint64_t x = seed ^ (0xD1B54A32D192ED03ULL * (member + 1));
    for (int i = 0; i < 4; i++) r->s[i] = splitmix64(&x);
    r->have = 0;
}
static inline cplx complex_normal(rng_t *r) {  /* (X + iY)/sqrt(2), X, Y iid N(0,1): Box-Muller, both outputs used */
    double rad = sqrt(-log(unif(r))), th = 2.0 * M_PI * unif(r);
    return rad * cos(th) + I * rad * sin(th);  /* sqrt(-2 log U)/sqrt(2) = sqrt(-log U) */
}

/* U(m) addresses shells m = -1..N+2 */
#define U(m) u[(m) + 1]

static double turnover(const cplx *u, int n, int N) {  /* T_n = k_n^{-1} (sum_{m >= n-2} |u_m|^2)^{-1/2}; +inf if the sum is 0 */
    double s = 0.0;
    for (int m = n - 2; m <= N; m++) s += creal(U(m)) * creal(U(m)) + cimag(U(m)) * cimag(U(m));
    return s > 0.0 ? 1.0 / (ldexp(1.0, n) * sqrt(s)) : INFINITY;
}

/* Eq. 22 / 57 on shells n, n+1 with step dt. With p = u_n + u'_n, r = u_{n+1} + u'_{n+1}, a = i dt/4,
 * al = 2 k_{n+1} u_{n+2}, be = k_n u_{n-1} (cj = complex conjugate):
 *   p = 2u_n + a(al cj(r) + cj(be) r),  r = 2u_{n+1} + a(be p - al cj(p)).
 * Eliminating r: s p - w cj(p) = c0, s = 1 + dt^2 (|al|^2 + |be|^2)/16, w = dt^2 al cj(be) / 8,
 * c0 = 2u_n + 2a(al cj(u_{n+1}) + cj(be) u_{n+1}), so p = (s c0 + w cj(c0)) / (s^2 - |w|^2), denominator > 0 since |w| < s.
 * At n = N, u_{n+1} = u_{n+2} = 0 and the second relation is omitted, so the new u_N equals u_N. */
static void implicit_pair(cplx *u, int n, int N, double dt) {
    if (n >= N) return;
    double kn = ldexp(1.0, n), kn1 = ldexp(1.0, n + 1);
    cplx a = I * dt / 4.0, al = 2.0 * kn1 * U(n + 2), be = kn * U(n - 1);
    double s = 1.0 + dt * dt * (creal(al * conj(al)) + creal(be * conj(be))) / 16.0;
    cplx w = dt * dt * al * conj(be) / 8.0;
    cplx c0 = 2.0 * U(n) + 2.0 * a * (al * conj(U(n + 1)) + conj(be) * U(n + 1));
    cplx p = (s * c0 + w * conj(c0)) / (s * s - creal(w * conj(w)));
    cplx r = 2.0 * U(n + 1) + a * (be * p - al * conj(p));
    U(n) = p - U(n);
    U(n + 1) = r - U(n + 1);
}

static cplx ou_value(cplx un, int n, double dt, double D, double C, rng_t *rng) {
    double mag = cabs(un);
    cplx z = complex_normal(rng);  /* drawn at every regularized step, even when the noise amplitude is zero */
    if (mag == 0.0) return un;
    double kn = ldexp(1.0, n), nu = D * kn * mag, sigma = C * sqrt(kn) * pow(mag, 1.5);
    double damp = exp(-nu * dt), amp = nu > 0.0 ? sqrt(-expm1(-2.0 * nu * dt) / nu) : sqrt(2.0 * dt);
    return un * damp + sigma * amp * z;
}

static void ou_step(cplx *u, int n, double dt, double D, double C, rng_t *rng) { U(n) = ou_value(U(n), n, dt, D, C, rng); }

/* One sample. Returns status (0 ok, 1 blowup, 2 step limit); writes the final shells into u (length N+4, offset form). */
static int run_one(const dtles_params *p, cplx *u, rng_t *rng, double *tau, int64_t *steps) {
    const int N = p->N;
    int64_t count = 0;
    for (int m = 1; m <= N; m++) tau[m] = 0.0;
    while (tau[N] < p->T) {
        int n = N;
        while (n > 1 && tau[n - 1] == tau[N]) n--;                         /* (a) */
        double dt;
        if (n == 1) {
            double T1 = turnover(u, 1, N), cap = p->T - tau[1];
            double dt1 = fmin(p->eps * T1, cap);                           /* Eq. 19 on the current state */
            cplx Bm = I * (-2.0 * U(2) * conj(U(0)) + 0.5 * 1.0 * U(0) * U(-1));  /* B_1^-: k_1 = 2, k_0 = 1 */
            U(1) += Bm * dt1;                                              /* (b) Eq. 25 */
            if (p->recompute_dt1) { T1 = turnover(u, 1, N); dt = p->eps * T1; } else dt = dt1;
            if (dt >= cap) { dt = cap; tau[1] = p->T; } else { tau[1] += dt; if (tau[1] >= p->T) { dt = cap; tau[1] = p->T; } }
        } else {
            double Tn = turnover(u, n, N), cap = tau[n - 1] - tau[n];
            dt = p->eps * Tn;
            if (dt >= cap) { dt = cap; tau[n] = tau[n - 1]; }
            else { double t0 = tau[n]; tau[n] += dt; if (tau[n] >= tau[n - 1]) { tau[n] = tau[n - 1]; dt = tau[n] - t0; } }
        }                                                                  /* (c) */
        implicit_pair(u, n, N, dt);                                        /* (d) */
        if (p->nreg > 0 && n > N - p->nreg) ou_step(u, n, dt, p->D, p->C, rng);  /* (e) */
        if (++count > p->max_steps) { *steps = count; return 2; }
        if ((count & 1023) == 0) {
            double e = 0.0;
            for (int m = 1; m <= N; m++) e += creal(U(m) * conj(U(m)));
            if (!(e <= p->blowup_energy)) { *steps = count; return 1; }
        }
    }
    double e = 0.0;
    for (int m = 1; m <= N; m++) e += creal(U(m) * conj(U(m)));
    *steps = count;
    return (e <= p->blowup_energy) ? 0 : 1;
}

/* Run members member0 .. member0+count-1. a: initial shells 1..N as 2N doubles (re, im). out: count x nrec complex (2 doubles),
 * final u_1..u_nrec. steps_out, status: per member. Returns 0, or -1 on bad arguments. */
int dtles_run(const dtles_params *p, const double *a, uint64_t seed, int64_t member0, int64_t count, int nrec,
              double *out, int64_t *steps_out, int *status) {
    if (!p || p->N < 3 || p->N > 60 || nrec < 1 || nrec > p->N || p->nreg < 0 || p->nreg > p->N || !(p->eps > 0) || !(p->T > 0))
        return -1;
    const int N = p->N;
    cplx *u = malloc(sizeof(cplx) * (N + 4));
    double *tau = malloc(sizeof(double) * (N + 1));
    if (!u || !tau) { free(u); free(tau); return -1; }
    for (int64_t j = 0; j < count; j++) {
        memset(u, 0, sizeof(cplx) * (N + 4));
        U(-1) = p->bm1_re + I * p->bm1_im; U(0) = p->b0_re + I * p->b0_im;
        for (int m = 1; m <= N; m++) U(m) = a[2 * (m - 1)] + I * a[2 * (m - 1) + 1];
        rng_t rng; rng_seed(&rng, seed, (uint64_t)(member0 + j));
        status[j] = run_one(p, u, &rng, tau, &steps_out[j]);
        for (int m = 1; m <= nrec; m++) { out[2 * (j * nrec + m - 1)] = creal(U(m)); out[2 * (j * nrec + m - 1) + 1] = cimag(U(m)); }
    }
    free(u); free(tau);
    return 0;
}

/* Test hook: one implicit pair step on a given state (shells -1..N+2 as 2(N+4) doubles, modified in place). */
int dtles_pair_step(int N, int n, double dt, double *state) {
    if (N < 3 || n < 1 || n > N) return -1;
    implicit_pair((cplx *)state, n, N, dt);
    return 0;
}

/* Test hook: apply one OU step (Eq. 24 with Eq. 26 coefficients) at shell n to the same value u0, count times with
 * independent z from stream (seed, 0); out receives count complex results. */
int dtles_ou_samples(int n, double dt, double D, double C, double u0_re, double u0_im, uint64_t seed, int64_t count, double *out) {
    if (n < 1 || count < 1) return -1;
    rng_t rng; rng_seed(&rng, seed, 0);
    for (int64_t j = 0; j < count; j++) {
        cplx v = ou_value(u0_re + I * u0_im, n, dt, D, C, &rng);
        out[2 * j] = creal(v); out[2 * j + 1] = cimag(v);
    }
    return 0;
}

int dtles_abi_version(void) { return 1; }
