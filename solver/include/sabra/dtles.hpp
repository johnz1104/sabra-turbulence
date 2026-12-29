// Discrete-time fluctuating LES for the Sabra shell model.
// See Mailybaev, arXiv:2510.01204v2, Sec. III and Appendix VIII.
//
// Shells n=1..N have k_n=2^n. Shells -1 and 0 are prescribed, and
// shells N+1 and N+2 are zero. Each shell has its own local time.
// Compile with -ffp-contract=off and without -ffast-math. Define
// SABRA_DTLES_FUSED=1 consistently across translation units to reproduce
// the two contractions in the Apple Clang arm64 reference build.

#pragma once

#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <thread>
#include <vector>

#include "sabra/sabra.hpp"

namespace sabra::dtles {

constexpr int kMaxShells = 60;

struct Params {
  int N;              // Number of physical shells.
  int nreg;           // Apply damping and noise to the last nreg shells.
  int recompute_dt1;  // Reevaluate T_1 after the lower boundary update.
  double eps, T;      // Fraction of turnover time and final time.
  double D, C;        // Damping and noise coefficients (Eq. 26).
  double bm1_re, bm1_im, b0_re, b0_im;
  double blowup_energy;
  std::int64_t max_steps;
};

enum MemberStatus { member_completed = 0, member_blowup = 1, member_step_limit = 2 };

namespace detail {

// Scalar intermediates only. Keep complex products in the reference order,
// including the zero real part of i and the sign of conjugated zeros.
struct Value {
  double re, im;
};

inline Value product(Value a, Value b) {
  return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
}

inline Value scale(double x, Value a) { return {x * a.re, x * a.im}; }
inline Value conj(Value a) { return {a.re, -a.im}; }

// xoshiro256** with SplitMix64 initialization for one ensemble member.
class Generator {
 public:
  Generator(std::uint64_t seed, std::uint64_t member) {
    std::uint64_t x = seed ^ (0xD1B54A32D192ED03ULL * (member + 1));
    for (auto& word : s_) {
      std::uint64_t z = (x += 0x9E3779B97F4A7C15ULL);
      z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
      z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
      word = z ^ (z >> 31);
    }
  }

  // Box-Muller with E|z|^2 = 1, using both real samples.
  Value complex_normal() {
    constexpr double pi = 0x1.921fb54442d18p+1;
    const double rad = std::sqrt(-std::log(uniform()));
    const double theta = 2.0 * pi * uniform();
    const double sine = std::sin(theta);
    return {rad * std::cos(theta) + 0.0 * rad * sine, rad * sine};
  }

 private:
  std::uint64_t s_[4];

  static std::uint64_t rotl(std::uint64_t x, int k) {
    return (x << k) | (x >> (64 - k));
  }

  double uniform() {
    const std::uint64_t result = rotl(s_[1] * 5, 7) * 9;
    const std::uint64_t t = s_[1] << 17;
    s_[2] ^= s_[0];
    s_[3] ^= s_[1];
    s_[1] ^= s_[2];
    s_[0] ^= s_[3];
    s_[2] ^= t;
    s_[3] = rotl(s_[3], 45);
    return ((result >> 11) + 0.5) * 0x1.0p-53;
  }
};

}  // namespace detail

// Shell n occupies slot n+1 of the padded state. Times use physical indices,
// with tau[0] set to T so every step has the same upper bound tau[n-1].
struct Workspace {
  double ur[kMaxShells + 4]{};
  double ui[kMaxShells + 4]{};
  double tau[kMaxShells + 1]{};

  detail::Value get(int n) const { return {ur[n + 1], ui[n + 1]}; }

  void set(int n, detail::Value u) {
    ur[n + 1] = u.re;
    ui[n + 1] = u.im;
  }
};

// T_n = 1 / (k_n * sqrt(sum_{m=n-2}^N |u_m|^2)), including boundary data.
inline double turnover(const Workspace& u, int n, int N) {
  double sum = 0.0;
  for (int m = n - 2; m <= N; ++m) {
    const auto z = u.get(m);
#if defined(SABRA_DTLES_FUSED) && SABRA_DTLES_FUSED
    sum += std::fma(z.re, z.re, z.im * z.im);
#else
    sum += z.re * z.re + z.im * z.im;
#endif
  }
  return sum > 0.0 ? 1.0 / (std::ldexp(1.0, n) * std::sqrt(sum))
                   : std::numeric_limits<double>::infinity();
}

// Implicit midpoint update (Eqs. 22, 57). The sums p = u_n + u'_n and
// r = u_{n+1} + u'_{n+1} satisfy a linear system over the reals.
// Eliminating r gives s*p - w*conj(p) = c0 with s > |w|.
inline void implicit_pair(Workspace& u, int n, int N, double dt) {
  if (n == N) return;
  using detail::Value;
  using detail::scale;
  const Value x = u.get(n);
  const Value y = u.get(n + 1);
  const Value a{0.0 * dt / 4.0, dt / 4.0};
  const Value alpha = scale(2.0 * std::ldexp(1.0, n + 1), u.get(n + 2));
  const Value beta = scale(std::ldexp(1.0, n), u.get(n - 1));

  const double s = 1.0 + dt * dt * (product(alpha, conj(alpha)).re +
                                    product(beta, conj(beta)).re) / 16.0;
  const Value t = product(scale(dt * dt, alpha), conj(beta));
  const Value w{t.re / 8.0, t.im / 8.0};
  const Value left = product(alpha, conj(y));
  const Value right = product(conj(beta), y);
  const Value offset = product(scale(2.0, a), {left.re + right.re, left.im + right.im});
  const Value c0{2.0 * x.re + offset.re, 2.0 * x.im + offset.im};
  const Value wc = product(w, conj(c0));
#if defined(SABRA_DTLES_FUSED) && SABRA_DTLES_FUSED
  const double denominator = std::fma(s, s, -product(w, conj(w)).re);
#else
  const double denominator = s * s - product(w, conj(w)).re;
#endif
  const Value p{(s * c0.re + wc.re) / denominator, (s * c0.im + wc.im) / denominator};
  const Value bp = product(beta, p);
  const Value ap = product(alpha, conj(p));
  const Value delta = product(a, {bp.re - ap.re, bp.im - ap.im});
  const Value r{2.0 * y.re + delta.re, 2.0 * y.im + delta.im};
  u.set(n, {p.re - x.re, p.im - x.im});
  u.set(n + 1, {r.re - y.re, r.im - y.im});
}

// In-place pair update on interleaved shells -1..N+2, including all ghosts.
inline void pair_step(int N, int n, double dt, double* state) {
  if (N < kMinShells || N > kMaxShells || n < 1 || n > N ||
      !finite(dt) || dt < 0.0 || state == nullptr) {
    throw InvalidArgument("invalid DT-LES pair step");
  }
  validate_state(state, N + 4);
  if (n == N) return;
  Workspace u;
  for (int m = n - 1; m <= n + 2; ++m) {
    u.set(m, {state[2 * (m + 1)], state[2 * (m + 1) + 1]});
  }
  implicit_pair(u, n, N, dt);
  for (int m = n; m <= n + 1; ++m) {
    state[2 * (m + 1)] = u.get(m).re;
    state[2 * (m + 1) + 1] = u.get(m).im;
  }
}

namespace detail {

// Exact Ornstein-Uhlenbeck step with rates frozen at the midpoint update's
// output (Eqs. 24, 26). Consume a draw even if the noise amplitude vanishes.
inline void ou_step(Workspace& u, const Params& p, int n, double dt, Generator& rng) {
  const Value x = u.get(n);
  const double mag = std::hypot(x.re, x.im);
  const Value z = rng.complex_normal();
  if (mag == 0.0) return;
  const double k = std::ldexp(1.0, n);
  const double nu = p.D * k * mag;
  const double sigma = p.C * std::sqrt(k) * std::pow(mag, 1.5);
  const double damp = std::exp(-nu * dt);
  const double amp = nu > 0.0 ? std::sqrt(-std::expm1(-2.0 * nu * dt) / nu)
                              : std::sqrt(2.0 * dt);
  u.set(n, {x.re * damp + sigma * amp * z.re, x.im * damp + sigma * amp * z.im});
}

inline double advance_time(Workspace& u, const Params& p, int n) {
  const double target = u.tau[n - 1];
  const double cap = target - u.tau[n];
  double dt = p.eps * turnover(u, n, p.N);
  if (n == 1) {
    // B_1^- uses the prescribed shells 0 and -1 (Eq. 25).
    dt = std::fmin(dt, cap);
    const Value first = product(scale(-2.0, u.get(2)), conj(u.get(0)));
    const Value second = product(scale(0.5, u.get(0)), u.get(-1));
    const Value b = product({0.0, 1.0}, {first.re + second.re, first.im + second.im});
    const Value x = u.get(1);
    u.set(1, {x.re + b.re * dt, x.im + b.im * dt});
    if (p.recompute_dt1) dt = p.eps * turnover(u, 1, p.N);
  }
  // Assign the cap directly, including when addition rounds up to it.
  // The next step tests synchronized local times for exact equality.
  if (dt >= cap || u.tau[n] + dt >= target) {
    u.tau[n] = target;
    return cap;
  }
  u.tau[n] += dt;
  return dt;
}

inline double energy(const Workspace& u, int N) {
  double sum = 0.0;
  for (int m = 1; m <= N; ++m) {
    const Value x = u.get(m);
    sum += product(x, conj(x)).re;
  }
  return sum;
}

inline int run_one(Workspace& u, const Params& p, Generator& rng, std::int64_t& steps) {
  u.tau[0] = p.T;
  steps = 0;
  while (u.tau[p.N] < p.T) {
    // The times are nonincreasing. Choose the first shell at the minimum.
    int n = p.N;
    while (n > 1 && u.tau[n - 1] == u.tau[p.N]) --n;
    const double dt = advance_time(u, p, n);
    implicit_pair(u, n, p.N, dt);
    if (n > p.N - p.nreg) ou_step(u, p, n, dt, rng);
    if (++steps > p.max_steps) return member_step_limit;
    if ((steps & 1023) == 0 && !(energy(u, p.N) <= p.blowup_energy)) {
      return member_blowup;
    }
  }
  return energy(u, p.N) <= p.blowup_energy ? member_completed : member_blowup;
}

inline void validate(const Params& p) {
  if (p.N < kMinShells || p.N > kMaxShells || p.nreg < 0 || p.nreg > p.N ||
      (p.recompute_dt1 != 0 && p.recompute_dt1 != 1)) {
    throw InvalidArgument("invalid DT-LES shell counts or recompute_dt1");
  }
  if (!finite(p.eps) || p.eps <= 0.0 || !finite(p.T) || p.T <= 0.0 ||
      !finite(p.D) || p.D < 0.0 || !finite(p.C) || p.C < 0.0 ||
      !finite(p.bm1_re) || !finite(p.bm1_im) || !finite(p.b0_re) || !finite(p.b0_im)) {
    throw InvalidArgument("invalid DT-LES coefficients or boundary values");
  }
  if (!finite(p.blowup_energy) || p.blowup_energy < 0.0 || p.max_steps < 0 ||
      p.max_steps == std::numeric_limits<std::int64_t>::max()) {
    throw InvalidArgument("invalid DT-LES energy or step limit");
  }
}

}  // namespace detail

// Process absolute member indices member0..member0+count-1 independently.
// The initial state holds N interleaved complex values. Each member writes
// its first nrec shells to out, including on blowup or step limit.
inline void run_ensemble(const Params& p, const double* initial, std::uint64_t seed,
                         std::int64_t member0, std::int64_t count, int nrec,
                         int threads, double* out, std::int64_t* steps, int* status) {
  detail::validate(p);
  if (!initial || !out || !steps || !status) {
    throw InvalidArgument("DT-LES buffers must not be null");
  }
  if (member0 < 0 || count < 1 || nrec < 1 || nrec > p.N || threads < 0 ||
      member0 > std::numeric_limits<std::int64_t>::max() - (count - 1) ||
      count > std::numeric_limits<std::ptrdiff_t>::max() /
                  (2 * nrec * static_cast<std::ptrdiff_t>(sizeof(double)))) {
    throw InvalidArgument("invalid DT-LES ensemble dimensions");
  }
  validate_state(initial, p.N);

  // As in the C expression re + i*im, retain the signed real zero of i*im.
  Workspace base;
  base.set(-1, {p.bm1_re + 0.0 * p.bm1_im, p.bm1_im});
  base.set(0, {p.b0_re + 0.0 * p.b0_im, p.b0_im});
  for (int m = 1; m <= p.N; ++m) {
    const double re = initial[2 * (m - 1)];
    const double im = initial[2 * (m - 1) + 1];
    base.set(m, {re + 0.0 * im, im});
  }

  std::atomic<std::int64_t> next_member{0};
  auto work = [&]() {
    for (;;) {
      const auto j = next_member.fetch_add(1);
      if (j >= count) return;
      Workspace u = base;
      detail::Generator rng(seed, member0 + j);
      status[j] = detail::run_one(u, p, rng, steps[j]);
      double* row = out + 2 * j * nrec;
      for (int m = 1; m <= nrec; ++m) {
        row[2 * (m - 1)] = u.get(m).re;
        row[2 * (m - 1) + 1] = u.get(m).im;
      }
    }
  };

  std::int64_t workers = threads > 0 ? threads
                                    : std::max(1u, std::thread::hardware_concurrency());
  workers = std::min(workers, count);
  std::vector<std::thread> pool;
  sabra::detail::ThreadJoiner join_workers(pool);
  pool.reserve(static_cast<std::size_t>(workers - 1));
  try {
    for (std::int64_t t = 1; t < workers; ++t) pool.emplace_back(work);
  } catch (...) {
    next_member.store(count);
    throw;
  }
  work();
}

}  // namespace sabra::dtles
