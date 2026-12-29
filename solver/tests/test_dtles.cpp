// Independent equation checks and exact comparisons with the frozen C solver.

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <random>
#include <vector>

#include "sabra/dtles.hpp"

extern "C" {
struct ReferenceParams {
  int N, nreg, recompute_dt1;
  double eps, T, D, C;
  double bm1_re, bm1_im, b0_re, b0_im;
  double blowup_energy;
  std::int64_t max_steps;
};

int dtles_run(const ReferenceParams*, const double*, std::uint64_t, std::int64_t,
              std::int64_t, int, double*, std::int64_t*, int*);
int dtles_pair_step(int, int, double, double*);
int dtles_abi_version();
}

namespace {

using sabra::dtles::Params;
using sabra::dtles::run_ensemble;
using Complex = std::complex<double>;
int failures = 0;

void check(bool ok, const char* what) {
  if (!ok) {
    std::fprintf(stderr, "FAIL: %s\n", what);
    ++failures;
  }
}

Params setup(int shells) {
  return {shells, 2, 1, 0.075, 0.12, 0.8, 0.15, -0.3, 0.6, 1.0, -0.25,
          1e8, 100000};
}

struct Output {
  std::vector<double> values;
  std::vector<std::int64_t> steps;
  std::vector<int> status;

  Output(int count, int recorded)
      : values(2 * count * recorded), steps(count), status(count) {}

  bool same(const Output& other) const {
    return steps == other.steps && status == other.status &&
           values.size() == other.values.size() &&
           std::memcmp(values.data(), other.values.data(), values.size() * sizeof(double)) == 0;
  }
};

void test_pairs() {
  constexpr int shells = 12;
  std::mt19937_64 rng(97);
  std::uniform_real_distribution<double> sample(-1, 1);
  for (int n = 1; n <= shells; ++n) {
    std::vector<double> state(2 * (shells + 4), 0.0);
    for (int j = 0; j < 2 * (shells + 2); ++j) state[j] = sample(rng);
    auto ref = state;
    auto shell = [&](int m) { return Complex(state[2 * m + 2], state[2 * m + 3]); };
    const Complex u = shell(n), v = shell(n + 1);
    const double k = std::ldexp(1.0, n), dt = 0.35 / k;
    const Complex al = 4.0 * k * shell(n + 2), be = k * shell(n - 1);
    sabra::dtles::pair_step(shells, n, dt, state.data());
    check(dtles_pair_step(shells, n, dt, ref.data()) == 0 &&
              std::memcmp(ref.data(), state.data(), state.size() * sizeof(double)) == 0,
          "pair step matches C including the boundary slots");
    if (n == shells) {
      check(shell(n) == u, "terminal shell identity");
      continue;
    }
    const Complex p = u + shell(n), r = v + shell(n + 1), a(0, dt / 4);
    check(std::abs(p - 2.0 * u - a * (al * std::conj(r) + std::conj(be) * r)) < 1e-13,
          "first midpoint equation");
    check(std::abs(r - 2.0 * v - a * (be * p - al * std::conj(p))) < 1e-13,
          "second midpoint equation");
    check(std::abs(std::norm(u) + std::norm(v) - std::norm(shell(n)) -
                   std::norm(shell(n + 1))) < 1e-13, "pair energy");
  }
}

void compare(const Params& p, const std::vector<double>& initial, std::uint64_t seed,
             std::int64_t first, int recorded, int expected) {
  constexpr int count = 3;
  Output ref(count, recorded), port(count, recorded);
  const ReferenceParams args{p.N, p.nreg, p.recompute_dt1, p.eps, p.T, p.D, p.C,
                             p.bm1_re, p.bm1_im, p.b0_re, p.b0_im, p.blowup_energy, p.max_steps};
  check(dtles_run(&args, initial.data(), seed, first, count, recorded, ref.values.data(),
                  ref.steps.data(), ref.status.data()) == 0, "valid reference inputs");
  run_ensemble(p, initial.data(), seed, first, count, recorded, 1, port.values.data(),
               port.steps.data(), port.status.data());
  if (!ref.same(port)) {
    std::fprintf(stderr, "Mismatch at N=%d nreg=%d recompute=%d first=%lld\n",
                 p.N, p.nreg, p.recompute_dt1, static_cast<long long>(first));
    ++failures;
  }
  check(std::all_of(port.status.begin(), port.status.end(),
                    [expected](int s) { return s == expected; }), "member status");
}

void test_reference() {
  check(dtles_abi_version() == 1, "reference version");
  std::mt19937_64 rng(17);
  std::uniform_real_distribution<double> sample(-0.25, 0.25);
  for (int shells = 4; shells <= 20; ++shells) {
    Params p = setup(shells);
    std::vector<double> initial(2 * shells);
    for (int n = 1; n <= shells; ++n) {
      initial[2 * n - 2] = sample(rng) / n;
      initial[2 * n - 1] = sample(rng) / n;
    }
    // Keep the finest shells active without a long high-resolution run.
    p.T = std::min(p.T, std::ldexp(40.0 * shells, -shells));
    for (int nreg = 0; nreg <= 3; ++nreg) {
      p.nreg = nreg;
      for (int reuse = 0; reuse <= 1; ++reuse) {
        p.recompute_dt1 = reuse;
        compare(p, initial, rng(), 0, shells, 0);
        compare(p, initial, rng(), 100 + shells, 2, 0);
      }
    }
  }

  Params p = setup(6);
  std::vector<double> initial(12, 0.0);
  initial[0] = 1.0;
  p.max_steps = 2;
  compare(p, initial, rng(), 7, p.N, 2);
  p.max_steps = 10000;
  p.blowup_energy = 0.01;
  compare(p, initial, rng(), 7, p.N, 1);
  p.eps = 1e-5;
  compare(p, initial, rng(), 7, p.N, 1);

  p = setup(3);
  p.bm1_re = p.bm1_im = p.b0_re = p.b0_im = 0;
  initial[0] = -0.0;
  compare(p, initial, rng(), 1, p.N, 0);
}

void test_ensemble() {
  const Params p = setup(7);
  std::vector<double> initial(2 * p.N, 0.05);
  Output one(6, p.N), repeat(6, p.N), many(6, p.N), chunks(6, p.N);
  auto run = [&](Output& out, int offset, int count, int threads) {
    run_ensemble(p, initial.data(), 5, 13 + offset, count, p.N, threads,
                 out.values.data() + 2 * p.N * offset, out.steps.data() + offset,
                 out.status.data() + offset);
  };
  run(one, 0, 6, 1);
  run(repeat, 0, 6, 1);
  check(one.same(repeat), "repeated execution");
  run(many, 0, 6, 4);
  check(one.same(many), "thread independence");
  run(chunks, 0, 2, 0);
  run(chunks, 2, 4, 2);
  check(one.same(chunks), "member offsets across chunks");
  check(!std::equal(one.values.begin(), one.values.begin() + 2 * p.N,
                    one.values.begin() + 2 * p.N), "distinct member streams");
}

// With no OU step, halving epsilon should halve the leading global error.
// Compare synchronized final states at three successive refinements.
void test_convergence() {
  Params p = setup(4);
  p.nreg = 0;
  const double initial[] = {0.7, -0.1, 0.5, 0.2, -0.2, 0.1, 0.05, -0.15};
  double states[3][8];
  p.eps = 0.005;
  for (auto& state : states) {
    std::int64_t steps;
    int status;
    run_ensemble(p, initial, 0, 0, 1, 4, 1, state, &steps, &status);
    check(status == 0, "deterministic refinement completed");
    p.eps *= 0.5;
  }
  auto distance = [](const double* a, const double* b) {
    double sum = 0.0;
    for (int j = 0; j < 8; ++j) sum += (a[j] - b[j]) * (a[j] - b[j]);
    return std::sqrt(sum);
  };
  const double ratio = distance(states[0], states[1]) / distance(states[1], states[2]);
  check(ratio > 1.7 && ratio < 2.3, "first-order time convergence");
}

void test_lattice() {
  Params p = setup(4);
  p.nreg = 0;
  sabra::dtles::Workspace u;
  u.tau[0] = p.T;
  u.tau[1] = 0.1;
  u.tau[2] = 0.03;
  u.tau[3] = u.tau[4] = 0.01;
  // Zero turnover energy gives infinite proposed duration. With a zero
  // step budget exactly one update runs, selecting the first tied shell.
  p.max_steps = 0;
  sabra::dtles::detail::Generator rng(0, 0);
  std::int64_t steps;
  const int status = sabra::dtles::detail::run_one(u, p, rng, steps);
  check(status == sabra::dtles::member_step_limit && steps == 1 &&
            u.tau[1] == 0.1 && u.tau[2] == 0.03 && u.tau[3] == u.tau[2] &&
            u.tau[4] == 0.01, "first minimum and exact cap");
}

void test_arguments() {
  Params p = setup(4);
  double a[8]{}, out[8];
  std::int64_t steps;
  int status;
  auto rejects = [&]() {
    try {
      run_ensemble(p, a, 0, 0, 1, 4, 1, out, &steps, &status);
    } catch (const sabra::InvalidArgument&) {
      return true;
    }
    return false;
  };
  p.nreg = 5;
  check(rejects(), "regularized shell count");
  p.nreg = 0;
  p.eps = 0;
  check(rejects(), "zero epsilon");
}

}  // namespace

int main() {
  test_pairs();
  test_reference();
  test_ensemble();
  test_convergence();
  test_lattice();
  test_arguments();
  return failures == 0 ? 0 : 1;
}
