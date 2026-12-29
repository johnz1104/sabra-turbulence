// Check the exported DT-LES interface through the shared library.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>

#include "sabra/dtles_capi.h"

namespace {

int failures = 0;

void check(bool ok, const char* what) {
  if (!ok) {
    std::fprintf(stderr, "FAIL: %s\n", what);
    ++failures;
  }
}

void test_pair() {
  char error[4] = "old";
  double state[16]{};
  state[4] = 1;
  state[8] = 0.5;
  check(sabra_dtles_pair_step(4, 1, 0.1, state, error, sizeof error) == SABRA_OK &&
            !error[0] && state[7] != 0 && state[8] == 0.5, "padded pair layout");
  check(sabra_dtles_pair_step(4, 0, 0.1, state, error, sizeof error) == SABRA_INVALID_ARGUMENT &&
            error[0] && !error[3], "truncated error message");
  check(sabra_dtles_pair_step(4, 4, 0.1, nullptr, nullptr, 0) == SABRA_INVALID_ARGUMENT,
        "null pair state with no error buffer");
}

void test_ensemble() {
  constexpr int count = 8;
  sabra_dtles_params p{4, 1, 1, 0.1, 0.005, 0.8, 0.4, 0, 0, 0, 0, 100, 1000};
  double initial[8]{};
  initial[0] = 0.5;
  initial[6] = 1.0;
  double out[8 * count]{};
  std::int64_t steps[count]{};
  int status[count]{};
  char error[128] = "old";
  auto run = [&](const sabra_dtles_params* params, int threads, double* values) {
    return sabra_dtles_run(params, initial, 42, 5, count, 4, threads, values, steps,
                           status, error, sizeof error);
  };

  check(run(&p, 2, out) == SABRA_OK && !error[0], "ensemble success");
  // Only the first and last shells are nonzero. Choose a threshold between the smallest
  // and largest final energies to exercise both outcomes in one call.
  double energy[count]{};
  for (int j = 0; j < count; ++j) {
    check(status[j] == SABRA_DTLES_COMPLETED && steps[j] == 4, "synchronized steps");
    energy[j] = 0.25 + out[8 * j + 6] * out[8 * j + 6] +
                out[8 * j + 7] * out[8 * j + 7];
  }
  const auto limits = std::minmax_element(energy, energy + count);
  check(*limits.first < *limits.second, "distinct final energies");
  p.blowup_energy = (*limits.first + *limits.second) / 2;
  double prefix[2 * count]{};
  check(sabra_dtles_run(&p, initial, 42, 5, count, 1, 1, prefix, steps,
                        status, nullptr, 0) == SABRA_OK, "mixed ensemble call status");
  for (int j = 0; j < count; ++j) {
    check(std::memcmp(prefix + 2 * j, out + 8 * j, 2 * sizeof(double)) == 0,
          "recorded prefix including failed members");
    const int expected = energy[j] > p.blowup_energy ? SABRA_DTLES_BLOWUP : SABRA_DTLES_COMPLETED;
    check(status[j] == expected && steps[j] == 4, "per-member energy check");
  }

  p.max_steps = 1;
  check(run(&p, 0, out) == SABRA_OK && status[0] == SABRA_DTLES_STEP_LIMIT &&
            steps[0] == 2, "step limit");
  check(run(nullptr, 1, out) == SABRA_INVALID_ARGUMENT && error[0], "null parameters");
  check(run(&p, -1, out) == SABRA_INVALID_ARGUMENT, "negative thread count");
  check(run(&p, 1, nullptr) == SABRA_INVALID_ARGUMENT, "null output");
  check(sabra_dtles_run(&p, initial, 0, INT64_MAX, 2, 1, 1, prefix, steps,
                        status, nullptr, 0) == SABRA_INVALID_ARGUMENT, "member index overflow");
  initial[0] = std::numeric_limits<double>::quiet_NaN();
  check(run(&p, 1, out) == SABRA_NONFINITE, "nonfinite initial state");
}

}  // namespace

int main() {
  check(sabra_abi_version() == SABRA_ABI_VERSION && SABRA_ABI_VERSION == 1, "RK4 ABI");
  check(sabra_dtles_abi_version() == SABRA_DTLES_ABI_VERSION, "DT-LES ABI");
  test_pair();
  test_ensemble();
  return failures == 0 ? 0 : 1;
}
