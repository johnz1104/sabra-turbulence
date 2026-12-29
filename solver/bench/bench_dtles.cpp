// DT-LES usage example with the parameters of Mailybaev, arXiv:2510.01204v2,
// Secs. II D and V D (Fig. 8). Time a small ensemble at one cutoff.

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <vector>

#include "sabra/dtles.hpp"

int main() {
  constexpr int shells = 10, members = 32, recorded = 2;
  sabra::dtles::Params p{};
  p.N = shells;
  p.nreg = 2;
  p.recompute_dt1 = 1;
  p.eps = 0.1;
  p.T = 1.5;
  p.D = 1.0;
  p.C = 0.5;
  p.bm1_re = p.b0_re = 1.0;
  p.blowup_energy = 1e8;
  p.max_steps = 10000000;

  std::vector<double> initial(2 * shells, 0.0), out(2 * members * recorded);
  initial[0] = 1.0;
  std::vector<std::int64_t> steps(members);
  std::vector<int> status(members);
  const auto start = std::chrono::steady_clock::now();
  sabra::dtles::run_ensemble(p, initial.data(), 0, 0, members, recorded, 0,
                             out.data(), steps.data(), status.data());
  const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - start;
  if (std::any_of(status.begin(), status.end(), [](int s) { return s != 0; })) {
    std::fprintf(stderr, "Incomplete ensemble\n");
    return 1;
  }
  const double total = std::accumulate(steps.begin(), steps.end(), 0.0);
  std::printf("%d members, %.3f seconds, %.0f lattice steps/s\n",
              members, elapsed.count(), total / elapsed.count());
}
