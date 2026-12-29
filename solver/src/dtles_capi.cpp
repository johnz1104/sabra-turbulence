// Translate DT-LES parameters and exceptions at the C boundary.

#include "sabra/dtles_capi.h"

#include <cstdio>
#include <exception>

#include "sabra/dtles.hpp"

namespace {

static_assert(sabra::dtles::member_completed == SABRA_DTLES_COMPLETED);
static_assert(sabra::dtles::member_blowup == SABRA_DTLES_BLOWUP);
static_assert(sabra::dtles::member_step_limit == SABRA_DTLES_STEP_LIMIT);

template <class F>
int guarded(char* error, size_t error_size, F body) {
  auto finish = [&](int status, const char* text) {
    if (error != nullptr && error_size > 0) {
      std::snprintf(error, error_size, "%s", text);
    }
    return status;
  };
  try {
    body();
    return finish(SABRA_OK, "");
  } catch (const sabra::InvalidArgument& e) {
    return finish(SABRA_INVALID_ARGUMENT, e.what());
  } catch (const sabra::NonFinite& e) {
    return finish(SABRA_NONFINITE, e.what());
  } catch (const std::exception& e) {
    return finish(SABRA_INTERNAL_ERROR, e.what());
  } catch (...) {
    return finish(SABRA_INTERNAL_ERROR, "unknown DT-LES error");
  }
}

}  // namespace

extern "C" {

int sabra_dtles_abi_version(void) { return SABRA_DTLES_ABI_VERSION; }

int sabra_dtles_run(const sabra_dtles_params* params, const double* initial,
                    uint64_t seed, int64_t member0, int64_t count, int nrec,
                    int threads, double* out, int64_t* steps, int* status,
                    char* error, size_t error_size) {
  return guarded(error, error_size, [&] {
    if (params == nullptr) {
      throw sabra::InvalidArgument("DT-LES parameters must not be null");
    }
    const auto& p = *params;
    const sabra::dtles::Params model{p.N, p.nreg, p.recompute_dt1, p.eps, p.T,
                                     p.D, p.C, p.bm1_re, p.bm1_im, p.b0_re, p.b0_im,
                                     p.blowup_energy, p.max_steps};
    sabra::dtles::run_ensemble(model, initial, seed, member0, count, nrec,
                               threads, out, steps, status);
  });
}

int sabra_dtles_pair_step(int N, int n, double dt, double* state,
                          char* error, size_t error_size) {
  return guarded(error, error_size, [&] { sabra::dtles::pair_step(N, n, dt, state); });
}

}  // extern "C"
