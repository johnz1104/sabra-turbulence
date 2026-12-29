/* C ABI for discrete-time fluctuating LES.
 *
 * Uses the SABRA_* call statuses and error convention of sabra_capi.h.
 * All arrays belong to the caller and must be disjoint and of the specified
 * lengths. Complex arrays contain interleaved (re, im) doubles in row-major
 * order, matching NumPy complex128. Nonfinite state inputs return
 * SABRA_NONFINITE. Invalid parameters return SABRA_INVALID_ARGUMENT.
 * Exceptions are caught inside the library. If error != NULL and error_size
 * is positive, the message is NUL-terminated and empty on success.
 */

#ifndef SABRA_DTLES_CAPI_H
#define SABRA_DTLES_CAPI_H

#include <stdint.h>

#include "sabra_capi.h"

#ifdef __cplusplus
extern "C" {
#endif

#define SABRA_DTLES_ABI_VERSION 1

/* Per-member outcomes, independent of the call status. */
#define SABRA_DTLES_COMPLETED 0
#define SABRA_DTLES_BLOWUP 1
#define SABRA_DTLES_STEP_LIMIT 2

/* All floating-point parameters must be finite. */
typedef struct {
  int N;              /* physical shells, 3..60 */
  int nreg;           /* last shells with damping and noise, 0..N */
  int recompute_dt1;  /* 1 to recompute after the boundary update, 0 to reuse */
  double eps, T;      /* turnover fraction and final time, both positive */
  double D, C;        /* nonnegative damping and noise coefficients */
  double bm1_re, bm1_im, b0_re, b0_im;  /* prescribed shells -1 and 0 */
  double blowup_energy;  /* nonnegative upper bound on sum |u_n|^2 */
  int64_t max_steps;     /* 0 <= max_steps < INT64_MAX */
} sabra_dtles_params;

int sabra_dtles_abi_version(void);

/* Run count > 0 members starting at member0 >= 0. The last index must fit
 * int64_t. Each stream depends only on seed and the absolute member index.
 * threads >= 0, with zero selecting hardware concurrency. 1 <= nrec <= N.
 * All pointers except error are required. Supply 2*N doubles in initial,
 * 2*count*nrec doubles in out, and count entries each in steps and status.
 *
 * SABRA_OK means the ensemble was processed. For each member, out holds
 * the first nrec shells at its stopping step, including on failure.
 * SABRA_DTLES_STEP_LIMIT occurs after step max_steps+1, before the energy
 * check. Nonfinite or excessive energy at a check (every 1024 steps and
 * at completion) gives SABRA_DTLES_BLOWUP. Otherwise the member finishes
 * with SABRA_DTLES_COMPLETED. A failed call may leave partial outputs.
 */
int sabra_dtles_run(const sabra_dtles_params* params, const double* initial,
                    uint64_t seed, int64_t member0, int64_t count, int nrec,
                    int threads, double* out, int64_t* steps, int* status,
                    char* error, size_t error_size);

/* Apply only the implicit midpoint update to shells n and n+1 in place.
 * state must hold 2*(N+4) doubles for shells -1..N+2. Supply 3 <= N <= 60,
 * 1 <= n <= N and finite dt >= 0. At n == N the state is unchanged.
 */
int sabra_dtles_pair_step(int N, int n, double dt, double* state,
                          char* error, size_t error_size);

#ifdef __cplusplus
}
#endif

#endif /* SABRA_DTLES_CAPI_H */
