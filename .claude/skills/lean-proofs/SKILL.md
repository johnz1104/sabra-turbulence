---
name: lean-proofs
description: >-
  Write or review Lean 4 proofs for the Sabra RK4 and DT-LES solvers.
  Check theorem axioms and correspondence with the C++ implementation.
---

# Solver proofs

## State the claim

Read `lean/README.md`, the matching header under `solver/include/sabra/` and
the closest module under `lean/Research/`. Name the C++ function in a short
docstring. Write the exact real or complex statement before proving it.
Keep the agreed hypotheses and conclusion fixed. Report a counterexample
or a missing premise if the proposed statement fails.

Check shell numbering, ghost values and the order of operations in the map.
RK4 uses two zero ghosts on each side. DT-LES prescribes shells −1 and 0
and stores shell n at n+1. Separate claims about an individual update from
claims about the entire integrator. For example, pair energy conservation
covers the midpoint update alone.

## Build and audit

Use the pinned `lean/lean-toolchain` and `lean/lake-manifest.json`. Never run
`lake update`. From `lean/`, reuse the local Mathlib cache or run
`lake exe cache get` on a fresh checkout. Build the changed module first,
for example `lake build Research.DTLES.Energy`. Add new modules to
`Research.lean` and run `lake build` as CI does. The lean4 plugin is optional
for proof search and diagnostics.

Leave no `sorry`, `admit`, new axioms or `native_decide`. Inspect the dependencies
of every new or changed theorem, including through helper lemmas. From
`lean/`, adapt this check to the public names in the patch.

```sh
audit_dir=$(mktemp -d "${TMPDIR:-/tmp}/sabra-axioms.XXXXXX")
cat > "$audit_dir/Check.lean" <<'LEAN'
import Research
#print axioms Research.DTLES.implicitPair_energy
LEAN
lake env lean "$audit_dir/Check.lean"
```

Only the standard `propext`, `Classical.choice` and `Quot.sound` are expected.
Investigate unexpected dependencies and new build warnings before reporting
success.

## Check the correspondence

Compare independent formulas and boundary cases against the C++ implementation.
Use exact byte comparisons where the reference requires them and justify
tolerances for mathematical residuals. Keep reference sources unchanged.
From the repository root, use fresh builds for each GCC/G++ or Clang/Clang++
pair in `.github/workflows/ci.yml`. For example,

```sh
build_dir=$(mktemp -d "${TMPDIR:-/tmp}/sabra-proof.XXXXXX")
cmake -S solver -B "$build_dir" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER=clang -DCMAKE_CXX_COMPILER=clang++
cmake --build "$build_dir" --parallel 2
ctest --test-dir "$build_dir" --output-on-failure
```

Report any skipped checks, including the Apple-specific fused comparison.
In `lean/README.md`, describe the module, the corresponding solver function
and the hypotheses. State which properties Lean proves in exact arithmetic
and which behaviors the numerical tests check.
