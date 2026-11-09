# S1 memory/time optimization — measured notes (2026-11-09)

Scope: existing C++ `programs/src/s1_mesh/*` + `programs/tests/s1/acceptance.py`.
R1–R10 criteria, thresholds and the frozen criteria hash are unchanged.

## Implemented changes (reuse, no rewrite)

1. **Flat fixed-size census face** (`s1_mesh.hpp`, `s1_geom.cpp`): `FaceRec` keeps a
   64-bit lookup key, canonical sorted `int32 verts[4]`, inline `cell[2]`/`local[2]`
   owners and `nowners`. No per-face `std::vector` heaps. Non-manifold faces are
   counted in `nowners`; detailed per-face vectors exist only for small fixtures.
2. **Chained open hash** replaces `unordered_map<uint64, vector<int64>>`:
   `hash_head` + `hash_next` int32 arrays. Equality still compares canonical vertex
   ids (the 64-bit key is only an accelerator). Rehash keeps chains.
3. **Duplicate-cell detection** uses one `cell_head`/`cell_next`/`cell_paired`
   chain set over sorted cell keys plus exact `int32[8]` comparison; the old
   `pair<uint64, vector<int64>>` set and second bucket map are gone.
4. **int32 indices** for census cells/faces/zones/sections with explicit
   `INT32_MAX` checks; oversized meshes throw `IndexOutOfRange` instead of truncating.
5. **No `GeometryOut::faces` second copy**: face areas/eta_f stream from the shared
   census; `topology` calls the census once and skips the face-metrics pass.
   `detailed_faces`/`cells` are only allocated when explicitly requested.
6. **One census per command**: `topology`, `geometry --bc-config` and `map_bc`
   share the census (`analyze_geometry_with_census`, `map_bc(..., &lc)`), so no
   3–4 repeated rebuilds.
7. **Acceptance driver memoization**: `run_sub` caches backend/info/counts/
   topology/geometry/bc by binary stat + every input file stat + canonical argv.
   A rebuilt binary or edited fixture invalidates the key, so no stale pass.

## Measured results (this session, one process at a time, `/usr/bin/time -v`)

Build/test:

```
cmake -S programs -B /tmp/opencode/s1-build -G Ninja      # rc=0
cmake --build /tmp/opencode/s1-build -j4                  # rc=0, no warnings
ctest --test-dir /tmp/opencode/s1-build --output-on-failure --no-tests=error
# 100% tests passed, 16/16
```

Peak RSS and wall time (CLI, single mesh):

| mesh | cells | command | peak RSS | wall |
|---|---:|---|---:|---:|
| tetgrid5x45x21 | 3,520 | topology | 9.5 MB | 0.10 s |
| tetgrid5x45x21 | 3,520 | geometry --jacobian full | 9.1 MB | 0.16 s |
| grid33x353x161 | 1,802,625 | topology | 537 MB | 17.9 s |
| grid33x353x161 | 1,802,625 | geometry --jacobian full | 533 MB | 49.3 s |
| tetgrid17x177x81 | 1,351,680 | geometry --jacobian full | 260 MB | 10.6 s |
| tetgrid33x353x161 | 10,813,440 | topology | 2,026 MB | 58.1 s |
| tetgrid33x353x161 | 10,813,440 | geometry --jacobian full | 2,026 MB | 86.6 s |

Largest tet counts matched metadata: 10,813,440 cells, 43,253,760 face
instances, 21,772,288 unique faces, 290,816 singly owned, 21,481,472 twice
owned, 0 non-manifold, 0 negative/zero volume, 0 bad orientation.

Focused acceptance: `--only R1` exited 0, R1 pass, including bitwise roundtrip
of `extreme_doubles`, `bc_family`, `two_zone_gc` and all eight TMR files.

## Before/after

The prior design was never successfully run on the largest tet grid: the
recorded failure was OOM during `topology`. The review's ~9.8–10.3 GiB figure
is a **size/malloc estimate, not a measurement**, so it is not compared as if
measured. After the changes the measured peak on that grid is **~2.03 GiB**
(topology and geometry), which leaves room for the CLI, test parent and cgroup
overhead under the 8 GiB worker cap.

## Remaining issues / limits

- `s1_mesh_cli` still reads every `--mesh` argument before processing, so a
  multi-file invocation holds all models. The acceptance driver invokes one
  mesh per command, so this does not affect the gate; sequential per-mesh
  processing would be the next memory improvement if multi-file use grows.
- `hash_head` is sized at 2x expected faces (≈268 MB on the largest tet grid).
  It is not the current peak driver; shrinking it is optional and not risk-free.
- Full R1–R10 acceptance in one process must still be executed after this
  checkpoint; the cached commands are shared within that single process.

## Final acceptance on the final source (2026-11-09)

`cmake -S programs -B /tmp/s1-validation-build -G Ninja`, build and CTest were
rerun after the last source edit: build rc=0, CTest 16/16 passed.

Full R1–R10 acceptance in one process on the final source (after the review's
duplicate-cell fix):

```
TMR_ROOT=/reference/tmr S1_BUILD_DIR=/tmp/s1-validation-build \
  /usr/bin/time -v python3 programs/tests/s1/acceptance.py \
  --output /work/build/s1-evidence/s1_acceptance_final.json
```

Result: exit 0, `status=pass`, 46/46 checks, 0 timeouts/signals/parse failures,
0 CLI contract gaps. Measured wall time **5:20.94**, peak RSS **2,026,668 kB
(~1.93 GiB)**, still under the 8 GiB cap. The earlier "full acceptance still to
run" item is therefore closed. See `docs/s1_review.md` for the correctness
review, the duplicate-cell fix and its probe evidence.

S1-REVIEW addendum: the later review changed only the Python acceptance driver
(scaled-error normalization, NMF corroboration, R2 evidence honesty); no C++
source or memory behavior changed. Rebuild CTest was 16/16 and the affected
R2/R5/R6/R7/R10 checks were rerun and pass (peak 2,026,256 kB, unchanged). The
full suite is left to the independent gate because the driver changed after the
recorded 46/46 run.
