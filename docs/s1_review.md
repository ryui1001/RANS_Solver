# S1 mesh-IO — implementation review (2026-11-09)

Scope: final `programs/src/s1_mesh/*`, `programs/CMakeLists.txt`,
`programs/tests/s1/*`. Criteria `programs/tests/criteria/mesh_io.toml` were not
edited; body hash remained
`f31877ef63ba2518d9b654710e3a6d49a465297b6ada8731587496e2955ad6bf`.

## Method

1. Read the existing implementation, the memory notes and the frozen criteria.
2. Checked whether the earlier recorded R1–R10 pass still applied to the final
   source: `s1_geom.cpp`/`s1_mesh.hpp` were modified after that run, so the old
   pass was treated as a lead only.
3. Reviewed the census/duplicate logic, strict error ordering, BC matching,
   reader count handling and the acceptance driver's assertions.
4. Fixed one concrete correctness issue found in the review (below).
5. Rebuilt the gate-equivalent tree and reran CTest and the full acceptance
   driver on the final source.

## Concrete finding and fix

**Duplicate-cell rejection depended on boundary-face counts.** In strict
geometry the frozen `DuplicateCell` error was raised only inside the branch
`owned_once == 0` (a mesh with no singly-owned face). The frozen negative
fixture happens to be exactly that shape, so the suite passed, but a duplicate
cell coexisting with valid boundary cells was accepted and its volume was
double-counted. This is the failure mode explicitly excluded by TASK.md
("duplicate detection must not depend solely on boundary-face counts") and by
R3 ("reject duplicate cells").

Fix in `s1_geom.cpp` (`analyze_geometry_impl`): after the existing repeated-vertex
and non-manifold checks, reject any non-empty `lc.duplicate_groups` with
`DuplicateCell`; the old `owned_once == 0` branch now only reports a mesh with
no exterior face. The check is deliberately after the non-manifold test so the
frozen `neg_face_three_owners` fixture (which also contains a duplicate pair)
keeps its frozen `NonManifoldFace` code.

Evidence (same `s1_mesh_cli geometry` command, before/after fix):

| mesh | before fix | after fix |
|---|---|---|
| `/tmp/opencode/dup_boundary.cgns` (valid tet B + duplicate tet A/A, boundary faces present) | exit 0, `duplicate_cells=1`, volume double-counted | exit 1, `DuplicateCell`, context `cells 1 and 3` |
| frozen `neg_duplicate_cell` | exit 1, `DuplicateCell` | exit 1, `DuplicateCell` |
| frozen `neg_face_three_owners` | exit 1, `NonManifoldFace` | exit 1, `NonManifoldFace` |

`dup_boundary.cgns` was built from `/tmp/opencode/dup_boundary.msh` with
`s1_fixture_builder --mesh ... --out ...`; this is a review probe, not a gate
fixture, and no frozen fixture was changed.

## Review findings that are limitations, not gate failures

- `LightCensus::duplicate_groups` records *pairs*; three identical cells yield
  one group, so the reported `duplicate_cells` undercounts duplicate cells.
  Rejection still triggers, and TMR has zero duplicates, so R3's "0 duplicates"
  assertion is unaffected.
- `s1_mesh_cli geometry` prints both `min_volume` and `min_abs_volume` from the
  signed minimum `GeometryOut::min_volume`. On a successful strict run every
  volume is positive, so both fields are the true minimum magnitude; in
  `--lenient` mode the `min_abs_volume` name can be misleading. The gate uses
  strict geometry only.
- For a face with more than two owners, only the first two owners are retained
  for face metrics; strict analysis rejects such a mesh before metrics, so this
  only affects lenient output.
- `topology` still evaluates per-cell volume/orientation to report
  `orientation_bad`; it does not retain face areas. This was measured as part
  of the existing memory/time work, not changed here.
- `FlatModel::vpid` contains a tautological ternary
  (`c.section >= 0 ? c.zone : c.zone`) and `DeclaredFace::c` is an unused
  placeholder. Cosmetic only; left untouched after the passing run to avoid
  unnecessary post-acceptance churn.
- The driver report label `stage` is the literal `S1-PLAN`; the host gate reads
  `status`, `criteria_hash`, per-R status/evidence and `source_hashes`, so the
  label is informational only.
- R8 correspondence remains explicitly unknown, as required: the driver records
  candidate pairs with `correspondence=unknown` and checks every file only
  against its own metadata; no nesting or six-tets-per-hex claim is made.

## Final verification of the implementation (S1-IMPLEMENT driver, before the S1-REVIEW test fixes)

```
cmake -S programs -B /tmp/s1-validation-build -G Ninja            # rc=0
cmake --build /tmp/s1-validation-build -j4                        # rc=0
ctest --test-dir /tmp/s1-validation-build --output-on-failure --no-tests=error
# 100% tests passed, 16/16 (14 S1 + harness + smoke)
TMR_ROOT=/reference/tmr S1_BUILD_DIR=/tmp/s1-validation-build \
  /usr/bin/time -v python3 programs/tests/s1/acceptance.py \
  --output /work/build/s1-evidence/s1_acceptance_final.json
# rc=0, status=pass, 46/46 checks pass
# 0 timeouts, 0 signal deaths, 0 stdout parse failures, 0 CLI contract gaps
# wall 5:20.94, peak RSS 2,026,668 kB (~1.93 GiB, under the 8 GiB cap)
```

Measured acceptance evidence includes 14,414,400 TMR cells (8 meshes),
30,598,320 interior face pairs with `eta_f_max=0`, worst `eta_c=1.02e-15`
(<= `closure_rel=1e-12`), 67,953,600 sampled Jacobians with minimum detJ
`2.50e-11`, 64 preserved BC tags, 23/23 frozen negative cases, a sliver volume
of exactly `5e-13` (relative error 0) and scaled analytical errors of 0.
The 8 original CGNS SHA256 values in the report agree with independent
`sha256sum` and with `fixtures/tmr_expected.json`.

## S1-REVIEW second pass (2026-11-09, independent recheck)

Method: read the final source/test diff, criteria, fixtures and the prior
46-check report; independently re-derived the report's thresholds, source
hashes, counts, census, face-pair coverage and analytical normalizations from
`tmr_expected.json`/`analytical.json` and the real `/reference/tmr` files with
`build/s1-evidence/review_audit.py` (it does not trust the driver's verdict);
rebuilt the final source in `/tmp/opencode/s1-review-build` and reran only the
requirements whose driver code changed.

Concrete driver findings and fixes (test-only; no criteria, fixture, threshold
or C++ source change):

1. **R10/R6/R7 scaled-error normalization was weaker than the documented
   definition.** The driver divided the *relative* error by `L_ref^3` (volume)
   or `L_ref^2` (area vector). `docs/s1_design.md` 6.4 defines
   `|V−V_ref|/L_ref^3` and `‖S−S_ref‖/L_ref^2`, i.e. the absolute difference,
   not the relative error. On `scaled_cube_large` this understated the
   normalized error by the vector magnitude (`2^40`), silently weakening the
   approved `analytical_rel` check. Fixed with `scaled_vector_error()` plus the
   R10 volume term; every affected value remains exactly 0 on the final code.
2. **R5 NMF corroboration never ran.** The driver looked for
   `<stem>_vol.nmf`, while the supplied files are `<stem>.nmf`
   (`grid5x45x21_vol.cgns` → `grid5x45x21.nmf`), and its 4-integer regex
   rejected the trailing spaces of the NMF data line. All eight files were
   therefore recorded as missing. Fixed the path mapping and regex; the four
   hex levels now corroborate their `idim/jdim/kdim`, and the four tet levels
   are recorded as having no NMF (NMF is optional corroboration).
3. **R2/no_abs_repair evidence was mislabeled.** `signed_sum_equals_abs_sum`
   only tested that the signed sum was present; it now tests actual equality.
   The separate `abs_repair` list already drove failure, so this is evidence
   honesty, not a verdict change.
4. Removed a tautological R5 NMF condition left over from the earlier driver.

Recheck results on the final source and final driver:

```
cmake -S programs -B /tmp/opencode/s1-review-build -G Ninja   # rc=0
cmake --build /tmp/opencode/s1-review-build -j4               # rc=0
ctest --test-dir /tmp/opencode/s1-review-build --output-on-failure --no-tests=error
# 100% tests passed, 16/16
TMR_ROOT=/reference/tmr S1_BUILD_DIR=/tmp/opencode/s1-review-build \
  /usr/bin/time -v python3 programs/tests/s1/acceptance.py --only R6,R7,R10 --output ...
# rc=0, pass, wall 2:36.56, peak RSS 2,026,172 kB
TMR_ROOT=/reference/tmr S1_BUILD_DIR=/tmp/opencode/s1-review-build \
  /usr/bin/time -v python3 programs/tests/s1/acceptance.py --only R2,R5 --output ...
# rc=0, pass, wall 4:19.17, peak RSS 2,026,256 kB (R5 rerun after the regex fix)
python3 build/s1-evidence/review_audit.py
# AUDIT PASS: criteria hash/thresholds, 46 statuses, 8 hashes, R5 counts+NMF,
#             R2/R6/R7 coverage, R10 re-derived normalization, R1/R3/R4/R8/R9
```

The duplicate-cell fix from the earlier review was re-probed on the final
binary: a duplicated tetrahedron that also has valid boundary faces exits 1
with `DuplicateCell`, `neg_duplicate_cell` exits 1 with `DuplicateCell`, and
`neg_face_three_owners` still exits 1 with `NonManifoldFace` (frozen order).
Unchanged R1/R3/R4/R8/R9 remain covered by the prior 46/46 report; the
independent gate repeats the full suite because `acceptance.py` changed after
that report.

Additional limitations recorded, not gate failures:

- R4's missing-BC error names the required physical type in the message and
  the configuration path in the context, but not each unmapped BC name that
  `matrix.json`'s prose mentions. Criteria R4 only requires a diagnostic
  failure with a structured error, which holds; not changed.
- R5 NMF remains optional corroboration: a missing or divergent NMF is
  recorded but cannot fail the requirement by itself (per criteria R5).

## Residual risk

- The host gate repeats configure/build/ctest/full acceptance on the final
  source and final driver. The C++ implementation did not change after the
  recorded 46/46 run; only `acceptance.py` changed in R2/R5/R6/R7/R10, and
  those requirements were rerun on the final source and pass.
- No criterion, tolerance, frozen fixture, coverage class or gate file was
  changed. The scaled-error fix tightens a normalization the implementation
  already satisfies exactly, and the NMF fix makes a previously vacuous
  corroboration path real without making NMF mandatory.
