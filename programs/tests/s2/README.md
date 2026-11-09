# programs/tests/s2 — S2 test map

S2 tests are CTest binaries linked directly to `s2_flux` (no new acceptance
framework). Proposed tolerances are recorded in `docs/s2_criteria_proposal.md`
and are **not approved criteria**.

| CTest | File | Coverage |
|---|---|---|
| `s2_state_tests` | `tests/unit/s2_state_tests.cpp` | gas validity, primitive↔conservative round-trip, EOS `p/T/a`, tiny positive acceptance, invalid gas/state rejection, no-clipping, diagnostics |
| `s2_flux_tests` | `tests/unit/s2_flux_tests.cpp` | quiescent flux, uniform central = physical, L/R symmetry, normal reversal, power-of-two area scaling, owner/neighbour cancellation, bad geometry |
| `s2_mesh_view_tests` | `tests/unit/s2_mesh_view_tests.cpp` | S1 fixture integration (hex pair, tet pair, unit cube): exact cell/interior/boundary counts, owner<neighbour, positive areas, closed-surface sum, cross-check to S1 census and area vectors |
| `s2_residual_tests` | `tests/unit/s2_residual_tests.cpp` | synthetic interior-face ring, exact pair cancellation, boundary skip, global residual normalisation, count/gas/state/owner-order errors |

`s2_mesh_view_tests` requires the three CGNS fixtures. Three `s2_fixture_*`
CTest entries are registered as `FIXTURES_SETUP s2_mesh_fixtures`, so
`ctest -L s2` is self-contained in a fresh build directory and does not depend
on running the unfiltered suite first. The setup tests only run
`s1_fixture_builder`; they do not modify S1.

Commands:

```sh
cmake -S programs -B build/s2 -G Ninja \
  -DCGNS_DIR=/reference/cgns-build -DCGNS_SRC_DIR=/reference/cgns-src
cmake --build build/s2 -j4
ctest --test-dir build/s2 -L s2 --output-on-failure
ctest --test-dir build/s2 --output-on-failure --no-tests=error
```

The full suite also runs the existing S1 fixture/CLI tests and harness smoke
tests as a regression check; the large S1 TMR acceptance meshes are not run.
