# S5 実装・検証記録

## 2026-11-17: 高速化 第1段階（統合結果）

- **範囲:** 優先度1の17 IDのみ実施。項目別の事前時間計測なし。この第1段階記録時点では第2段階は未着手。合否criteria・正式結果は変更せず、S5 acceptanceは未合格。
- **基準と作業場所:** 参照baseline commit `f046021`。candidateは専用worktree `s5-perf-phase1` のnamed branch `perf/s5-phase1` に保持。branchはmainへmergeしておらず、pushなし。
- **先行S5-only統合:** Release configureと全target build成功（100%）。S5 CTest **15/15 PASS**、11 CLI scenarioは数値を含むJSON全項目が完全一致（`walltime`値だけ除外）、ASan/UBSan unit **8/8 PASS**。この時点ではS1–S4の37登録testを再実行していなかった。NASA参照データはsandboxに共有されず、formal `identity/mms/cases` は別出力先で前後SHA-256一致を確認。
- **最終full-suite follow-up:** filterなし `ctest --test-dir /build --output-on-failure` は **54/54 PASS、skipなし、632.53秒**（S1 14 / S2 7 / S3 10 / S4 6 / S5 15、harness 1、smoke 1）。最終ログは[こちら](../results/S5/phase1/integration-20261117/final-full-ctest.log)、exit code `0`。8つのS3/S4/S5 formal JSONは前後SHA-256およびbackupとのbyte比較が一致（[before](../results/S5/phase1/integration-20261117/final-full-ctest-formal-before.sha256)、[after](../results/S5/phase1/integration-20261117/final-full-ctest-formal-after.sha256)）。全体reviewは[こちら](../results/S5/phase1/integration-20261117/final-review.md)。これらもS5 formal acceptanceではない。
- **性能計測:** `S3_THREADS=1`、CPU 0にpin、baseline/candidate交互実行。各CLI subprocess全体（setup・warm start・diagnostics込み）を計時。LU-SGSは5反復、Newtonは3反復。仕事量と終了状態が一致した24 paired runs。Newtonはrestart/max 20/20、warm 20 + 10 step、`S5_NEWTON_DEBUG=1`。以下は各5/3反復のmedianで、正式判定や一般的な性能保証ではない。

| 条件 | baseline → candidate median (s) | speedup |
|---|---:|---:|
| LU-SGS grid 0 (64×48), 400 steps | 1.220524 → 0.919968 | 1.327× |
| LU-SGS grid 1 (128×64), 400 steps | 3.275662 → 2.423236 | 1.352× |
| LU-SGS grid 2 (256×96), 400 steps | 9.941853 → 7.435535 | 1.337× |
| Newton precond 1, grid 0; warm 20 + 10 steps | 0.970099 → 0.669100 | 1.450× |
| Newton precond 2, grid 0; warm 20 + 10 steps | 0.919857 → 0.619170 | 1.486× |
| Newton precond 5, grid 0; warm 20 + 10 steps | 1.821782 → 0.769831 | 2.366× |

- 6条件すべてbaseline/candidateでstep数、GMRES表示count、converged/aborted/plateau等が一致。全24 pairで未abort・未収束。Newton各stepの`gmres=21`は20 Arnoldi iterationに真の残差再計算matvecを1回加えた表示で、設定上限を21へ変更したものではない。
- **計測guardの経緯:** 初回計測は`gmres=21`を設定max 20超過と誤認するguardで停止し、初回partial結果は採用していない。実装を調査して「設定20/20を維持、表示21を許容し、baseline/candidateの各step countは厳密比較」へ修正。guard self-testをRED→GREEN確認後、6条件を再計測して全24 pair一致を監査した。
- **独立review:** Operator / Newtonともspec compliance PASS・quality PASS、production blockerなし。nonblocking P3は4件: Operator exactness helperの`+0/-0`同一扱い、wall統合fixtureのshear/work出力比較不足、Newton恒久fixtureのmulti-pivot line factor不足（一時probeは旧実装と`maxerr=0`）、JSON duplicate-key validatorがPython equalityで`true`と`1`を同一扱いしうるmalformed-input edge。いずれも観測されたproduction不具合ではなく、今回修正せずfollow-upとして記録する。
- **計装上の限界:** Newtonのrow-weight、`dstar/dcell`、選択的mode data、Lusgs object、mesh adjacencyの構築回数/寿命を直接数えるsolver-level counterはない。helper testsとsource/review、完全なCLI出力一致で確認したが、カウンターで再利用回数を証明したとは扱わない。steady allocation testはstate/residualサイズのallocationを数え、elapsed timeは測っていない。
- **証拠:** [統合・比較・計測ログとJSON](../results/S5/phase1/integration-20261117/)（Git ignored）。初回失敗を含む詳細、全run JSON/log、性能summaryを保存。正式`results/S5`とcriteriaは変更なし。

### 主な再現コマンド

全build/test/benchmarkは`/tmp/opencode/s5-phase1/run-sandbox.py`経由。Release configure/build:

```sh
S5_PHASE1_BUILD=/tmp/opencode/s5-phase1/build python3 /tmp/opencode/s5-phase1/run-sandbox.py cmake -S /work/programs -B /build -DCMAKE_BUILD_TYPE=Release -DCGNS_DIR=/deps/cgns -DCGNS_SRC_DIR=/deps/cgns-src
S5_PHASE1_BUILD=/tmp/opencode/s5-phase1/build python3 /tmp/opencode/s5-phase1/run-sandbox.py cmake --build /build --parallel 2
```

先行S5-only CTest command (そのrunでは`identity/mms/cases` outputをformal `results/S5`から一時redirectし、前後SHAを確認。再実行時も保護する):

```sh
S5_PHASE1_BUILD=/tmp/opencode/s5-phase1/build python3 /tmp/opencode/s5-phase1/run-sandbox.py ctest --test-dir /build --output-on-failure -L '^s5$'
```

最終full-suite command (そのrunでは8 formal JSONを一時redirectし、restore後にhash/bytes比較):

```sh
S5_PHASE1_BUILD=/tmp/opencode/s5-phase1/build python3 /tmp/opencode/s5-phase1/run-sandbox.py ctest --test-dir /build --output-on-failure
```

formal結果を守る同等の一時redirectなしに上記CTestを再実行しない。最終suiteのbackup・output・hash evidenceはintegration evidence folderに保存。

Independent CLI comparison:

```sh
S5_PHASE1_BUILD=/tmp/opencode/s5-phase1/build python3 /tmp/opencode/s5-phase1/run-sandbox.py python3 -B /work/programs/tests/s5/test_phase1_equivalence.py --compare --candidate /build/s5_navier_cli --reference-dir /build/phase1-reference-correctness --out-dir /build/phase1-candidate-equivalence
```

Use a fresh `--out-dir` for a rerun; the comparator refuses to overwrite evidence.

Paired timing self-test and driver:

```sh
S5_PHASE1_BUILD=/tmp/opencode/s5-phase1/build python3 /tmp/opencode/s5-phase1/run-sandbox.py python3 -B /work/results/S5/phase1/integration-20261117/benchmark.py --self-test
S5_PHASE1_BUILD=/tmp/opencode/s5-phase1/build python3 /tmp/opencode/s5-phase1/run-sandbox.py python3 -B /work/results/S5/phase1/integration-20261117/benchmark.py
```

The driver writes to a fixed evidence directory and refuses overwrite; use a fresh evidence directory for another timing run. Reproduction inputs/results and ASan/UBSan logs are listed in the linked integration evidence folder.

### 第1段階17 ID: 実装・寿命・検証対応

| ID | 実装箇所 | 再利用・cache寿命 | 試験・比較結果と限界 |
|---:|---|---|---|
| 1 | `s5_operator.cpp`, `s5_geometry_cache.hpp`, `s5_navier.hpp` | 固定meshのcellごとにOperator初期化時構築、Operator lifetime | `s5_cache_tests` PASS。非一様・周期・rank 0/1/2と旧LS参照を確認。P3: signed zeroは同一扱い。 |
| 2 | 同上 | cell geometryを保持し、u/v/w/Tで疑似逆行列を共有 | `s5_cache_tests` PASS。4勾配とstencil形状を確認。signed-zero oracle caveatはID 1参照。 |
| 14 | `s5_operator.cpp`, `s5_geometry_cache.hpp`, `s5_navier.hpp` | no-slip faceごとに第2/第3 inward cellをOperator初期化時に探索 | `s5_cache_tests` PASS。第2/第3セル有無・fallbackを確認。 |
| 16 | 同上 | wall face geometry・G2/G3係数をOperator lifetime保持。値依存検査/fallbackは評価時 | `s5_cache_tests` PASS。finite/NaN/Inf・退化geometryを確認。P3: 統合wall fixtureはshear/work出力を比較しない。 |
| 20 | `s5_newton.cpp` | `row_weight`をNewton呼出し内で一度計算、step間保持 | scaling/workspace tests PASS。Newton mode 0–6の2-step CLI比較は完全一致。mode 1/2/5も性能計測。row-weight construction counterなし。 |
| 22 | `s5_steady.cpp` | `Rnext`をsteady_solve呼出し内で保持。borrowed residualは次回評価前にcopy | steady workspace allocation/abort test PASS、3-step LU-SGS CLI比較一致。3格子400-step性能計測済み。 |
| 23 | `s5_steady.cpp` | state/trialをstep内swap、残差成功後のみcommit | 初回abort・1 step commit後abortでstate保持。3-step LU-SGS CLI比較一致。 |
| 24 | `s5_newton.cpp`, `s5_newton_workspace.hpp` | packed residual、RHS、matvec/FD scratchをNewton呼出し内で再利用 | workspace test PASS、mode 0–6 CLI比較一致。FD/各bufferのsolver-level lifetime counterはなし。 |
| 25 | `s5_newton.cpp` | Newton呼出し内のLusgsが`dstar`/`dcell`を保持、各適用で全cell上書き | 統合build・mode 0–6 CLI比較PASS。`dstar/dcell`専用reuse test/countなし。 |
| 26 | `s5_newton_operator.hpp`, `s5_newton.cpp` | `raw_rhs`をNewton呼出し内で保持し、適用ごとに上書き | `s5_workspace_tests` allocation RED/GREEN、legacy scaling一致。Newton CLI比較PASS。 |
| 27 | `s5_newton_workspace.hpp`, `s5_newton.cpp` | GMRES basis/Hessenberg等をNewton呼出し内で保持 | independent dense solve、異なるRHS、allocation reuse tests PASS。Newton CLI比較PASS。 |
| 28 | `s5_steady.cpp`, `s5_newton.cpp`, `s5_newton_workspace.hpp` | steady/Newtonで全上書きbufferを再利用。必要なzero/fallbackは維持 | steady allocation/abortとworkspace overwrite tests PASS。CLI比較PASS。steady allocation countはelapsed timeではない。 |
| 30 | `s5_newton.cpp`, `s5_newton_workspace.hpp` | `add_state_direction`出力をtrial bufferとして再利用、base copyなしで全成分上書き | 変更base stateとoutput reuse test PASS。Newton CLI比較PASS。 |
| 41 | `s5_newton.cpp` | modeを先に選択。scalar diagは全mode、block inverseはmode 6、line factorはmode 5のみ | mode 0–6式とCLI比較PASS。構築回数counterなし。 |
| 42 | `s5_newton.cpp` | LusgsをNewton loop外に保持し、状態依存量をstepごと更新 | CLI比較PASS。実solver寿命を直接測るfixture/counterなし。 |
| 43 | `s5_newton.cpp` | fixed meshのcell-face adjacency/dimensionsをNewton呼出し内で構築 | CLI比較PASS。cache構築回数counterなし。 |
| 47 | `s5_newton.cpp`, `s5_newton_workspace.hpp` | mode 5 line matrix/factorをstepごとに更新、同じstepのGMRESで再利用 | old Thomasとbitwise一致、異なるRHS/matrix/fallback test PASS。P3: permanent multi-pivot fixtureなし。一時probe `maxerr=0`。 |

## 2026-11-17: 高速化第2段階（優先度2-C、21 ID）

### 範囲・Thread policy

- 対象は ID `4,5,6,8,34,35,37,38,44,45,46,50,51,52,65,67,68,69,70,71,73` のみ。優先度2-A/B、3、criteria、既定solver選択、S1–S4は変更していない。S5 formal acceptanceの再判定・Stage closeでもない。
- baseline は `b51bec342563a33e40234a6ae11e263f21d93de3` の凍結CLI/source/reference。全build/test/benchmarkは `/tmp/opencode/s5-phase1/run-sandbox.py` 経由。初回の `configured_threads()` は `SIZE_MAX` を `long long` に狭めてwork-limitを誤算し、実workerが1だった。`make_parallel_plan(8, SIZE_MAX, 1, ...)` 回帰テストは修正前RED、修正後GREEN。このため修正前の第2段階性能値はすべて無効とし、以下は修正後の再計測のみ。
- `S3_THREADS` の既定は1のまま。明示要求はS5側でprocess affinity、physical-core、読み取れたcgroup quota、4-worker preference、loop work sizeに制限する。requestがS5のresource/preference capを上回る場合（例: 8→4）は、S3側を変更せずS5の新規parallel workをserialへfallbackし、共有thread requestに対してS5だけ小さいOpenMP teamを反復生成する経路を避ける。OpenMPなしでは1 worker。Face fluxは別々に計算し、residual/boundary/wall集計は旧face順で適用する。

### 確定候補のpaired性能（診断用）

Release baseline/candidateを同じworkloadで各3回、CPU 36–39（NUMA node 2）にpinし、`S3_THREADS=4` で測定。下表はsetup・warm start・診断出力を含むtotal CLI median。全ペアでwork/終了状態が一致し、steadyは400 steps、Newtonはwarm 20 + 10 stepsのbounded plateau workload。未収束の性能計測であり、criteria PASSではない。

| workload | total CLI baseline → candidate (s) | ratio |
|---|---:|---:|
| LU-SGS grid0 (64×48) | 0.71675 → 0.51594 | 1.389× |
| LU-SGS grid1 (128×64) | 1.71732 → 1.21656 | 1.412× |
| LU-SGS grid2 (256×96) | 5.14809 → 4.22764 | 1.218× |
| Newton mode1, grid2 | 3.27593 → 3.02416 | 1.083× |
| Newton mode2, grid2 | 3.68484 → 3.47384 | 1.061× |
| Newton mode5, grid2 | 4.58430 → 3.57606 | 1.282× |
| Newton mode6, grid2 | 3.67715 → 3.27375 | 1.123× |

Solver walltimeも同じ方向（steady grid0/1/2: `0.649/1.635/4.981 → 0.463/1.124/4.071 s`）。speedupはこのCPU/設定/格子での観測であり、他構成へ一般化しない。raw logs / JSONは [`results/S5/phase2/integration-20261117/`](../results/S5/phase2/integration-20261117/) と `/tmp/opencode/s5-phase2/`、`/tmp/opencode/s5-phase1/build-phase2/` の `final-conditional-*` / `final-newton-*` evidenceに保存。

### 21 IDの試行と処置

| ID | 処置 | 実装・実測根拠 |
|---:|---|---|
| 4 | 採用 | Cellwise gradient chunks。operator tests、3格子steadyの全出力/work一致。群のsolver timingに含み、単独寄与は未分離。 |
| 5 | 採用 | 粘性/熱伝導face workをparallel evaluateし、集計はserial face order。operator testsとexact CLI比較PASS。単独寄与未分離。 |
| 6 | 採用 | 境界faceのflux評価を並列化し、wall measure/exceptionを決定的に処理。operator testsとexact CLI比較PASS。単独寄与未分離。 |
| 8 | 採用 | 保存量→primitive変換をcellwise化し、エラー検査順を維持。operator testsとexact CLI比較PASS。単独寄与未分離。 |
| 34 | 採用 | 定常solverのprimitive/radius/diagonal等の独立cell仕事を並列化。3格子で出力/work exact、上表の測定。 |
| 35 | 採用 | 更新cap・trial生成・admissibility検査を並列化し、scalar判定を安定順に集約。abort/workspace testsと3格子exact比較PASS。 |
| 37 | solverでは不採用 | 一般cell依存level scheduleは代表的unstructured meshで性能改善を実証できず、一般solver経路では不採用。共通schedule helperはunit test対象に加え、ID38のsteady structured tile-wavefront経路（`s5_steady.cpp`）で実callerが残るため維持。 |
| 38 | 条件採用 | 検証済みstructured gridかつ `nc <= 8192` のみtile wavefront。sweep ablationでgrid1 total CLIは約7.7%短縮、grid0 totalはほぼ同等、grid2では約2.4%遅くなったためgrid2以上はserial sweep。3格子exact。 |
| 44 | 採用 | Newton scalar/block cell kernels。grid2 modes1/2/5/6はtotal CLI 1.061–1.282×。group計測であり個別寄与未分離。 |
| 45 | 不採用 | Newton LU-SGS sweepはserialに戻した。active mode2は3.926 s対baseline 3.734 sで遅く、serial ablationは3.676 s、最終serialは3.474 s。Newton grid2 mode0–6 exact。 |
| 46 | 採用（性能帰属は限定） | Newton mode5の独立line-column build/apply dispatch。mode5 grouped total CLI `4.5843→3.5761 s`は個別寄与の証拠ではない。記録済みablationはserial median `4.3804 s`→parallel `3.5750 s`（3 paired repeats）で、scoped rereviewがwork/JSON exactnessを独立確認。ただしserial variantのsource snapshot/diff/hashは保存されておらず、「line-column dispatchだけを変更」の分離はauthor-reportedで独立監査不能。したがってablationはbenefitを示唆するがsource-only因果帰属は未確定。残存binary/run/hash evidenceは[`fixwave mode5 provenance`](../results/S5/phase2/integration-20261117/fixwave/mode5-line-ablation-t4-r3-provenance/)。mode6はblock-JacobiでありID46根拠ではない。 |
| 50 | 採用 | AXPY/scale/state loopを並列化。1M要素×24回microtrialはserial 15.142 ms、別parallel region 2.712 ms、bitwise exact。solverではNewton群として計測。 |
| 51 | 不採用 | fixed-block dotは0.028422→0.008699 sだが直列値との差 `1.1859810911118984e-09`。dot/normは旧演算順を保ってserialのまま。 |
| 52 | 不採用 | persistent-region AXPY 3.181 msはregion-dispatch 2.712 msより遅い。orthogonalization serial/separate/persistentは1.389/1.432/1.423 msでexactだが融合benefitなし。 |
| 65 | 条件採用 | 既定1、最大4 preference、work-size fallbackを維持。requestがS5 capより大きい場合はS5新規parallel workをserialへfallback（policy test RED→GREEN）。4-worker winsを維持。 |
| 67 | 条件・NUMA policyなし | qualified測定は4 worker/node2。fix-wave request8/cap4のgrid2 medianはsame-node total `5.942 s` vs b51 `5.792 s`、cross-node `5.045 s` vs `4.888 s`。従来のsame-node 39.84 s severe regressionは解消し、両maskでoutput/work exact。残る小幅差はNUMA単独要因ともspeedupとも主張せず、production placementは強制しない。 |
| 68 | 不採用 | 32 MiB first-touch scan: same-node serial/parallel touch後1.478/1.471 ms、cross-node 1.444/1.461 ms。再現性ある改善なし。 |
| 69 | 不採用 | persistent regionが別region dispatchを超えず（ID52）。 |
| 70 | 採用 | empty/tiny workはserial fallback。policy/chunk tests PASS。 |
| 71 | 採用 | nested parallel requestはinner serial fallback。nested-team test PASS。 |
| 73 | 条件採用 | affinity/physical-core/preferenceとcgroup quota parser/pathをテスト。sandboxはcgroup mount/quotaを不可視にするためlive quota適用は未検証・主張しない。 |

### Synthetic large-mesh 診断（criteria / Blasius ではない）

- ignored harness `results/S5/phase2/large-mesh/` で、凍結 b51 と候補の各 1/4 thread、32,768 / 131,072 / 524,288 cells、各3反復を interleave して測定。全36ケース（3サイズ×3反復の**9つの四変種組**）が5 stepを完了し、abort/timeout/checksum mismatchなし。4つの数値digest（初期state、first residual、5 step後state、最終residual）は各組でbitwise一致（計時値自体の一致を意味しない）。fully periodic x/y/z（nz=1）の合成場、Rusanov + Upwind4、5 bounded LU-SGS steps、3 fixed residual evaluations。BlasiusでもS5 criteria evidenceでもない。Machine summary は `guard_pass=true`, `mismatches=[]`。
- 時間はharness内部のmonotonic clock区間であり、CLI process startup時間ではない。`setup_total` は `t_begin` からmesh/operator/state初期化の終了まで。`residual_loop_per_eval` は初回residual後に行う3回の `Operator::residual` 呼出しのみを測り、loop時間を3で割った値（copy/norm/digestなし）。`steady_per_step` は `steady_wall / 5` だが、`steady_wall` は `steady_solve` 全体を包み、step loop前の初期 `op.residual + residual_norm` も含む。したがって初期residualを5に償却した値であり、漸近的な1 stepの限界時間ではない。`total` は `t_begin` から、setup、first residual+copy/norm/digest、hot loop、tail residual+copy/norm/digest、初期residualを含む `steady_solve`、final residual+copy/norm/state/residual digestまでのharness内部elapsed。JSON serializationとprocess startupは含まない。個別fieldは独立計測された中央値であり、加算分解として扱わない。
- 以下のratioは中央値からの `left / right`。1より大きければright側が速い。b51の1→4はphase1から存在するS3並列効果を含む。候補の1→4も既存S3効果とS5追加並列をまとめたscalingであり、S5の増分は右端の **b51 t4 / candidate t4** で比較する。

| cells | b51 t1→t4 (residual / step / total) | candidate t1→t4 (residual / step / total) | b51 t4 / candidate t4 (residual / step / total) |
|---:|---|---|---|
| 32,768 | 1.472 / 1.139 / 1.089 | 1.421 / 1.334 / 1.088 | 0.981 / 1.164 / 0.991 |
| 131,072 | 1.508 / 1.178 / 1.121 | 1.308 / 1.329 / 1.093 | 0.886 / 1.129 / 0.973 |
| 524,288 | 1.689 / 1.167 / 1.135 | 1.611 / 1.346 / 1.126 | 0.942 / 1.100 / 0.976 |

- 候補自身の1→4 scalingはresidual 1.31–1.61×、steady_solve wall/5 quotient 1.33–1.35×。ただしb51も既に1→4でresidual 1.47–1.69×、steady_solve wall/5 1.14–1.18×を得ている。b51の4-threadと候補4-threadの増分比較では、候補residualは約2–13%遅く（ratio 0.886–0.981）、steady_solve wall/5は約10–16%速い（1.100–1.164）、harness totalは約1–3%遅い（0.973–0.991）。steady_solve quotientは初期 residual/norm を5 stepへ償却し、漸近的な1 step時間ではない。既存S3のthreading効果を候補S5の増分として数えない。
- Absolute medians（秒）は以下。setup差だけをend-to-end差の原因としない。最大格子の4-threadではsetup median差は0.0053 sだがtotal差は0.1263 s。first-residual blockはb51 0.305 s、candidate 0.531 s（candidate側 +0.226 s）、steady_wallはcandidate側が約0.18 s短い。candidateの初回residualではparallel buffer（`primitive_errors_`, `face_work_`, gradients）のper-call resizeが起きるが、first-touch/resize/OpenMP launch/residual callごとの寄与は分離計測しておらず、遅延原因は特定していない。各fieldの中央値は独立計測なので、これらを足し引きした因果分解も行わない。

| cells | variant | residual / eval | steady / step | setup_total | total |
|---:|---|---:|---:|---:|---:|
| 32,768 | b51 t1 | 0.0118 | 0.0263 | 0.1191 | 0.3357 |
| 32,768 | b51 t4 | 0.0080 | 0.0231 | 0.1216 | 0.3082 |
| 32,768 | candidate t1 | 0.0116 | 0.0264 | 0.1214 | 0.3383 |
| 32,768 | candidate t4 | 0.0082 | 0.0198 | 0.1235 | 0.3111 |
| 131,072 | b51 t1 | 0.0480 | 0.1083 | 0.4847 | 1.3658 |
| 131,072 | b51 t4 | 0.0318 | 0.0920 | 0.4834 | 1.2181 |
| 131,072 | candidate t1 | 0.0470 | 0.1083 | 0.4854 | 1.3676 |
| 131,072 | candidate t4 | 0.0360 | 0.0815 | 0.4925 | 1.2517 |
| 524,288 | b51 t1 | 0.2134 | 0.4621 | 2.1113 | 5.8806 |
| 524,288 | b51 t4 | 0.1263 | 0.3958 | 2.1084 | 5.1809 |
| 524,288 | candidate t1 | 0.2161 | 0.4840 | 2.1187 | 5.9761 |
| 524,288 | candidate t4 | 0.1341 | 0.3597 | 2.1137 | 5.3072 |

- 測定時hostはidleではなく、load average約21–29、別ユーザーの8-thread Blasius process、NUMA node memory pressure、ほぼ満杯のswapがあった。CPU 36–39は別NUMA node上でvariantを交互実行したが、absolute time/spreadには交絡が残る。他processには触れていない。結果からoptimization roundを増やさず、既定1 threadを維持。4 threadの効果はこの測定条件・workloadに限って記録し、21 IDの万能高速化とは主張しない。request8/cap4のfix-waveで残った小幅な遅れも別途開示（上記request-8節）。
- Raw harness artifacts / 36 JSON / machine summary: [`results/S5/phase2/large-mesh/`](../results/S5/phase2/large-mesh/), corrected readable run report: `/tmp/opencode/s5-phase2/large-mesh-results.md`。報告とmachine summaryはいずれも9組（3 sizes×3 repeats×4 variants）で一致。criteria・formal JSON・thread defaultは変更しない。

### Request-8 affinity anomaly・fix-wave verification

- 修正前は4 CPU affinity（36–39）、request8でcandidate grid2 solver median `39.67 s` vs b51 `5.76 s`（total `39.84` vs `5.93 s`）。8 CPU cross-node mask（36–43）でもcandidate total `5.525 s` vs `4.992 s`。S5 probeはcap後4 workerだった。既存S3 `cell_threads()` はprocess affinityを見ずhardware concurrencyを基準にし、両系統が`S3_THREADS`を共有しているためcross-layer team-size mismatchの懸念があった。原因を単独確定はせず、S3は変更していない。
- fix-waveではS5 resource/preference capを明示requestが超えたら、S5側だけ新規parallel workをserial化。request8 grid2の3-repeat medianは4 CPU maskでcandidate solver/total `5.806/5.942 s` vs b51 `5.650/5.792 s`、8 CPU cross-node maskで`4.925/5.045 s` vs `4.725/4.888 s`。小幅に遅いがsevere regressionは再現せず、両maskの各3出力はb51とwalltimeを除きexact。S1–S4および`S3_THREADS`のsizingは不変。
- fix-wave OpenMP/no-OpenMP focused S5 suiteは各4/4 PASS、CLI comparatorは各11/11 exact。OpenMP Newton grid2 modes0–6、request8の両maskもexact。全55件unfiltered CTestはskipなし55/55 PASS、647.07秒（`/tmp/opencode/s5-phase2/fixwave-full-ctest.log`）。S3/S4/S5 formal JSON 8件をvalidated backupから復元しbyte/SHA-256一致を再確認（fix-wave logs/manifestsは[`results/S5/phase2/integration-20261117/fixwave/`](../results/S5/phase2/integration-20261117/fixwave/)と`/tmp/opencode/s5-phase2/`）。
- 正式acceptance JSON、criteria、既定one-thread policyは変更せず、NASA参照未共有でS5 acceptance未合格・Stage `in_progress`のまま。

## 2026-11-17: criteria 合格に向けた修正・検証の高速化整理

### 位置付け・背景

- 人間の指示による認識の整理: **S5 の初期実装はひとまず完了しており、現在は criteria PASS のための修正・検証段階**である。「初期実装が完了」と「criteria 合格・Stage close」は別であり、現在状態の正本は引き続き [STATUS.md](../STATUS.md) とする。
- Blasius の定常収束に多数の step を要し、修正案を比較する検証時間が長い。対策は「必要 step 数を減らす」と「1 step の計算時間を下げる」の二系統に分け、今回の検討はまず後者を対象とする。高速化自体で収束未達や A-04a の問題が解消したとは扱わない。
- 正式ベースラインは 100k steps、残差比 `0.0503 / 0.0520 / 0.0490`、`converged=false`。残課題は Blasius 関連の C-06 / R-07 と A-04a。閾値・格子系列・必須合否条件は変更しない。
- S4 由来の非粘性面流束・残差組立は既に並列化されているが、`S3_THREADS` の既定値は 1。S5 固有の勾配、粘性・熱伝導・境界流束、定常更新、Newton / GMRES には直列部分が残る。
- S4 の既存記録では V6_128 の中央値が 1 thread `25.688 ms/step`、8 threads `5.102 ms/step`。これは S4 のケースの実測であり、S5 の高速化率ではない。方式と制約は [S4 実装記録](s4_implementation.md) の「Adopted: two-pass parallel face assembly」を参照。
- S5 の既存 20 物理コア診断は warm 200 + Newton 1000 step、実時間 438.34 秒、残差比 `7.685019e-7`、未収束。1 thread・200 step の約67.8秒とは条件が異なり、速度比較の根拠にはしない。
- 読取調査で確認した主な候補は、固定格子の勾配用疑似逆行列の反復計算、未使用の Newton block 前処理構築、反復内の作業配列確保・コピー。これらの存在は確認したが、各処理の時間占有率と S5 全体への効果は未計測。
- 調査時の CPU は EPYC 7402P（24物理コア / 48論理CPU / 4 NUMAノード）。実際の worker の CPU 許可範囲・quota・他作業との競合も測定条件に含め、ホストの全コアを自由に占有できるとは仮定しない。

### 今回行うこと・行わないこと

今回の成果物は、1 step 高速化を中心とした **86候補の棚卸しと暫定分類の文書化**である。コード変更、ビルド設定変更、性能試験、正式 acceptance 再実行はこの記録時点では行っていない。86項目すべての採用・一括実装を意味しない。

後続の修正では、基準計測 → 重複計算・確保・コピーの削減 → 並列化 → CPU向け最適化の順を基本に、依存関係と実測で着手対象を決める。大規模な Jacobian / kernel 変更は独立に評価する。85・86は1 step短縮ではなく、検証全体の所要時間短縮として別集計する。

### 3×5 マトリックス（未計測段階の暫定評価）

優先度は人間が指定した次の3段階とする。実装工数の小ささ・数値的安全性・無条件の採用順を表すものではない。

1. **計画段階で高速化の実現度が高い**: 不要な繰り返し処理をコード上で特定できるもの。効果量と正しさの確認は必要。
2. **計測が必要かもしれないが、寄与が大きそう**: 有望だが、同期・帯域・追加メモリ・適用条件等との比較が必要なもの。
3. **高速化できてもわずか、もしくは逆効果のもの**: 現行経路では対象が少ない、既にコンパイラが最適化する可能性がある、または追加コストの懸念が強いもの。実測前の仮説であり不採用確定ではない。

| 実装内容の分類 | 主目的 |
|---|---|
| A: 計算の省略・事前計算 | 不変量の保存、重複計算・未使用計算の除去 |
| B: メモリ・データ配置 | 確保、初期化、コピー、アクセス構造の改善 |
| C: 並列化・スレッド制御 | OpenMP、依存関係付き並列化、thread数・NUMA配置 |
| D: 数値カーネル・線形代数 | 小行列、Jacobian積、専用式・kernelへの置換 |
| E: ビルド・実行運用 | コンパイラ最適化、ログ、独立ケースの並列実行等 |

複数分類に関係する項目も主目的の1か所だけに置く。IDは会話中の1〜86を維持する。

| 優先度 | A: 計算の省略・事前計算 | B: メモリ・データ配置 | C: 並列化・スレッド制御 | D: 数値カーネル・線形代数 | E: ビルド・実行運用 |
|---|---|---|---|---|---|
| 1 | 1, 2, 14, 16, 20, 41, 43, 47 | 22, 23, 24, 25, 26, 27, 28, 30, 42 | — | — | — |
| 2 | 3, 9, 17, 21, 36, 39, 49, 54, 55, 82 | 10, 29, 31, 32, 33, 40, 53, 58, 81, 83 | 4, 5, 6, 8, 34, 35, 37, 38, 44, 45, 46, 50, 51, 52, 65, 67, 68, 69, 70, 71, 73 | 12, 48, 56, 57, 62, 63 | 74, 75, 76, 77, 78, 85 |
| 3 | 11, 13, 15, 18, 19, 79, 84 | 59, 60, 64 | 7, 66, 72 | 61 | 80, 86 |

件数は優先度1が17、2が53、3が16、合計86。分類別は A=25、B=22、C=24、D=7、E=8。

### ID 対応表（候補一覧、実施済み一覧ではない）

| ID | 候補 | 区分 |
|---|---|---|
| 1 | 勾配用疑似逆行列を初期化時に保存 | A1 |
| 2 | u・v・w・Tの勾配で格子依存処理を共有 | A1 |
| 3 | 4物理量の近傍走査を統合 | A2 |
| 4 | 勾配計算をセル単位で並列化 | C2 |
| 5 | 粘性・熱伝導の面流束を二段階方式で並列化 | C2 |
| 6 | 境界流束を面単位で並列化 | C2 |
| 7 | 周期境界の粘性流束を並列化 | C3 |
| 8 | S5の保存変数→物理量変換を並列化 | C2 |
| 9 | S5 / S3間の物理量変換の重複削減 | A2 |
| 10 | 非粘性残差の全配列コピー削減 | B2 |
| 11 | 有限値検査とセル別集計の走査を統合 | A3 |
| 12 | 面種別の処理リストを事前構築しkernelを分離 | D2 |
| 13 | 面法線・面積逆数を保存 | A3 |
| 14 | 壁の第2・第3セル探索を初期化時に実施 | A1 |
| 15 | 壁から各セルまでの距離を保存 | A3 |
| 16 | 壁面再構成の行列・小行列式・係数を保存 | A1 |
| 17 | 流入・遠方境界の固定量を保存 | A2 |
| 18 | 気体定数由来の係数を整理 | A3 |
| 19 | 体積・面積由来の拡散係数を保存 | A3 |
| 20 | Newtonの行スケールを事前計算 | A1 |
| 21 | 向き付きセル面情報を事前構築 | A2 |
| 22 | LU-SGSの次残差bufferを再利用 | B1 |
| 23 | 状態更新のコピーをswapに置換 | B1 |
| 24 | Newton matvecの作業領域を再利用 | B1 |
| 25 | 前処理のdstar / dcellを再利用 | B1 |
| 26 | スケール変換用raw_rhsを再利用 | B1 |
| 27 | GMRES基底・Hessenberg行列の領域を再利用 | B1 |
| 28 | 全要素上書き前の不要なゼロ初期化を削減 | B1 |
| 29 | pack_flux用中間配列を削減 | B2 |
| 30 | add_directionの先行コピーを除去 | B1 |
| 31 | Newton line searchの初期コピーを削減 | B2 |
| 32 | 隣接情報をCSR形式へ変更 | B2 |
| 33 | GMRES基底を連続領域に配置 | B2 |
| 34 | LU-SGSの物理量・スペクトル半径・対角計算を並列化 | C2 |
| 35 | 更新幅制限・試行状態生成・正値性判定を並列化 | C2 |
| 36 | 正値性判定で得た物理量を後続で再利用 | A2 |
| 37 | sweepを依存関係付きlevel schedulingで並列化 | C2 |
| 38 | 構造格子用wavefront / タイル化 | C2 |
| 39 | sweepの状態依存係数を反復内で保存 | A2 |
| 40 | 順方向・逆方向の隣接リストを分離 | B2 |
| 41 | 選択したNewton前処理だけを構築 | A1 |
| 42 | 前処理オブジェクトをNewtonループ外で保持 | B1 |
| 43 | 前処理の隣接表・格子寸法推定を一度だけ実施 | A1 |
| 44 | scalar / block前処理をセル並列化 | C2 |
| 45 | LU-SGS前処理を依存関係付き並列化 | C2 |
| 46 | Newton line前処理を列単位で並列化 | C2 |
| 47 | line行列の構築・因子分解をNewton step内で再利用 | A1 |
| 48 | 5×5逆行列の反復構築を小行列LU等へ置換 | D2 |
| 49 | LU-SGS前処理の係数をGMRES中に再利用 | A2 |
| 50 | axpy・スケール適用・状態生成をSIMD / 並列化 | C2 |
| 51 | 内積・ノルムを再現可能な方式で並列化 | C2 |
| 52 | 直交化中のthread起動・同期を統合 | C2 |
| 53 | スケール変換・PTC対角加算等のループを統合 | B2 |
| 54 | 最終の真の線形残差評価を同一条件で再利用 | A2 |
| 55 | 残差だけ必要なprobe向け評価モードを分離 | A2 |
| 56 | 解析的 / 自動微分によるJacobian-vector積 | D2 |
| 57 | 疎Jacobian組立＋SpMVとの比較 | D2 |
| 58 | AoS / SoA / AoSoAの比較 | B2 |
| 59 | 内部面を連続アクセスしやすい順に配置 | B3 |
| 60 | セル・面のタイル化、必要時のprefetch | B3 |
| 61 | 応力テンソル全体を作らずtractionを直接計算 | D3 |
| 62 | 構造格子・軸方向面向け専用kernel | D2 |
| 63 | 小行列演算のバッチSIMD化 | D2 |
| 64 | false sharingを避ける分割・alignment | B3 |
| 65 | 格子サイズ別に最適thread数を選択 | C2 |
| 66 | 物理コア優先とSMT使用を比較 | C3 |
| 67 | NUMA内配置とNUMA跨ぎを比較 | C2 |
| 68 | first-touchでメモリ配置を調整 | C2 |
| 69 | persistent parallel regionを検討 | C2 |
| 70 | 小ループ・空の周期処理の並列起動を回避 | C2 |
| 71 | nested OpenMP / BLASの過剰並列を防止 | C2 |
| 72 | 待機方式・static chunk・affinityを比較 | C3 |
| 73 | 使用可能CPU数・quotaに応じたthread上限制御 | C2 |
| 74 | 実際のReleaseフラグ・OpenMP有効化を確認 | E2 |
| 75 | 対象CPU向けAVX2最適化 | E2 |
| 76 | LTO / IPOを比較 | E2 |
| 77 | PGOを比較 | E2 |
| 78 | GCC / Clang・ベクトル化reportを比較 | E2 |
| 79 | hot loop内の環境変数検索を外へ移動 | A3 |
| 80 | 診断ログの追加計算・I/Oを分離 | E3 |
| 81 | stable_dtの作業配列を再利用・並列化 | B2 |
| 82 | 安定時間刻みと残差計算の物理量を共有 | A2 |
| 83 | SSP-RK2の中間配列・コピーを削減 | B2 |
| 84 | 壁面診断の計算時点を整理 | A3 |
| 85 | 独立格子・独立ケースを並列実行 | E2 |
| 86 | build・参照読込み・初期化を再利用 | E3 |

### 適用条件・正しさの制約

- 優先度1は固定計算・不要構築・反復内確保の削減を根拠とする。並列化を優先度2に置くのは、実装可能性ではなく、同期・帯域により実時間短縮が保証できないため。優先度3は後回しの候補であり、測定で再分類してよい。変更理由と測定結果は本書に記録する。
- Newton固有候補は既定LU-SGSを直接速くしない。特に46・47はNewtonのline前処理使用時に限る。既定の変更・診断手法の本番採用は、この棚卸しでは行わない。
- 7は現在のBlasiusでは同一セルの粘性周期ペアを既にskipするため寄与が小さい。一方、非粘性周期処理や勾配まで無条件に省略してよいという意味ではない。
- 37・38・45は先行セル依存を保存する。定常ソルバのlineモードにもline間依存があり、Newtonの独立line前処理とは異なる。Modified Gram–Schmidtの基底方向も単純並列化しない。
- S4方式にならい、面流束を一度計算してからセルごとに旧順序で集計する。atomic加算による順序不定化を避け、壁面診断の出力順・境界総和の順序も管理する。
- cacheは固定格子・同一基底状態等の有効期間を明示する。状態更新後の物理量やNewton stepを跨いだ状態依存係数を誤再利用しない。任意のsource callbackはthread安全性を確認してから並列化する。
- 1と2、14と15、46と47などの効果は重複する。86項目の効果を単純加算・乗算しない。74のような計測前提の確認は、優先度2でも最初に必要となる。
- 演算順序維持型は原則bitwise一致を目指す。丸め変更型（係数化、SIMD reduction、FMA等）は別に評価し、A-04aの丸め床、残差履歴、壁面量、保存会計への影響を確認する。固定ブロックreductionでも旧直列とのbitwise一致は自明ではない。
- 異常値・正値性検査、abort時に元状態を保持する契約、真の線形残差診断、物理時間の壁熱・仕事積分を削って高速化しない。54は同一作用素・同一方向・差分条件等の一致を確認できる場合だけ再利用する。
- `-ffast-math`でNaN / Inf検査等を壊す一括最適化は行わない。2D専用化でも保存変数や必須方程式を勝手に省略しない。
- 必要step数削減、GMRES restart / 許容誤差 / 再直交化回数の変更は、同条件の1 step高速化から分離する。高速化のためにcriteriaや既存テスト・判定を緩めない。
- S1〜S4保護を維持する。9・10等で共有APIに触れる案は保護制約との整合を先に確認する。並列翻訳単位の分離などS4の直列性能保護の知見も参照する。
- 独立ケース並列実行は計算ジョブの候補であり、Ralph / Qwenの1 worker制約を変更する意味ではない。実装・実測は所定の専用作業コピー・OS隔離経路で行い、GPPS不可視、datasets読取専用、Strata維持、push禁止を守る。GPU / MPI移植やホスト全体の設定変更は今回の対象外。

### 後続の計測・記録方法

1. 格子 `64×48 / 128×64 / 256×96`、ソルバ、初期状態、step数、flux / 再構成、CFL、前処理、停止条件を固定した基準実行を用意する。実際のcompile command、binary / commit、CPU許可範囲・配置、thread数、NUMA配置、ホスト負荷も保存する。
2. 物理量変換、勾配、非粘性流束、粘性・境界流束、集計、係数構築、sweep、更新・正値性判定、残差ノルムの時間内訳を測る。Newtonでは前処理構築 / 適用、Jv、直交化、line searchを分ける。確保・コピー・cache miss・帯域・同期の調査は必要に応じ追加する。
3. thread数 `1 / 2 / 4 / 8 / 許可された物理コア上限`を基本に、NUMA・SMTを別条件として比較する。基準と変更後を交互に複数回実行し、中央値とばらつきを記録する。計測用instrumentationの負荷と、instrumentationなしの総時間を区別する。
4. Newtonの1 stepはGMRES反復数やFD再試行数で仕事量が変わるため、秒/stepだけでなく残差評価数、Jv数、GMRES反復数、line search回数も保存する。固定状態でのkernel比較と、同条件のsolver全体比較を分ける。
5. 総実時間には初期化・初期残差・warm start・最終診断を含め、solver内部の計時範囲と別記する。現行Newtonの内部timerは初期残差より後で開始し、warm startは別処理である。計時範囲を外して速く見せない。
6. 小さな変更単位で性能と正しさを検証する。既存・独立テスト、残差・壁面量・保存会計・必要なMMS等を確認し、未実行・skip・未収束をPASSにしない。高速化試験だけで正式S5合格やStage closeを宣言しない。
7. 技術的理由、再現コマンド、測定表、採用 / 不採用理由は本書へ記録し、機械判定用JSON・ログは `results/S5/` の規則に従って保存する。性能診断は正式acceptanceの証跡と区別し、既存結果を上書きしない。datasets / resultsをGit登録しない。
8. `STATUS.md`は現状・最新ベースライン・未達課題の短い要約に留め、86候補や途中日記を転記しない。criteriaの初期設定 / 途中変更・緩和 / Stage closeと次Stage移行は人間判断とし、それ以外の実装手段に新しい人間承認gateは設けない。

## 2026-11-17: Blasius 計測格子の表示

単一格子の診断出力で、参照比較と C-06d/e が実際の格子によらず `256x96` と表示されていた。
これらの値は計測された最細格子に対応するため、その `nx` と `ny` から表示を作る。
R-07 の mass/momentum/energy は選択格子全体の成分別最大値であり、各最大値が別の
格子から来る場合がある。単一格子ではその格子名、複数格子では `all_grids` と表示する。
基準の格子系列・閾値・受入判定は変更していない。

独立テストは128x64単独と全3格子の各1ステップで出力を読み、ラベル・成分別最大値・
実測格子系列を確認する。修正前の出力は誤ラベルで FAIL、修正後は PASS。旧結果は
変更せず、GPPS非共有・ネットワーク遮断の隔離ビルドで
`ctest --test-dir /build -L '^s5$' --output-on-failure` は 10/10 PASS。
このテストは収束・正式受入の証明ではない。R-07個別判定の格子網羅性確認は別途未解決。

## 2026-11-17: R-07 の格子別保存会計

従来のR-07判定は集約値3項目のみを確認し、1格子の値や格子別値を欠いた結果でも
個別IDがPASSになり得た。承認済みC-06格子系列の3格子が重複なく含まれること、
各格子のmass/momentum/energyが有限かつ非負であることを確認し、各成分の最大値を
格子別実測から再計算する。報告済み集約値との一致も検査し、再計算値に従来の
`1e-10` 閾値を適用する。収束フラグの判定は従来どおりC-06bの責務とし、criteriaは変更しない。

独立回帰は単独・欠落・重複格子、非有限値、巨大な不正整数、集約値の過小報告、
格子別の閾値超過、および正常な3格子を検査する。変更前は欠陥ケースで偽PASSを再現し、
変更後 `python3 programs/tests/s5/test_r07_acceptance.py` は隔離環境で7/7 PASS。
候補統合のS5 CTestは11/11 PASS。これは正式なS5合格を意味しない。
P-01の固定必須テスト名一覧へ後発テストを追加する保守性は別件として未解決。

## 2026-11-16: S5 実装と診断の記録

## S5 作業: P-01 のテスト実行漏れ検出（2026-11-16）

- 既存 gate は `ctest -L s5` が0件でも終了コード0なら P-01 を PASS とする欠陥があった。空登録・必須テスト欠落で再現。
- P-01 で必須7件の登録、登録済み S5 全件の起動、listing の終了コード、skip を確認。`measure5` との両ラベルは許容し、`measure5` のみのテストは FAIL。数値基準は変更していない。
- 新規 `programs/tests/s5/test_p01_gate.py` の6ケースを GPPS 非共有・ネットワーク遮断の bwrap 内で実行し 6/6 PASS。修正前の4ケースの失敗も同じ隔離下で確認。コマンド: `python3 programs/tests/s5/test_p01_gate.py`（隔離内で対象ディレクトリと CTest を読取専用共有）。
- 別途隔離コピーのビルドで `ctest --test-dir /build -R '^s5_(kernel|mesh|operator)_tests$' --output-on-failure` は 3/3 PASS、`ctest --test-dir /build -R '^s5_mms_cli$' --output-on-failure` は 1/1 PASS。MMS記録の A-04 は引き続き FAIL。S5全体の受入判定は未再実行。



## S5 作業: Newton 線形残差診断（2026-11-16）

- 既存の Newton 線形残差表示は、GMRES の行列に含む PTC 対角項を省いていた。行スケール済み PTC 作用素を matvec と診断で共有し、診断対象を一致させた。反復の停止条件・数値基準は変更しない。
- 独立の密行列テストは旧式で RED（相対残差 0.14598268）、修正後 GREEN。非一様な行重み・対角と PTC=0 を検証。
- GPPS 非共有・ネットワーク遮断の一時ビルドで `ctest --test-dir /build -L s5 --output-on-failure` は 8/8 PASS。更新後ライブラリで再リンクした既存 kernel/mesh/operator テストは別途 3/3 PASS。初回 build は CMake 再構成前のため対象未登録で失敗、再構成後に成功。既存 narrowing 警告2件あり。
- これは線形残差表示の修正であり、Newton の収束改善・S5 PASS を意味しない。Blasius smoke は40 step。共有 results と S5 全体の正式判定は更新していない。


## S5 作業: Blasius の壁面せん断（2026-11-16）

- C-06 の摩擦係数は壁面の粘性せん断を要求するが、従来は法線成分を含む全粘性 traction の大きさを使用していた。既存 `tau_n` の意味は保持し、接線 traction `tau_t` を追加して Blasius の Cf と摩擦速度に使用。物理 flux・criteria・閾値は変更していない。
- 射影、解析的な混合応力を持つ壁面、Cf 補間の独立テストを追加。不正な壁面番号・座標不足を明示的に拒否。旧式で RED、修正後 GREEN を確認。
- GPPS 非共有・ネットワーク遮断の一時ビルドで `ctest --test-dir /build -L s5 --output-on-failure` 8/8 PASS。実Blasiusの収束・参照比較は未再計測、共有 results の旧記録は更新していない。
- 追加調査: 実格子の流入端は `-0.25490196 L`、criteria記載の `-0.25 L` と約1.49 mm 異なる。固定Nx・等間隔・前縁を格子線に置く整数条件の両立可否と、この差の影響は未解決。


## S5 追加調査: A-04a と Newton 収束（2026-11-16）

- A-04a の二次 Couette 温度場を、現行の壁温＋3セル平均からの三次再構成に入力すると、厳密算術では全格子で壁熱流束誤差がゼロとなり、単調減少の次数は定義できない。binary64 の独立診断で既存誤差列を約 3e-17 以内で再現し、温度復元だけでなく再構成係数・平均値演算にも丸め誤差を確認。`float_floor_kappa_dT_over_h` は独立な床予測ではなく実測最大誤差のコピー。A-04a は承認済み現行基準では引き続き FAIL。
- criteria §5.1.2 の定義では現行の壁温＋セル平均の多項式再構成は G2 に相当し、従来記録の G3（LS 面法線勾配＋Dirichlet）表記と不一致。過去の手法選択記録との整合は未解決。
- Newton の隔離診断: 64x48、warm=200、PTCFIX=200、GMRES restart/max=120/120、tol=1e-3。5 step の preconditioner 0〜6 比較では、既定1が残差比0.500520、0が0.686240、6が0.643037。これは短時間診断で PASS を意味しない。
- 同条件40 step では preconditioner 1 が step8 の残差比0.292856後に停滞、0 は0.350508まで単調減少。0 の延長は step150=0.0971225、step198=0.0904795で線形残差0.836・alpha=0.000244と停滞したため SIGINT（exit 130、200 step未完了）。ログ出力間隔から約112秒。非正値・非有限・abort の記録なし。既定の変更や S5 PASS の主張なし。
- 診断は bwrap `--unshare-all` でGPPS・ネットワーク不可視、出力は `/tmp/rans-s5-comparison/out/`。例: `S5_BLAS_GRID=0 S5_BLAS_MAXSTEPS=200 S5_BLAS_NEWTON=1 S5_BLAS_WARM=200 S5_NEWTON_PTCFIX=200 S5_NEWTON_GMRES=120 S5_NEWTON_GMRES_MAX=120 S5_NEWTON_GMRES_TOL=1e-3 S5_NEWTON_PRECOND=0 s5_navier_cli blasius --out /out/newton.json --dataset /out/empty-dataset`。共有 results は変更していない。


## S5 作業: Newton 前処理の尺度整合（2026-11-16）

- GMRES は行・列スケールされた系を解くが、LU-SGS 系（mode 2–4）と壁法線 line（mode 5）の右前処理にはその逆変換が欠けていた。生空間の近似逆の前後に行・列スケールの逆変換を適用。mode 0/1/6 の既存動作と既定値は保持し、criteria は無変更。
- 独立した既知行列によるdispatch・変換テストを追加。旧raw mapは期待と誤差0.903396で RED、修正後は GREEN。NaN/Inf 拒否とmode 0/1/6の旧式一致も確認。
- 64x48、warm=200、PTC=200、GMRES=120/120、tol=1e-3の mode 2 診断は修正後200 stepで残差比0.00398021、線形残差0.00165、全step alpha=1、非abort・非有限なし、約67.8秒。step capで未収束（基準1e-8）。mode 5 は短時間比較で改善せず。正式結果や既定値は更新していない。
- GPPS 非共有・ネットワーク遮断の一時ビルドで `ctest --test-dir /build -L s5 --output-on-failure` は 9/9 PASS（Blasius は40-step smoke）。既存narrowing警告2件あり。

## 2026-11-17: 20 物理コアの Blasius Newton 診断

- 統合候補の Release ビルド、64×48、`S3_THREADS=20`、物理コア 0–19、`OMP_PROC_BIND=true`, `OMP_PLACES=cores`。GPPS・ネットワーク非共有の bwrap、NASA 参照のみ read-only。
- `S5_BLAS_GRID=0 S5_BLAS_MAXSTEPS=1000 S5_BLAS_NEWTON=1 S5_BLAS_WARM=200 S5_NEWTON_PTCFIX=200 S5_NEWTON_GMRES=120 S5_NEWTON_GMRES_MAX=120 S5_NEWTON_GMRES_TOL=1e-3 S5_NEWTON_PRECOND=2`。
- elapsed 438.34 s（solver 出力 437.55 s）、Newton 1000 step、残差比 `7.685019e-7`、`converged=false`、abort なし。JSON とログは一時領域 `/tmp/s5-thread-eval/bench/`、正式 results は更新なし。
- 以前の1スレッドの200 step記録（67.8 s）とは反復数が異なるため、1000 stepの厳密な高速化率は未測定。S5固有の粘性・熱伝導・Newton は S3 並列化の対象外。
