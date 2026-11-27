# STATUS（最新状態サマリ）

> 過去の詳細ログ（2026-11-06〜11-16）は [docs/status_archive_20261116.md](docs/status_archive_20261116.md) に退避済み。

## 段階承認状況（正本）

| Stage | Status | 承認日 | 備考 |
|---|---|---|---|
| S1 | approved | 2026-11-08 | PASS |
| S2 | approved | 2026-11-09 | PASS |
| S3 | approved | 2026-11-11 | PASS（`c20759f`、Roe + Upwind4） |
| S4 | approved | 2026-11-16 | ACCEPTANCE PASS（23/23、`V5_nonlinear` / `upwind_bound=OFF`） |
| S5 | in_progress | — | **全必須基準 PASS（`s5_pass_claimable: True`, 0 failed）・`s5-dev` 高速化統合完了・S5.5 前処理強化完了（採用不成立＝既定維持）・人間の Stage close 承認待ち** |

### 承認・許可系統の運用ルール（2026-11-17 改訂）
- **人間の承認対象（3点のみ）**:
  1. 各Stageのcriteria初期設定
  2. criteria自体の途中変更・緩和
  3. Stageの最終完了（close）および次Stageへの移行宣言
- **AIの自律裁量**: criteriaを満たすための実装手段（計算手法の変更、高次化、当初計画外の機能追加、ソルバ/リミッタの切り替え等）は、**人間の事前承認なしで自律実行**する（理由・実測結果の丁寧な説明・記録は必須）。
- 前段階の SHA 固定および前段階の未達状態による後続段階の自動停止は廃止済み。
- 提案書 Markdown のバイト単位 SHA 凍結チェックおよび実装オプション固定は廃止済み。

---

## S4 の確定状態
- **ACCEPTANCE PASS**（23/23 必須 ID・`failed_required_ids = []`）。構成は `MUSCL2` + `VK-eps`（K=1.0）+ `upwind_bound = OFF`（本番既定も OFF 承認済み）。A-02 参照は非線形等エントロピー単純波 `V5_nonlinear`（`p_obs_min = 1.9682 >= 1.9`）。

---

## S5 の現在状態（`in_progress` — 全必須項目 PASS、`s5-dev` 高速化統合済み、承認待ち）

### 実装・既定ソルバ
- **既定 Blasius 検証構成**: `SlauFlux` + `Upwind4`（一様 $x$ 格子）+ `OutflowPressure` + `Riemann` + `Newton–Krylov GMRES + Line-SGS` + 格子連続法（`grid_seq=true`）+ `bc_max <= 5e-11` ポーリッシュ。（流束既定は 2026-11-20 人間決定で L2Roe から変更・従来既定は `--flux l2roe` で選択可）
- **並列既定**: `max_threads()` 既定は `min(アフィニティ内物理コア数, 6)`（2026-11-20 変更・過剰並列対策。`RANS_THREADS`/`OMP_NUM_THREADS` の明示指定が優先。集約はスレッド数非依存で数値不変）。
- **GMRES 既定 restart 120**（2026-11-21 スキャン採用・`GmresConfig`。事前宣言基準「3 格子合計収束 wall が 360 比 +15% 以内の最小 restart」の充足は 360/240/160/120 で最小 120。80 は 64×48 が 300 steps 内未収束）。新既定の本番受入は **①〜④ 全格子 PASS**（3 格子合計 wall 1679.5 s = 360 基準比 −22.6%・④ ×0.53/×0.77/×0.83 へ裕度拡大・e_max_cf は 360 受入とビット一致＝収束解不変）。② bc_max は低 restart で単調悪化するため polish を「bc 再評価つき最大 3 回×60 steps・tol 係数 0.1」へ強化して達成（基準 5e-11・発動条件 >5e-11 は不変・②達成済み実行には無作用）。効果: GMRES 基底 =(m+1)×5cell×8B が 14.4→4.8 kB/cell・600 万 cells 換算 ~118 GB（破綻）→ ~64 GB。実測表は `docs/s5_implementation.md` の 2026-11-21 restart スキャン節。
- **S5.5 前処理強化（2026-11-21 完了・判定「不成立＝現既定維持」）**: 既存ノブ（omega/diag_mult/low_mach）に matvec/step の伸びなし、nsweeps 2/3 は apply 占比 17→53 % のみ、RedBlackGS は実時間 −11 %だが列結合で品質が劣る。採用候補 rb+lm0+nsweeps2+restart80 のフル受入で C1/C3 不成立（64×48 が 300 steps 内未収束・matvec 予算枯れ）。既定は restart 120・SymmetricLineGS・low_mach on・nsweeps 1。突破口はヤコビアン忠実度（解析的 J·v）。表・機序は `docs/s5_5_preconditioning.md`、機械判定 `programs/tools/judge_s55.py`。
- **数値流束部品棚**: 本番既定は `SlauFlux`（2026-11-20 人間決定・採用テスト ①〜④ 全格子合格。cf 2.27/1.10/0.71 %・bc_max ≤ 2.38e-11・ratio ≤ 9.70e-9）。選択可能部品は `roe` / `l2roe`（従来の既定）/ `rusanov` / `ausm`（AUSM⁺ᵘᵖ・M=0.100 の本番構成で全格子 Newton 中止のため**不採用**）/ `shus`（③ が 128×64・256×96 で未達のため**不採用**）。SLAU の Δp 散逸係数は 2026-11-21 人間承認で開発者系 χ/2aF（½ 内側）へ切替済み（`cbf189d`）。裕度小: SHUS/SLAU の 64×48 ratio は上限 1e-8 の 92 %/97 %。係数論拠・実測表は `docs/s5_implementation.md` の 2026-11-20/21 節。
- **不成立・非採用とした代替案**:
  - `Roe` + `NoLimiter`（`64x48`）: `ratio=4.07e-5` で停滞・`cf_max=0.053`（低マッハ数散逸過大）。
  - `L2Roe` + `MUSCL(κ=1/3)` + `Venkatakrishnan` / `VanAlbada`（`kRt=1.0, fmin` 含む）: `64x48`（`cf_max=0.0369`）は収束しても `128x64` で line-search 停滞・abort（非滑らか制限関数と Newton 法の不整合）。
  - `L2Roe` + `MUSCL(κ=1/3)` + `NoLimiter`（一様格子、`mcut=0` / `0.3`）: 前縁特異点由来の $2\Delta x$ 振動が `x/L=0.1` に残り `p_obs_cf = -0.45`（`d1_cf < d2_cf`）。
  - `L2Roe` + `MUSCL` + `x_cluster=2.0`（`mcut=0` / `0.3`）: `p_obs_cf = 1.252` / `0.996`（`1.5` 未達）。

### 計算高速化統合（`s5-dev`・2026-11-19 完了）
- GMRES 並列・Line-SGS 列並列は既定 ON（`RANS_GMRES_PARALLEL=0` / `RANS_LINE_PARALLEL=0` で無効化）。
  Newton 128×96 で 1.369×、flux/recon/viscous の 2-pass 化でさらに 1.130×、GMRES ゼロ埋め削除で 1.013×。
- `perf_bench`（RANS_THREADS=1 vs 6）で residual 256×96 が 1.39〜2.01×、lusgs 128×64 が 1.70×。
  checksum/L2 は完全一致。Task 単位の採用・却下内訳は `docs/s5_implementation.md`。

### 検証状況（統合後・最新確定値）
- **CTest**: `uvx --from cmake ctest --test-dir build --output-on-failure` — **8/8 PASS**（Gate 4 + verification 3 + `perf_bench_smoke`）。※S5 承認時点の実測。S6 で Gate を増やし、直近実測は **17/17**（下記「平均流の定常収束」）。
- **Blasius 3格子系列（`results/S5/blasius.json`）**:
  - `64x48`: `steps=110`, `ratio=7.866e-9`, `bc_max=2.347e-11`, `e_max_u=0.004771`, `e_max_cf=0.021305`, `wall=381.9s`（統合前 `393.6s`）
  - `128x64`: `steps=72`, `ratio=1.055e-10`, `bc_max=2.134e-11`, `e_max_u=0.002808`, `e_max_cf=0.010846`, `wall=951.6s`（統合前 `879.2s`）
  - `256x96`: `steps=101`, `ratio=2.263e-10`, `bc_max=1.834e-11`, `e_max_u=0.003032`, `e_max_cf=0.006613`, `wall=3374.8s`（統合前 `3769.5s`）
  - 格子収束次数: **`p_obs_u = 1.9641 >= 1.5`**, **`p_obs_cf = 1.8450 >= 1.5`**（`S5-C-06`・`S5-R-07` ともに **PASS**）。
- **S5 受入判定（`results/S5/acceptance.json`）**: `python3 programs/tests/s5/acceptance.py --root .` — **`all_required_pass: True`**, **`s5_pass_claimable: True`**, **`failures: none`**（exit 0）。
- **残課題**: S5 自体の技術的未達項目なし。S5.5 前処理強化は完了（採用基準 C1/C3 不成立→既定維持・機序記録済み）。人間の判断待ち: (i) Stage 5 close 承認、(ii) restart 80 挑戦へ次段（P4 ヤコビアン忠実度・解析的 J·v）へ進むかの可否。

---

## S6 の現在状態（`in_progress` — 5 章は 2026-11-24 close、未達は新章 5b へ移設、criteria は部分承認済、次は 5b と 6 章）

### 分割（2026-11-21）
- S6 = **2D 乱流閉包（SA 1 式 + k-ω SST 1994 版・TMR 命名 SSTm）と 2D 検証**。3D TMR bump3d との数値比較・3D 前処理と高速化は **S6b** へ分離し、`nasa_tmr_bump3d.toml` は S6b が持つ（`docs/roadmap.md` の S6 / S6b）。

### 完了済み（`openspec/changes/s6-turbulence-2d/tasks.md` 1・2 章）
- 出典登録: knowledge 036（TM-103975）/ 041（Menter 1994）/ 042（SST-2003 差分）と `datasets/knowledge/tmr_equations/`（tex）・`tmr_pages/`（HTML+画像）。
- ベンチマーク収得: `datasets/benchmarks/nasa_tmr/{bump2d,flatplate2d,backstep2d,coflowingjet2d}` 原本 555 f（245.5 / 48.2 / 97.1 / 87.0 MB）。各 ID に README・acquisition.json・CHECKSUMS.sha256、SHA-256 照合全件 OK。
- criteria `turbulence_2d.toml` を起案し、**2026-11-21 に部分承認を取得**（`approved_by = "inui (human chat 2026-11-21)"`、`approved_utc = 2026-11-21T10:01:06Z`、`content_sha256 = 8b06cc9d0a645500…00362719`）。書いた数値は TMR 収束 DAT から実測した量のみ（導出: `programs/tools/processing/s6_criteria_derivation.py` → `results/S6/criteria_derivation_2d.json`）。`criteria_lint` の判定は **pass（承認メタデータ＋本文ハッシュ一致）**。承認値は 平板 0.005/0.006 と y+ 上限 SST 0.2 / SA 1.0、bump2d SA .005/.008/.010/.010、SST .007/.005/.006/.006、後方段差 実測差 0.40（報告用）。合成則は RSS、平板 SST 参照は SSTm(1994) で確定。
- 技術記録: `docs/s6_implementation.md`（方針と不採用案の理由、出典対応表、閾値導出の実測表、承認記録と残る未決事項）。
- **壁距離(A1) 実装・Gate 通過（2.1〜2.4）**: `programs/{include/rans/mesh,src/mesh}/wall_distance.*` に `WallDistance`／`WallDistanceField`（最近傍壁面の内法線 + 周囲壁面中心の偶数次曲面 fit、k-d ツリー k=4 最近傍、未定義は sentinel `-1.0`）。Gate `s6_wall_distance_gate` は **ALL PASS**（ctest **9/9**）で、平板 1 壁・上下 2 壁・直角 corner・幾何級数伸縮格子・候補数 1 は**相対誤差 0.000e+00（機械精度）**、円筒壁（手組み O グリッド）は整列格子で 2.0e-16、シアー格子で order **2.861/2.244/2.063**。計画の「非構造は壁面交点探索＋節点内挿」は `Mesh` が節点座標を持たないため不採用し、構造・非構造で 1 経路へ変更（理由は記録済）。詳細は `docs/s6_implementation.md`「壁距離(A1)の実装と Gate 実測」。

### 壁距離・メッシュ経路の確定（2026-11-21〜22・第 2〜4 回承認で closure）
- 壁距離の合否判定は 4 キーすべて実施済みで、いずれも実測は閾値の内側:
  曲壁 `max_err_vs_mesh_wall_over_cell_width = 0.25`（実測 worst 1.080e-01・第 2 回）、
  構造格子 `max_rel_err_analytic_structured = 1.0e-12`（実測 worst 0.000e+00・第 3 回）、
  `mindist.dat` 3 キー（壁接 `max |d/(Δ/2)−1| = 3.808e-14`、非接 p95 2.914e-10・max ≤1e-6・第 4 回・verdict=pass）。
- 第 3 回承認の mindist 判定式（壁直上 mix で p95 ≤1e-6）は**参照側の定義で無効**と実測判明
  （`mindist.dat` は壁面節点に 0 でなく床値 Δ。壁接セルの ratio は 0.5）。基準は緩めず判定式を作り直した。
- メッシュは A 案（PLOT3D `.p2dfmt(.gz)` + `.nmf` → 厚み 1 の `.rmesh`）で通った。
  融合は `.nmf` の one-to-one 宣言のみで行う（座標一致だけでは作れない）。実測 3 例
  （jet 5120・bump 225280・backstep 19968 セル）は全セル正体積・内部面 1 対 1・パッチ被覆完了。
- 旧壁距離の接平面無限外挿バグ（ノズル板延長線上で d=0.0033 に潰れていた）は
  前面のみ `d = max(h−q, L−R_f)` で拘束して修正。`flatplate2d` には格子が添付されていない
  （criteria の「flatplate=quad 545x385」は未充足・平板検証は自作格子）。
- 詳細（承認ハッシュ・実測表・ギャップ調査）は [docs/status_archive_20261125.md](docs/status_archive_20261125.md) へ退避。

### 可視化基盤の完了（Task 9、2026-11-22）
- `validation_runner.py --cases programs/tools/cases/s6_visualization.toml --results-dir results/S6` を実走（run dir `results/S6/20261122T181920Z`）。`figures_flatplate_laminar`（28 枚）と `figures_jet2d_mesh`（11 枚）は **pass**。
- 発散検出の実測: `--nx 48 --ny 24 --steps 200 --field-out results/S6/diverge_check/field` → exit 0 で **final_res 21963.188 > init_res 1076.598**（下図 28 枚）。
- 未実施のまま残る限界: 実格子 flow driver 不在で bump2d 級の図は未生成。`--cfl` は local time LU-SGS 経路で実効ゼロ（1e4〜1e8 でビット一致）。criteria 空欄キーは不変（「未達・次の判断」参照）。

### 3 章 乱流輸送系骨格の完了（2026-11-23・tasks 3.1〜3.5）
- **3 章完了・次は 4 章**。新規 6 部品（`TurbField`／スカラー LS 勾配／`ScalarTransport`／`ScalarLineSgs`／`turb_bc`／`CoupledSolver`）を追加し、平均流 5×5 と既定の層流パスは変更していない。統合 Gate `s6_turb_transport_gate` は **20 ケース ALL PASS**、`ctest` は **12/12**、`test_python.sh` は既知 3 件のみ fail。本タスクではコード・テストを変更していない。
- 主要裁定（スカラー主レイアウト／2 点面差分拡散／`dt_c` の ρ なし／収束分母は初回残差 `L_1`／σ=2/3 ハードコード）と LU-SGS 発散の真因・実測（2.2e97 → 0.0266、再現ケース `convective_uniform_flow_bounded`）は `docs/s6_implementation.md`「3 章 乱流輸送系骨格」に記録。
- **Blasius 回帰は一致（比較基準の訂正付き）**: 初回は s5-dev の旧 `Roe` / `max_steps=150` 実行（2026-11-18）を誤って基準にしたが、回帰基準を `STATUS.md` の S5 確定値（L2Roe・steps 300・2026-11-19 統合後）へ切り替えた。全誤差量（`e_max_u` / `e_max_cf`）と格子収束次数（`p_obs_u=1.9641` / `p_obs_cf=1.8450`）は確定値と一致し、64x48 の反復経路量も一致 → **回帰 PASS**。128x64 / 256x96 の反復経路量（steps・ratio・bc_max）の差は実行ゆらぎか 2026-11-19 測定時との条件差か未特定（決定性チェックは実行コストに見合わず中止）。平均流離散化無変更は `git log 8de67c2..HEAD` で裏取り済み。詳細は `docs/s6_implementation.md`。
- 既知の留保:
  - `ScalarLineSgs::solve` の `sweeps>=2` は数学的に no-op。5 章 MMS 前にトリアージする（`sweeps<1` は 2026-11-24 の final review 指摘で `SolverError` へ変更済み）。
  - `coupled_solver.cpp:55` の `ScalarTransportSpec` ハードコード（5 章 MMS で cfl/sweeps を外から変える口が必要）。
  - Ω の二重経路: `viscous_term.cpp:78` が `compute_eddy_viscosity` へ grad_u/grad_v を渡すが `SaModel` は未使用（Ω 実効は `scalar_transport.cpp` の `ctx.omega`）。`grad_v` 追加は計画が認めた唯一の既存閉包変更として残しており、将来撤回を検討してよい。

### 4 章 乱流 SA 閉包と源項の完了（2026-11-24・tasks 4.1〜4.5）
- **4 章完了・次は 5 章**。SaModel（temp1.tex Eq.(1) の破壊括弧を f_t2 込みで採用、破壊は陰項 −Λν̂_new が全権）／陰線形化／D4 クリップ 1 種／乱流 BC（壁 0・入口 ν̂/ν=3・遠方保存）を実装。`s6_sa_gate` **15/15 ALL PASS**、`ctest` **13/13**、`test_python.sh` は既知 3 件のみ fail。平均流 5×5 離散・既定の層流パスは不変（実機 stdout は `diff` 完全一致）。
- **driver 配線**: `flat_plate_main --turb sa` で WallDistance → TurbField（ν̂=3ν∞）→ SaModel → ScalarTransport → CoupledSolver。層流では WallDistance の遅延計算を維持し、`--field-out` 書式も不変（ν̂ 列なし）。実機スモーク（48×24・100 steps）は exit 0、外側 20 反復（上限到達）、輸送残差 1.356904e-03、converged=false、平均流 final_res 1244.6983、全計算列有限（`k` / `omega` は SST 未実装の既存 NaN）。ログは `results/S6/flat_plate_sa_smoke.log`（Git 登録外）。
- 診断アクセサ `residual_cells` / `net_boundary_flux_sum` を追加し、保存則収支 `ΣR = 境界正味流束 + ΣV(Λφ−s)` を Gate が機械精度（誤差 0）で検査。`residual_l2` の数式・既存挙動は不変。負 ν̂ 許容形（SA-neg）は f_v1 の符号・陰係数・D4 の観点から不採用（理由は `docs/s6_implementation.md` 4.8 節）。

### 5 章 空間次数と乱流検証（2026-11-24 **close 済み**・段階 1 と層流極限を完了範囲とする）
- **段階 1（速度場固定 SA 輸送 MMS）完了**: 32/64/128 格子・Newton–GMRES で残差 10 桁以上低下・クリップ 0。E_L2 = 9.2180841e-07 / 2.2920102e-07 / 5.7553736e-08、
  **`p_obs` L2 = 2.0007427 / L∞ = 2.0048131**（連続ペア L2 2.0079/1.9936、L∞ 2.0150/1.9947）。**`verdict = pass`**（第 5 回承認の `tol_p = 0.05` に対し偏差 0.00074/0.00481）。
- **層流極限**: Couette 5.56e-10（ny=16/24/32、ny≥48 は skip）、Poiseuille 1.28e-4（32/64/128 単調低減）、SA あり/なし差 ≤ 1e-13・クリップ 0。
  `--nu-ratio 1.0` で χ 峰 7.8/5.8・速度差 4.24e-2/3.92e-2 へ拡大し vacuous でないことを確認。
- **ZPG 平板**: y+ 0.293〜0.777（全実行 ≤1）、u_tau は壁面せん断から（1 次勾配比 0.999〜1.000）。
  **壁則は定性不一致（pass ではない）・対数領域なし**。連成は未収束（残差比 0.60〜0.97）で、CFL 8→32・輸送 20→200・外側 1/2/20・steps 20000（17.9 分）の掃引も未収束。
- **5 章 close（2026-11-24 人間の承認）**: `tasks.md` の 5.2・5.4 はチェック済み。未達の 5.1（連成 MMS）・5.3（収束解の壁則）は**新章 5b（5b.1・5b.2）へ移設**した。
- p=0.90 系にとどまっていた経緯と主因特定、不成立手法、クリップの実測推移、`tol_p` の導出は [docs/status_archive_20261125.md](docs/status_archive_20261125.md) へ退避（技術的正本は `docs/s6_implementation.md` 5.15 節）。

### 外部照合への対応（2026-11-25・5b の方向を確定）
- 依頼文 `docs/s6_coupled_convergence_consult_20261124.md` へ外部からコード照合の回答があり、指示された順序（実測版の特定 → 峰 1 セルの粘性比照合 → 収束の遅さ → 項別収支）で調査した。回答は同文書 §8/§9、詳細は `docs/s6_implementation.md` 5.16〜5.18 節。
- **誤記の訂正**: 初版が ν̂ 不足の根拠にした「境界層内 μ_t/μ ≤ 1e-3」は、**次元付き Pa·s を比と誤読した 2 桁の誤記**（実測 0.32〜2.57）。壁則 CSV は μ_t（直前の平均流評価）と ν̂（最後の輸送更新後）を同じ行に出していたが、同時点で再評価すると恒等式が全 46080 セルで機械精度（1.3e-15）に付き、**閉包・定数・流束受け渡しは正しい**（計算は有効）。
- **§7（生残差を 3 時点）**: SA 更新が残差へ与える影響は最大 **+0.07 %**（序盤は 2 % 下げる）で、**「μ_t との結合が停滞の原因」は棄却**。平均流 run 内（200 step）の低下は 4.9 % のみで、停滞は平均流ソルバ側。
- **§6（凍結平均流の項別収支）**: 壁距離は d/y 偏差が全 46080 セル **0.0000** で棄却。**対流が他項より 4 桁小さい**（conv/V ~4e-5 に対し s_net ~1）ため ν̂ プロファイルは x 非依存で、流れ方向の発達が起きていない。入口近傍の壁第一セルでは Ω=9.97 s⁻¹ に対し **ν̂·f_v2/(κ²d²) = −8.446e+06** が勝って Ŝ<0 とし、生成が負（= ν̂ の破壊）。ν̂/(u_τ d) は y+=0.5 の 0.393 から y+=1002 で 0.0030 に減り、χ は y+>30 で入口値 3 に張り付く。
- **方向の結論（留保付き。下記「平均流の定常収束」参照）**: ν̂ が平衡値に育たない原因として**入口条件と S̃ の壁近傍挙動**を挙げたが、これは未収束の平均流に対する測定だった。block-coupled 化で解けないという判断は変わらない。
- 潜在的不整合を 1 件記録（対流のみ `mdot = ρ_f(u·n)A` の ρ 重みで拡散・源項は ρ なし。MMS は同じ規約を織り込むため検出できず、本ケースでは対流が 4 桁小さいため影響実測ゼロ）。`c_w1 = c_b1/κ² + (1+c_b2)/σ = 3.239` は原典どおりで正しい（c_b3 を使う疑いは誤り）。

### 平均流の定常収束（2026-11-25・5b の前提を解消）
- 層流平板の平均流が定常解に達しない原因は **LUSGS（前進・後退 1 スイープ）の収束速率**。
  格子・境界条件・流束を固定して時間進行部品だけ差し替えた分離実験で確定した
  （64×48・Roe・cfl 8・Re_L=787650: `lusgs` 2000 step は残差比 0.7679 で δ_99 が x に一定、
  `newton` 200 step は残差比 1.789e-5 で δ_99 が 7.136e-4→1.538e-3 と成長し Blasius に 3〜8 %、
  cf に 0.2〜5.7 % で一致）。既存 `blasius_verification` でも同じ傾向
  （newton 200 step で残差比 1.419e-6・cf 誤差 2.269 %、lusgs 2000 step で 0.4845・u 誤差 46.9 %）。
- LUSGS を 100000 step（96×480・cfl 32）まで延すと残差比 0.004826 まで下がり δ_99 が
  x と共に成長し始める → **構造的な固定点ではなく単なる収束不足**。
- 製品変更（AI 裁量・既定は従来経路のまま）: `flat_plate_main` に `--mean-solver lusgs|newton`
  と `--nk-warm`（既定 200）を追加（新設 `rans/time/integrator_factory.*`）。**Newton は一様初期
  状態から直接だと線探索が全 step を却下して凍結**するため LUSGS 予備進行が必須
  （24×16 で残差比 0.984 → 予備進行ありで 2.034e-4）。統合 Gate `s6_mean_solver_gate` を追加。
- **5.18 の結論（対流が他項より 4 桁小さい・流れ方向の発達が解に存在しない）は未収束の
  平均流に対する測定だった**ため留保を付し、収束解での測り直しを 5b の前提に含めた。
- 検査: `ctest` **17/17**、`test_python.sh` 130 passed / 既知 3 件のみ、既定経路は数値ビット一致
  （`--nx 48 --ny 24 --steps 100` の init/final_res が 2026-11-24 記録と完全一致）。詳細は
  `docs/s6_implementation.md` 5.19 節。

### 非構造格子対応 v1（2026-11-27・設計 §7.1〜§7.4 実装済み）
- 承認済み設計 `docs/superpowers/specs/2026-11-26-unstructured-mesh-support-design.md` の v1 を実装:
  `Mesh::structured` フラグ（ビルダが明示設定、Box/FlatPlate=true・UnstructuredMeshBuilder=false）、
  `Upwind4Reconstructor` の非構造 fail-fast（`SolverError(InvalidParameter)`・静黙フォールバックなし）、
  `recon_factory`（構造→upwind4 / 非構造→MUSCL VK1.0 κ=0 の自動既定。`flat_plate_main --recon` 既定を
  自動選択へ変更、明示指定は従来どおり）。統合 Gate `s6_unstructured_recon_gate` **11/11 ALL PASS**
  （`ctest` **17/17**、`results/S6/unstructured_recon.json`）。MUSCL は既存実装のまま直交・せん断・曲がり
  HEXA_8 で全成分有限・正圧力・均一流不動点（1e-12 以内）を確認。詳細は `docs/s6_implementation.md`
  「2026-11-27: 非構造格子対応 v1」。
- **v2（Line-SGS 線検出緩和・設計 §7.5）は未実装**: 壁法線方向の鎖ベース検出（col=0=最下流、
  y_slot=0=壁最寄り、検出失敗は Block-Jacobi フォールバック維持）は別承認・別計画で着手する。

### 未達・次の判断
- **criteria 空欄キー（承認待ち。AI は数値を埋めない）**: 後方段差の同一モデル参照との差 `reattach_vs_same_model_ref_abs_tol` と、不使用のまま残した mindist 旧キー 3 つ（`mindist_nearwall_p95_rel_err` / `mindist_nearwall_outlier_frac_max` / `mindist_outlier_band`）。承認されるまで該当比較は **skip**（pass にしない）。壁距離の合否判定は 4 キーすべて実施済み（曲壁 0.25＝第 2 回／構造格子 1.0e-12＝第 3 回／mindist 3 キー＝第 4 回。いずれも実測は閾値の内側）。乱流 MMS の `tol_p` は第 5 回承認で 0.05 が入り空欄から外れた。
- bump2d の $S_{ref}/C_{ref}$ 公式定義の突き合わせ（判定には使わず相対比較に限定）。
- **完了済みの経緯**: 2.6（2026-11-22）で `mindist.dat` との定義差 2 件（TMR は節点値・分節限定距離／当方はセル中心・面限定距離）を実測解消し、壁距離の遠方クランプ修正と Gate 化まで完了。3.1〜3.5・4.1〜4.5 と 5 章の段階 1 も完了（上記各章節）。
- **既存テストの既知失敗（本変更とは無関係・2026-11-21 実測）**: `programs/tests/verification/test_checksums_format.py` の 3 件は `datasets/CHECKSUMS.sha256`（トップレベル台帳）を要求するが、本ツリーの `datasets/` には ID 別台帳（`datasets/benchmarks/nasa_tmr/*/CHECKSUMS.sha256`）しか無く失敗する。テストの書き換えで緑にせず、台帳の再作成側で対応する（2026-11-24 再測も 130 passed / 3 failed）。
- 3 章・4 章・5 章（段階 1）は完了し、5 章は 2026-11-24 に close。**次は新章 5b**。連成の停滞は平均流ソルバ側と特定済みで、上記「平均流の定常収束」で `--mean-solver newton`（LUSGS 予備進行 200 step 付き）という着手可能な手段を得た。5b.1（連成 MMS）と 5b.2（収束解の壁則）はこれを平均流に使って進め、入口 ν̂ の扱い（S̃ の壁近挙動）は収束解を測ってから判断する。壁距離の合否判定は曲壁 0.25・構造格子 1.0e-12・mindist 3 キー（verdict=pass）を実施済み。

---

## 環境・運用制約
- S10 前で停止、GPPS は S1〜S9 工程から不可視、datasets 読取専用（`datasets/`・`results/` の Git 登録禁止、force push 禁止）、S1–S4 保護。開発途中でも検証済みコードの `git push` は許可（2026-11-19改訂）。
