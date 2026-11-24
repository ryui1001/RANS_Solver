# STATUS（最新状態サマリ）

> 過去の詳細ログ（2026-11-06〜11-16）は [docs/status_archive_20261116.md](docs/status_archive_20261116.md) に退避済み。

## 段階承認状況（正本）

| Stage | Status | 承認日 | 備考 |
|---|---|---|---|
| S1 | approved | 2026-11-08 | PASS |
| S2 | approved | 2026-11-09 | PASS |
| S3 | approved | 2026-11-11 | PASS（`c20759f`、Roe + Upwind4） |
| S4 | approved | 2026-11-16 | ACCEPTANCE PASS（23/23、`V5_nonlinear` / `upwind_bound=OFF`） |
| S5 | approved | 2026-11-19 | ACCEPTANCE PASS（`61031d8`, `s5_pass_claimable: True`, 0 failed・`s5-dev` 高速化統合済） |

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
- **判定**: **ACCEPTANCE PASS**（23/23 必須 ID 通過、`failed_required_ids = []`、`acceptance_ok = true`）。
- **構成**: `MUSCL2` + `VK-eps`（`K=1.0`）+ `upwind_bound = OFF`（本番既定も OFF 承認済み）。
- **A-02 参照**: S3 と分離した非線形等エントロピー単純波（`V5_nonlinear`、特性曲線 Newton 法）を使用（`p_obs_min = 1.9682 >= 1.9`）。

---

## S5 の現在状態（`in_progress` — 全必須項目 PASS、`s5-dev` 高速化統合済み、承認待ち）

### 実装・既定ソルバ
- **既定 Blasius 検証構成**: `L2Roe` + `Upwind4`（一様 $x$ 格子）+ `OutflowPressure` + `Riemann` + `Newton–Krylov GMRES + Line-SGS` + 格子連続法（`grid_seq=true`）+ `bc_max <= 5e-11` ポーリッシュ。
- **不成立・非採用とした代替案**:
  - `Roe` + `NoLimiter`（`64x48`）: `ratio=4.07e-5` で停滞・`cf_max=0.053`（低マッハ数散逸過大）。
  - `L2Roe` + `MUSCL(κ=1/3)` + `Venkatakrishnan` / `VanAlbada`（`kRt=1.0, fmin` 含む）: `64x48`（`cf_max=0.0369`）は収束しても `128x64` で line-search 停滞・abort（非滑らか制限関数と Newton 法の不整合）。
  - `L2Roe` + `MUSCL(κ=1/3)` + `NoLimiter`（一様格子、`mcut=0` / `0.3`）: 前縁特異点由来の $2\Delta x$ 振動が `x/L=0.1` に残り `p_obs_cf = -0.45`（`d1_cf < d2_cf`）。
  - `L2Roe` + `MUSCL` + `x_cluster=2.0`（`mcut=0` / `0.3`）: `p_obs_cf = 1.252` / `0.996`（`1.5` 未達）。

### 計算高速化統合（`s5-dev` マージ＋新規部品への横展開完了・2026-11-19）
- **`s5-dev` 統合内容**: Task 1〜9 完了（GMRES 並列・Line-SGS 列並列は main 統合後に既定 ON へ転換、下記 Batch 1 参照）、VK リミッタのセル別 CSR 並列化、LU-SGS スイープ CSR 化＋周期面判定 $O(P+B)$ 化、`parallel_for` 閾値 `4096→512`（採用 13 / 却下 3〔Task 10・Task 15・B3〕 / 中止 1〔Task 10〕）。
- **マージ後の高速化 (2026-11-19, bit-match コントラクト終了; 数値 PASS は Gate の相対許容誤差により保証)**: バッチ1では GMRES 並列リダクションと Line-SGS 列並列をデフォルトの ON に切り替え (`RANS_GMRES_PARALLEL=0` / `RANS_LINE_PARALLEL=0` で無効化; Newton 128×96 で **1.369×** を計測)。バッチ2では flux/recon/viscous の評価ごとの周期ペアループ5つを並列化 (Newton 128×96 プロダクションパス `l2roe+muscl_va` がさらに **1.130×**, 1208 → 1070 ms/step; lusgs 128×96 **1.179×**)。バッチ3では GMRES `vbuf_` 基底バッファのソルブごとのゼロ埋めを削除 (**1.013×**; 読み取りの前には常に current-call 書き込みが行われる)。
- **新規部品への同等高速化適用**:
  - `LowMachRoeFlux`: `compute_faces_impl<bool LowMach>` テンプレートにより `wL/wR` 再利用＋2-pass `parallel_for`＋例外退避＋固定順集約を適用（ループ内分岐ゼロ）。
  - `VanAlbadaLimiter`: `VenkatakrishnanLimiter` と `LimiterCsrCache`／`ensure_limiter_csr`／`gather_neighbour_minmax` を共有し、メッシュ毎 CSR 構築（非周期境界面除外）・固定チャンク `g_min/g_max` 並列還元・メンバ作業領域再利用（毎ステップ確保ゼロ）・ビット一致を達成。
- **並列・ビット一致実測（`perf_bench`、RANS_THREADS=1 vs 6）**:
  - `residual 256×96`: `upwind4+l2roe` `18.90 → 13.55 ms`（**1.39×**）、`muscl_va+l2roe` `31.14 → 15.53 ms`（**2.01×**）、`muscl+roe` `26.45 → 14.32 ms`（**1.85×**）— 全件 checksum/L2 完全一致。
  - `lusgs 128×64 (30 steps)`: `muscl_va+l2roe` `13.15 → 7.74 ms`（**1.70×**）— `residual_checksum`/`state_checksum` 17 桁完全一致。

### 検証状況（統合後・最新確定値）
- **CTest**: `uvx --from cmake ctest --test-dir build --output-on-failure` — **8/8 PASS**（Gate 4 + verification 3 + `perf_bench_smoke`）。※S5 承認時点の実測。S6 で `s6_wall_distance_gate` を追加し現在は **9/9**（下記 S6 節）。
- **Blasius 3格子系列（`results/S5/blasius.json`）**:
  - `64x48`: `steps=110`, `ratio=7.866e-9`, `bc_max=2.347e-11`, `e_max_u=0.004771`, `e_max_cf=0.021305`, `wall=381.9s`（統合前 `393.6s`）
  - `128x64`: `steps=72`, `ratio=1.055e-10`, `bc_max=2.134e-11`, `e_max_u=0.002808`, `e_max_cf=0.010846`, `wall=951.6s`（統合前 `879.2s`）
  - `256x96`: `steps=101`, `ratio=2.263e-10`, `bc_max=1.834e-11`, `e_max_u=0.003032`, `e_max_cf=0.006613`, `wall=3374.8s`（統合前 `3769.5s`）
  - 格子収束次数: **`p_obs_u = 1.9641 >= 1.5`**, **`p_obs_cf = 1.8450 >= 1.5`**（`S5-C-06`・`S5-R-07` ともに **PASS**）。
- **S5 受入判定（`results/S5/acceptance.json`）**: `python3 programs/tests/s5/acceptance.py --root .` — **`all_required_pass: True`**, **`s5_pass_claimable: True`**, **`failures: none`**（exit 0）。
- **残課題**: 技術的未達項目なし。人間の Stage 5 close 承認待ち。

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

### 第 2 回承認（2026-11-21 人間 chat）— 曲壁の壁距離は criteria 反映・Gate 合否化まで完了
- **曲壁（非構造／曲面）の壁距離判定 → 反映完了**: `turbulence_2d.toml` の `max_rel_err_analytic_unstructured` を **`max_err_vs_mesh_wall_over_cell_width = 0.25`** へ置き換え（参照を**格子自身の境界面（多面体）への厳密距離**へ変更、理想円筒面との差は報告専用）。Gate `s6_wall_distance_gate` が円筒 8 本すべてで合否を判定し、**実測 worst `|d−d_mesh_wall|/h = 1.080e-01 <= 0.25`（n_θ=32。fine 格子は 1.04e-03）**。JSON へ `polar_cases` を記録。`criteria_lint` pass（新 `content_sha256 = 4dd219f4419ea69d…`、第 1 回ハッシュは commit `921af65`）、`test_criteria_lint.py` 7 passed、`ctest` 9/9。詳細は `docs/s6_implementation.md`「曲壁の判定を criteria へ反映」。
- **Plot3d 格子の扱い**: TMR 2D 格子（`coflowingjet2d/Grids` の `.nmf`+`.p3dfmt/.p2dfmt`、bump2d/backstep2d も同系列）の読み込み・変換経路を **AI 裁量で実装してよい**と承認。`mindist.dat` との 1 対 1 比較はこの経路が通り次第 BLOCKED 解除。実装中も壁距離の実格子比較は skip のまま。
- **メッシュ経路のギャップを調査・記録**（`docs/mesh_io_gap_20261121.md`）: 現行 `cgns_reader.cpp` は Structured zone を拒否（`:176-178`）、体積セルは HEXA_8/TETRA_4 のみで QUAD_4/TRI_3 は境界要素扱い（`:281-289`）、GridConnectivity 未読で多ゾーンを単一 census へ融合（`:272-279`、s1-mesh-io 仕様違反）、BC 型は保持されず PointList/PointRange boco は面 0 枚で `validate()` 落ち。**実データ走査で bump2d の CGNS も `Unstructured` + QUAD_4 と確定** → 壁距離だけでなく **S6 の実格子検証そのものがメッシュ経路の決定に依存**する。候補は A: Python で厚み 1 押し出し HEXA_8 化（現行リーダと `nz=1` 運用をそのまま使う／推奨）、B: リーダに 2D 要素を体積扱いで追加、C: Structured + GridConnectivity を仕様どおり実装（S6b にも効く）。CGNS をライブラリで実際に開いての ZoneType 確認は未実施。

### メッシュ経路（A 案）— Python/C++ 両経路・mindist 定義差実測まで完了（2026-11-22・tasks 2.6）
- 追加（C++）: 共有ビルダ `unstructured_builder.*`（DD 補償幾何・面 census・patch 割当・validate 閉合・`face_radius`）、`.rmesh` リーダ `native_mesh_reader.*`（破損 8 種を全 `SolverError`）、ダンプ CLI `rmesh_field_dump`、Gate `s6_rmesh_gate`。**ctest 10/10**。`cgns_reader.cpp` は CGNS 解析専用に縮小（回帰は `s1_mesh_gate` が継続）。
- 実測（jet2d_3levdn）: 5120 セル全定義・`viscous_solid` 32 面/面積 20・重心 1 対 1 の最大ズレ 4.475e-08。`mindist.dat` との壁距離は**壁直上 n=288 で p95 比 1.0000000003**（ただしこれは壁接セルを混ぜた値で、後に壁接 32 セルが ratio 0.5 と判明。下記【第 3 回承認】を参照）。遠方 n=4832 は median 0.99224・min 0.1224（TMR の zone 別壁集合・分節限定距離との定義差として再現）。診断スクリプト `programs/tools/scripts/mindist_compare.py`。詳細は `docs/mesh_io_gap_20261121.md` ⑧ と `docs/s6_implementation.md` 2026-11-22 節。
- **付随修正（実測で判明）**: 旧壁距離は接平面の無限外挿で、ノズル板延長線上の遠方セルが d=0.0033（真の最近傍壁 149 先）に潰れていた（SA 破壊項 ∝ 1/d²・SST F1 が遠方で暴れる）。前面のみ `d = max(h−q, L−R_f)`（`FaceGeom::face_radius`）で拘束・背面は従来どおり除外（初版の背面 reach 適用＝板裏漏れバグは Gate 10b `nozzle_plate_backface` で固定）。既存検査（平板 0.000e+00・円筒 order 2.861/2.244/2.063・worst /h 1.080e-01）は不変。
- TMR 2D 格子（PLOT3D `.p2dfmt(.gz)` + V2k `.nmf`）を **厚み 1 層 HEXA_8 の内部バイナリ `.rmesh`** へ変換する経路を作った（A 案・承認済み）。追加: `programs/tools/processing/{mesh_reader,grid2d,rmesh}.py`、`programs/tools/scripts/tmr_grid_to_rmesh.py`、テスト `programs/tests/verification/test_mesh_reader.py`（**17 passed** = 合成 13 + 実データ 4）。ruff・mypy は新規 4 ファイル無警告。
- **融合は座標一致では作れない**（ノズル壁 y=0.5 の両側で節点座標が完全一致するが両側とも壁）。**.nmf の one-to-one 宣言だけで**融合し、宣言のない一致節点は統合しない。coflowingjet2d 3levdn: 5347→5281 節点、接続面の節点差 **0.0**、宣言面の内部面化 32/32・32/32。
- **.nmf 面番号の対応を実測確定**（面 1,2=第 3 軸垂直／3,4=退化軸垂直／5,6=第 2 軸垂直。PLOT3D 標準 I/J/K 番号とはズレる）。独立性の確認として `mindist.dat` と突き合わせ、**.nmf が `viscous_solid` とする面 = x∈[-10,0], y=0.5 で全 17 節点が床値 2.003073692e-03**、壁でない面の中央値は 0.225〜201.5。
- 実測（`results/S6/mesh/*.report.json`）: jet 3levdn 5281 節点・5120 セル・ΣV 21000、bump 1levdn 226305・225280・257.4831254、backstep 3levdn 20297・19968・1490。3 例とも全セル正体積・内部面 1 対 1・境界面 1 回だけ・パッチ被覆完了を検査通過。`.nmf` 配付の変種（backstep2d の `Block#` 全行 1 → 振替 **+ warning・exit 1**、LS89 のクォート無し境界名、bump/backstep の範囲分割面）も吸収。詳細は `docs/mesh_io_gap_20261121.md` ⑦。
- **新規ギャップ**: `flatplate2d` には格子が添付されていない（結果 .dat/.nml のみ）→ criteria の「flatplate=quad 545x385」は未充足。平板検証は既存 `flat_plate_generator` の自作格子か別途入手が必要。

### 第 3 回承認（2026-11-22 人間 chat・JST 00:39）— 壁距離の残り 2 項目。うち mindist 判定は同日の実測で無効と判明
- **承認された内容**: ① `max_rel_err_analytic_structured = 1.0e-12` ② `mindist.dat` との比較（壁直上のみ判定・遠方は分布記録のみ）。`content_sha256 = 85ace1398f6aaebbe834d95b…`（第 2 回の 4dd219f4… は commit `ba0c4d0` までの本文）。
- **①は合否へ組み込み完了**: Gate `s6_wall_distance_gate` の平板 1 壁／上下 2 壁／候補数 1／伸縮格子／直墙角の 5 ケースが `max_rel < 1e-12` を判定（**実測 worst max_rel = 0.000e+00**）。Gate の JSON note と末尾印字を「合否へ組み込み済み／判定保留」の区別に更新。
- **②は判定式が無効と判明（実測 fail。基準は緩めていない）**: 承認式（壁直上 mix で `p95 |r−1| ≤ 1e-6` ＋ 外れ ≤ 1%）の実測は **p95 0.500・外れ 32/288 = 11.1%**。原因は参照側の定義で、**`mindist.dat` は壁面上の節点に 0 でなく床値（第一セル高さ Δ）を入れる**（zone0 で床値 2.003074e-03 の節点 33 個が y=0.497997 と y=0.5 の両列にまたがる）。よって壁に接する第一層セルは 4 節点平均が Δ・当方の重心値は Δ/2 で ratio=0.5（32 セルの中央値 0.500000、31 件は 2e-14 以下、最大 9.283e-03 はノズル後端隅の 1 セル）。**実装誤差ではなく承認式の設計ミス**なので、判定キーを空欄へ戻して **skip**（第 3 回承認時に記録した「外れ 1 件」は母集団を分けておらず誤り。正しくは 32 件）。
- **壁接／非接の機械的分類を追加**: `rmesh_field_dump` の CSV へ `n_wall_faces` 列（そのセルが持つ壁 patch 面数。jet2d は 32）。`mindist_compare.py` は壁接 32（`|ratio−0.5|`）と非接 256（`|ratio−1|` の p95・外れ割合）を分けて分布を出し、`--criteria` のキーが揃ったときだけ判定、空欄なら `verdict=skip`。回帰テスト `programs/tests/verification/test_mindist_criteria.py`（10 件）。非接の実測は **p95 = max = 2.914e-10・外れ 0 件**。
- **第 4 回承認（2026-11-22 人間 chat・JST 13:34）で mindist 判定 3 キーが確定 → 判定実施して pass**: 「ゆるくないか」の指摘を受けて締め直した。壁接 32 件は 4 節点平均をやめ、**ファイル内の床値 Δ（zone 別最小）へ向けて `max |d/(Δ/2)−1| ≤ 1.0e-12`**（実測 3.808e-14。手順値 1e-13 に環境差を見て 1 桁。後端隅の 1 件も含む）。非接 256 件は `p95 |r−1| ≤ 1.0e-9`（実測 2.914e-10＝手順値そのもの）と `max ≤ 1.0e-6` の 2 条件。第 3 回承認の 1e-6（手順値 1e-9 より 3 桁ゆるい）と「割合 ≤ 1%」（実測 0 件なのに大外れ 2 件分の予算）は**使わなかった**。`mindist_compare.py --criteria` の verdict=pass（exit 0）。
- 検査: `ctest` **11/11**、`test_python.sh` **127 passed / 3 failed**（既知の 3 件のみ）、ruff・mypy は変更ファイル無警告、clang-tidy error 0。

### 可視化基盤の完了（Task 9、2026-11-22）
- **実証**: `validation_runner.py --cases programs/tools/cases/s6_visualization.toml --results-dir results/S6` を実際に走らせた(run directory `results/S6/20261122T181920Z`)。`figures_flatplate_laminar` / `figures_jet2d_mesh` は **pass**(実 PNG: `flatplate_laminar/fig/` 28 枚、`jet2d_mesh/fig/` 11 枚。詳細実測は `docs/s6_implementation.md`「可視化・超過度（2026-11-22）」)。
- **発散実測**: `./build/flat_plate_main --nx 48 --ny 24 --steps 200 --field-out results/S6/diverge_check/field` → exit=0、**`final_res (21963.188) > init_res (1076.598)`**、図 28 枚生成(`results/S6/diverge_check/fig/`)。
- **登録済み限界（未実施のまま）**: 実格子 flow driver 不在のため bump2d 級の図は未生成（未実施）。`--cfl` は local time LU-SGS 経路で実効ゼロ（1e4〜1e8 でビット一致）。
- **criteria 空欄キーは本タスクでも変わっていない**（現行の空欄一覧は「未達・次の判断」参照）。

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
- **経緯と帰属**: 0.9067/0.8979（Task 6）→ 0.8997/0.8917（6c・誤差 28 % 減どまり）→ 2.0007/2.0048（6d）。
  **主因はハーネスの流入 Dirichlet を解析面上値へ是正**（p 1.246→2.204）で、製品の流出 3 点二次補外は 16/32 で p −0.066 の低下寄与（`MusclScalarReconstructor` へ移し着脱可能化）。VK 固定 φ=1 でも p=0.9433 で主因でない。A〜J 分離実験は `73d53db` 基底。
- **層流極限**: Couette 5.56e-10（ny=16/24/32、ny≥48 は skip）、Poiseuille 1.28e-4（32/64/128 単調低減）、SA あり/なし差 ≤ 1e-13・クリップ 0。
  `--nu-ratio 1.0` で χ 峰 7.8/5.8・速度差 4.24e-2/3.92e-2 へ拡大し vacuous でないことを確認。
- **ZPG 平板**: y+ 0.293〜0.777（全実行 ≤1）、u_tau は壁面せん断から（1 次勾配比 0.999〜1.000）。
  **壁則は定性不一致（pass ではない）・対数領域なし**。連成は未収束（残差比 0.60〜0.97）で、CFL 8→32・輸送 20→200・外側 1/2/20・steps 20000（17.9 分）の掃引も未収束。
  主因は平均流 LU-SGS の遅さと外側ごとの `initial_residual_l2` 再基準化（比 0.95→0.0188）。ν̂ が育たない（峰 3.30/6.47/5.26・遠方 3）のは独立論点で、収束解の壁則検証は製品変更が必要（人間の判断対象）。
- **クリップ**: 旧 LU-SGS は累計 91136 回（大半が桁落ち級）。増分量形（Task 6b）以降はスモーク・MMS・層流極限で 0、ZPG 長時間実行は初期 ν̂ 由来の 1 step 96 セルのみ。
- **`mms.tol_p = 0.05` を第 5 回承認で確定・反映（2026-11-24）**: 判定式 `|p_obs − 2| <= tol_p`（L2・L∞ 両方）。
  実測偏差は最大 0.0150（連続ペア L∞）、p_obs で 0.00074/0.00481。最大偏差の約 3.3 倍の余裕で p≈0.90 と p≈1.23 を棄却。
  criteria へ反映し `content_sha256` を再生成、ハーネスは既定 variant・格子 3 段階以上・全格子収束のときだけ判定し
  `--quick`（2 格子・p=2.138 で偏差 0.138）は skip のまま exit 0。詳細は `docs/s6_implementation.md` 5.15.9。
- 不成立手法（案 B 完全線形化・案 C ジェネリック化・Task 2 初版の 1 次等価・`mesh.faces` 添字統一・旧 LU-SGS 絶対値形・境界拡散 `0.5(φ_o+face_ext)`）と再現コマンドは `docs/s6_implementation.md` 5.15 節。
  **5 章 close（2026-11-24 人間の承認）**: `tasks.md` の 5.2・5.4 はチェック済み。未達の 5.1（連成 MMS）・5.3（収束解の壁則）は**新章 5b（5b.1・5b.2）へ移設**した。
- **5b の調査依頼**: 連成未収束（外側あたり残差比 0.95〜0.97）と ν̂ が平衡値に育たない件を、外部へ説明するための自己完結文書 `docs/s6_coupled_convergence_consult_20261124.md` を作成した（実測表・切り分け済み事項・質問 4 件を収録）。製品変更の**形**は未確定のまま調査に付す。

### 未達・次の判断
- **criteria 空欄キー（承認待ち。AI は数値を埋めない）**: 後方段差の同一モデル参照との差 `reattach_vs_same_model_ref_abs_tol` と、不使用のまま残した mindist 旧キー 3 つ（`mindist_nearwall_p95_rel_err` / `mindist_nearwall_outlier_frac_max` / `mindist_outlier_band`）。承認されるまで該当比較は **skip**（pass にしない）。壁距離の合否判定は 4 キーすべて実施済み（曲壁 0.25＝第 2 回／構造格子 1.0e-12＝第 3 回／mindist 3 キー＝第 4 回。いずれも実測は閾値の内側）。乱流 MMS の `tol_p` は第 5 回承認で 0.05 が入り空欄から外れた。
- bump2d の $S_{ref}/C_{ref}$ 公式定義の突き合わせ（判定には使わず相対比較に限定）。
- **完了済みの経緯**: 2.6（2026-11-22）で `mindist.dat` との定義差 2 件（TMR は節点値・分節限定距離／当方はセル中心・面限定距離）を実測解消し、壁距離の遠方クランプ修正と Gate 化まで完了。3.1〜3.5・4.1〜4.5 と 5 章の段階 1 も完了（上記各章節）。
- **既存テストの既知失敗（本変更とは無関係・2026-11-21 実測）**: `programs/tests/verification/test_checksums_format.py` の 3 件は `datasets/CHECKSUMS.sha256`（トップレベル台帳）を要求するが、本ツリーの `datasets/` には ID 別台帳（`datasets/benchmarks/nasa_tmr/*/CHECKSUMS.sha256`）しか無く失敗する。テストの書き換えで緑にせず、台帳の再作成側で対応する（2026-11-24 再測も 130 passed / 3 failed）。
- 3 章・4 章・5 章（段階 1）は完了し、5 章は 2026-11-24 に close。**次は新章 5b（NS+SA 連成 MMS と収束解での壁則検証）**で、平均流ソルバ／収束判定の製品変更が必要（変更自体は承認済み、形は未確定）。壁距離の合否判定は曲壁 0.25・構造格子 1.0e-12・mindist 3 キー（verdict=pass）を実施済み。

---

## 環境・運用制約
- S10 前で停止、GPPS は S1〜S9 工程から不可視、datasets 読取専用（`datasets/`・`results/` の Git 登録禁止、force push 禁止）、S1–S4 保護。開発途中でも検証済みコードの `git push` は許可（2026-11-19改訂）。
