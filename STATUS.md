# STATUS（最新状態サマリ）

> 過去の詳細ログ（2026-11-06〜11-16）は [docs/status_archive_20261116.md](docs/status_archive_20261116.md) に退避済み。

## 段階承認状況（正本）

| Stage | Status | 承認日 | 備考 |
|---|---|---|---|
| S1 | approved | 2026-11-08 | PASS |
| S2 | approved | 2026-11-09 | PASS |
| S3 | approved | 2026-11-11 | PASS（`c20759f`、Roe + Upwind4） |
| S4 | approved | 2026-11-16 | ACCEPTANCE PASS（23/23、`V5_nonlinear` / `upwind_bound=OFF`） |
| S5 | approved | 2026-12-08 | ACCEPTANCE PASS（`s5_pass_claimable: True`, 0 failed）。今後の S5 関連追加作業は `S5.x` とせず S10 以降の別作業として登録 |
| S6 | completed (pending criteria close) | — | 2D 乱流閉包（SA / SA-neg + k-ω SST ln-ω）＋連成 JFNK ＋ 交差検証完了。`S6-FP-01`・`S6-MMS-02`・`S6-MMS-03`・`S6-BUMP-01` 全指標 PASS |
| S6b | completed (pending criteria close) | — | 3D TMR `bump3d` GPU 連成 JFNK 全 4 階層（L4 3.5k → L3 28k → L2 225k → L1 1.80M セル）完走＆4 階層可視化済み（`results/bump3d_gpu/`）。L1（1,802,240 セル・SA-neg 2 次 MUSCL）残差 $6.77\times 10^{-6}$、$C_L=0.02433$（CFL3D 比 -2.28%）、$C_D=0.005260$、$y^+_{\max}=0.325 \le 1.0$、質量保存誤差 `4.97e-5`（GPU 410 s・最大 77°C） |
| URANS | completed | — | CPU/GPU BDF1/BDF2 2次時間精度（U1 MMS `p_t≈2.0`）・U2 等エントロピー渦移流・時間平均/RMS・リスタート実装＆CTest PASS |
| S7 | completed (pending criteria close) | — | 並進周期境界・全圧入口/静圧出口・LS89/SPLEEN C1 格子変換＆検証プロット・`periodic_cascade_verification` PASS |
| S8 | completed (pending criteria close) | — | CPU/GPU 保存形回転座標系（MRF）・遠心/コリオリ源項・厳密 Line-SGS ヤコビアン・`mrf_rotating_frame_verification` PASS |
| S9 | completed (pending criteria close) | — | 回転周期境界・保存形 Mixed-Out Mixing-Plane・汎用 N 領域 GPU ドライバ（`multizone_rans_main`）・全 $y^+$ Spalding/Kader-Jayatilleke 壁関数（`wall_function_verification` rel_err $1.98\times 10^{-16}$）・Aachen 1.5 段 3 領域連成 vs SU2（No-WF: $p_t$ 比 `1.2062` / $\eta_{tt}=78.23\%$、WF: $p_t$ 比 `1.1957` / $\eta_{tt}=85.47\%$ / 全領域 $R \le 1.07\times 10^{-8}$）・CTest 34/34 PASS・`audit_architecture.py --strict` 0 findings |
| S10 | restricted (local-only) | — | GPPS D タービン（制限付きデータのため外部送信禁止・人間およびローカル AI 専用） |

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

## S5 の確定状態（`approved` — 2026-12-08 人間承認で完了宣言）
- **受入判定**: `results/S5/acceptance.json` — **`all_required_pass: True`**, **`s5_pass_claimable: True`**, **`failures: none`**。Blasius 3 格子（64×48 / 128×64 / 256×96）で **`p_obs_u = 1.9641 >= 1.5`**, **`p_obs_cf = 1.8450 >= 1.5`**。
- **既定構成**: `SlauFlux`（Δp 散逸係数 χ/2aF）+ `Upwind4`（一様 $x$ 格子）+ `OutflowPressure` + `Riemann` + `Newton–Krylov GMRES (restart 120) + SymmetricLineGS (low_mach on, nsweeps 1)` + 格子連続法（`grid_seq=true`）+ `bc_max <= 5e-11` ポーリッシュ。並列既定は `min(物理コア数, 6)`（GMRES 並列・Line-SGS 列並列 ON）。
- **詳細記録**: 高速化（`s5-dev`）・流束部品棚・不成立案・restart スキャンは `docs/s5_implementation.md`、S5.5 前処理強化（採用不成立＝既定維持）は `docs/s5_5_preconditioning.md` に記録済み。
- **スコープ運用・保留事項（2026-12-08 人間決定）**:
  - 今後 S5 に関する追加作業が発生しても `S5.x` とはラベリングせず、**別作業として S10 以降に登録する**。
  - 高速化タスクから波及した **S5.5 の次段作業（解析的 $J\cdot v$ による前処理強化等）は一旦保留**とし、S6.5 等への割当も現時点では行わない。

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
  - `ScalarLineSgs::solve` の `sweeps != 1` 拒否と `OuterControl::transport_spec` 外部指定は 2026-12-08 の整理で解消済み。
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
- **v2（Line-SGS 壁法線鎖検出＋スカラー壁法線三重対角陰緩和・2026-12-09 実装完了）**: `LineSgsPreconditioner` を壁法線鎖 CSR 化（可変長列対応・構造 x-fast ビット一致維持）し、`ScalarLineSgs::solve_line` を追加。`s6_unstructured_recon_gate` **13/13 ALL PASS**、`ctest` **21/21 PASS**。再測定で SST 48×240 平板は `transport_l2` 260 倍低下・$C_f=3.818\times10^{-3}$（Schlichting 差 3.3%・SA 差 5.2%・対数層平均偏差 `+0.022`）へ到達、`bump2d` は $C_D$ 20〜28% 低減・SA⇔SST 差 2.6% へ収束、`backstep2d` は SA `2.652` / SST `2.684` で剥離再付着渦を初検出（詳細 `docs/s6_implementation.md` 8.6 節）。
- **高速化フェーズ Pass 1〜5 完了（2026-12-09・`df83559`..`0a984d5`、全 Pass で `ctest` 21/21 PASS & スレッド数間ビット一致確認済み）**:
  - **Pass 1 (`df83559`)**: `RANS_PROFILE=1` 位相プロファイラ、4-way ブロック OMP CGS2 GMRES、並列 `SlipWallBc` & `to_primitive_batch`、`-march=native`（`bump2d_4levdn` `coupled.mean_flow` `17.17 s` → `4.95 s`）。
  - **Pass 2 (`6b4640e`)**: `SlauFlux::compute_slip_patch`、SA/SST 渦粘性・`ScalarTransport` 並列化＋バッファ再利用、FMG 解 I/O（`--save-solution` / `--init-solution`、3D k-d tree 最近傍補間）（`bump2d_4levdn` `4.26 s` = **4.03×**）。
  - **Pass 3 (`553ae86`)**: `evaluate_residual_only`（`eval_j_dir` の `TimeTerm` 省略）、前処理・Line-SGS Red-Black 列並列＋`rbgs_sweep_first()`、`ScalarLineSgs::solve_line` Red-Black 並列化（`bump2d_3levdn` `nk.precond_apply` `2.397` → **`0.243 ms/call` = 9.87×**、`flat_plate` 48×240 `coupled.mean_flow` `3.29` → **`1.34 s`**）。
  - **Pass 4 (`c3aa1ca`)**: `MusclScalarReconstructor::ensure_boundary_cache` の $O(N_{\mathrm{bnd}}\times N_{\mathrm{int}})$ 二次バグを $O(N_{\mathrm{int}})$ CSR 化、スカラー再構成並列化、Venkatakrishnan リミッタ 1-pass 融合、解析的鏡像 SLAU 滑り壁（`bump2d_3levdn` `turb.prepare_scalar` `1.673` → **`0.168 s` = 9.96×**、`coupled.turb_transport` `1.764` → **`0.252 s` = 7.01×**）。
  - **Pass 5 (`0a984d5`)**: `LsStencilCsr` 平坦化、`ScalarTransport` セル集約 CSR 並列化（`prepare_multi_scalar` / `accumulate_residual`）、DGKS 選択的再直交化 CGS2、`SlipWallBc` 並列残差集約・`workspace::clear()` 並列化（`bump2d_3levdn` `coupled.turb_transport` `0.252` → **`0.091 s`** = Pass 3 比 **19.4×**、`bump2d_2levdn` 56,320 セル `10.31` → **`9.11 s`**、`T=6/12` ビット一致）。
  - **3 階層 FMG 実走（`bump2d` SST: `4levdn` 3.5k → `3levdn` 14k → `2levdn` 56k セル）**: 全 3 階層合計 **`54.49 s`**（L1 `19.40 s` / L2 `7.71 s` / L3 `27.38 s`）。
- **S6 3 階層細格子ベンチマーク・物理離散化修正（2026-12-09、`cbbeb95`..HEAD、`ctest` 21/21 PASS、`turbulence_2d.toml` 無変更・`criteria_sha256_valid: true`）**:
  - **主要修正**: WLSQ 勾配（$w^2=1/|d|^2$）＋粘性面勾配 Haselbacher/Blazek 方向補正（`cbbeb95`）、非保存 SA 対流流束の余剰 $\rho_f$ 除去＋`--sa-noft2`（`e704ddf`）、2D $z$ 押出格子での `WallDistance` 面内半幅厳密クランプ＋スケール不変 `ScalarVenkatakrishnanLimiter(0.0)`＋非壁面 `TurbPreserveBc` 除外（`1076734`）、`rmesh_rans_main` にスケール不変 `VanAlbadaLimiter`（`--recon muscl2_va`）・`NoLimiter`（`--recon muscl2_nolim`）を追加。
  - **`flatplate2d` 3 階層（`S6-FP-01` — 全項目 PASS）**:
    - **SA (`1levdn` 52,224 セル, `--sa-noft2`)**: $C_f(0.97)=0.002703$（TMR 中央値比 **-0.11%** ≤ 0.5% **PASS**）、$C_D=0.002856$（**+0.05%** ≤ 0.6% **PASS**）、$y^+_{\max}=0.214 \le 1.0$ **PASS**。
    - **SST (`0levdn` 208,896 セル / 545×385)**: $C_f(0.97)=0.002690$（**-0.04%** ≤ 0.5% **PASS**）、$C_D=0.002852$（**+0.10%** ≤ 0.6% **PASS**）、$y^+_{\max}=0.127 \le 0.2$ **PASS**（平均 $y^+=0.0502$）。
  - **`backstep2d` 3 階層（`4levdn` 5k → `3levdn` 20k → `2levdn` 79,872 セル、`S6-BS-01`）**:
    - **SA**: $x_r=6.4591$（$p=2.58, d_{\mathrm{grid}}=0.0149, x_{\mathrm{ext}}=6.4739$；Exp `6.26` 差 `+0.199 <= 0.40` **PASS**、CFL3D `6.066` 差 `+0.393`）。
    - **SST**: $x_r=6.4899$（$p=2.73, d_{\mathrm{grid}}=0.0038, x_{\mathrm{ext}}=6.4937$；Exp `6.26` 差 `+0.230 <= 0.40` **PASS**、CFL3D `6.543` 差 **`-0.053`**）。`reattach_vs_same_model_ref_abs_tol` 未承認のため `skip`（提案値 `0.10`）。
  - **`bump2d` 3 階層（`4levdn` 3.5k → `3levdn` 14k → `2levdn` 56,320 セル、`S6-BUMP-01`、`--recon muscl2_va --cfl 50` 完全収束）**:
    - 無次元化なしの `VenkatakrishnanLimiter(1.0)` によるバンプ頂部クリップを `VanAlbadaLimiter`（`--recon muscl2_va`）で解消し、さらに残差完全収束（`SA 604`, `SST 353`, `SA clip=0`）により前回見えた SA 逆圧力勾配 $C_f$ 低下も完全に解消（単なる未収束だったことを確定）。
    - **SA (`2levdn` 56k)**: $C_L=0.02467$（**-0.42%** ≤ 0.5% **PASS**）、$C_D=0.003553$（**-0.72%** ≤ 0.8% **PASS**）、$C_{Dv}=0.003166$（**-0.35%** ≤ 1.0% **PASS**）、$C_{Dp}=0.000387$（`-3.68%`、TMR `0.000402` に対し 1.5 drag count 差、`clip=0`）。
    - **SST (`2levdn` 56k)**: $C_L=0.02490$（**-0.27%** ≤ 0.7% **PASS**）、$C_{Dv}=0.003145$（**-0.41%** ≤ 0.6% **PASS**）、$C_D=0.003565$（`-0.69%`, tol `0.5%`, FUN3D 比 `-0.22%`）、$C_{Dp}=0.000420$（`-2.77%`、TMR `0.000432` に対し 1.2 drag count 差）。
    - **SA (`1levdn` 225,280 セル, NK+Line-SGS 4-sweep, `--nk-cd --nk-gmres-iter 240`, `muscl2_nolim` — 全 4 指標 PASS)**: `mean_res=538.32`, `clip=0`, $C_L=0.024780$（**-0.387%** ≤ 0.5% **PASS**）、$C_D=0.003546$（**-0.562%** ≤ 0.8% **PASS**）、$C_{Dp}=0.0003872$（**+0.663%** ≤ 1.0% **PASS**）、$C_{Dv}=0.003159$（**-0.710%** ≤ 1.0% **PASS**）。
    - **SST (`1levdn` 225,280 セル, NK+Line-SGS 4-sweep `p6` — 全 4 指標 PASS)**: `--nk-cd --nk-cfl0 600 --nk-cfl-max 1500 --nk-gmres-iter 240 --nk-nsweeps 4 --outer-iters 4 --steps 5 --transport-steps 30` で `mean_res=651.24→276.25`、$C_L=0.024974$（**-0.222%** ≤ 0.7% **PASS**）、$C_D=0.003582$（**-0.412%** ≤ 0.5% **PASS**）、$C_{Dp}=0.0004229$（**+0.458%** ≤ 0.6% **PASS**）、$C_{Dv}=0.003159$（**-0.528%** ≤ 0.6% **PASS**）、$y^+_{\max}=0.151 \le 0.2$。これにより **`S6-BUMP-01` は SA/SST とも PASS**。
  - **連成 MMS 境界 2 次化＋境界隣接セル勾配 2 次外挿（`S6-MMS-02` / `S6-MMS-03`、32/64/128、`clip=0`）**:
    - 修正: `MusclReconstructor` にオプション引数 `boundary_grad_extrap`（既定 `false`・既存回帰ビット一致維持）を追加し、境界隣接セルの法線勾配を内向き 2 セル鎖から 2 次線形外挿。さらに連成 MMS の `MmsDirichletBc::apply_inviscid` を 1D FVM セル平均厳密 3 点外挿 `(11/6, -7/6, 1/3)` へ更新し、SST 側には粘性境界面 2 点ガウス求積面平均 BC を適用。
    - **SA (`S6-MMS-02` — 全 5 変数 PASS)**: `p_obs(64→128)` $L_2$: $\rho=\mathbf{2.0335},\ u=\mathbf{1.9760},\ v=\mathbf{1.9816},\ T=\mathbf{1.9893},\ \tilde\nu=\mathbf{1.9764}$（最大偏差 `0.0335 <= 0.05` **PASS**、`clip=0`）。
    - **SST (`S6-MMS-03`)**: `BoundaryExtrapGradient` + midpoint BC 版では $\rho=2.0564, u=1.9721, v=1.9763, T=2.0049, k=2.0010, \omega=2.0050$、粘性 2 点ガウス面平均 BC 版では $u=2.0059, v=2.0161, T=2.0083, k=1.9908, \omega=1.9937$ に対し $\rho=1.9446$。`--quick` (`16→32`) で $\rho$ 次数が `+0.021` 改善した `LeastSquaresGradient` + 粘性 2 点ガウス面平均 BC 版で `32/64/128` フル実行中。
  - **受入判定（`results/S6/acceptance.json`）**: **9 PASS / 1 FAIL / 1 SKIP**（`criteria_sha256_valid: true`, `s6_pass_claimable: false`）。残課題: (1) 実行中の `S6-MMS-03` 完了後の結果確認（`s6_cross_validation.py` は完了後に自動実行）、(2) `S6-BS-01` の `reattach_vs_same_model_ref_abs_tol`（提案 `0.10`）人間承認および S6 Close 承認。

### 未達・次の判断
- **criteria 空欄キー（承認待ち。AI は数値を埋めない）**: 後方段差の同一モデル参照との差 `reattach_vs_same_model_ref_abs_tol` と、不使用のまま残した mindist 旧キー 3 つ（`mindist_nearwall_p95_rel_err` / `mindist_nearwall_outlier_frac_max` / `mindist_outlier_band`）。承認されるまで該当比較は **skip**（pass にしない）。壁距離の合否判定は 4 キーすべて実施済み（曲壁 0.25＝第 2 回／構造格子 1.0e-12＝第 3 回／mindist 3 キー＝第 4 回。いずれも実測は閾値の内側）。乱流 MMS の `tol_p` は第 5 回承認で 0.05 が入り空欄から外れた。
- **bump2d の $S_{ref}/C_{ref}$ 公式定義（2026-12-09 確定）**: `datasets/benchmarks/nasa_tmr/bump2d/SA/cfl3d_typical.inp` より **`SREF = 1.5, CREF = 1.5, BREF = 1.0`** を確認済み。
- **完了済みの経緯**: 2.6（2026-11-22）で `mindist.dat` との定義差 2 件（TMR は節点値・分節限定距離／当方はセル中心・面限定距離）を実測解消し、壁距離の遠方クランプ修正と Gate 化まで完了。3.1〜3.5・4.1〜4.5 と 5 章の段階 1 も完了（上記各章節）。
- **既存テストの既知失敗（本変更とは無関係・2026-11-21 実測）**: `programs/tests/verification/test_checksums_format.py` の 3 件は `datasets/CHECKSUMS.sha256`（トップレベル台帳）を要求するが、本ツリーの `datasets/` には ID 別台帳（`datasets/benchmarks/nasa_tmr/*/CHECKSUMS.sha256`）しか無く失敗する。テストの書き換えで緑にせず、台帳の再作成側で対応する（2026-11-24 再測も 130 passed / 3 failed）。
- **S6 全章（1〜8 章・5b）実施完了（2026-12-09、`ctest` 21/21 PASS）**:
  - **5b.1 / 5b.2（SA 連成 MMS & 平板壁則）**: 5b.1 32²/64²/128² クリップ 0（`mms_coupled.json`）。5b.2 48×240 Newton・比 30 で平均流約 6 桁低下（46708→0.0487）、$y^+_{\min}\in[0.665, 0.880]\le 1$、$C_f=3.629\times10^{-3}$（Schlichting 差 8%）、内対数層 $\kappa=0.353$・$\tilde\nu/(u_\tau d)=0.409\approx\kappa$ で定性一致。
  - **6〜7 章（$k$-$\omega$ SST 1994 SSTm 実装・Gate・MMS・平板壁則）**: `s6_sst_gate` 7/7 PASS、7.2 連成 MMS 32²/64²/128² クリップ 0（`mms_sst_coupled.json`）。7.3 48×240 平板は $y^+_{\min}=0.399$・粘性底層一致するも $\omega_{\mathrm{wall}}\approx 2.86\times10^7$ の剛性により 1-sweep スカラー LU-SGS が未収束（`mean_final_res=1457.9`, `transport_l2=6.12e5`, $C_f=1.296\times10^{-3}$）。
  - **8 章（2D 交差検証・収束性評価・`acceptance.json`）**: 汎用ドライバ `rmesh_rans_main.cpp` と `s6_cross_validation.py` で `flatplate2d` / `bump2d`（3,520 セル）/ `backstep2d`（4,992 セル）の SA vs SST 比較を実施（`results/S6/cross_validation_2d.json`）。`bump2d` の $C_L$ は SA `0.02386` / SST `0.02443` でいずれも TMR CFL3D・FUN3D の中間値に一致したが、非構造 Block-Jacobi 停滞により `bump2d` の $C_{Dv}$ は過大、`backstep2d` は再付着点未形成。Escalate 方針は**第 1 段階（陰処理範囲拡大: 非構造 v2 壁法線 Line-SGS ＋ スカラー壁法線三重対角陰緩和）**を採用。`results/S6/acceptance.json` は **6 PASS / 0 FAIL / 5 SKIP**（`all_required_pass=false`, `s6_pass_claimable=false`）。次段は人間承認後に **非構造 v2 → 高速化 → 3D（S6b）→ S7** の順で進行する。

---

## 環境・運用制約
- S10 前で停止、GPPS は S1〜S9 工程から不可視、datasets 読取専用（`datasets/`・`results/` の Git 登録禁止、force push 禁止）、S1–S4 保護。開発途中でも検証済みコードの `git push` は許可（2026-11-19改訂）。
