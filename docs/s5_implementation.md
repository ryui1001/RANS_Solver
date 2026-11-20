# S5 実装・検証記録

## 2026-11-19: S5 Blasius S5-C-06 / S5-R-07 突破と全項目 PASS 達成

### 課題と原因の切り分け
- `L2Roe` + `MUSCL(κ=1/3)` + `OutflowPressure` + `Riemann` + `Newton–Krylov Line-SGS` において、残る未達項目は `S5-C-06c`（および制限関数停滞に起因する `S5-C-06b/d/e`, `S5-R-07`）であった。
- **制限関数あり（`Venkatakrishnan` / `VanAlbada`）**:
  - `Venkatakrishnan` は `64x48` step 23 で `ratio=0.2633` にて line-search 停滞・abort。
  - `VanAlbada`（`kRt=1.0`, `std::fmin` 修正後）は `64x48` で収束するものの（`mcut=0.0`: `113 steps`, `cf_max=0.03695`、`mcut=0.3`: `67 steps`, `cf_max=0.03862`）、`128x64`（`mcut=0.3`）の `step=43`（`ratio=2.80e-7`）で Newton line search が停滞・abort した。
- **制限関数なし（`MUSCL(κ=1/3) + NoLimiter`）**:
  - 全3格子で `residual_ratio <= 1e-8` まで収束するが、前縁 `x=0`（`SlipWall`→`NoSlipWall` 特異点）直後の壁面 $C_p$ に $2\Delta x$ 偶奇振動が残り、`x/L=0.1` で `64x48` と `128x64` が誤差相殺・逆位相となるため `d1_cf < d2_cf`（`p_obs_cf = -0.35`〜`-0.45`）となった。
  - `RoeParams::mach_cut`（`0.15` / `0.20` / `0.30` / `0.50`）による低マッハ数散逸下限や、`FlatPlateSpec::x_cluster=2.0` による前縁格子集中を併用検証した結果を下表に示す。

### 手法比較表（Blasius `64x48 → 128x64 → 256x96`・`Newton-Krylov Line-SGS`）

| 構成（Flux / Recon / Limiter / Option） | 3格子収束 | `256x96` `u_e_max` | `256x96` `cf_e_max` | `p_obs_u` | `p_obs_cf` | `S5-C-06` 判定 |
|---|---|---|---|---|---|---|
| `Roe` + `MUSCL` + `NoLimiter`（64×48単体） | `ratio=4.07e-5` 停滞 | (64×48: `0.02589`) | (64×48: `0.05305`) | — | — | — |
| `L2Roe` + `MUSCL` + `VanAlbada` (`kRt=1, fmin`, `mcut=0.3`) | `128x64` abort (`2.80e-7`) | — | — | — | — | FAIL |
| `L2Roe` + `MUSCL` + `NoLimiter` (`mcut=0.0`, 一様 $x$) | 全3格子収束 | `0.00335` | `0.00551` | `~2.42` | `< 0` (`d1<d2` @0.1) | FAIL (`C-06c`) |
| `L2Roe` + `MUSCL` + `NoLimiter` (`mcut=0.3`, 一様 $x$) | 全3格子収束 | `0.00307` | `0.01036` | `1.8624` | `-0.4530` | FAIL (`C-06c`) |
| `L2Roe` + `MUSCL` + `NoLimiter` (`x_cluster=2.0`) | 全3格子収束 | `0.00422` | `0.00516` | `1.2176` | `1.2519` | FAIL (`C-06c`) |
| `L2Roe` + `MUSCL` + `NoLimiter` (`mcut=0.3, x_cluster=2.0`) | 全3格子収束 | `0.00302` | `0.00763` | `2.3713` | `0.9958` | FAIL (`C-06c`) |
| **`L2Roe` + `Upwind4`（`mcut=0.0`, 一様 $x$・採用）** | **全3格子収束** | **`0.00303`** | **`0.00661`** | **`1.9641`** | **`1.8450`** | **PASS** |

### 採用手法（`L2Roe` + `Upwind4`）の確定実測値
- 既存の `Upwind4Reconstructor`（4次精度風上再構成）を Blasius 検証の既定（`blasius_verification.cpp` の `recon_mode = "upwind4"`）とし、`RoeParams::mach_cut`（既定 `0.0`）および検証 CLI オプション `--mcut`, `--x-cluster` を整理した（`slope_limiter.cpp` の `kRt=1.0, std::fmin` 修正は `s4_muscl_gate` PASS を維持）。
- 一様 $x$ 格子・`mcut=0.0` のまま、3格子とも残差比 `<= 1e-8` および境界保存会計 `<= 1e-10` を達成した：
  - `64x48`: `steps=109`, `ratio=8.184e-9`, `bc_max=4.663e-11`, `e_max_u=0.004771`, `e_max_cf=0.021305`, `wall=393.6s`
  - `128x64`: `steps=73`, `ratio=9.303e-11`, `bc_max=2.113e-11`, `e_max_u=0.002808`, `e_max_cf=0.010851`, `wall=879.2s`
  - `256x96`: `steps=100`, `ratio=2.332e-10`, `bc_max=1.545e-11`, `e_max_u=0.003032 (e_L2=0.001172)`, `e_max_cf=0.006613 (e_L2=0.004862)`, `wall=3769.5s`
  - `S5-C-06c`: `u_self_diff = [0.005269, 0.002011]` (`p_obs_u = 1.9641`), `cf_self_diff = [4.941e-5, 1.999e-5]` (`p_obs_cf = 1.8450`)。
- `python3 programs/tests/s5/acceptance.py --root .`：`all_required_pass: True`, `s4_blocked: False`, `s5_pass_claimable: True`, `failures: none`（exit 0）。

### 再現コマンド
```bash
make -C build -j$(nproc)
uvx --from cmake ctest --test-dir build --output-on-failure
./build/blasius_verification --acceptance --no-field --steps 300 --out results/S5/blasius.json
python3 programs/tests/s5/acceptance.py --root .
./build/blasius_verification --out results/S5/blasius_field.json
uv run --project programs/tools python programs/tools/plot_blasius.py results/S5/blasius.json --out results/S5/blasius_diagnostic.png
uv run --project programs/tools python programs/tools/plot_blasius_field.py results/S5/blasius_field.json --out results/S5/blasius_field.png
```

## 2026-11-19: `s5-dev` 高速化ブランチの `main` 統合および新規部品への横展開

### 統合・追加実装内容
- `s5-dev`（`5b54906`）を `main` へ統合し、`main` 側で新規追加していた `LowMachRoeFlux` および `VanAlbadaLimiter` へ同等の高速化を適用した。
- **`LowMachRoeFlux`（`roe_flux.hpp` / `roe_flux.cpp`）**: `wL/wR` 再利用シグネチャ、`compute_faces_impl<bool LowMach>` による 2-pass `parallel_for`、OpenMP 例外退避（`std::exception_ptr`）、`ws.accumulate_interior_to_cells(mesh)` による固定順集約を適用（コンパイル時テンプレート分岐によりループ内分岐ゼロ）。
- **`VanAlbadaLimiter`（`slope_limiter.hpp` / `slope_limiter.cpp`）**: `VenkatakrishnanLimiter` と共通の `LimiterCsrCache`・`ensure_limiter_csr()`・`gather_neighbour_minmax()` を使用し、非周期境界面除外の既存仕様（`kRt = 1.0`, `std::fmin` 等）を保ったまま、1 メッシュ 1 回のセル別 CSR・`eps_base_` キャッシュ、固定チャンク（`kChunk = 256`）による並列 `g_min`/`g_max` 還元、およびメンバ作業配列再利用（毎ステップ確保ゼロ）を実装した。
- **`NewtonKrylovIntegrator`・Gate テスト**: `s5-dev` のバッファ再利用・`gmres_parallel`・`line_parallel` と `main` の `preserve_ptc_state`・CFL バックオフ改善（`max_rejects=8`、`cfl_used > 1e4` での `0.01` 倍）を両立。`s4_muscl_gate.cpp`・`s5_navier_gate.cpp` に `VanAlbadaLimiter` / `LowMachRoeFlux` の 1 vs 6 スレッド・ビット一致検査および並列例外送出検査を統合した。

### 統合後の実測結果（`perf_bench`・CTest・S5 acceptance）
- **CTest**: `8/8 PASS`（Gate 4 + verification 3 + `perf_bench_smoke`）。
- **1 vs 6 スレッド・ビット一致・速度比較（`perf_bench`, 256×96 `residual` 50 steps × 3 / 128×64 `lusgs` 30 steps）**:
  - `residual upwind4 + l2roe`: `18.898 ms → 13.554 ms`（**1.39×**、checksum 完全一致）
  - `residual muscl_va + l2roe`: `31.142 ms → 15.532 ms`（**2.00×**、checksum 完全一致）
  - `residual muscl(VK) + roe`: `26.453 ms → 14.324 ms`（**1.85×**、checksum 完全一致）
  - `lusgs muscl_va + l2roe`: `13.148 ms → 7.741 ms`（**1.70×**、`residual_checksum=525.6552593517639`, `state_checksum=849724189.02005887` 17 桁一致）
- **Blasius 3 格子系列（`./build/blasius_verification --series --out results/S5/blasius.json`）**:
  - `64x48`: `steps=110`, `ratio=7.866e-9`, `bc_max=2.347e-11`, `e_max_u=0.004771`, `e_max_cf=0.021305`, `wall=381.9s`（統合前 `393.6s`）
  - `128x64`: `steps=72`, `ratio=1.055e-10`, `bc_max=2.134e-11`, `e_max_u=0.002808`, `e_max_cf=0.010846`, `wall=951.6s`（統合前 `879.2s`）
  - `256x96`: `steps=101`, `ratio=2.263e-10`, `bc_max=1.834e-11`, `e_max_u=0.003032`, `e_max_cf=0.006613`, `wall=3374.8s`（統合前 `3769.5s`）
  - `p_obs_u = 1.9641`, `p_obs_cf = 1.8450`。
- **S5 Acceptance（`python3 programs/tests/s5/acceptance.py --root .`）**: `all_required_pass: True`, `s5_pass_claimable: True`, `failures: none`（exit 0）。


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
- 独立ケース並列実行は計算ジョブの候補である。実装・実測は GPPS 不可視、datasets 読取専用を守る。GPU / MPI 移植やホスト全体の設定変更は今回の対象外。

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

## 2026-11-19: 計算高速化 Task 1 — 計測基盤と基準値記録（s5-dev worktree）

### 位置付け

- 設計書 [s5_perf_design.md](s5_perf_design.md)、実装計画 [2026-11-19-s5-performance.md](superpowers/plans/2026-11-19-s5-performance.md) に従う Task 1。目的は「以後のすべての高速化変更の合否を機械判定できる基準」を置くことで、このコミット自体に数値変更はない。
- 作業は別 worktree `s5-dev`（base `89ccc91`）。`main` チェックアウトでは S5 の criteria PASS 作業が並行中のため触らない。`datasets/` と CGNS バイナリは main の実体への symlink（読み取り専用）。削除操作は行っていない。
- 現状の tree には並列化が一切無いことを grep で再確認した（`find_package(OpenMP)` / `#pragma omp` / `std::thread` ともに 0 件）。上記 11 行目の「S4 由来の並列化」はリファクタ `f66f24f` で失われており、`S3_THREADS` は効かない。この事実は設計書 §2 にも記録した。

### 追加したもの

- `programs/tests/verification/perf_bench.cpp`（schema `s5_perf_v1` の JSON を stdout / `--out` へ）
  - `--mode residual` は同一状態のまま `EquationSystem::evaluate` を `--steps` 回、`lusgs` / `newton` は `Solver::run` の実時間 ÷ step 数。`newton` は `--warm` の LU-SGS の後に Newton を回し、`--gmres-max` で反復上限を絞る。
  - 定義（以後の全タスクで変えない）: `residual_l2 = sqrt(Σ_c ΔV_c‖R_c/ΔV_c‖₂²)`（`ResidualWorkspace::l2_norm`）、`residual_checksum = Σ_c Σ_k |R_{c,k}|`、`state_checksum = Σ_c Σ_k |U_{c,k}|`。
- `programs/tools/scripts/perf_run.py` — `taskset` でコア固定、前後 1 秒の割り当てコア使用率と loadavg を採取し、閾値（既定 5 パーセント）超なら `perf_run.contaminated: true`（exit 3）。`--bench-lock` で `results/S5/perf/.bench_lock` を取得。
- `programs/tools/scripts/perf_ab.py` — 2 つのビルド／スレッド設定を **ABBA 交互**に走らせ、配対比の中央値で高速化率を出す。絶対時間は他セッションとの共有で揺れるため、速度の証拠はこちらの paired 値を用いる。
- `programs/CMakeLists.txt` — `perf_bench` タゲットと `perf_bench_smoke`（`--nx 16 --ny 12 --steps 3`、LABEL `perf`）を追加。

### 基準値（`taskset -c 18-23,42-47` ＝ NUMA node3・物理 6 コア）

| 条件 | ms / 単位 | min–max | `residual_checksum` | `state_checksum` |
|---|---|---|---|---|
| `residual` 256×96（24576 cells / 98656 faces）100 steps × 5 | **29.051** | 28.922–29.454 | 1.639923799847e+01 | 2.54916895206e+09 |
| `lusgs` 128×64（8192 cells）300 steps × 3 | **12.460** | 12.432–12.471 | 4.939080422383e+01 | 8.49676725167e+08 |

- JSON は `results/S5/perf/`（Git 登録しない）。
- **両 run とも `contaminated: true`**。node3 上で他プロセスが cpu20 / cpu22 と SMT 側を消費しており、採取使用率は before 7.5 / after 5.7 パーセント（閾値 5 パーセント）だった。数値の再現性は良い（`lusgs` の spread 0.3 パーセント）が、速度の絶対値は参考扱いとし、採用判断は `perf_ab.py` の paired 値と `checksum` 一致で行う。

### ノイズフロア（同一バイナリ A = B、`residual` 128×64、100 steps × 3、4 rounds）

- `speedup_median` **0.9977**、`speedup_min` 0.9629、`speedup_max` 1.0313（run 内 spread 約 5.7 パーセント）。`checksum_equal: true`。
- 運用規則: **絶対値 3 パーセント未満の「改善」は申告しない**。改善として報告する場合は必ず非汚染の paired 比較（`speedup_min > 1`）を添える。

### 検証

- `ctest --test-dir build` = **8/8 pass**（Gate 4 本 + verification 3 本 + `perf_bench_smoke`）。`build/perf_bench --mode residual --nx 16 --ny 12 --steps 3` は exit 0。
- 再現コマンド: `python3 programs/tools/scripts/perf_run.py --cores 18-23,42-47 --out results/S5/perf/<name>.json -- --mode residual --nx 256 --ny 96 --steps 100 --repeats 5`
- 既知の pytest 失敗 3 件（`test_checksums_format.py`、`datasets/CHECKSUMS.sha256` 未存在）は main でも再現する元からの失敗で、本タスクとは無関係（ユーザー承認済み）。

## 2026-11-19: 計算高速化 Task 2・3 — 確保の定常化と状態変換の一元化

### 変更内容（数値はビット一致のまま）

- **Task 2**（コミット `74276ae`）: 呼出ごとに行われていたヒープ確保を再利用バッファへ移した。
  - `ResidualWorkspace` に `cell_scratch_a` / `cell_scratch_b`（`n_cells`）を追加。`resize()` で確保し `clear()` では消さない（使用前に部品が埋め直す契約）。`SteadyLocalTimeTerm` の `max_spec` と `UniformTimeTerm` の `sum_spec` をここへ移す。
  - `VenkatakrishnanLimiter` の `q_min` / `q_max` / `eps3` を `mutable` メバへ（`k_ == 0` のときは明示的に 0 クリア）。
  - `GmresSolver` の `V_` / `H_`（`vector<vector<double>>`）を平坦 1 本 `vbuf_`（`(m+1)*n`）/ `hbuf_` に変更。必要個数が増えたときだけ再確保し、各 restart で使用範囲を 0 クリア（Review Focus #5 の残値混入を防ぐ）。256×96 で 1 solve 約 355 MB 级の再確保が消失。
- **Task 3**（コミット `0a87883`）: 保存量→基本状態量の変換を残差評価あたり **3 回 → 1 回** に集約。
  - `EquationSystem::evaluate` が `prim_` を 1 回だけ作り、`std::span<const Primitive>` として `InviscidTerm` → `BoundarySet` → `ViscousTerm` へ渡す（呼出順は従来どおり）。
  - `Reconstructor` / `InviscidTerm` / `ViscousTerm` のシグネチャに `prim` を追加し、部品内の `to_primitive_batch()` とメンバ `prim_` を除去（`n_cells` 分の `Primitive` バッファ 3 本が不要に）。`prim.size() == n_cells` の検査を追加。

### 一致確認（before = 各タスク着手時のソースを /tmp に展開してビルド）

4 条件（`residual 64×48` / `residual 128×64` / `lusgs 64×48` / `newton 48×36 gmres-max 80`）で
`residual_checksum` / `state_checksum` / `residual_l2` / `matvecs_last_step` が**すべて完全一致**。
Newton 経路は GMRES の平坦バッファ化を通すための実測（48×36・warm 20・5 step・`matvecs 81` 一致）。

### 累積の速度効果（ABBA paired・`perf_ab.py`・node3 固定・baseline = Task 1 時点バイナリ）

| 条件 | speedup median | min | max | checksum |
|---|---|---|---|---|
| `residual` 256×96（100 steps × 3、4 rounds） | **1.0377** | 1.0271 | 1.0573 | 一致 |
| `lusgs` 128×64（200 steps × 2、4 rounds） | **1.0423** | 1.0197 | 1.0573 | 一致 |

- 両条件とも 4 ラウンドすべて `speedup > 1`。ノイズフロア（§前の表: median 0.9977・min 0.9629）に対して有意。
- JSON: `results/S5/perf/ab_task3_vs_baseline_residual_256x96.json`、`ab_task3_vs_baseline_lusgs_128x64.json`（非登録）。
- 絶対時間: `residual` 256×96 が 29.05 → 27.7 ms/eval（この run では A=29.1 / B=27.7 相当）。
- 効果は「無駄除去」の初期段階としては预期どおりの 4 パーセント级。本命は Task 6・7 の面/セルループ並列化と Task 10 の $Jv$ 削減。

### 検証

- `ctest --test-dir build` = 8/8 pass（Task 2・3 各自）。`pytest`（`programs/tools`）= 20 passed / 3 failed（3 件は main でも再現する既知失敗）。

## 2026-11-19: 計算高速化 Task 4 — 面基本状態量の再利用（許容差タスク）

### 変更内容

- 再構成部品（FirstOrder / Upwind4 / MUSCL）が、面の保存量 `qL/qR` に加えて**作り終えた面の
  基本状態量** `wL_out` / `wR_out` を返すようになった。MUSCL・Upwind4 は `finish_and_check`
  済みの `Primitive` を保存、FirstOrder は `prim[cell]` をそのまま使う。境界面スロットは未使用。
- `InviscidFlux::compute_faces` は `wL` / `wR` の span を受け取り、Roe / Rusanov / Central の
  カーネルは面あたり 2 回の `gas.to_primitive(...)` を呼ばない。境界用の `evaluate_single`
  は従来どおり内部で変換するため、**境界流束・BC 経路はビット一致のまま**。

### 数値一致（before = Task 3 完了時のソースを /tmp に展開してビルド）

| 条件 | 相対差（`residual_checksum` / `state_checksum` / `residual_l2`） |
|---|---|
| `residual` 64×48・固定状態 20 評価 | **0 / 0 / 0（ビット一致）** |
| `residual` 128×64・固定状態 50 評価 | **0 / 0 / 0（ビット一致）** |
| `lusgs` 64×48・100 steps | 1.5e-11 / 3.7e-16 / 5.6e-13 |
| `newton` 48×36・warm20 5 steps | 3.9e-05 / 4.5e-10 / 6.4e-05（`matvecs 81/81`） |

- 固定状態の 1 残差評価は 2 条件とも**完全一致**で、計画の目標 `<=1e-12` を超過達成した。
- lusgs / newton の多段反復経路に残った差は、MUSCL 再構成の完成済み Primitive を流束へ渡す
  ことで `finish -> to_conservative -> to_primitive` の往復丸めが 1 段消えたことによる ulp 差が、
  反復と GMRES で増幅した結果である。数値離散の変更ではなく計画どおりの許容差タスクで、
  Gate 4 本・`ctest` 8/8 pass、`aborted` なし・GMRES 反復数も同一。

### 速度実測（ABBA paired・4 rounds・node3 固定）

| 比較 | 条件 | speedup median | min | max |
|---|---|---|---|---|
| Task 4 単独（before = Task 3 時点） | `residual` 256×96 | **1.102** | 1.074 | 1.114 |
| Task 4 単独（before = Task 3 時点） | `lusgs` 128×64 | **1.056** | 1.037 | 1.099 |
| **累積（before = Task 1 時点 baseline）** | `residual` 256×96 | **1.145** | 1.136 | 1.148 |

- 単独・累積とも 4 ラウンドすべて `speedup > 1`。ノイズフロア（median 0.998・min 0.963）に対し有意。
- `lusgs` の paired 比較は上記の丸め差で `checksum_equal: false` になるため、速度の証拠として
  引用しつつ、数値の一致判定は上の固定状態 2 条件（完全一致）を使う。
- 絶対時間: `residual` 256×96 が baseline 29.05 → 25.4 ms/eval 相当。

### 検証

- `ctest --test-dir build` = 8/8 pass。JSON は `results/S5/perf/task5/`、
  `ab_task4_residual_256x96.json` / `ab_task4_lusgs_128x64.json` /
  `ab_task4_vs_baseline_residual_256x96.json`（いずれも非登録）。

## 2026-11-19: 計算高速化 Task 5 — 勾配ステンシルの重複実装解消（ビット一致）

### 変更内容

- 新規 `grad/ls_stencil.hpp/.cpp` に最小二乗勾配の幾何部品（`LsStencil`・
  `sym3_pseudoinverse`・`build_ls_stencils`）を集約した。従来 2 箇所にあった
  Jacobi 擬似逆（`gradient_evaluator.cpp` の `jacobi_sym3_pinv` と
  `reconstructor.cpp` の `sym3_pseudoinverse`）は演算順序まで同一の転載で 1 実装に統合。
- `LeastSquaresGradient` と `MusclReconstructor::ensure_cache` の両方が
  `build_ls_stencils` を参照するようになった（隣接列挙順・オフセット定義
  `d = (x_face - x_cell) + (x_other - x_other_face)`・ATA 組み立て順は既存と同一）。
- 挙動の揃え方: 周期ペアの `cell_a == cell_b`（自己隣接）は gradient 側の既存動作どおり
  ステンシルから除外した。MUSCL 側は従来これを ATA に含め適用時 `cells[k] == c` で
  スキップしていたが、除外前後で ATA の寄与は厳密に 0 のため数値不変（全テストメッシュに
  自己隣接周期ペアは存在しないことを確認済み）。ランタイムの自己隣接ガードは維持。

### 数値一致（before = Task 4 完了時 HEAD を /tmp に展開してビルド）

| 条件 | 結果 |
|---|---|
| `residual` 64×48・128×64（固定状態） | 3 値とも**ビット一致** |
| `lusgs` 64×48・100 steps | 3 値とも**ビット一致** |
| `newton` 48×36・GMRES 81 matvecs 同一 | 3 値とも**ビット一致** |

- 純リファクタでステンシルデータの丸めが一切変わらないため、Task 4 まで増幅差の残った
  lusgs / newton も含め全条件完全一致となった。

### 速度実測（ABBA paired・4 rounds・node3 固定）

- `residual` 256×96: speedup median **1.005**（min 1.004）— ノイズフロア内で、
  ±3% 未満のため高速化としては申告しない（退行なしの確認のみ）。
- 本タスクの目的は maintainability（重複 197 行削除・新規 159 行）と、Task 6 以降の
  並列化で勾配ステンシル構築を 1 箇所で修正できること。

### 検証

- `ctest --test-dir build` = 8/8 pass。全変更ファイル 500 行未満（最大 reconstructor.cpp 343 行）。
- JSON は `results/S5/perf/task5/`（before/after 8 本・`ab_task5_residual_256x96.json`、非登録）。

## 2026-11-19: 計算高速化 Task 6 — 非粘性流束の 2-pass 化と OpenMP 並列化（ビット一致）

### 変更内容

- `core/parallel_for`（新設）: `max_threads()`（解決順 `RANS_THREADS` → `OMP_NUM_THREADS` →
  アフィニティ内**物理コア数** → OpenMP 既定）、`effective_threads(n)`（1 スレッド最低
  `kMinTasksPerThread=4096` 件まで減らす）、`parallel_for`（std::function 版＋ホットループ用
  テンプレート版）。OpenMP 不在構成では逐次ループにフォールバック。
- `RoeFlux`/`RusanovFlux`/`CentralFlux` の `compute_faces` を 2-pass 化:
  pass 1 は面ごとの独立評価を `ws.face_flux[idx]` へ書くだけ（`parallel_for`）、
  pass 2 は `ResidualWorkspace::accumulate_interior_to_cells()`（CSR: セル別面一覧、
  内面 face id 昇順→周期ペア出現順）で従来と**同一の加算列**をセル別に実行。
  周期ペアは face_a の流束のみ保存し、cell_a 加算/cell_b 減算を集約側で行う（寄与 1 度きり）。
- 並列ループ内の `NonPositiveState` 等は `std::atomic_flag`＋`std::exception_ptr` に退避し
  ループ後に再送出（OpenMP 領域から例外は直接送出できないため）。
- `clear()` の `face_flux` 0 化は撤去（毎評価 n_faces×40B の無駄 memset。集約が読む面は
  流束カーネルが必ず書く契約）。
- `CMakeLists.txt`: `find_package(OpenMP)` → PUBLIC リンク＋`RANS_HAVE_OPENMP` 定義。

### 設計判断（計画書からの変更 2 点・理由）

1. **既定スレッド数**: 計画書は「既定 1」だが、集約がスレッド数非依存・ビット一致であることが
   実証できたため OpenMP 既定へ変更。ただし論理 CPU 数（SMT 12 スレッド）を既定にすると
   256×96 で **0.864×** の減速（SMT シスコア同居）を測定したため、既定は
   **アフィニティマスク内の物理コア数**（sysfs `thread_siblings_list` 走査・起動時 1 回）とした。
   単一スレッドで測りたい場合は `RANS_THREADS=1`。
2. **小メッシュの過剰スレッド化**: 128×64 で 12 スレッド（t12 15.7ms vs t1 8.9ms）の悪化を
   測定。`effective_threads`（4096 件/スレッド未満なら減スレッド）で対策し、以降は
   既定動作で小メッシュ退行なしを確認。

### 数値一致（before = Task 5 完了時 HEAD `0d79e45` を /tmp に展開してビルド）

| 条件 | 結果 |
|---|---|
| `residual` 64×48・128×64（固定状態） | 3 値とも**ビット一致** |
| `lusgs` 64×48・100 steps | 3 値とも**ビット一致** |
| `newton` 48×36・GMRES 81 matvecs 同一 | 3 値とも**ビット一致** |
| `residual` 128×64・スレッド数 1/2/3/6/12 | 全チェックサム**完全一致**（スレッド数非依存） |
| `clear()` 0 化撤去後・既定スレッド変更後 | 上記 4 条件を再確認、全ビット一致 |

### 速度実測（ABBA paired・node3=18-23,42-47 ピン・external load 4–8 のため paired 運用）

probe 内訳（512×192・t1・一時計測コード、撤去済み）: inviscid ≈83ms/eval
（recon ≈54・flux ≈29）、viscous ≈13、bc ≈0.3 → Task 6 の対象は flux のみ。

| 比較 | メッシュ | median | min–max |
|---|---|---|---|
| 既定（物理 6）vs Task 5 | 512×192 | **1.032×** | 1.028–1.044 |
| 既定（物理 6）vs Task 5 | 256×96 | 0.983× | 0.982–1.009 |
| t6 vs t1（同一バイナリ・GOMP 物理 6 ピン） | 512×192 | 1.044–1.094× | — |

- flux 部だけの内訳では 29→20ms/eval（t6）で約 1.45×。全体が recon 優位（65%）のため
  見かけのspeedupは上記どまり。**Task 7 以降で recon/viscous を並列化すれば効果が直る**。
- 256×96 の −1.7% は ±3% 未満かつ face_flux staging の余剰メモリトラフィック（40B×面数
  の書込+読出）が並列利得を上回る規模効果として説明でき、容認（タスク目的は Task 7〜10 の
  並列化基盤）。SMT 同居 12 スレッド構成（0.864×）のみ明確な退行として回避する。

### 検証

- `ctest --test-dir build` = 8/8 pass。
- `s5_navier_gate` セクション 7 を追加（Task 6 Step 5 のピン）:
  (a) 全面周期 128×64＋一様状態で残差総和が 1e-10×scale 以内（周期寄与の重複/欠損検出）、
  (b) 6 スレッド領域で `wR.rho=-1` → `ErrCode::NonPositiveState` が呼び出し元へ伝播。
- 計測 JSON: `results/S5/perf/task6/`・`ab_task6_*.json`（非登録）。

## 2026-11-19: 計算高速化 Task 7 — 粘性・勾配・再構成・時間項のループ並列化（ビット一致）

### 変更内容

- `ResidualWorkspace` に `face_flux_visc` と `accumulate_viscous_to_cells()` を追加
  （Task 6 の CSR 集約キャッシュを共用し、符号規約のみ逆: owner `-=` / neighbour `+=`。
  `clear()` では 0 化しない — 集約が読む面は粘性カーネルが必ず書く契約）。
- `ViscousTerm::accumulate()` の内面ループを 2-pass 化し面単位 `parallel_for` 化。
  周期ペア（件数小・集約順の定義）と境界 BC 適用は逐次保留。
- `LeastSquaresGradient::compute_gradients` のセルループ、`MusclReconstructor` の
  セル勾配ループと面外挿ループ（recon ≈54ms/eval の本命）、`Upwind4Reconstructor`・
  `FirstOrderReconstructor` の面ループを `parallel_for` 化（例外は exception_ptr 退避→再送出）。
- `SteadyLocalTimeTerm` のセル別 Δt ループを並列化。面→セル最大集約と `dt_min` の
  昇順 fmin 走査は逐次のまま（集約順の定義側。Task 7 計画 Review Focus #3/#5 準拠）。
- `VenkatakrishnanLimiter` の minmax／phi 更新は計画どおり逐次保留（同一セルへ複数面が
  書き込む shared reduction のため、並列化にはセル別面一覧への変更が必要＝次工程以降）。

### 数値一致（before = Task 6 完了時 HEAD `5be400b` を /tmp に展開してビルド）

| 条件 | 結果 |
|---|---|
| `residual` 64×48・128×64（固定状態） | 3 値とも**ビット一致** |
| `lusgs` 64×48・100 steps | 3 値とも**ビット一致** |
| `newton` 48×36・GMRES 81 matvecs 同一 | 3 値とも**ビット一致** |
| `lusgs` 256×96・スレッド数 1/2/3/6（並列経路発火規模） | 全チェックサム**完全一致** |

- 並列化した全ループは「出力がセル別・面別に一意」な箇所のみ。加算列は従来の
  面優先順（内面 face id 昇順→周期ペア出現順）を CSR で再現しているため無変更。

### 速度実測（ABBA paired・node3=18-23,42-47 ピン・before=Task 6 完了時バイナリ）

| 比較 | メッシュ | median | min–max |
|---|---|---|---|
| 既定（物理 6）vs Task 6 | residual 256×96 | **1.357×** | 1.313–1.385 |
| 既定（物理 6）vs Task 6 | lusgs 256×96 | **1.259×** | 1.195–1.278 |
| 既定（物理 6）vs Task 6 | residual 512×192 | **1.305×** | 1.286–1.351 |

- Task 1 ベースラインからの累積: residual 256×96 が 29.05→19.12 ms/eval = **1.519×**。
- Task 6 で効果の小さかった流束 2-pass 化は、recon（65%）が並列化されたことで
  全体効果として発現（流束 1.45××recon 並列化の合成）。

### 検証

- `ctest --test-dir build` = 8/8 pass。
- 計測 JSON: `results/S5/perf/task7/`・`ab_task7_*.json`（非登録）。

## 2026-11-19: 計算高速化 Task 8 — GMRES 線形代数の並列化（opt-in・既定 OFF）

### 変更内容

- `GmresConfig::parallel_reductions`（既定 false）を追加。true のとき `solve()` 内の
  線形代数を並列化:
  - `dot`: 固定順序ブロック部分和（4096 要素/ブロック、部分和は昇順に 1 本合成）。
    分割・合成順は長さ n だけで決まり**スレッド数に依らない**が、丸め順序が
    直列 1 本ループと**一致しない**（= Arnoldi の収束経路が変わりうる）。
  - `axpy` / ベクトルスケーリング（v0 正規化・vnext 生成）/ 残差更新 `r=b-Jv` は
    要素別に一意なので並列化しても直列とビット一致。
- **最低長さガード** `kDotMinParallel=16384`: MGS の内側は dot ごとに OpenMP 領域を
  作るため、小ベクトルではチーム作成が勝つ（48×36 の n=6912 で **0.615×** の退行を
  実測）。ガード未満では直列 1 本ループ（opt-in ON でもビット一致）。
- `NewtonKrylovConfig::gmres_parallel`（既定 false）と perf_bench の
  `--gmres-parallel` / 環境変数 `RANS_GMRES_PARALLEL=1` を追加（ABBA 計測用）。

### 数値一致（before = Task 7 完了時 HEAD `386bb3b` を /tmp に展開してビルド）

| 条件 | 結果 |
|---|---|
| 既定 OFF（4 条件: residual 64×48・128×64 / lusgs 64×48 / newton 48×36） | 3 値とも**ビット一致** |
| opt-in ON・ガード後 48×36（n=6912 < 16384 → 直列フォールバック） | OFF と**ビット一致** |
| opt-in ON・128×96（n=49152 → ブロック dot 発火） | チェックサムは直列と違う（契約どおり）。**matvec 数は不変**（106=106、48×36 も 81=81）で収束経路は安定 |
| ブロック dot 経路のスレッド数非依存（128×96 ON・t1 vs t6） | 全チェックサム**完全一致** |

### 速度実測（ABBA paired・node3 ピン・同一バイナリで env 切替 OFF vs ON）

| 比較 | ケース | median | min–max |
|---|---|---|---|
| ON / OFF | newton 128×96・gmres-max 120 | **1.244×** | 1.235–1.280 |
| ON / OFF | newton 48×36・ガード後 | 0.989×（±3% 内＝無退行） | 0.864–0.991 |

### 判定（計画 Task 8 Step 3）

- GMRES 支配の大きいケース（n≥16k・GMRES イテレーション多数）で 1.24× の改善。
- matvec 数は両ケースで不変だが、丸め順が変わる設計のため**既定は OFF を維持**
  （opt-in のみ）。小メッシュでは中立〜不利なので、ON は GMRES 支配ケースに限定して
  使うこと。基準の自己緩和ではなく、既定動作を従来とビット一致に固定した判断。

### 検証

- `ctest --test-dir build` = 8/8 pass（gate/blasius は既定 OFF のため経路不変）。
- 計測 JSON: `results/S5/perf/task8/`・`ab_task8_*.json`（非登録）。

## 2026-11-19: 計算高速化 Task 9 — Line-SGS 前処理の壁法線列並列化（opt-in・既定 OFF）

### 変更内容

- `LineSgsPreconditioner::set_parallel_columns(bool)`（既定 false・opt-in）を追加。
  true のとき (1) `build()` の列組立＋Block-Thomas 分解ループ（列数 nx、1 列
  ≈ 10^5 flops の重いタスク）と (2) `streamwise_sgs=false` の `apply_raw()` の壁法線
  列求解を列単位 `parallel_for_heavy` で並列化する。
- **streamwise（既定）の x 方向前後進 Gauss-Seidel は列が結合するため逐次保留**
  （計画どおり。x 方向の並列化は B3/波面または Task 10 の接線線形側で扱う）。
- 従来 mutable メンバだった `line_work_/line_rhs_scratch_/line_sol_scratch_/
  b_l_u_scratch_` を `.cpp` の `thread_local LineScratch`（スレッド別）へ移行。
  共有 mutable スクラッチは列並列時のデータ競合源であり、列内の演算順序は
  従来と完全に同じまま競合だけを除去した。
- `parallel_for_heavy()` を `parallel_for` に追加（`kMinTasksPerThread=4096` の
  減スレッドヒューリスティクスは 1 件が重い列求解で誤作動するため適用しない）。
- `NewtonKrylovConfig::line_parallel`（既定 false）と perf_bench の
  `--line-parallel` / 環境変数 `RANS_LINE_PARALLEL=1` を追加（ABBA 計測用）。
  前処理器が `LineSgsPreconditioner` のときだけ有効化（BlockJacobi フォールバック不変）。

### 数値一致（before = Task 8 完了時 HEAD `3f93f18` を /tmp に展開してビルド）

Task 8（GMRES dot）と違い、**列並列は丸め順序を変えない**（列が互いに独立で
列内 Thomas の演算順も不変）ため、opt-in ON でもビット一致を要求できた:

| 条件（48×32 flat plate・Lcg 固定 rhs） | 結果 |
|---|---|
| streamwise ON × 列並列 OFF（逐次参照値 $P^{-1}y$ と比較） | **ビット一致** |
| streamwise ON × 列並列 ON | **ビット一致**（build 列分解のみ並列） |
| streamwise OFF × 列並列 OFF / ON | 参照値と**ビット一致** |
| 列並列 ON のスレッド数非依存（t1 vs t6・streamwise ON/OFF 両方） | **ビット一致** |
| perf_bench 既定 OFF 4 条件 vs before | 3 値とも**ビット一致**（mutable→thread_local 移行のみ） |
| ABBA paired の `checksum_equal`（両ケース） | **true** |

### 速度実測

probe 単体（128×96・RANS_THREADS=6・同一バイナリで par0/par1 切替）:

| ループ | OFF | ON | 比 |
|---|---|---|---|
| build（列組立＋Block-Thomas 分解） | 22.63 ms | 14.33 ms | **1.58×** |
| apply（streamwise OFF: 列求解のみ） | 0.375 ms | 0.073 ms | **5.13×** |
| apply（streamwise ON: x-GS 逐次） | 1.183 ms | 1.171 ms | 中立（設計どおり逐次） |

paired ABBA（node3・同一バイナリ env 切替・`newton` モード）:

| ケース | median | min–max |
|---|---|---|
| newton 128×96（GMRES 支配） | 1.018× | 0.992–1.028 |
| newton 48×36 | 1.003× | 0.996–1.081 |

### 判定（計画 Task 9 Step 3）

- 列並列そのものは build 1.58×・apply 5.13× の実効があるが、既定の newton 配線
  （streamwise ON）では 1 step あたり build 1 回・apply は x-GS 逐次のままのため、
  end-to-end では ±3% 以内（中立）に留まる。**基準の誇張申告はしない**。
- 既定 OFF を維持（既定は従来と完全同一コード経路）。streamwise apply の逐次性が
  newton 前処理コストの主残存であり、そこは Task 10（$Jv$ 接線線形）〜 B3（波面
  Line-SGS）の領域と判断して本 Task では計画どおり逐次保留とする。
- 数値リスクゼロ（全条件ビット一致）なので、列並列 ON を使った運用
  （`--line-parallel` / `RANS_LINE_PARALLEL=1`）は直ちに可能。

### 検証

- `ctest --test-dir build` = 8/8 pass。
- 計測 JSON: `results/S5/perf/task9/`・`ab_task9_*.json`・
  `results/S5/perf/task9/probe_timing_128x96.txt`（非登録）。

## 2026-11-19: 計算高速化 Task 11（プローブ駆動の追加発見）— VK リミッタのセル別 CSR 並列化（ビット一致・既定 ON）

### 動機（Task 10 用のコスト分解プローブで発覚）

Task 10（$Jv$ 接線線形化）の実装前に、1 残差評価（= FD matvec）の部品別実測
（/tmp/opencode/task10_probe、perf_bench newton と同一構成 muscl/roe/κ=1/3・laminar・
flat plate 128×96・RANS_THREADS=6・node3）を行うと、`compute_limiters`（VK）が
**逐次ループのまま eval の 27.5%（3.29/11.98 ms）**を占めていた。流束 Roe は 17.9%
で、B1 の当初想定（流束主体）と逆の偏りだった。

### 実装

- `VenkatakrishnanLimiter::compute_limiters` の (1) 近傍 min/max gather と
  (2) 面毎 φ fmin 減約を、**追加順を直列版と完全一致させたセル別 CSR**
  （内面昇順 → 周期ペア出現順 → 境界面昇順）に作り替え、セル単位 `parallel_for_heavy`
  で並列化。fmin/fmax の適用順がセルごとに逐次版と同一なので**スレッド数非依存・
  ビット一致**（Task 6/7 と同じ集約順序保全方式）。
- CSR は 1 メッシュ 1 回構築（`ensure_cache` は pointer+n_cells+n_interior_faces
  一致で再利用 — MusclReconstructor と同パターン）。
- 初期化・η³ ループ（cbrt）も同ループに統合し、3 ループとも `parallel_for_heavy`
  を使用。`parallel_for` の減スレッドヒューリスティクス（4096 件/スレッド）は
  1728 セル級で 0 スレッド扱い→逐次となり CSR 間接化分だけ 2.7% 退行した
  （48×36 newton で ABBA 全ラウンド 0.96–0.98× を実測して検出）。1 セルあたり
  200–500 ns の中重量タスクは同ヒューリスティクスの想定外なので Task 9 の
  `parallel_for_heavy`（ヒューリスティクス非適用・同じビット一致契約）へ寄せた。
- `parallel_for_heavy` に std::function を迂回するテンプレート版を追加
  （`parallel_for` の既存テンプレート版と同型。評価あたり 3 回の間接呼び出し回避）。

### 数値一致

- `ctest --test-dir build` = 8/8 pass（ゲートは記録済み固定チェックサム照合）。
- perf_bench 4 条件（residual 64×48 / 128×64・lusgs 64×48・newton 48×36）の
  residual/state checksum と L2 が before(HEAD `8e0f0e2`) ビルドと**ビット一致**。
- ABBA paired 全ケース `checksum_equal = true`。

### 速度実測（ABBA paired・node3・A=before / B=after・rounds 4）

| ケース | median | min–max |
|---|---|---|
| residual 256×96 | **1.426×** | 1.391–1.521 |
| newton 128×96 | **1.242×** | 1.225–1.246 |
| residual 48×36 | **1.172×** | 0.930–1.224（1 ラウンドは外乱） |
| newton 48×36 | **1.104×** | 1.005–1.189 |

部品別（128×96・同一バイナリ probe・6 スレッド）: eval 合計 11.98 → 7.64 ms
（**1.57×**）、limiter 3.29 → 0.60 ms（5.5×）、recon 全体 7.61 → 3.22 ms。

### Task 10（B1）への影響（コストモデル更新）

1 残差評価（128×96）の内訳は now: recon(勾配15+extrap) ≈ 2.62 ms (34%)、
Roe 流束 ≈ 1.97 ms (26%)、limiter 0.60 ms (8%)、time_term 0.28 ms、粘性勾配 0.16 ms、
BC 合計 ≈ 0.2 ms、プリミティブ 0.24 ms。B1 のハイブリッド $Jv$ は
「流束 1 回 + 線形要素のみ」で理論上限 ~40% まで削れる設計だが、リミッタ並列化で
end-to-end の主残存は recon 勾配+extrap と流束そのものに移った。

### 検証・再現

- probe 由来: `/tmp/opencode/task10_probe/`（非登録、breakdown_*.txt あり）。
- 計測 JSON: `results/S5/perf/ab_task11_*.json`（非登録）。

## 2026-11-19: Task 10（B1: $Jv$ 接線線形＋限定 FD）— 実装前のコストモデル再検証と保留判定

計画 Task 10 Step 2（`jacobian_vector_kernel.*` 実装）に着手する前に、Task 11 で
導入した部品別プローブ（128×96・MUSCL(κ=1/3,VK)/Roe・laminar・6 スレッド・node3）で
FD matvec（= 1 残差評価 7.64 ms）の内訳を測った結果を設計判断に使う。

### 測定点（1 eval あたり）

| 部品 | ms | share | 接線化で省けるか |
|---|---|---|---|
| recon LS 勾配(15)+面外挿 | 2.62 | 34% | 勾配は線形写像そのもの（apply も同コスト）。外挿も線形部再計算で同コスト |
| Roe 流束 | 1.97 | 26% | 凍結 `|Ā|` 凍結接線は d\|Ā\|ΔQ 項が落ちて FD と O(1) 乖離 → 1e-6 ゲート不可視通過のため面毎 FD 相当（≈再計算 1×）が必要。解析 Roe Jacobian（Roe 平均の微分込み）は工数・リスク大 |
| VK リミッタ | 0.60 | 8% | prepare で凍結可。ただし φ 活性セルでは dφ/dQ·v を落とすので FD と O(1) 乖離 → 活性セルは FD fallback（=再計算）が必要で、 savings は φ≡1 領域のみ |
| time term + prim + 粘性勾配 + 集約 + BC | 0.99 | 13% | 線形/局所なので再計算と同コスト |
| 粘性面・mu 評価 | ≈1.4 | 18% | laminar+定数粘性では線形部のみ。Sutherland/SA では局所 FD が必要 |

### 判定（正直な見積り）

- FD matvec は既に 1 評価のみ（`rbase_` 再利用済み）。HybridTangent の apply が
  1e-6 一致を満たすには勾配・流束・外挿を実質再計算することになり、理論的な節約は
  「limiter 凍結が安全な領域」+「viscous 係数局所化」で **matvec の ~10–20%、
  Newton step では ~10%（1.1× 前後）**にとどまる。当初設計（docs/s5_perf_design.md §5 B1、
  「Newton step で 10〜30 倍」）は Task 6/7/11 前の逐次コストを前提としており、
  **測定の結果、前提が成立しなくなった**。
- 一方、リミッタ凍結や `|Ā|` 凍結のような「打切り誤差」を伴う近似 Jv は、GMRES の
  反復数・線形探索の受け入れ判定（slope/lin_res）経由で収束経路を変えうるため、
  基準（FD と相対 1e-6）を緩める判断は AGENTS 規則上**人間の承認対象**。

### 処置

- Task 10 の Step 1〜5 は**未チェックのまま保留**（計画書に保留注記）。
- 次善として同一コストモデルで費用対効果が確認済みの B3（Line-SGS streamwise の
  波面並列化: apply 逐次部の除去）と、opt-in 運用中の GMRES 並列（`RANS_GMRES_PARALLEL=1`・
  128×96 newton で追加 1.30×）を優先する。

## 2026-11-19: Task 10（B1: $Jv$ 接線線形＋限定 FD）— 中止確定（ユーザー承認）

- **決定**: 2026-11-19、ユーザー承認により中止（不採用で閉じる）。
- **根拠**（実装前のコストモデル再検証・`docs/s5_implementation.md` Task 10 節）:
  FD matvec（7.64 ms）のうち 1e-6 一致を保ちながら省けるのは limiter 凍結相当の
  ~8% のみ。勾配・外挿・Roe 流束・粘性は連鎖律でも再計算が必要で、end-to-end の
  Newton step では ~1.1× の見込みにとどまる（当初設計の 10〜30× は前提崩壊）。
- **基準緩和の拒否**: Roe $\lvert\bar A\rvert$ 凍結や limiter $\varphi$ 凍結は FD と
  O(1) 乖離となり GMRES 反復数・線形探索受け入れ判定を媒介して収束経路を変えるため、
  1e-6 基準を緩める判断は人間の承認対象。本決定では緩和しない。
- **影響**: コード変更なし。Newton 収益は既定 1.24×（opt-in GMRES 併用 ~1.6×）を維持。
  高速化プログラム完了。

## 2026-11-19: 計算高速化 Task 13 — LU-SGS スイープグラフの CSR 化と周期面判定の O(B×P) 修正（ビット一致・既定 ON）

### 動機

production 既定ソルバ LU-SGS の 128×96 step=15.06ms のうち eval 6.94ms を除く
~8ms がスイープ群（対角集約・前進・後退）の見積もりだった（B3 の前段として
vector<vector> の定数コストを CSR で削る狙い。加算順はセル単位で不変なので
ビット一致枠）。

### 過程（回退を実測して根本原因へ至った経緯）

1 回目の CSR 実装（追加順・走査ロジックは正しい・ビット一致）は ABBA で
**かえって大幅な回退**（lusgs 256×96 median **0.704×**・128×96 0.882×・64×48 1.00×）を
実測。perf record は perf_event_paranoid=4 で使用不可のため、`step()` 内と
`ensure_cache()` に一時タイマを挿入して分解した（数値不変・計測後除去済み）:

| フェーズ (256×96) | before | CSR 1 回目 |
|---|---|---|
| 対角集約 | 0.59 ms | 0.17 ms |
| 前進スイープ | 0.91 ms | 0.87 ms |
| 後退スイープ | 0.87 ms | 0.85 ms |
| キャッシュ再構築 1 回 | **587 ms** | **1180 ms** |

再構築が支配的であり、しかも CSR 2 パス目がコストを倍増させていた。真因は
**周期面判定の O(B×P) 線形走査**: 境界面ごとに `periodic_pairs` 全体を舐める
旧来ロジックで、flat plate は z 周期（`periodic_axes={F,F,T}`, nz=1）のため
ペア数 P=n_cells、境界面 B≈2n_cells → 256×96 で 49856×24576 ≈ 1.2×10^9 回
≒ **0.6 秒/再構築 1 回**（HEAD 時点から存在した既存の欠点。CSR は 1 パス目にも
同じループを書いたため 2 倍化した）。`measure_lusgs` は repeat ごとに
LusgsIntegrator を再生成するため、steps/repeat が小さいベンチで特に高くついた。

### 実装

- `ensure_cache` の周期面判定を**ビットマップ O(P+B)**（面 index → uint8）へ置換。
  判定結果は従来と同一 → 追加順・加算順・結果はビット一致のまま。
- `lower_/upper_/cell_faces_`（vector<vector>）を **CSR**（`lower_off_/lower_data_` 等・
  2 パス構築、追加順=内面昇順→周期ペア出現順→境界面昇順で従来と完全一致）へ。
- 走査は `for (e = off[c]; e < off[c+1]; ++e)`。per-cell の寄与順不変 →
  スレッド数非依存・ビット一致（将来のレベル並列化の下地にもなる）。

### 数値一致

- `ctest --test-dir build` = 8/8 pass。
- perf_bench 4 条件の residual/state checksum・L2 が基準 JSON と**ビット一致**。
- ABBA paired 全ケース `checksum_equal = true`。

### 速度実測（ABBA paired・node3・A=before(`9645e37`) / B=after・rounds 5・median [min–max]）

| ケース | median | 備考 |
|---|---|---|
| lusgs 256×96 (40steps×3) | **1.869×** [1.66–2.15] | A=33.71 → B=17.85 ms/step。再構築 0.6s/repeat が消える効果が主 |
| lusgs 128×96 (60steps×3) | **1.285×** [1.26–1.29] | A=12.18 → B=9.51 ms/step |
| lusgs 64×48 (200steps×3) | 1.027× | 定常寄与（対角 0.4ms/step 相当）に薄まった再構築分 |
| lusgs 48×36 (300steps×3) | 1.009× | 同上 |
| newton 128×96 | 1.005×（中立） | Newton の hot path は Line-SGS 前処理で LU-SGS integrator を通らない（想定通り） |

ステップ数あたりに収斂する定常改善は 対角集約 0.59→0.17ms・スイープ ±0（CSR
自体は小さいが、再構築 O(nc²) 除去はソルバ生成ごと（短時間実行・restart 多発運用）に
効く固定利得）。B3（スイープの波面並列）は前進/後退の GS 依存が本体なので
引き続き opt-in 候補として分離して検討する。

### 検証・再現

- 一時タイマによる分解ログ（256×96・40steps×3）: before cache_build=612ms/回,
  CSR 1 回目=1180ms/回, 周期ビットマップ後 ≪1ms。
- 計測 JSON: `results/S5/perf/ab_task13_*.json`（非登録。1 回目 CSR の回退測定も
  同名的に上書き済みだが上表に残す）。

## 2026-11-19: 計算高速化 Task 14 — parallel_for 減スレッド閾値 4096→512（ビット一致・既定）

### 経緯（前回の不成立実験の訂正を含む）

同日先に 512 への変更を試みたが、**A/B バイナリ作成手順を誤った**（512 で
リビルドした後の `build/perf_bench` を A にコピーしており A==B の同一バイナリ
だった。median ≈1.00 は自己比較の結果で、この実験は無効）。今回は A を
4096 ビルド（HEAD `8f3aeb1`）、B を 512 ビルドとして `cmp` でバイナリ相違を
確認した上で ABBA をやり直した。

### 実測（ABBA paired・node3・A=4096 / B=512・rounds 5・median [min–max]・全件 checksum_equal=true）

| ケース | median | 備考 |
|---|---|---|
| lusgs 64×48 | **1.388×** [1.30–1.41] | 面 6080/セル 3072 が 4096 ルールで逐次扱いだった |
| lusgs 48×36 | **1.139×** [1.13–1.14] | 同上 |
| residual 48×36 | **1.166×** [1.16–1.19] | |
| newton 48×36 | **1.075×** [1.07–1.09] | |
| lusgs 128×96 | **1.071×** [1.04–1.09] | |
| residual 256×96 | 1.002（中立） | 大メッシュは元から 6 スレッド |
| lusgs 256×96 | 見かけ 1.228× だが A の rounds が 22.2/17.9 と二峰性 | 同一コード経路であり環境外乱。A の速い round ≈ B の速い round（17.9 vs 18.0）で中立と判定 |

### 妥当性

- `effective_threads` の集約順序契約（スレッド数非依存・ビット一致）は不変。
  perf_bench 4 条件が基準 JSON とビット一致、`ctest` 8/8 pass。
- 1 件 ~10-50ns の面/セルループでは 512 件/スレッドでも OpenMP 領域作成（数µs）は
  amortize される（小メッシュ全ケースで正味改善を実測、退行ケースなし）。
- 注: `parallel_for_heavy` を使う VK リミッタ・GMRES 経路は元々この閾値の影響を受けない。

### 検証・再現

- 計測 JSON: `results/S5/perf/ab_task14_mtt512_*.json`（非登録）。

## 2026-11-19: 計算高速化 Task 15 — Roe 接線基底の面キャッシュ（実測で元なし・却下）と B3 波面並列マイクロベンチ（却下）

### Task 15: Roe 接線基底 t1/t2 キャッシュ — 実装・検証済みだが速度が伸びず却下

動機: probe 分解（128×96・`breakdown_128x96_task14.txt`）で `roe compute_faces` が
2.13ms/eval（eval の 31%）。カーネルは面法線 n のみの関数である接線基底
(t1, t2) を評価毎に再計算（分岐 + sqrt + 割り算 3 + 外積）していたため、
1 メッシュ 1 回の面キャッシュ化で 1〜3% を見積もった。

実装（`make_tangent` 抽出で演算順を旧インライン実装と一字一句同一にし、
`RoeFlux::ensure_tangents` が内面 ∪ 周期 face_a のみ構築）はビット一致を達成:
`ctest` 8/8、perf_bench 4 条件が基準 JSON とビット一致
（`results/S5/perf/task9/*_tan15.json`）。

ところが速度は伸びなかった:

- probe 再計測: `roe compute_faces` 2.134→2.171ms。**変化なし**（同一コードの
  `recon` 列が 2.81→2.71ms と動いており、この分解の run-to-run 噪声は ±0.1ms
  ≈ ±4%。roe の差分は噪声内）。
- ABBA paired（node3・A=`35dc00b` / B=キャッシュ版・rounds 5・全件
  `checksum_equal=true`・`results/S5/perf/ab_task15_*.json`）:

| ケース | median 比 | A/B 中央値の比 | 判定 |
|---|---|---|---|
| newton 128×96 | 1.036 [0.957–1.070] | 1579.8→1564.3 = 1.010 | 噪声内（両側バラつき大） |
| residual 256×96 | 1.049 [0.786–1.107] | 12.70→12.57 = 1.010 | B round1 15.63 の外れ値、噪声内 |
| lusgs 128×96 | 1.006 | 8.97→8.93 | ±3% 未満（申告対象外） |
| residual 64×48 | **0.979 [0.977–0.987]** | 1.63→1.67 ms | **狭幅で再現性のある退行** |

数値解析: sqrt+除算は FMA と別ポートでパイプライン化されており、Roe カーネルは
5 波分解の加算・乗算スループット律速のため flop 削減は wall time に乗らない。
代わりに 48B/面の追加ロードストリーム（`tangents_`）がメモリの寄せ書き圧を上げ、
L2 在住の小メッシュ（64×48: 292KB）で −2% の退行として現れた。
**±3% ルールで申告可能な改善なし + 退行 1 ケース**のため、設計書 §6 ルール 4 に
より却下・revert（`git checkout --`、HEAD `35dc00b` へ。撤去後 ctest 8/8・
perf_bench ビット一致再確認済み: `*_revert.json`）。

示唆: Roe/recon の热点は flop 削減では動かない（スループット律速）。既定枠での
次の実測候補は残すところ eval 2.71ms の recon 列だが、同じ失敗モード
（定数演算の除去が wall に乗らない）のリスクが高く、次は opt-in の B3 ではなく
実運用メッシュ（1024×192 級）での B3 再評価か Task 10 判断待ちが妥当。

### B3（LU-SGS / Line-SGS スイープの波面・カラーリング並列・opt-in）— マイクロベンチで却下

設計書 §5 B3 は「既定 OFF」を明記し criteria 変更も不要なので、実装前的に
レベル同期波面の実現可能性をマイクロベンチで測った
（`/tmp/opencode/b3_probe/wave_micro.cpp`・使い捨て・非登録。1 レベル =
平均セル数で実メッシュの依存グラフ統計を模倣。セル作業は euler_jacobian_vec
積立 ~40flops×4 エッジを校正、OMP_NUM_THREADS=6・node3）:

| 相当メッシュ | レベル×/level | 1 レベル作業 | バリア付き並列 | vs 逐次 | バリア無し（理想） |
|---|---|---|---|---|---|
| 256×96（352 レベル×70 cell） | 1.099µs | ~0.8µs | 1.510µs | **0.73×** | 5.78× |
| 128×96（224×55） | 0.849µs | ~0.5µs | 1.506µs | **0.56×** | 5.55× |
| 1024×192 級（512×350） | 5.444µs | ~5.4µs | 2.264µs | 2.40× | 4.91× |

OpenMP バリア ~1.3µs/レベルが 256×96 級までの 1 レベル作業（0.8〜1.1µs）を
上回るため、レベル同期波面では**対象メッシュ帯で常に負**（理想値 5〜6× は
バリア除去が前提で、レベル非同期化は bit 一致契約も壊す）。1024×192 級でだけ
2.40× のため、実運用がその規模へ移行する場合のみ再評価する。
B3 は**実装せず却下**（計画書の該当タスクは「実測に基づく不採用」で閉じる）。

## 2026-11-19 (main 統合後): 数値 PASS 優先方針への転換と GMRES/Line-SGS 並列の既定 ON

main 統合（`b788fe0`）に伴いビット一致契約を解除（Gate の相対許容差 1e-12 級で
数値 PASS を担保する方針へ）。既存 opt-in 2 件を既定 ON に反転:

- `NewtonKrylovConfig::gmres_parallel`（GMRES dot/axpy 並列）既定 true。
  丸め順が変わり Arnoldi 収束経路が軽微に変化するため、収束パスは従来と
  非一致（checksum 一致は要求しない。Gate 8/8 pass で判定）。
  無効化スイッチ: `RANS_GMRES_PARALLEL=0` / `RANS_LINE_PARALLEL=0`。
- `line_parallel`（Line-SGS 列単位の build/block-Thomas apply 並列）既定 true。
  （列内演算順不変なのでこれは従来とビット一致のまま。）
- perf_bench の env 意味を「=1 で ON」→「既定 ON・=0 で OFF」に変更。

実測（ABBA・node3・rounds 3・A=既定 OFF バイナリ / B=既定 ON）:

| ケース | median | A(off) → B(on) |
|---|---|---|
| newton 128×96 | **1.369×** [1.26–1.41] | 1632 → 1164 ms/step |
| newton 48×36 | 1.002（中立） | 187 → 186 ms/step（n=8640 < ガード 16384 で従来どおり逐次） |

検証（1 回のみ）: `ctest` 8/8 pass（s5_navier_gate・blasius_verification_quick 含む）。
計測 JSON: `results/S5/perf/ab_p1_newton{128,48}.json`（非登録）。

## 2026-11-19 バッチ2: 評価ごとの周期的ペアループの並列化

対象：各 `eq.evaluate()` で実行される残りの逐次的な `for (const PeriodicPair& pp : ...)` ループ（ニュートンステップあたり約106個のmatvecs、LUSGSスイープごとにも1回）。ベンチメッシュにはスパン方向（z）の周期的なペアがあるため、これらのループはホットパス上にある。

変更済み（4ファイルで5ループ）：

- `programs/src/flux/roe_flux.cpp`: 周期的な Roe/L2Roe フラックスループ（1イテレーションあたり `roe_kernel<LowMach>` を使用し、try/catch + `atomic_flag` + `exception_ptr` による再スローを行い、内部ループパターンに準拠）。
- `programs/src/flux/rusanov_flux.cpp`: 両方の周期的ループ（`RusanovFlux::compute_faces` と `CentralFlux::compute_faces`）。
- `programs/src/recon/reconstructor.cpp`: `FirstOrderReconstructor` の周期的な面状態コピーと `MusclReconstructor` の周期的な外挿（書き込みはすべて `face_a` のみへ）。
- `programs/src/terms/viscous_term.cpp`: 周期的な粘性流束と `face_spec_rad +=` の更新（縮退ペアの `continue` がラムダ式内で `return` になった）。

安全性に関する主張：各周期的なペアは、互いに素かつ内部面とも素である自身の `face_a`/`face_b` インデックスのみを書き込み、また各ペアの値は他のどのペアにも依存しないため、スレッド数に関わらず結果は同一となる。`accumulate_*_to_cells` におけるセルの集約順序は変更されない。

本バッチから除外：メッシュごとに1回実行されるコールド構築システム（slope-limiter CSRビルド、ls_stencilビルド、lusgs `ensure_cache`、ワークスペース集約） — 評価ごとのコストは発生しない。

測定結果（ABBA、第3ラウンド、node3; A = バッチ1のバイナリ `84af5fe`、B = バッチ2）：

| ケース | 中央値 | A → B |
|---|---|---|
| newton 128×96 プロダクションパス (`--flux l2roe --recon muscl_va`) | **1.130×** [1.06–1.36] | 1208 → 1070 ms/step |
| lusgs 128×96 | **1.179×** [1.17–1.29] | 16.1 → 12.7 ms/step |

検証（1回実行）: `ctest` 8/8 パス（s1/s2_s3/s4/s5 のすべての演習用周期メッシュをパス）。
計測 JSON: `results/S5/perf/ab_p2_newton128_prod.json`, `results/S5/perf/ab_p2_lusgs128.json`（未登録）。

## 2026-11-19 Batch 3: GMRES基底バッファのソルブごとのゼロ埋めを削除

`GmresSolver::ensure_basis()` は、GMRESのソルブごとに `vbuf_` 全体（n=61440, m=120 時点で約 59 MB）を再ゼロ化していた。これはニュートン反復ごとにKrylov基底全体の概ね1 Memset分に相当し、数値的なメリットはない。

削除の根拠：`solve()` 内では、`v(0)` は `r/beta` によって完全に上書きされ、各 `v(k+1)` は `w*inv_hn` によって完全に上書きされる。また、`v(i)` の読み取り（matvec 入力、Arnoldi ドット、解の展開）は、すべて同一呼び出し内での書き込み後に行われる。分解ケース `hn == 0` では、Givens ステップで `res = 0` となるため、未書き込みの `v(k+1)` が読み取られる前に内部ループが終了し、古いデータが直交化に混入することはない。`hbuf_` のゼロ埋めは、マルチパス再直交化によって `h(i,k) += hi` が累積され、列がゼロから始まる必要があるため維持されている。

測定結果（ABBA、ラウンド3、node3; A = バッチ2バイナリ `c570203`、B = バッチ3; newton 128×96 プロダクションパス `l2roe+muscl_va`）：中央値 **1.013×** [1.01–1.06] (977 → 964 ms/step)。小さいが一貫して正（全ラウンドを通じて最小値 > 1）。

検証（1回実行）: `ctest` 8/8 パス。計測用JSON: `results/S5/perf/ab_p3_newton128_prod.json`（未登録）。

## 2026-11-20: AusmFlux（AUSM⁺ᵘᵖ）部品追加と Blasius 参考計測

### 追加した部品

`include/rans/flux/ausm_flux.hpp` / `src/flux/ausm_flux.cpp` に Liou (2006) "A sequel to
AUSM, Part II: AUSM+-up for all speeds" (JCP 214:137-170) の AUSM⁺ᵘᵖ を実装した。
既定係数は `AusmParams{Kp=1/4, Ku=3/4, sigma=1, M_coaf=1e-2}`（コンストラクタ注入可）。
`M̄` は全速度の二乗平均（法線成分のみではない Liou 定義）。`compute_faces()` は
`roe_flux.cpp` と同型の 2-pass 並列で、ループ内分岐なし（Batch-Loop 規約）。
数式移植は FEST-3D `ausmUP.f90` と SU2 `ausm_slau.cpp` の 2 独立実装と構造化突合済み
（`Mp = -2Kp·max(1-σM̄²,0)Δp/(f_a(ρL+ρR)C²)`、`Pu = -Ku·βL·βR·(ρL+ρR)·f_a·C·Δv_n`、
`f_a = M_o(2-M_o)`、`ρ_up` は符号で選択）。`--flux ausm` は `flat_plate_main` /
`perf_bench` / `blasius_verification` で選択可。**本番既定（l2roe）は変更していない。**

### Gate 結果（`s2_s3_euler_gate` §1/§2/§5・全項目 PASS・約 3.6 s）

| 検査 | 結果 |
| --- | --- |
| 逆対称性・負密度/負圧拒否（§1） | PASS（`Ma⁻(M):=-Ma⁺(-M)` 定義でビット単位逆対称） |
| 自由流厳密保存（§2 box・周期ペア経路含む） | `\|\|R\|\|∞ == 0.0`（scheme=3 として Roe/L2Roe/Rusanov と並列検査） |
| 2a 完全静止一様 | 質量流束が厳密 0.0、運動量 = p·S |
| 2b 一様速度平衡 | 質量流束 == ρ·v_n·S（相対 1e-13） |
| 2c 静止接触 | 面圧 = (p_L+p_R)/2（絶対 1e-15）、質量流束は圧力拡散の閉形式と 1e-12 |
| 超音速極限 | `M̄>1` で質量・エネルギー流束が `Kp=0`（素の AUSM+）とビット一致 |
| Sod 10 step 保存 | 質量・エネルギー相対 1e-13 |
| 滑らか M=0.1 波 2 次精度 | `p_obs=2.77411 ≥ 1.9`（e32=3.87541e-06・e64=5.66535e-07） |
| 音波 M=0.1・Upwind4 2 次精度（流束感応） | `p_obs=1.96353 / 1.98655 ≥ 1.9`（e32=2.68385e-04・e64=6.88138e-05・e128=1.73646e-05・CFL 0.025。最終レビュー Important-2 対応で追加。動機と安定性データは実測性質 3） |
| M=1e-3 音波 100 step | 非中止・全有限・振幅 141.684 → 135.113 Pa（≤ 2×） |
| 接触線解像度 | 参考のみ: 帯幅 AusmFlux=17 / Roe=17 セル（合否なし） |

仕様 Gate 2 の原案「静止接触で質量流束 ≈ 0」は AUSM⁺ᵘᵖ の設計と非整合であることが
FEST-3D・SU2 の突合で確認でき、2a/2b/2c の 3 項目に訂正した（2026-11-20 人間承認）。

### 実測で分かった性質 3 件

1. **明示時間進行での圧力拡散の安定エンベロープ**: `Mp ∝ 1/f_a` の格子規模モード成長率が
   `dt/f_a` に比例し、M=1e-3・nx=64・M_coaf=1e-3 で CFL 0.015 は発散、CFL 0.005 は 100 step
   安定（2026-11-20 実測）。Gate の低マッハ音波は包絡内の dt（0.005·dx/a0）で実施。
   本番の暗時間進行（LUSGS/Newton）では別問題として扱う。
2. **既定スレッド数の過剰並列**（Blasius 収束後段で顕在化）: 既定 24 物理スレッドで
   格子 128×64 の 1 step が約 250 s（基準 taskset 6 コアでは ≈7 s/step 相当域）に膨張し、
   1 回の acceptance が 3 時間超で未完だった。`max_threads()` の既定を
   `min(アフィニティ内物理コア数, 6)` へ変更（コミット `0d1e2d2`・ユーザー指示。
   `RANS_THREADS`/`OMP_NUM_THREADS` の明示指定は従来どおり優先）。集約ビット一致規約で
   数値結果への影響なし。変更後 l2roe 全 3 格子が約 37 分で完走。
3. **AUSM+Upwind4 の明示時間進行における追加の CFL 制約**（Gate(6b) 音波ハーネスで実測）:
   周期 box・M=0.1 の右行単純音波・t=0.25/a0 で流束×再構成×CFL×振幅をスイープした。
   AUSM+Upwind4 は CFL 0.05 で e64 が e32 を超え（1.42e-03 > 2.66e-04）nx=128 で発散、
   振幅 M=0.02 では CFL 0.05 が全解像度で発散した。同条件で Roe/L2Roe+Upwind4 は正常
   （p_obs 1.94〜1.99）なので、発散は AUSM の `Mp ∝ 1/f_a`（u→0 の面で f_a ≈ 0.02 に
   クリップ）に起因する固有制約で、実測エンベロープ CFL ≲ 5·f_a ≈ 0.1（性質 1）と同一系列。
   CFL 0.025 で全流束・全解像度（32→128）が安定し p_obs 1.96〜1.99 となったため、Gate(6b)
   の dt を CFL 0.025 とする（dt 側の選択であり基準 1.9 は非変更）。参考: MUSCL+VK では
   極値の制限関数減次で全流束 1.74〜1.89 にとどまる（流束非依存のハーネス特性）ため、
   次数検査は本番既定の Upwind4 を用いる。Gate(6) のエントロピー波は Δp=0・一様速度で
   あらゆる流束が同一の素朴 upwind 移流へ帰着し流束を識別できないため、(6b) が音波を
   併設する根拠（最終レビュー Important-2）。

   スイープ実測値（周期 box 音波・解像度 32/64/128・「発散」= 実行中に密度負化等で中止。
   M=0.1・CFL 0.025 と 0.0125 は全流束でほぼ同一値のため AUSM の 1 行のみ代表掲示）:

   | 流束 | 再構成 | CFL | M | e32 | e64 | e128 | p_obs 32→64 / 64→128 |
   | --- | --- | --- | --- | --- | --- | --- | --- |
   | AUSM⁺ᵘᵖ | Upwind4 | 0.05 | 0.1 | 2.66e-04 | 1.42e-03 | 発散 | — |
   | AUSM⁺ᵘᵖ | Upwind4 | 0.05 | 0.02 | 発散 | 発散 | 発散 | — |
   | AUSM⁺ᵘᵖ | Upwind4 | 0.025 | 0.1 | 2.68e-04 | 6.88e-05 | 1.74e-05 | 1.96 / 1.99 |
   | AUSM⁺ᵘᵖ | MUSCL+VK | 0.05 | 0.1 | 2.28e-03 | 6.82e-04 | 2.03e-04 | 1.74 / 1.75 |
   | L2Roe | Upwind4 | 0.05 | 0.1 | 2.62e-04 | 6.81e-05 | 1.72e-05 | 1.94 / 1.98 |
   | Roe | Upwind4 | 0.05 | 0.1 | 2.63e-04 | 6.82e-05 | 1.72e-05 | 1.95 / 1.99 |
   | Roe | MUSCL+VK | 0.05 | 0.1 | 1.61e-03 | 4.79e-04 | 1.39e-04 | 1.75 / 1.79 |
   | L2Roe | MUSCL+VK | 0.05 | 0.1 | 1.58e-03 | 5.62e-04 | 1.53e-04 | 1.49 / 1.88 |

### Blasius 参考比較（合否なし・本番既定構成との対照・格子 64×48→128×64→256×96）

`blasius_verification --acceptance --no-field --steps 300`（L2Roe 側は既定 Upwind4/
CFL 8/格子連続法。JSON は `results/S5/ausm/` 配下・未登録）:

| 構成 | 64×48 | 128×64 | 256×96 | 備考 |
| --- | --- | --- | --- | --- |
| **L2Roe（本番既定）** | 収束 110step/364s | 収束 69step/462s | 収束 101step/1361s | cf 最大相対誤差 2.13%/1.08%/0.661%・bc_max ≤ 2.4e-11 |
| **AUSM⁺ᵘᵖ（Upwind4・CFL 8）** | 中止 step17 | 中止 step15 | 中止 step14 | 全格子で `Newton line search found no decreasing admissible step`・bc_max 17.9/76.6/86.3 に爆発 |
| AUSM⁺ᵘᵖ（MUSCL+VA・CFL 8） | 収束 115step/1800s | 中止 step38 | 中止 step11 | 粗格子のみ収束するが bc_max 1.05e-7（境界収支基準 5e-11 は未達） |
| AUSM⁺ᵘᵖ（Upwind4・CFL 2） | 中止 step18 | 中止 step18 | 中止 step46 | CFL を下げても回避できず（最良で残差比 1.7e-3 まで） |

切り分け（2026-11-20 追試・64×48・300 step・Upwind4・CFL 8・診断オプション
`--ausm-mcoaf`/`--ausm-kp`/`--mach-scale` はコミット `2f5c8e7`）:

| 実行 | 結果 |
| --- | --- |
| AUSM 既定（Kp=1/4・M_coaf=0.01・M=0.100） | 中止 step 17 |
| ＋ M_coaf=0.03 | 中止 step 17・既定と step/残差比までビット一致 |
| ＋ M_coaf=0.10 | 中止 step 13 |
| ＋ マッハ 3 倍（M=0.30） | **収束** 123 step・ratio 3.70e-10 |
| ＋ マッハ 0.5 倍（M=0.05） | 中止 step 14 |
| L2Roe M=0.05（対照） | 収束 130 step・7.63e-9 |
| ＋ Kp=1/8（M=0.10） | **収束** 220 step・7.82e-10・2379 s・cf 最大 2.167% |
| ＋ Kp=1/16（M=0.10） | **収束** 116 step・8.03e-9・360 s・cf 最大 2.169% |
| ＋ Kp=1/32（M=0.10） | **収束** 114 step・8.24e-9・364 s・cf 最大 2.161% |

（l2roe 参考基準: 64×48 で 110 step・364 s・cf 最大 2.13%）

機序は **Mp = −2Kp·max(1−σM̄²,0)Δp/(f_a(ρ_L+ρ_R)C²) の圧力-速度連成強度**と確定した。
(1) M_coaf=0.03 が既定とビット一致 = 中止時点まで M̄<0.03 の面が存在せず、当初候補の
「境界層 u→0 面での f_a クリップ増幅」は否定（中止は初期過渡で、M_coaf=0.1 ではむしろ
一歩早い step 13）。(2) 失敗はバルクの運転マッハ M≤0.1 に固有で、Mp の M 依存は 1/f_a
のみ（5.3@M=0.1 → 2.0@M=0.3）。M=0.3 は同一構成で収束し、L2Roe は M=0.05 でも無傷
（圧力跳び項が M̄² で消える設計）。(3) Kp を 1/2・1/4 に下げると M=0.1 で収束し、cf 精度は
2.16〜2.17% と l2roe（2.13%）と同水準のまま（定常解では Mp の寄与が小さく、不安定性の
主因だけが取り除かれる）。Kp=1/8 は 220 step・2379 s と剛性の名残を示すのに対して、
1/16・1/32 は 360 s 台で l2roe と同歩調。(4) 同一ソルバ+Upwind4 が平板 box
（perf_bench 48×36・190.7/186.2 ms/step・非中止）で無傷だったことは、亜音速開境界を
伴う外流運転点でのみ顕在化することを意味する。明示系のエンベロープ CFL ≲ 5·f_a
（実測性質 1・3）や、散逸の多い MUSCL+VK なら粗格子で収束する分岐も同一の機序と整合する。
Newton 線探しが壊れる内部過程（どの面のどの制約が最初の不可行を作るか）は計装しておらず、
残る未調査事項として記録する。SU2 が参照マッハ入り up² 変種を持ち、低マッハ整合を
カットオフマッハ不要の SLAU 系へ移す動向（実測性質 3）は同じ論点で、当実装の既定係数の
ままでは M≈0.1 外流と両立しないことを実証的に裏付ける。

### 性能参考

`perf_bench --mode newton --nx 128 --ny 96 --recon muscl_va`（taskset 物理 6 コア・
GMRES 120・l2roe 基準 964-1070 ms/step との比較）: **AUSM 969.1 ms/step**（最小 857.0・
matvec 93・非中止）= L2Roe と同等。JSON `results/S5/ausm/perf_ausm128.json`（未登録）。

### 付随修正

`blasius_verification` の JSON scheme ラベルに ausm 分類がなく `"Rusanov"` と誤記していた
（ラベル専用の分岐追加で `"AUSM+-up"` に修正。数値経路は変更なし）。

### 再現コマンド

```
./build/blasius_verification --acceptance --no-field --steps 300 \
  --out results/S5/ausm/blasius_l2roe_ref.json                 # 本番既定の参考基準
./build/blasius_verification --acceptance --no-field --steps 300 --flux ausm \
  --out results/S5/ausm/blasius_ausm.json                       # 全格子 line search 中止
./build/blasius_verification --acceptance --no-field --steps 300 --flux ausm --recon muscl \
  --out results/S5/ausm/blasius_ausm_muscl.json                 # 粗格子のみ収束
./build/blasius_verification --acceptance --no-field --steps 300 --cfl 2 --flux ausm \
  --out results/S5/ausm/blasius_ausm_cfl2.json                  # CFL 2 でも中止
taskset -c 18-23,42-47 ./build/perf_bench --mode newton --nx 128 --ny 96 --warm 20 --steps 5 \
  --gmres-max 120 --repeats 2 --flux ausm --recon muscl_va \
  --out results/S5/ausm/perf_ausm128.json                       # 969 ms/step
./build/blasius_verification --no-field --steps 300 --flux ausm --ausm-kp 0.125 \
  --out results/S5/ausm/diag_ausm_kp0.125.json      # Mp 半減で M=0.1 収束（機序確定の決め手）
./build/blasius_verification --no-field --steps 300 --flux ausm --mach-scale 3 \
  --out results/S5/ausm/diag_ausm_m3.json           # M=0.3 収束（運転点対照）
./build/blasius_verification --no-field --steps 300 --flux ausm --ausm-mcoaf 0.03 \
  --out results/S5/ausm/diag_ausm_mcoaf003.json     # 既定とビット一致（クリップ仮説否定）
```

結論（参考・合否なし）: Gate の定義特性・2 次精度・保存性・コストはいずれも実用域だが、
**本番 Blasius 構成（M=0.100・Upwind4・CFL 8）では既定係数のままでは全格子で Newton
line search 中止**（機序は Mp∝Kp/f_a の圧力-速度連成強度と実証。Kp=1/16 で 64×48 は
回避可能だが、3 格子 acceptance・bc 収支基準の未検証と Gate 係数前提の変化を伴う）。
**人間の決定（2026-11-20）: 本番既定には採用しない。選択可能な数値流束としてはそのまま
残す**（`--flux ausm` で利用可・既定係数と実装は変更なし・本番既定は l2roe 維持）。
変種（up²/SLAU 系）や係数再調整（Kp 変更）の究明は指示がないため終結とし、上記の
未検証事項を再開時の材料として記録する。

## 2026-11-20: ShusFlux / SlauFlux（SHUS + SLAU）

### 追加した部品

立石敦 博士論文 (2015) 第4章 §4.1.2 Eq. 4.12〜4.19 の逐語写しを
`include/rans/flux/shus_flux.hpp` / `src/flux/shus_flux.cpp`（**ShusFlux**・コミット `044ed78`）、
SU2 の `ausm_slau` kernel（`CUpwSLAU_Flow::ComputeMassAndPressureFluxes`・ローカルコピー
L742-782 の逐語転記）を `include/rans/flux/slau_flux.hpp` / `src/flux/slau_flux.cpp`
（**SlauFlux**・コミット `de68ba3`）に実装した。いずれもパラメータなし（`= default`・`final`）で、
骨格は `ausm_flux.cpp` と同一の 2-pass 並列（ループ内分岐ゼロ・Batch-Loop 規約）。
`--flux shus|slau` は `flat_plate_main` / `perf_bench` / `blasius_verification` で選択可
（コミット `b04b860`）。本番既定（l2roe）はこの実装時点では変更なしだったが、**2026-11-20
人間の決定により本番既定を SlauFlux へ変更**（下記「本番既定の決定」参照）。

- **ShusFlux（SHUS）**: 圧力混合 `p^{1/2} = β⁺p⁺ + β⁻p⁻`（Eq. 4.13）、
  `β± = ¼(2∓M)(M±1)²`・超音速で厳密 `(1,0)/(0,1)` 切替（Eq. 4.14-4.16）、
  質量流束 Eq. 4.17 の Δp 数値粘性係数 `½(|M̄+1|+|M̄−1|−2|M̄|)`（v=0 で 1 に張る）。
  決め打ち（spec）: `M± = Vn±/c̄`（界面平均音速 `c̄ = √(γ(pL+pR)/(ρL+ρR))`・Eq. 4.19）、
  速度・全エンタルピの風上は `sign(m)`。
- **SlauFlux（SLAU）**: Shima & Kitamura (AIAA J. 47(2), 2009) の SU2 実装準拠。
  `aF = ½(c_L+c_R)`（SHUS の c̄ とは別定義・両流束の数値差の本体）、`M̄o` は全速度 rms、
  `χ = (1−M̄o)²`、`f_rho` 密度重み付き |Vn| 分割。β± は SHUS と同一式（Gate で面圧閉形式
  4 点一致を検査）。**質量流束の Δp 散逸項の係数は、当初実装では承認済み spec 式どおり
  `−(χ/aF)Δp` を ½ の**外側**に置いていたが（SU2 コード `χ/2aF` に対し散逸係数 2 倍の
  既知変種・コミット `456ed1d`）、**2026-11-21 B案人間承認により開発者系 χ/2aF
  （½ 内側の `−½(χ/aF)Δp`・SU2 L760 と逐語一致）へ切替**（spec 同時改訂・コミット `cbf189d`）。
  以降の Gate 実測値と採用テストは切替後の係数での値（旧 χ/aF 係数の採用テスト表は
  歴史記録として注記付きで保持）。SLAU2 枝（SU2 L782）は spec 非目標で対象外。
- **SLAU Δp 散逸係数の原文突合（2026-11-20 完結・レビュー Important-1）**: Shima-Kitamura
  原文 PDF 自体（SLAU 学術誌版 = "Parameter-Free Simple Low-Dissipation AUSM-Family
  Scheme for All Speeds", AIAA J. 49(8), 2011, doi:10.2514/1.J050905）は有料で**未取得**。
  ただし SLAU 開発者自身が質量流束を再掲した権威文献、Kitamura & Shima, "Towards
  shock-stable and accurate hypersonic heating computations: A new pressure flux for
  AUSM-family schemes", J. Comput. Phys. 245, 62-83 (2013) の Eq.(2.3i) を突合した
  ところ、`−(χ/c1/2)Δp` は ½ の**内側**（係数 `χ/2c1/2`・SU2 コードと一致）で、当実装の
  ½ 外側 `χ/aF` は開発者式に対して散逸係数 2 倍の既知変種であることが**確認**できた。
  追加突合で、開発者系の他の再掲 2 件 — Kitamura et al., ECCOMAS CFD 2010 Eq.(4c) と
  Commun. Comput. Phys. 10(1), 2011 Eq.(2.9c)（preprint PDF:
  <http://www.aero.ynu.ac.jp/Preprint_Kitamuraetal2011CiCP_LowSpeeds.pdf>）— も ½ 内側と
  確認。½ 外側 χ/aF 形は arXiv:2502.02570 Eq.(3.4)（第 3 者）とのみ一致した。
  本節執筆時点では採用式を承認済み spec のまま変更しない（変種である旨の記録のみ更新）
  としていたが、**2026-11-21 B案人間承認により spec・実装とも開発者系 χ/2aF へ切替した**
  （切替後の採用テスト再実行は下記「B案: 開発者式 χ/2aF への切替」節）。
  参照: Eq.(2.3i) は著者公開 preprint PDF p.5
  <https://researchmap.jp/read0149739/published_papers/4866806/attachment_file.pdf>、
  arXiv 側は <https://arxiv.org/html/2502.02570v1> §3.1 Eq.(3.4)。

### Gate 実測サマリ（`s2_s3_euler_gate` §1/§2/§5・全項目 PASS・約 6.4 s）

Task 1〜4（コミット `044ed78` `2967602` `de68ba3` `e2ecba9` `999551a`）の実測値を転記。
（6）の SLAU 列は 2026-11-20 の Gate 再実行出力（`e32=3.87541e-06 e64=5.66535e-07 p_obs=2.77411`）へ再転記した（初回転記値は誤記・内部不一致）。
**2026-11-21 更新**: SLAU 列は B案（Δp 散逸係数を開発者系 χ/2aF へ切替・コミット `cbf189d`）後の Gate 再実行実測へ再転記し直した。再実行出力のうち (6)(8) は切替前の転記値と同一表示（(8) は超音速で χ=0 厳密のため項自体が消える。一方 (6b) 場では下記 (ii) RMS が動く＝流束値自体は変化していることに注意。p_obs は誤差比なので係数差に鈍い）。変化したのは静止接触 m・低マッハ振幅比・相互突合 (ii) RMS・Sod 保存の丸み項。合否は従来どおり各検査の相対許容誤差による判定で、ビット一致は要求しない（2026-11-19 にビット一致コントラクト終了済み）。

| 検査 | SHUS 実測 | SLAU 実測 |
| --- | --- | --- |
| 逆対称性・負密度/負圧拒否（§1・相対 1e-13 / NonPositiveState） | PASS | PASS |
| 自由流厳密保存（§2 周期 box・`\|\|R\|\|∞ == 0.0`・scheme 4/5） | PASS | PASS |
| 静止接触の閉形式（m == −Δp/c̄ / −½(χ/aF)Δp・相対 1e-12・面圧=(pL+pR)/2） | m=**−0.769234** == 閉形式・p_face=0.55 | m=**−0.401514** == 閉形式・p_face=0.55 |
| 相互突合 (i) 一様==物理流束（(2e)・6 点×2 流束×5 成分・1e-13） | max rel=**2.78966e-16**（両流束同一検査） | 同左 |
| Sod 10 step 保存（相対 1e-13） | mass=4.63e-16・energy=1.86e-16 | mass=4.63e-16・energy=1.86e-16 |
| (6) 滑らか M=0.1 波 2 次精度（p_obs ≥ 1.9） | **2.837**（e32=6.51e-06・e64=9.11e-07） | **2.774**（e32=3.88e-06・e64=5.67e-07） |
| (6b) 音波 M=0.1・Upwind4・CFL 0.025（p_obs 32→64 / 64→128 ≥ 1.9） | **1.951 / 1.986** | **1.942 / 1.985** |
| (7) 低マッハ M=1e-3・100 step（非中止 + 振幅 ≤ 2×） | 振幅比 **0.9998**（141.684→141.661 Pa） | 振幅比 **1.0005**（141.684→141.759 Pa） |
| 超音速 β± 厳密切替（面圧=pL/pR・1e-14） | (β⁺,β⁻)=(1,0)/(0,1)・Δp 係数 厳密 0.0・混合符号の第 3 ケースは論文式閉形式 pL+pR と一致 | 同型 + χ 厳密 0（chi_hand=0・chi_recovered=−0・1e-16） |
| β 多項式分岐 p_exp 閉形式（pL≠pR 8 点・1e-12） | 最大実誤差 **3.40e-16**（両流束） | 同左 |
| 相互突合 (ii) 面流束差の規格化 RMS（(6b) 場・nx=64・faces=64・参考） | mass=**1.10e-08**・energy=**1.10e-08**（mom 1.02e-08・B案切替後再測） | — |
| (10) 接触帯幅（参考・t=0.2） | 17 セル（AUSM/Roe と同） | 17 セル |

静止接触の m は SHUS −0.769234 に対し SLAU −0.401514（B案開発者式 χ/2aF・旧 χ/aF 実装では
−0.803028）で、Δp 散逸係数と、c̄=√(γ(pL+pR)/(ρL+ρR)) vs aF=½(cL+cR) の定義差が重なった
本質的な数値差であり、互いの一致ではなく各自の閉形式との一致を検査している（バグではない・
Gate コメントに記載）。(ii) の RMS が 1e-8 台で厳密ゼロでないのは仕様どおり（対流主項は共有し、
圧力散逸項の差＝SHUS の |M̄±1| 形 vs SLAU の χ/2aF が残る）。旧 χ/aF 実装時の 1.79e-09 から
約 6 倍へ拡大したが、これは SLAU 係数の半減だけ SHUS の散逸項との差が開いたことで整合する。

### 採用テスト（合否・Blasius 本番 3 格子連続・基準 ①〜④ は人間承認済み・非変更）**【旧係数 χ/aF（½ 外側）での実行・2026-11-20・歴史記録】**

※ 本節の数値は SLAU が Δp 散逸係数 χ/aF（SU2 比 2 倍変種）だった 2026-11-20 時点の実測。
2026-11-21 の B案（開発者系 χ/2aF への切替・人間承認）後は下記「B案: 開発者式 χ/2aF への切替」節で再実行・再判定している。SHUS は係数切替の影響を受けないため本節の数値が現在も有効。

`blasius_verification --acceptance --no-field --steps 300 --flux shus|slau`（Upwind4・CFL 8・
Newton–KGMRES–LineSGS・格子連続法・M=0.100）。JSON の `criteria_sha256` は l2roe 参考と同一
（`1301a63a…`）・実行時 HEAD `b04b860`（`results/S5/shus_slau/HEAD_at_run.txt`）・既定スレッド 6
（2026-11-20 の max_threads 変更後）。l2roe 参考 JSON は `results/S5/ausm/blasius_l2roe_ref.json`
（110/69/101 step・364/462/1361 s・cf 2.13/1.08/0.661%）。JSON・ログは `results/S5/shus_slau/` 配下
（未登録）。**JSON から再抽出したそのままの値**（丸みなし・bc_max は boundary_account の最大成分）:

| 流束 | 格子 | steps | walltime (s) | residual_ratio | aborted | bc_max | e_max_cf |
| --- | --- | --- | --- | --- | --- | --- | --- |
| SHUS | 64×48 | 102 | 387.662061860 | 9.239383963757089e-09 | false | 3.7059633901348173e-11 | 2.1308053484927682e-02 |
| SHUS | 128×64 | 80 | 497.157123299 | 2.8727285696063134e-10 | false | 6.2628784744821635e-12 | 1.8061448594466421e-02 |
| SHUS | 256×96 | 104 | 1300.641869559 | 2.3110136578419469e-10 | false | 9.1462356723297652e-12 | 1.4051076215624844e-02 |
| SLAU | 64×48 | 112 | 324.427357301 | 7.875983424330256e-09 | false | 4.293153072184234e-11 | 2.2764181541345123e-02 |
| SLAU | 128×64 | 77 | 468.289351481 | 7.387063891695404e-11 | false | 2.3733133133408e-12 | 1.0893363520329165e-02 |
| SLAU | 256×96 | 102 | 1342.595333715 | 1.6402765932465994e-10 | false | 1.4745158168704068e-11 | 7.0707684861935100e-03 |

判定（spec 原文の各格子ごとの読みどおり。① 全格子 !aborted かつ ratio ≤ 1e-8、
② bc_max ≤ 5e-11、③ 各格子 e_max_cf ≤ 同格子の l2roe 値 + 絶対 0.5 pt、④ wall ≤ 1.5× l2roe）:

| 基準 | SHUS | SLAU |
| --- | --- | --- |
| ① 収束 | PASS（最悪 64×48 の 9.24e-9・上限の 92%） | PASS（最悪 64×48 の 7.88e-9・上限の 79%） |
| ② bc 収支 | PASS（最悪 64×48 の 3.71e-11・上限の 74%） | PASS（最悪 64×48 の 4.29e-11・上限の 86%） |
| ③ cf 精度（各格子） | **不合格（128×64・256×96）** | PASS |
| ④ 実行時間 | PASS（l2roe 比 1.06× / 1.08× / 0.96×） | PASS（0.89× / 1.01× / 0.99×） |

③ の格子別マージン（l2roe 参考値は上表の出典 JSON から）:

| 格子 | l2roe | 上限（+0.5 pt） | SHUS | SHUS 超過 | SLAU | SLAU 余裕 |
| --- | --- | --- | --- | --- | --- | --- |
| 64×48 | 2.131% | 2.631% | 2.131% | −0.500 pt PASS | 2.276% | −0.355 pt PASS |
| 128×64 | 1.085% | 1.585% | 1.806% | **+0.222 pt FAIL** | 1.089% | −0.496 pt PASS |
| 256×96 | 0.661% | 1.161% | 1.405% | **+0.244 pt FAIL** | 0.707% | −0.454 pt PASS |

**結論（合否）: SLAU は ①〜④ を全格子で合格。SHUS は ③ が 128×64・256×96 で未達
（1.806% > 1.585%・1.405% > 1.161%）のため不合格。** 会話での暫定判定「両流束とも ①〜④
全格子合格」は、③ の各格子指定（各格子 l2roe 値 + 絶対 0.5 pt以内・spec §採用テスト）の
読みとして JSON 実測と不整合であり、本節の再抽出（8 値×6 本すべて一致を確認）で上記に
訂正する（基準そのものは変更していない）。なお両 JSON とも内部の S5 受入サブクライテリア
（S5-C-06・S5-R-07・格子収束次数 p_obs）は pass=true で、06f のみ本番参考と同じ incomplete
（参考マッハ掃引の未実施・必須 ID 外）。
本節執筆時点では **本番既定 l2roe からの切り替えは行っていない（判断は人間の承認事項）**。
→ 2026-11-20 人間の決定により既定を SlauFlux へ切替済み（下記「本番既定の決定」）。

### 相互突合 (iii): 256×96 の cf プロフィール（3 流束並べ・参考・合否なし）

cf_ref（NASA GRC Blasius 表）は 3 流束で共通。err は cf の相対誤差（%・符号なし）。

| x/L | cf_num SHUS | cf_num SLAU | cf_num L2Roe | err SHUS | err SLAU | err L2Roe |
| --- | --- | --- | --- | --- | --- | --- |
| 0.1 | 4.65768e-03 | 4.69066e-03 | 4.69282e-03 | 1.405 | 0.707 | 0.661 |
| 0.2 | 3.29744e-03 | 3.31022e-03 | 3.31157e-03 | 1.038 | 0.654 | 0.614 |
| 0.3 | 2.69291e-03 | 2.69995e-03 | 2.70062e-03 | 0.923 | 0.663 | 0.639 |
| 0.4 | 2.33394e-03 | 2.33843e-03 | 2.33878e-03 | 0.683 | 0.492 | 0.477 |
| 0.5 | 2.08967e-03 | 2.09287e-03 | 2.09307e-03 | 0.728 | 0.576 | 0.567 |
| 0.6 | 1.90935e-03 | 1.91195e-03 | 1.91208e-03 | 0.555 | 0.419 | 0.413 |
| 0.7 | 1.76886e-03 | 1.77144e-03 | 1.77155e-03 | 0.514 | 0.369 | 0.363 |
| 0.8 | 1.65488e-03 | 1.65833e-03 | 1.65847e-03 | 0.428 | 0.221 | 0.212 |
| 0.9 | 1.55877e-03 | 1.56561e-03 | 1.56546e-03 | 0.525 | 0.089 | 0.098 |

SLAU と L2Roe は全測定点で同水準（err 差の絶対値 ≤ 0.05 pt。x/L=0.9 では SLAU 0.089% が
L2Roe 0.098% よりわずかに小さい）。SHUS は全測定点で 2 流束より大きく、最大は前縁下流の
x/L=0.1（1.405%）。

### 観察所見（事実として）

1. SHUS の e_max_cf は格子加密で **2.131 → 1.806 → 1.405%** と鈍く、l2roe 64×48 と同じ
   2.131% から大きく低下しない（256×96 で l2roe と 0.74 pt 差）。128×64 以降の最大誤差点は
   x/L=0.1。実行中の格子収束次数自体は p_obs_cf=2.313・p_obs_u=2.802（≥1.5・S5-C-06c PASS）で、
   次数崩れではなく誤差定数（漸近値の張り付き）の問題。これは静止近傍の Δp 散逸項係数
   `½(|M̄+1|+|M̄−1|−2|M̄|)` が低マッハで 1 に張る仕様（境界層よどみ近傍の圧力散逸が速度に
   比例して減衰しない）と整合的。機序の切り分けは AUSM 診断の型（`--mach-scale` 対照・
   コミット `2f5c8e7`。流束非依存のドライバオプションなので `--flux shus` でも実行可）が
   対応しているが、今回は追加実行していない（再開時の材料）。
2. SLAU は **0.707%**（上限 1.161%・l2roe 0.661%）で l2roe にほぼ並ぶ。χ=(1−M̄o)² が低マッハで
   Δp 散逸を抑制し超音速で厳密 0 になる設計（Gate 実測）と整合。
3. 裕度の小さい合格が 2 件ある（事実）: ① SHUS 64×48 の ratio 9.24e-9（上限 1e-8 の 92%）、
   ② SLAU 64×48 の bc_max 4.29e-11（上限 5e-11 の 86%）。どちらも合格だが再実行で境界を
   割る余地はゼロではない。

### 再現コマンド

```
./build/blasius_verification --acceptance --no-field --steps 300 --flux shus \
  --out results/S5/shus_slau/blasius_shus.json     # ③ 未達（128×64・256×96）・約 37 分
./build/blasius_verification --acceptance --no-field --steps 300 --flux slau \
  --out results/S5/shus_slau/blasius_slau.json     # 旧係数 χ/aF（2026-11-20・歴史記録）・約 36 分
./build/blasius_verification --acceptance --no-field --steps 300 --flux slau \
  --out results/S5/shus_slau/blasius_slau_b.json   # B案 開発者式 χ/2aF（2026-11-21）・約 36 分
./build/blasius_verification --acceptance --no-field --steps 300 \
  --out results/S5/shus_slau/blasius_default_slau_b.json  # 既定形状（--flux なし）・同一 JSON 確認用
./build/blasius_verification --acceptance --no-field --steps 300 \
  --out results/S5/ausm/blasius_l2roe_ref.json     # l2roe 参考（同一形状・同一運転点）
```

結論: **採用テストは SLAU 合格（①〜④ 全格子）、SHUS 不合格（③ が 128×64・256×96 で
l2roe+0.5pt 上限を +0.22/+0.24 pt 超過）**。本節執筆時点の本番既定は l2roe のまま（切り替え・
SHUS の機序切り分けや変種の再挑戦は人間の承認事項で、本節では行わない）→ 同日の人間決定で
**本番既定を SlauFlux への切替を実施**（下記「本番既定の決定」）。

### 本番既定の決定（2026-11-20・人間の承認済み判断）

- **本番既定の数値流束を l2roe から SlauFlux へ変更**（人間決定）。`blasius_verification` の
  既定を `flux_mode="slau"` とした。従来既定 l2roe は `--flux l2roe` で選択可。参考基準
  `results/S5/ausm/blasius_l2roe_ref.json` は l2roe 実行のまま不変。`flat_plate_main` /
  `perf_bench` の既定（roe）は計測・アプリ既定でありこの決定の対象外として変更しない。
- 根拠: 上記採用テストで **SLAU が ①〜④ 全格子合格**（cf 最大誤差 2.276/1.089/0.707%・
  bc_max ≤ 4.293e-11 ≤ 5e-11・wall ≤ 1.5× l2roe・全格子 ratio ≤ 1e-8・中止なし）。
- 切替後の既定形状（`--flux` なし）で 3 格子受入を再実行する試みは、2026-11-20 初回は
  64×48 step 86 でマシン再起動により中断した（痕跡 `results/S5/shus_slau/run_default.log`。
  JSON は未生成で、この時点の既定形状受入は**未完了**）。B案切替後の 2026-11-21 に
  新バイナリで再実行中（出力 `results/S5/shus_slau/blasius_default_slau_b.json`。
  コマンド `./build/blasius_verification --acceptance --no-field --steps 300 --out ...`。
  結果は下記「B案: 開発者式 χ/2aF への切替」節）。
- SHUS（③ 不合格）は**選択可能部品として棚維持**（`--flux shus`・人間確認済み）。
- 解消 (b) → **B案（2026-11-21 人間承認）**: SLAU 質量流束の Δp 散逸係数を承認済み spec の
  ½ 外側 χ/aF（開発者系に対し 2 倍の既知変種）から開発者系 χ/2aF へ切替（コミット `cbf189d`。
  spec 改訂・Gate 期待値 −(pR−pL)/aF → −(pR−pL)/(2aF)・3 格子受入の再実行とセット）。
  選択肢は A案（χ/aF 変種維持）・B案（開発者式へ切替）・C案（係数パラメータ化）で人間が
  B案を選択。詳細は下記「B案: 開発者式 χ/2aF への切替」節。

---

## 2026-11-21: B案 — SLAU Δp 散逸係数の開発者式 χ/2aF への切替

### 背景と裁定（人間の承認）

SLAU 質量流束の Δp 散逸項は、当時の承認済み spec どおり ½ 外側 `−(χ/aF)Δp`（実効 χ/aF）で
実装されていたが、2026-11-20 の突合でこれは開発者系に対し散逸係数 2 倍の既知変種で、
SU2 `ausm_slau` kernel（v8.6.0 `ausm_slau.cpp` L760）・JCP 245 (2013) Eq.(2.3i)・
ECCOMAS CFD 2010 Eq.(4c)・CiCP 10(1) 2011 Eq.(2.9c) と**開発者自身の公開文献すべて**が
½ 内側 `−½(χ/aF)Δp`（実効 χ/2aF）と確認された。½ 外側形は第 3 者 arXiv:2502.02570
Eq.(3.4) とのみ一致する（原文 Shima-Kitamura AIAA J 49(8) 2011 は有料で未取得のまま）。
A案（変種維持）・B案（開発者式へ切替）・C案（係数パラメータ化）の三択を提示し、
**人間が B案を選択**（2026-11-21）。

### 実装（コミット `cbf189d`）

- spec の質量流束式を `m = ½[...] − ½(χ/aF)(p_R − p_L)` へ改訂（実装と同時・式の正本を維持）。
- `slau_flux.cpp` kernel 1 行: `−(chi/aF)*Δp` → `−0.5*(chi/aF)*Δp`（SU2 L760 と係数・符号一致。
  SU2 側は 0.5 分配形で算術順序のみ ≤1 ulp 差）。
- Gate 期待値 2 箇所: 静止接触の閉形式 −(pR−pL)/(2aF)、χ 復元式への 2 乗算（χ>0 対比も ½ 内側）。
- 影響範囲は χ>0・Δp≠0 の入力のみ（超音速極限は χ=0、一様入力は Δp=0 で項が厳密ゼロのため
  数値不変）。SHUS/AUSM/L2Roe と l2roe 参考 JSON は不変。

### 切替後の再実行（ctest・採用テスト）

ctest **8/8 PASS**。Gate の SLAU 列は上記 §Gate 実測表へ再転記済み（静止接触 m=−0.401514 ==
閉形式・旧 −0.803028 の厳密半減、χ 復元 −0・1e-16、相互突合 (ii) RMS 1.79e-09→1.10e-08）。

採用テスト再実行（HEAD `cbf189d`・既定スレッド 6・3 格子連続・`--flux slau` と既定形状の 2 本）の
出力は `results/S5/shus_slau/blasius_slau_b.json` / `blasius_default_slau_b.json`。

実行: HEAD `cbf189d`・既定 6 スレッド・3 格子連続・2026-11-21 01:00〜02:17。

| 格子 | steps | walltime (s) | residual_ratio | aborted | bc_max | e_max_cf |
| --- | --- | --- | --- | --- | --- | --- |
| 64×48 | 108 | 344.92 | 9.697e-09 | false | 2.383e-11 | 2.2685% |
| 128×64 | 87 | 644.56 | 5.994e-11 | false | 3.267e-12 | 1.1001% |
| 256×96 | 102 | 1388.30 | 2.176e-10 | false | 1.280e-11 | 0.7102% |

**①〜④ 再判定（基準は人間承認値のまま・`--flux slau`）: 全格子 PASS**。
- ① ratio ≤ 1e-8: 最大 9.70e-9（64×48。上限占有 97% で旧係数の 7.88e-9=79% より裕度が縮小。step 数 112→108）
- ② bc_max ≤ 5e-11: 最大 2.38e-11（64×48・占有 48%。旧係数 4.29e-11=86% から裕度約半分以上へ拡大）
- ③ e_max_cf ≤ l2roe 同格子値 + 0.5pt: 2.2685/1.1001/0.7102% vs 上限 2.631/1.585/1.161%（余裕 −0.362/−0.484/−0.451 pt）
- ④ walltime ≤ 1.5× l2roe: ×0.95/×1.39/×1.02（128×64 は step 77→87 と背景プロセス競合で +38% 相当だが上限 1.5 を維持）

**既定形状（`--flux` なし・既定 slau）== `--flux slau` 一致検証: PASS**。
3 格子すべての収束量（steps・residual_ratio・boundary_account 全成分・e_max_cf）が
2 本の実行でビット一致した（walltime は 333.5/550.2/1319.4 s との差はあるが、これは
実行中の他プロセス競合による環境要因で、数値の差異ではない）。よって本番既定経路は
開発者系係数 χ/2aF の SLAU で基準①〜④を満たす。

## 2026-11-21: GMRES restart スキャンと既定 360→120 採用（600 万セル見通し）

### 目的と事前宣言

GMRES 基底メモリ =(restart+1)×5 cell×8 B が支配的で、既定 restart=360 では 600 万セルで
118 GB（実測外挿・下記）に達し単一ノード（実メモリ 123 GB・空き ~79 GB）で破綻する。
そこで「**3 格子合計収束 wall が restart=360 基準比 +15% 以内を満たす最小 restart**」を
採用基準として事前宣言し、実測スキャンで崖の位置を確定した。基準は宣言後に変更していない。

### round 1: perf_bench（uniform 起動）— 収束判定は不成立・メモリ実測は有効

`--gmres-max` で restart を変え 256×96×{360,160,80,40,20,10}・512×192×{360,80,40}・
1024×384×{360,40} を仕事量固定（steps 固定）で実行（`results/S5/perf/restart_sweep/p*_*.json`）。

- **収束側は判定不能**: uniform 起動（一様流から細格子で直接 Newton）は本番（格子連続）より
  過酷で、restart ≤80 では 250 steps で ratio ≈ 0.94〜0.99（収束停止）、360/160 のみ前進したが
  360 も step 92 で line search 中断。本番条件で再測が必要と判明した。
- **メモリ側は有効**（1024×384・393,216 cells 実測・`/usr/bin/time -v`）:

| restart | ピーク RSS | /cell | 600 万 cells 換算 |
| --- | --- | --- | --- |
| 360 | 7,750 MB | 19.25 kB | **~118 GB**（破綻） |
| 40 | 2,951 MB | 7.33 kB | **~45 GB** |

  差分 11.9 kB/cell ≈ 基底差分 12.8 kB/cell（320 本×40 B）と整合。**基底以外に ~5.7 kB/cell**
  （流束ワークスペース・probe_ws_・Newton 摂動scratch 等）があり、これが 600 万セルで ~34 GB
  の床になる（restart を 0 にしても消えない。将来の削減対象）。

### round 2: 本番受入モード（格子連続・tol 1e-8・polish 込み・6 スレッド）— 判定成立

`blasius_verification --acceptance --gmres-restart {360,240,160,120,80,40}`（`accept_r*.json`）。
基準 360 の再取得は B 案受入 JSON（`blasius_slau_b.json`）と全収束量がビット一致し、
観測パッチ（fe8025b・8611965）の数値不変を確認した。

| restart | 全格子収束 | steps 合計 | wall 合計 (s) | vs 360 | worst ratio | matvecs 合計 | 収束解 e_cf |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 360 | ○ | 297 | 2169.7 | 基準 | 9.70e-9 | 97,916 | 2.2685/1.1001/0.7102% |
| 240 | ○ | 379 | 1556.8 | −28.2% | 8.58e-9 | 86,954 | 同上（ビット一致） |
| 160 | ○ | 515 | 1256.2 | −42.1% | 9.38e-9 | 81,069 | 同上 |
| **120** | **○** | **658** | **1133.9** | **−47.7%** | **9.77e-9** | **78,750** | **同上** |
| 80 | ×（64×48 が 300 steps で 1.80e-6） | 840 | 1030.4 | −52.5% | 1.80e-6 | 67,859 | — |
| 40 | ×（全格子 1.3e-3〜1.9e-2・cf 57〜63%） | 900 | 672.0 | −69.0% | 1.41e-2 | 42,801 | — |

- 収束する範囲では **step 数増（297→658）を 1 step あたりコスト減（O(m²) 直交化・基底往復）が
  上回り、合計 wall は単調に改善**。matvecs 合計も 360→120 で −20%（1 step の平均 matvec 数が
  restart 未満で頭打ちのため純減）。収束解の e_max_cf は restart に完全非依存（同値）。
- **崖は 80 と 120 の間**（80 は最粗格子が 300 steps 内で収束打ち切り）。「+15% 以内の最小
  restart」基準の充足は 360/240/160/120 の 4 値すべて（いずれも基準より速い）で、**採用値は
  最小の 120**。メモリ 600 万セル換算は基底 4.84 + 非基底 5.9 ≈ 10.7 kB/cell → **~64 GB**（空き
  79 GB に収まるが裕度 ~15 GB。次の一手は非基底 34 GB の削減または前処理強化での restart 80 以下化）。

### 実装と受入再実行

`GmresConfig` 既定 restart/max_iter 360→120（`gmres_solver.hpp`・出典コメント付き）。
`s5_navier_gate` は元々 restart=120 明示で挙動不変、その他 Gate は Newton 既定値非依存で
ctest 8/8 green。

**発見点: 収束・wall だけでなく②境界収支も restart に依存**。新既定 120 の初回受入
（`blasius_slau_r120.json`）で ② が割れた（bc_max 1.34e-11 / 7.74e-11 / 4.02e-10 —
②は 360 のみ達成。240: 8.2e-11・160: 2.0e-10 と単調）。機序は低 restart ほど収束突破点の
最終残差が高いこと（r120 で 1.5e-9〜3.6e-9・r360 で 1e-10 台）で、既存 polish（単発 60 steps・
tol 係数 0.5）が尾を絞りきれない。**基準②（5e-11）は人間承認値のまま動かさず**、polish 側を
「bc を再評価しつつ最大 3 回×60 steps・tol 係数 0.1」へ強化した（`blasius_verification.cpp`。
発動条件 bc_max > 5e-11 は不変のため、②達成済み実行には一切作用しない単調な変更）。

新既定（120）＋強化 polish の本番受入（既定形状・`--flux` なし・HEAD 上記変更込み・
2026-11-21 07:0x〜07:3x・ピーク RSS 265 MB）— **①〜④ 全格子 PASS**:

| 格子 | steps | walltime (s) | residual_ratio | bc_max | e_max_cf | ①〜④ |
| --- | --- | --- | --- | --- | --- | --- |
| 64×48 | 282 | 191.4 | 9.768e-09 | 1.338e-11 | 2.2685% | PASS |
| 128×64 | 241 | 356.5 | 2.939e-10 | 1.476e-11 | 1.1001% | PASS |
| 256×96 | 315 | 1131.6 | 5.154e-10 | 2.915e-11 | 0.7102% | PASS |

- 3 格子合計 wall 1679.5 s（r360 基準 2169.7 s 比 **−22.6%**）。steps 増（297→838）を
  1 step 単価減が上回る構造はスキャン表と同一。④ は ×0.53/×0.77/×0.83 と旧既定
  （×0.95/×1.39/×1.02）から全格子で裕度が拡大。
- ③ e_max_cf は 2.2685/1.1001/0.7102% と restart・polish 変更前后で**ビット一致**（収束解不変）。
- ① の 64×48 = 9.77e-9（上限占有 97.7%）は 360 基準（9.70e-9=97%）と同じ裕度帯のまま。
- 収束解の物理量（cf 分布・bc 収支の符号系）は r360 受入と同じ解に収まっている。

### 600 万セルの見取り図（更新）

| restart（既定） | GMRES 基底/cell | 600 万 cells 換算（非基底 ~5.9 kB/cell 込み） |
| --- | --- | --- |
| 360（旧） | 14.4 kB | ~118 GB（破綻） |
| **120（新）** | 4.8 kB | **~64 GB**（空き 79 GB に収まる・裕度 ~15 GB） |

それでも 600 万セルはメモリ裕度が薄く、6 スレッド前提で数日オーダーのままである。
次候補は (a) 非基底 ~34 GB（ワークスペース・probe_ws_）の削減、(b) 前処理強化で restart 80 以下
でも ①〜④ を満たす道（80 未収束の原因は Newton 側ではなく線形解の質）、(c) 大規模域の
スレッド上限再スキャン。MPI は (a)(b) の後に判断。
