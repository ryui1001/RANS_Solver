# RANS_Solver CUDA バックエンド設計書

## 1. 背景と実測ボトルネック（2026-12-11 実測基準）

`struct-neumann`（AMD EPYC 7402P 24-Core + NVIDIA RTX A6000 × 2 [48 GB, CC 8.6] + RTX 3090 [24 GB, CC 8.6]）にて、20.9 万セル（`544 × 384 = 208,896` セル、`836,512` 面）の `flat_plate_main`（Newton–Krylov + SA, SLAU + MUSCL2, `RANS_THREADS=6`）を実測した結果は以下の通り。

### 1.1 関数別時間内訳（3 Newton steps, 合計 54.66 s）
- `nk.gmres_solve`（線形求解全体）: **49.59 s（90.7%）**
  - `nk.eval_j_dir`（$J\mathbf{v}$ 残差評価, 461 calls）: **38.18 s（69.8%）**
  - GMRES 本体（dot / axpy / MGS 等, 457 matvecs）: **8.71 s（15.9%）**
  - `nk.precond_apply`（Line-SGS 前処理, 461 calls）: **2.71 s（5.0%）**
- 残差評価 751 calls の内部内訳（合計 38.83 s）:
  - `inv.reconstruct`（WLSQ 勾配＋リミッタ＋MUSCL）: **23.05 s（59.4%）**
  - `inv.flux`（SLAU 流束＋セル集約）: **7.77 s（20.0%）**
  - `eq.viscous`（Nishikawa $\alpha$-damping 粘性流束＋セル集約）: **7.04 s（18.1%）**
  - 境界条件・原始変換・有限値検査: **0.97 s（2.5%）**

### 1.2 CPU スレッドスケーリング（メモリ帯域律速の実証）
`perf_bench --mode residual`（`544 × 384`）での実測:
- `RANS_THREADS=6`: **61.6 ms/eval**（最速 60.8 ms）
- `RANS_THREADS=12`: **81.8 ms/eval**
- `RANS_THREADS=24`: **75.5 ms/eval**

6 スレッドでメモリ帯域が飽和するため、CPU 並列数の増加ではこれ以上高速化できない。メモリ帯域が桁違いに広い GPU（RTX A6000: 768 GB/s, RTX 3090: 936 GB/s）へ **Newton–Krylov の内側ループ全体を常駐** させることで大きな高速化を得る。

## 2. 基本設計方針

1. **完全 GPU 常駐（PCIe 転送ゼロの内側ループ）**
   - 残差評価・GMRES・前処理の一部だけをオフロードすると 1 ステップあたり数百回の PCIe 往復が発生する。
   - 幾何・トポロジ・WLSQ 重み・ライン構造は初期化時に 1 回だけ GPU へ転送し、状態量・残差・GMRES 基底・前処理行列をすべて GPU 常駐にする。
2. **SoA（Structure of Arrays）メモリレイアウト**
   - CPU 側の `std::vector<Conservative>`（AoS）から、GPU 側では `rho[N], rhou[N], rhov[N], rhow[N], rhoE[N]` 等の SoA 配列へ変換してコアレスメモリアクセスを最大化する。
3. **混合精度戦略（FP64 残差＋FP32 前処理）**
   - 状態量・残差評価・GMRES 基底は収束精度（$10^{-11}$ 級）維持のため **FP64** を厳守する。
   - GA102（RTX A6000 / 3090）は FP64 が FP32 の 1/64 であるため、GMRES 内部の Line-SGS 前処理（$5\times 5$ ブロック三重対角 LU 分解・前後進スイープ）は **FP32** で実行する。これによりメモリ転送量とレジスタ消費を半減し、高い占有率（occupancy）を確保する。
   - 強連成 `NV=6/7` へ拡張する際も、Chisholm–Zingg 対称物理スケーリング後の無次元線形系に対して FP32 前処理を適用する。
4. **カラー内ライン長ソート付き非構造マルチカラー Line-SGS**
   - `LineTopology`（Mavriplis 1999 重み付きグラフ）のカラー別ライン群を GPU 転送時に **各カラー内でライン長降順ソート** することで、同一ワープ内のスレッド発散（warp divergence）を抑制する。
5. **CPU / CUDA 切替と純粋 C++20 公開ヘッダ**
   - CMake オプション `-DRANS_ENABLE_CUDA=ON/OFF`（既定 `OFF`）で切替可能とし、`OFF` 時は既存の CTest 22 本および `scripts/audit_architecture.py --strict`（0 findings）を完全に維持する。
   - 公開ヘッダ（`include/rans/cuda/*.hpp`）には `<cuda_runtime.h>` を露出させず、呼び出し側（`main/`, `tests/`, 将来の GUI）から純粋な C++20 として透過的に利用できるようにする。
   - 命名規約に従い、一時的な段階プレフィックス（`s1_`〜`s6_` 等）は一切使用しない。

## 3. モジュール構成（1 対 1 対応・500 行以内）

| ヘッダ (`programs/include/rans/cuda/`) | 実装 (`programs/src/cuda/`) | 責務 |
| :--- | :--- | :--- |
| `cuda_macros.hpp` | — | `RANS_HD`、デバイス情報構造体・照会宣言 |
| `device_mesh.hpp` | `device_mesh.cu` | 幾何・CSR トポロジ・WLSQ 重み・境界パッチ・ライン長ソート済み `LineTopology` の GPU 常駐転送 |
| `cuda_residual.hpp` | `cuda_residual.cu` | GPU 常駐残差評価（原始変換・WLSQ 勾配・Venkatakrishnan リミッタ・$\kappa$-MUSCL・SLAU/SLAU2・Nishikawa $\alpha$-damping 粘性・境界条件・固定順セル集約） |
| `cuda_line_sgs.hpp` | `cuda_line_sgs.cu` | FP32 マルチカラー Line-SGS 前処理（5x5 ブロック構築・LU 分解・カラー並列 Block-Thomas 前後進スイープ） |
| `cuda_newton_krylov.hpp` | `cuda_newton_krylov.cu` | GPU 常駐右前処理付き GMRES(m)（cuBLAS `ddot`/`daxpy`/`dnrm2`＋融合カーネル）および JFNK 時間進行（PTC / ラインサーチ） |

## 4. VRAM 見積もり（100 万セルあたり）

| バッファ | `NV=5` (平均流) | `NV=7` (強連成 SST) | 備考 |
| :--- | ---: | ---: | :--- |
| 幾何・CSR・WLSQ 重み・状態・勾配・面流束 (SoA, FP64) | ~1.8 GB | ~2.3 GB | 固定常駐 |
| Line-SGS ブロック行列 (FP32) | ~0.3 GB | ~0.6 GB | FP64 比で半減 |
| GMRES(120) 基底ベクトル (FP64) | ~4.8 GB | ~6.7 GB | restart=40 なら 1/3 |
| **合計** | **~6.9 GB** | **~9.6 GB** | A6000 (48 GB) で 500〜600 万セル級対応 |

## 5. 検証基準

1. **精度検証（`cuda_backend_gate`）**:
   - 残差評価（MUSCL2 + Venkatakrishnan + SLAU + Nishikawa 粘性 + 粘着壁/流入/流出/遠方境界）が CPU `EquationSystem` と相対誤差 $< 10^{-12}$ で一致すること。
   - GPU FP32 マルチカラー Line-SGS 前処理が有効に機能し、GPU 常駐 Newton–Krylov が CPU 版と同等の残差低下・収束を達成すること。
2. **速度検証（`cuda_perf_bench`）**:
   - 20.9 万セル（`544 × 384`）および中規模格子で、CPU（EPYC 7402P `RANS_THREADS=6`）と GPU（RTX A6000）の残差評価 1 回あたり時間・Newton–Krylov 1 ステップ時間を同一条件で比較・記録すること。
3. **既存回帰・静的監査**:
   - `-DRANS_ENABLE_CUDA=OFF` および `ON` の双方で既存 CTest 22/22 PASS＋新規 `cuda_backend_gate` PASS。
   - `python3 scripts/audit_architecture.py --strict` が 0 findings であること。


## 6. 実測精度・速度検証結果（RTX A6000 vs EPYC 7402P 6T）

計測環境: `struct-neumann`（CPU: AMD EPYC 7402P `RANS_THREADS=6` / GPU: NVIDIA RTX A6000 48 GB, CC 8.6, CUDA 12.8.93）。
テストケース: 2D 平板層流（SLAU + $\kappa=1/3$ MUSCL + Venkatakrishnan + Nishikawa $\alpha$-damping + 境界法線勾配外挿）。

### 6.1 精度検証（`cuda_backend_gate`）

- **CPU vs GPU 残差一致（`32 × 24` 平板）**: 相対 $L_2$ 誤差 **`1.321e-14`**、最大相対誤差 **`3.412e-12`**（FP64 機械精度レベルで一致）。
- **GPU 常駐 Newton–Krylov 収束（FP32 マルチカラー Line-SGS + FP64 JFNK + cuBLAS GMRES, `16 × 16` 平板 25 step）**: 残差 $L_2$ が `5.056e+06 → 8.677e-07`（相対比 **`1.716e-13`**、13 桁低下）、全セル正値性維持。

### 6.2 速度・精度ベンチマーク（`cuda_perf_bench`）

| 格子規模（セル数） | 残差 CPU/GPU 相対 $L_2$ | 残差 CPU (6T) | 残差 GPU (A6000) | 残差高速化 | NK 3 step CPU (6T) | NK 3 step GPU (A6000) | NK 合計高速化（1 matvec 比） |
|---|---:|---:|---:|---:|---:|---:|---:|
| `272 × 192`（52,224） | `1.797e-14` | `12.416 ms` | `2.364 ms` | **5.25x** | `5,580 ms` (`30.49 ms/mv`) | `1,320 ms` (`9.57 ms/mv`) | **4.23x** (**3.19x**) |
| `544 × 384`（208,896） | `1.099e-14` | `52.390 ms` | `5.706 ms` | **9.18x** | `24,015 ms` (`131.23 ms/mv`) | `2,150 ms` (`21.93 ms/mv`) | **11.17x** (**5.98x**) |

GPU 側 Newton–Krylov（`544 × 384`、98 matvecs、計 `2,149.5 ms`）の時間内訳:
- 残差評価（`k_interior_faces` 等）: `760.3 ms`（35.4%）
- FP32 マルチカラー Line-SGS 前処理: `942.7 ms`（43.9%）
- cuBLAS GMRES ベクトル演算: `387.7 ms`（18.0%）
- その他（PTC・ラインサーチ等）: `58.8 ms`（2.7%）

2D `544 × 384` ではカラーあたりライン数が 272 本（RTX A6000 の 84 SM に対して約 3.2 スレッド/SM）にとどまるため前処理比率が 44% となっているが、3D 格子（$(i,k)$ 方向に数千〜数万ライン）では全 SM が飽和し、さらなる高速化が見込める。


## 6. 強連成乱流輸送（SA / SA-neg `NV = 6`, SST `k-ω` / `k-ln(ω)` `NV = 7`）GPU 拡張

### 6.1 モジュール構成

- `DeviceMesh` 拡張: 壁距離 `d_wall_dist` と境界面別乱流 BC 記述子（`TurbBcKind`: `Preserve`, `WallZero`, `InletRatio`, `InletFixed`, `WallOmega`, `WallLogOmega`）を GPU 常駐化。
- `CudaResidualEvaluator` 2 段階フック:
  1. `prepare_primitives_and_gradients()`（原始量・分子粘性 `d_mu_mol_`・粘性速度勾配 `d_grad_visc_`）
  2. `CudaTurbTransport::compute_eddy_viscosity()` → `update_effective_viscosity()`（`μ_eff = μ_mol + μ_t`, `κ_eff = κ_mol + κ_t`）
  3. `finish_residual_on_device()`（平均流 5 変数残差）＋ `CudaTurbTransport::evaluate_residual_on_device()`（乱流 1〜2 変数残差）
- `CudaTurbTransport` (`cuda_turb_transport.hpp/.cu`):
  - SA / SA-neg（`use_ft2`, `sa_neg` 両対応）および SST `k-ω` / `k-ln(ω)` の渦粘性クロージャ・WLSQ 勾配・生成／破壊源項・1 次風上対流＋拡散流束・セル固定順集約をすべて FP64 SoA で GPU 上実行。
- `CudaCoupledNewtonKrylovSolver` (`cuda_coupled_nk.hpp/.cu`):
  - `NV = 5 / 6 / 7` 統一 SoA ベクトル上で Chisholm–Zingg スケーリング・cuBLAS 右前処理 GMRES(m)・`Decoupled`（FP32 5×5 Line-SGS ＋ GPU FD 乱流対角）および `FullBlock`（バッチ列摂動によるセル別 `NV × NV` 密ブロック求解）・Ceze–Fidkowski Constrained PTC ラインサーチを完全 GPU 常駐実行。

### 6.2 精度・性能実測結果（RTX A6000 vs EPYC 7402P `RANS_THREADS=6`）

#### CPU vs GPU 残差一致精度（`cuda_coupled_gate` および `cuda_perf_bench`）

| モデル | 格子 | `mean_rel_L2` | `turb0_rel_L2` | `turb1_rel_L2` |
| --- | --- | --- | --- | --- |
| SA-neg (`NV = 6`, `ft2=0`, 負値セル含) | `28 × 20` | `1.77e-14` | `6.09e-18` | — |
| SA (`NV = 6`, `ft2=1`) | `28 × 20` | `1.77e-14` | `5.36e-17` | — |
| SST `k-ln(ω)` (`NV = 7`) | `28 × 20` | `1.72e-14` | `2.36e-15` | `4.41e-15` |
| SST `k-ω` (`NV = 7`) | `28 × 20` | `1.72e-14` | `2.36e-15` | `1.19e-16` |
| SA-neg (`NV = 6`) | `544 × 384` (209k) | `2.48e-14` | `1.85e-15` | — |
| SST `k-ln(ω)` (`NV = 7`) | `544 × 384` (209k) | `2.45e-14` | `2.68e-15` | `6.38e-16` |

#### 強連成 JFNK 速度比較（`Decoupled` 前処理、`gmres_max=40`）

| モデル | 格子（セル数） | CPU (`RANS_THREADS=6`) | GPU (RTX A6000) | 1 matvec あたり倍率 | 総時間倍率 |
| --- | --- | --- | --- | --- | --- |
| SA-neg (`NV = 6`) | `272 × 192` (52k, 3 steps) | 5,934.2 ms (48.25 ms/mv) | 471.6 ms (8.73 ms/mv) | **5.52×** | **12.58×** |
| SST `k-ln(ω)` (`NV = 7`) | `272 × 192` (52k, 3 steps) | 6,918.1 ms (56.25 ms/mv) | 438.9 ms (8.78 ms/mv) | **6.41×** | **15.76×** |
| SA-neg (`NV = 6`) | `544 × 384` (209k, 2 steps) | 17,536.8 ms (213.86 ms/mv) | 574.0 ms (21.26 ms/mv) | **10.06×** | **30.55×** |
| SST `k-ln(ω)` (`NV = 7`) | `544 × 384` (209k, 2 steps) | 19,042.0 ms (232.22 ms/mv) | 537.7 ms (22.40 ms/mv) | **10.37×** | **35.42×** |
