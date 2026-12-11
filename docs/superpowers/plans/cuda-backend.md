# CUDA バックエンド実装計画

設計正本: `docs/cuda_backend_design.md`

## Phase 0: ツールチェーン整備（ユーザー空間・`sudo` 不使用）
- [x] `micromamba` により `~/.local/micromamba/envs/cuda12` へ CUDA 12.8 Toolkit（`nvcc`, `cuda-cudart-dev`, `libcublas-dev`, `cuda-cccl`, `gxx_linux-64=13`）を構築。
- [x] RTX A6000（CC 8.6）上で `nvcc` + `cuBLAS` スモークテスト実行・成功を確認。

## Phase 1: CMake 統合と GPU 常駐データ層
- [x] `programs/CMakeLists.txt` に `option(RANS_ENABLE_CUDA ... OFF)` を追加し、`ON` 時のみ `enable_language(CUDA)` + `CUDAToolkit`（`CUDA::cudart`, `CUDA::cublas`）を有効化。
- [x] `programs/include/rans/cuda/cuda_macros.hpp`: `RANS_HD`、`CUDA_CHECK`、`CUBLAS_CHECK`、デバイス情報取得ヘルパ。
- [x] `programs/include/rans/cuda/device_mesh.hpp` & `programs/src/cuda/device_mesh.cu`:
  - SoA セル幾何・面幾何・セル→面 CSR（固定順残差集約用）・WLSQ CSR 重み（MUSCL 用 `wdx`/`inv` と粘性用 `weights`）・境界パッチ記述子・ライン長ソート済みマルチカラー `LineTopology` を GPU へ一括転送。

## Phase 2: GPU 常駐残差評価（FP64 SoA）
- [x] `programs/include/rans/cuda/cuda_residual.hpp` & `programs/src/cuda/cuda_residual.cu`:
  - 保存変数→原始変数変換（SoA）
  - セル WLSQ 勾配（MUSCL 5 成分および粘性 4 成分）＋境界法線勾配外挿補正
  - Venkatakrishnan 制限関数（CSR 隣接 min/max + 面外挿制限）
  - 一般化 $\kappa$-MUSCL 面再構成＋SLAU / SLAU2 非粘性流束カーネル
  - 分子粘性（定数 / Sutherland）＋Nishikawa $\alpha$-damping（$\alpha=4/3$）粘性流束カーネル
  - 境界条件（粘着壁 G2/G3 断熱・等温、滑り壁、流入 Riemann/Total/FixedVelTemp、流出静圧、遠方 Riemann/OutflowPressure）
  - セル→面 CSR による競合ゼロ・固定順残差集約およびスペクトル半径集計

## Phase 3: FP32 マルチカラー Line-SGS 前処理＋GPU 常駐 Newton–Krylov
- [x] `programs/include/rans/cuda/cuda_line_sgs.hpp` & `programs/src/cuda/cuda_line_sgs.cu`:
  - $5\times 5$ Euler 流束ヤコビアン＋粘性対角・オフ対角ブロック構築（FP32）
  - カラー並列 1 スレッド＝1 ラインの $5\times 5$ Block-Thomas LU 分解および前後進スイープ（FP32、入出力 FP64 変換）
- [x] `programs/include/rans/cuda/cuda_newton_krylov.hpp` & `programs/src/cuda/cuda_newton_krylov.cu`:
  - GPU 常駐右前処理付き GMRES(m)（cuBLAS `ddot`/`daxpy`/`dnrm2`、再直交化付き MGS、Givens 回転）
  - ヤコビアン方向微分 $J\mathbf{v} = (R(U+\varepsilon \mathbf{v}) - R(U))/\varepsilon$ および PTC 対角項を含む GPU 常駐 Newton–Krylov 時間進行（内側ループ PCIe 転送ゼロ）

## Phase 4: 精度・速度検証および監査
- [x] `programs/tests/gates/cuda_backend_gate.cpp`:
  - CPU `EquationSystem` vs `CudaResidualEvaluator` の残差ビット近傍一致検証（相対誤差 `1.32e-14 < 1e-12`）
  - `CudaLineSgsPreconditioner` の前処理効果検証
  - `CudaNewtonKrylovSolver` の残差収束検証（13 桁低下、`ratio = 1.72e-13`）
- [x] `programs/tests/verification/cuda_perf_bench.cpp`:
  - 20.9 万セル（`544 × 384`）および 5.2 万セル（`272 × 192`）での CPU（6T）vs GPU（RTX A6000）残差評価・Newton–Krylov 速度比較ベンチマーク（20.9 万セルで残差 **9.18x**、NK **11.17x**）
- [x] `ctest` 全テスト PASS（CPU ビルド・CUDA ビルド双方）および `python3 scripts/audit_architecture.py --strict` 0 findings を確認し、`main` へコミット。


## Phase 6: 強連成乱流輸送（SA / SA-neg `NV = 6`, SST `NV = 7`）GPU 移植
- [x] `DeviceMesh` へ壁距離 `d_wall_dist` および境界面別乱流 BC 記述子（`TurbPatchDesc`）を追加。
- [x] `CudaResidualEvaluator` へ 2 段階強連成フック（`prepare_primitives_and_gradients`, `update_effective_viscosity`, `finish_residual_on_device`）を追加。
- [x] `CudaTurbTransport`（FP64 SoA SA / SA-neg・SST `k-ω` / `k-ln(ω)` 渦粘性クロージャおよびスカラー輸送残差）を実装。
- [x] `CudaCoupledNewtonKrylovSolver`（統一 `NV = 5 / 6 / 7` Chisholm–Zingg スケーリング・cuBLAS 右前処理 GMRES(m)・`Decoupled` / `FullBlock` 前処理・Constrained PTC）を実装。
- [x] `cuda_coupled_gate`（SA / SST 残差一致 `< 1e-12` ＋ 強連成 JFNK 収束検証）および `cuda_perf_bench --model sa|sst` で 52k / 209k セル精度・速度を実測（209k セルで 1 matvec あたり **10.06× / 10.37×**、総時間 **30.55× / 35.42×**）。
