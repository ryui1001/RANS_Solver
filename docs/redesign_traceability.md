# RANS_Solver 抜本設計刷新トレース表（Wave 0〜Wave 6）

基準線タグ: `s6-baseline`（CTest 21/21 PASS、`results/S6/acceptance.json` 10/11 PASS, 0 FAIL, 1 SKIP）

## 要件・改修項目トレース表

| ID | Wave | カテゴリ | 対象ファイル / コンポーネント | 完了条件（DoD） | 状態 |
| :--- | :--- | :--- | :--- | :--- | :--- |
| W0-01 | Wave 0 | 基準線 | Git (`s6-baseline`) | 既存 S6 成果をタグ固定し、CTest 21/21 PASS を確認 | DONE |
| W0-02 | Wave 0 | 静的監査 | `scripts/audit_architecture.py` | `dynamic_cast`, `getenv`, ジャグ配列, `mesh.structured`, ファイル行数上限を機械検査 | DONE |
| W0-03 | Wave 0 | 文献整備 | `datasets/knowledge/` (`README.md`, `MISSING.md`, `references_redesign.bib`, 公開 PDF) | 6 分野の一次原典 BibTeX・公開 PDF 取得・数式リファレンス `docs/theory_redesign_reference.md` 整備 | DONE |
| W1-01 | Wave 1 | 非構造 4 層 | `rans/mesh/mesh.hpp`, `mesh_topology.hpp`, `spatial_index.hpp` | `PeriodicTransform`（並進＋回転行列）、フラット CSR `MeshTopology`（cell_to_faces, cell_to_neighbors, face/cell colors）、共通 `SpatialIndex`（KD-tree）を実装 | DONE |
| W1-02 | Wave 1 | 非構造 4 層 | `recon/`, `bc/`, `mesh/wall_distance.cpp`, `time/` | 6 箇所の独自トポロジ・ジャグ配列・二重 KD-tree を共有 `MeshTopology` / `SpatialIndex` へ統一、`Mesh::structured` のコア漏れを解消 | DONE |
| W2-01 | Wave 2 | 勾配共有・3D | `rans/grad/gradient_bank.hpp`, `terms/viscous_term.cpp`, `solver/coupled_solver.cpp` | ステップ毎の 3D 速度・温度勾配を `GradientBank` で 1 回計算・粘性項/乱流輸送間で共有 | DONE |
| W2-02 | Wave 2 | 3D 乱流閉包 | `rans/model/turbulence_model.hpp`, `sa_model.cpp`, `sst_model.cpp`, `scalar_transport.*` | `compute_eddy_viscosity` および乱流セルコンテキストを 3D 速度勾配テンソル（`grad_w` 含む、3D 渦度・ひずみ）へ統一、重複勾配計算を撤去、3D せん断単体テスト追加 | DONE |
| W3-01 | Wave 3 | 非構造ライン | `rans/mesh/line_topology.hpp`, `time/line_sgs_preconditioner.cpp`, `turb/scalar_line_sgs.cpp` | Mavriplis (1999) 重み付きグラフによる座標軸非依存ライン抽出（長さ 1 ライン混在・マルチカラー）を実装し平均流・乱流で共有、グローバル $y$ 軸判定＆全領域フォールバックを撤去 | DONE |
| W3-02 | Wave 3 | 神クラス解体 | `rans/turb/scalar_transport.*`, `turb/scalar_transport_multi.cpp`, `turb/scalar_transport_diagnostics.cpp` | ジャグ配列を全面 CSR 化し、500 行以内に 3 分割して `oversized_src` 0 件を達成 | DONE |
| W4-01 | Wave 4 | 結合整理 | `solver/solver.cpp`, `time/newton_krylov_integrator.cpp`, `core/profiler.hpp`, `core/parallel_for.cpp` | `dynamic_cast` 0 件、コア層 `getenv` 0 件（明示 `Config` 注入） | DONE |
| W4-02 | Wave 4 | ドライバ解体 | `io/field_dump.*`, `app/*_driver.*`, `main/*.cpp` | `FieldDumpFile` フラット化、共通ドライバ/I/O をライブラリ昇格、`main/` を 120 行以下へ解体、`audit_architecture.py --strict` 0 件 PASS | DONE |
| W5-01 | Wave 5 | 空間離散化 | `grad/ls_stencil.cpp`, `grad/gradient_evaluator.cpp` | Householder QR 分解 WLSQ＋境界拘束 WLSQ 実装、`LsStencilCsr::weights` で $A^T A$ 条件数二乗を撤去 | DONE |
| W5-02 | Wave 5 | 粘性・リミッタ・流束 | `terms/viscous_term.cpp`, `recon/slope_limiter.cpp`, `flux/slau2_flux.*`, `flux/l2roe_flux.*` | Nishikawa $\alpha$-damping ($\alpha=4/3$) 統一・内面/周期コピペ撤去、スケール不変 VK-eps & $R_3$ リミッタ（`Minmod` スタブ削除）、SLAU2 / L2Roe 追加、全 Gate & MMS 検証 | DONE |
| W6-01 | Wave 6 | 乱流刷新 | `turb/sa_model.cpp`, `turb/sst_model.cpp`, `turb/turb_bc.*` | SA-neg (Allmaras et al. 2012) 実装、SST $\tilde{\omega}=\ln\omega$ 変換 (Bassi et al. 2005) + `TurbWallLogOmegaBc` 実装 | DONE |
| W6-02 | Wave 6 | 強連成 JFNK | `time/coupled_newton_krylov.*`, `tests/gates/s6_coupled_jfnk_gate.cpp` | 統一状態ベクトル `NV=5/6/7` 強連成 JFNK（Chisholm-Zingg スケーリング＋Ceze-Fidkowski Constrained PTC＋分離/全ブロック前処理切替）、CTest 22/22 PASS・`audit_architecture.py --strict` 0 件 | DONE |
