# RANS_Solver

3次元圧縮性 RANS/URANS ソルバー開発プロジェクト（有限体積法定式化に準拠したモジュラー C++20 / CUDA 実装）。

## ディレクトリ構成

| パス | 内容 | Git |
|---|---|---|
| `programs/include/rans/` | モジュール公開ヘッダ（1対1対応） | 追跡 |
| `programs/src/` | 実装（core / mesh / flux / recon / bc / model / grad / terms / time / solver / cuda / app） | 追跡 |
| `programs/main/` | 部品組み立て型アプリケーション（`flat_plate_main`, `cgns_rans_main`, `multizone_rans_main` 等） | 追跡 |
| `programs/tests/gates/` | 機能別統合 Gate テスト（`mesh_gate`, `navier_gate`, `sa_gate`, `sst_gate` 等） | 追跡 |
| `programs/tests/verification/` | 数値ベンチマーク検証（Euler, Navier/SA/SST MMS, Blasius, 周期翼列, MRF, Mixing-Plane, 壁関数等） | 追跡 |
| `programs/tools/` | Python 可視化・後処理スクリプト | 追跡 |
| `AGENTS.md` | 開発規則・規約 | 追跡 |
| `openspec/` | 仕様・タスクの正本 | 追跡 |
| `STATUS.md` | 現在状態の正本 | 追跡 |
| `docs/` | 設計書・技術報告（`architecture_design.md`, `s{N}_implementation.md` 等） | 追跡 |
| `datasets/` | ベンチマーク原本・論文PDF・実験データ（改変禁止） | 不入り |
| `results/` | 計算・検証ログと生成プロット | 不入り |
| `build/` | ビルド成果物 | 不入り |

`benchmarks` はユーザー指定の綴り。原本および GPPS/ETH の実データは Git 追跡禁止。

## 開発前に読むもの

1. `AGENTS.md`（開発規則・設計規約）と `STATUS.md`（現在状態）
2. `docs/architecture_design.md`（システム構造）
3. `openspec/` および対象ベンチマークの `datasets/benchmarks/<id>/README.md`

## ビルドとテスト

```bash
cmake -B build -S programs -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

Windows（Visual Studio + Ninja）:

```powershell
uv tool install ninja   # 初回のみ
powershell -NoProfile -ExecutionPolicy Bypass -File programs/tools/scripts/setup_cgns.ps1
powershell -NoProfile -ExecutionPolicy Bypass -File programs/tools/scripts/build.ps1 -Test
```

詳細は `docs/windows_build.md`。
