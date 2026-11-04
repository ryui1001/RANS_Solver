# ソルバー設計概要(計画 — 実装はソルバーフェーズ)

状態: **設計案**。実装されたコードは存在しない(Phase 2 は足場まで)。
実装時の数式根拠は `docs/specs/` と `datasets/knowledge/README.md` の文献 ID に
対応づける(AGENTS.md)。仕様変更は OpenSpec 経由。

## 全体構成

```
mesh (datasets/benchmarks/* → tools/processing で内部形式化)
  → C++ ソルバ本体 (src/、圧縮性 RANS・セル中心 FVM)
  → results/ (解・残差履歴 CSV・整合性の取れた実行メタデータ)
  → tests/verification (比較テスト) × tests/criteria (閾値)
  → results/validation/<run_id>/ (合否証跡)
```

## C++ コア (src/ — CMake targets、現状は harness_smoke のみ)

| モジュール | 責務 | 主な文献根拠(datasets/knowledge/ ID) |
|---|---|---|
| mesh | 内部接続形式・体積/面積・壁距離・品質検査 | cfd-mesh-io スキル |
| states/eos | 保存量↔原始量、気体定数・Sutherland 粘度 | 015 |
| flux | 対流 flux(Roe/AUSM 系)+勾配再構成+limiter | 005/008(Roe 定義転記) |
| viscous | 粘性 flux・格子上勾配 | 008 |
| time | 明示/陰的進行・CFL・残差監視 | 005 |
| bc | BC オブジェクト(亜音速入出力/壁/対称/mixing-plane 等)。特性境界は 012 の手順 | 012・009 |
| turb (SA) | 渦粘性輸送・壁境界・低 Re 挙動 | **001・002**・007 |
| turbo | 回転座標源項(遠心+コリオリ)、mixing-plane 連成、性能係数(rothalpy/Euler 仕事) | 012・cfd-turbomachinery スキル |
| io | 内部バイナリ入出力・結果 CSV/PNG 用ダンプ | — |

設計上の固定方針(Phase 2 決定):
- テキストメッシュ形式のパーサは Python 側(`tools/processing/`)。C++ は
  内部バイナリのみ読む(変換ミスの追跡を 1 箇所に)
- BC は switch でなくオブジェクト。MRFSlip など回転系対策で内部点
  再構成の分岐が散在すると壊れる(cfd-boundary-conditions)
- 負の渦粘性は仕様で 1 方式のみ実装(両方置いて切り替えない)

## Python 層 (tools/)

- `tools/processing/` — メッシュ変換・結果処理の純関数群(読取専用で
  datasets/ を触らない)。import 規約: `from processing.x import y`
  (pytest設定=tools/pyproject.toml、`tests/conftest.py` 参照)
- `tests/verification/` — pytest。閾値は必ず `tests/criteria/*.toml`
  から読む(テスト直書き禁止)。決定的・tmp_path・ネットワーク依存なし
- 実行は `tools/scripts/test_python.sh`(.venv 優先、無ければ uvx フォールバック)

## 検証の 2 系統

| 系統 | 目的 | 実体 |
|---|---|---|
| MMS | 離散の次数が理論通りか(数値バグ検出) | cfd-mms-verification スキル。criteria は次数下限のみ・導出可能なので初期から approved 可 |
| ベンチマーク | 実対象流との比較 | cfd-validation-protocol スキル + datasets/benchmarks/*/README.md §8。基準 draft の間は skip |

## ディレクトリ規約

| 領域 | git | 変更規則 |
|---|---|---|
| src/ tools/ tools/scripts/ | 入る | 通常レビュー |
| datasets/ | README・変換スクリプトのみ。生データは CHECKSUMS で管理 | 生データ無改変 |
| tests/criteria/ | 入る | **開発コードと同コミットで変更しない**(check_criteria_change.sh) |
| build/ results/ | 除外 | 再生成可能であること |

## 性能・並列(ソルバーフェーズで方針決定する事項、OpenSpec タスクへ)

- スレッド並列(初期)→ MPI(OpenMPI は導入検証済)。先に単一スレッドで
  正しさを固定し、並列化は数値不変テスト(ビット一致または閾値内)と共に入れる
- 目標対象:LS89 級(~10⁶ 要素)が対話的な速度で回ることを 1 つの目安にする
