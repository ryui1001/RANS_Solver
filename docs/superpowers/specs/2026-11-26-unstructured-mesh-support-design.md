# 非構造格子対応の設計書

作成日: 2026-11-26
対象: 非構造格子の実装ギャップ詰め直し（再構成・前処理・検出）
前提: S1〜S6 は完了済み（S5 は承認待ち）。S6 壁距離は `s6_wall_distance_gate` で非構造（手組み O グリッド）検証済み。本設計は対話調査の結果にもとづき、人間が chat で決定した 2 点（①スコープを広げる ②Upwind4 × 非構造は fail-fast）を前提にする

## 1. 意図と理由

現状、README・受入・ドキュメントのいずれも「非構造格子対応」と断言しておらず、実際に動くかどうかも確認されていない。調査の結果、**読み込み経路はほぼ動く**（CGNS Unstructured 読取・共有ビルダ・`.rmesh` リーダ）一方、**再構成と前処理の 2 本柱が構造格子前提**だった。

- `Upwind4`：等間隔 4 点 Lagrange 重み `(1/16, −5/16, +5/16)` を使う。セル選択には面法線（`pick_aligned_cell`）を使って含むが、面位置・セル距離・メトリクスは一切使わない（非等間隔セル位置を反映しない）。非構造格子では**静黙に誤った再構成値**を出す（フェイルファストなし）。唯一の実務上危険な箇所。
- `Line-SGS`：構造検出は「y 方向の行検出（ymin 行のセル数 nx）＋ `nc % nx == 0` ＋ 添字算術（`other == lc_id ± lnx / ± 1`）」で、**矩形配置・x-fast 行優先のセル id 順**のみを正しく回収する。非矩形配置（任意ビルダ順）・O グリッド（アジムス方向周期）・3D の z 層は**検出不能で静黙フォールバック**（block_jacobi_fallback）。性能は下がるが正しさは崩れない。

したがって本設計は、「非構造格子は対応している」と言える範囲を**改めて定義し、再構成の安全性を必ず担保し、前処理の検出を緩和する**ラウンドにする。

## 2. 人間が決定した事項（本設計の前提）

1. **スコープは広げる**（2026-11-26 chat）：最小単位の実装（非構造検出・Upwind4 fail-fast・recon 既定化・Gate）に加え、metric-aware な再構成方針と Line-SGS 構造検出緩和（曲ぎられた構造格子の回収）を含める。
2. **Upwind4 × 非構造は fail-fast**（2026-11-26 chat）：非構造メッシュ + Upwind4 は例外で中断。静黙フォールバックは置かない。構造格子の既定構成（S3/S4/S5）は維持する。

## 3. 現状の実態（2026-11-26 調査記録）

### 3.1 読み込み経路

| 経路 | 動作 | 制約 |
|---|---|---|
| CGNS Unstructured リーダ | ✅ | Unstructured のみ（Structured は例外拒否）。体積は HEXA_8/TETRA_4 のみ。QUAD_4/TRI_3 は境界面扱い。単一 census 融合（GridConnectivity 非読取）。BC は名前・点集合のみ |
| `UnstructuredMeshBuilder` + `.rmesh` リーダ（内部バイナリ） | ✅ | HEXA_8/TETRA_4、面 census・DD 補償幾何・validate 済み。S6 の壁距離 Gate で手組み O グリッドを実走済み |
| 2D 実格子（bump2d 等） | ❌ | QUAD_4 は境界面扱い、Structured は拒否、Plot3d は未実装（`docs/mesh_io_gap_20261121.md`） |

### 3.2 再構成（reconstructor.*）

| 方式 | 幾何の扱い | 非構造時 |
|---|---|---|
| FirstOrder | なし（セル値そのまま） | ✅ 安全 |
| MUSCL | LS 勾配（`build_ls_stencils`・面幾何ベース）＋ 実幾何 r_L/r_R（面重心 − セル重心）＋ 制限関数 | ✅ 安全 |
| Upwind4 | 等間隔 Lagrange 重みのみ（メトリクス・距離を使わない） | ❌ **危険（静黙の誤値）** |

### 3.3 前処理（Line-SGS）

- 検出（`ensure_line_cache`）：ymin 行のセル数 `count` から `nx_` を推定し `nc % nx_ == 0` を要求 → `ny_ = nc / nx_`。
- 列分解（`build_col`）は `c = i + nx_ * j` の添字算術でセルを引く。
- x-direction 隣接の特定は `other == lc_id ± 1`、y-direction は `other == lc_id ± lnx`。
- 非矩形配置では検出不能 → `structured_ok_ = false` → apply で `BlockJacobiPreconditioner::apply_raw` にフォールバック（正しさは崩れない）。
- `y_minus_/x_minus_` 等は内部アトリビュートにキャッシュされ、build ごとに再構築されるが、セル id が再配置されても再構築されないまま古いルックアップが残る可能性（→ 実装タスクで確認）。

### 3.4 metric-aware 再構成の位置づけ

本ソルバーは物理空間の保存型 FVM で、curvilinear mapping・metric 項はそもそも存在しない（`grep` で metric/Jacobian は LU-SGS 等の関係のみ）。MUSCL は LS 勾配＋実幾何 r で「距離・メトリクスを使った幾何ベース」の最小形を既に持ち、非構造に最適である。

厳密な「metric-aware 再構成」（非等間隔幾何から重みを計算する 4 次 Lagrange の一般化等）は本ソルバーの現行アーキテクチャでは意味を持たない（metric 項が存在しない）。本設計では「非等間隔幾何に対応した高次化」を**別ラウンド候補**として明示的に退避し、本設計の本質は「MUSCL（幾何ベース）の既定化と検証」に置く。

## 4. 目標・目標外・失敗に見えるもの

**目標**
- `Mesh::structured` フラグを導入し、建設子（Box/FlatPlate/Unstructured）が明示的に設定する
- Upwind4 × 非構造 → `SolverError`（fail-fast）— 全経路・全ドライバに対して効く
- 非構造メッシュ時の recon 既定値は MUSCL（構造格子は現状の upwind4 を維持）
- MUSCL が非構造メッシュ（手組み HEXA_8）を処理でき、Gate で確認できる
- Line-SGS 検出の緩和：壁法線方向の鎖検出で「セル id 順が任意でも壁法線方向の鎖を張れる」メッシュを Line-SGS に載せられるようにする（2D 矩形・曲ぎられた矩形配置・3D 構造格子。O グリッド・任意非構造は対象外）
- 文書・受入記録に「非構造対応範囲」と「前処理は検出不能時に block_jacobi_fallback」を明記する

**目標外（別ラウンド候補として記録）**
- 2D 実格子（bump2d/flatplate2d/backstep2d/coflowingjet2d）の読み込みと実格子検証（Plot3d/QUAD_4/Structured は別設計）
- 3D bump3d の本番 Line-SGS（`k-ω SST`・S6b の対象。本設計の Line-SGS 緩和は 2D/3D 共通の検出に適用されるが、S6b の k-ω SST 連成は別ラウンド）
- O グリッド（アジムス周期境界・z リング）の Line-SGS（周期境界を持つ壁法線鎖の扱い）
- 4 次 Lagrange 重みの幾何依存化（非等間隔 Lagrange の一般化）

**失敗に見えるもの（anti-goals）**
- 非構造メッシュを渡すドライバを「直し」で誤った recon を静黙既定化すること
- Line-SGS の検出緩和を急いで通し、「構造だと誤認して添字算術で壊れる」Silent エラーを確認せずに既定 ON にすること
- fail-fast を「起動時のみ」に限定し、ランタイムでの再評価経路で例外を逃がすこと（正攻法は constructor/メソッドガード）
- Upwind4 の既定維持と 非構造禁止を矛盾させる（構造格子は現状維持、非構造は明確に拒否）

## 5. 制約

- 構造格子の既定構成（S3/S4/S5 の受入・ビット一致）は**不変**
- スカラー分の 2D 運用（wall distance・unstructured builder・s6 系 Gate）の挙動は不変
- 面・セルループ内に分岐を作らない方針は既存と同じ（recon ガードはメソッド入口の「1 回」チェックのみ）
- `datasets/`・`results/` は編集しない。Git 登録禁止のまま

## 6. 検討した案と採用

### 6.1 非構造判定（Mesh::structured）

| 案 | 採用 |
|---|---|
| 案 A: Mesh 構造体に `bool structured = true` を追加し、ビルダが明示的に設定（box/flatplate は true、unstructured は false） | ✅ 採用 |
| 案 B: メッシュ内容からのヒューリスティック検出（行検出・nx 推定・座標分布） | 不採用（誤判定が silent な誤差になる） |

案 A は誤検出が起きえない（ビルダが真実を持つ）。案 B は Line-SGS 検出と同種の誤検出リスクを増やす。

### 6.2 Upwind4 fail-fast の位置

| 案 | 採用 |
|---|---|
| 案 A: `Upwind4Reconstructor::reconstruct_faces` 入口のガード（例: `Mesh::structured == false` なら例外） | ✅ 採用 |
| 案 B: ドライバ（flat_plate_main 等）の recon 選択時にだけガード | 不採用（ドライバの数に応じて保証が不統一になり、テスト経路を迂回できない・reconstructor 直接呼び出しで回避可能） |

案 A は全経路・全呼び出しで同じ保証を与え、面・セルループの外側（recon メソッドの入口）で 1 回だけ判定する。例外は `SolverError(ErrCode::InvalidParameter, ...)` で、`scheme_name()`/`--help` ではなく内部例外として全連鎖へ伝搬する。

### 6.3 非構造時の recon 既定値

| 案 | 採用 |
|---|---|
| 案 A: recon 未指定時に mesh kind で自動選択（構造→upwind4、非構造→MUSCL）、明示指定はそのまま（構造格子は現状維持） | ✅ 採用 |
| 案 B: recon 未指定の全既定を MUSCL にし、構造格子での upwind4 は明示オプトイン | 不採用（S3/S4/S5 受入の既定を変えるため） |
| 案 C: 非構造メッシュでは upwind4 は絶対に拒否し、既定は MUSCL | 案 A のサブセット。構造格子の受入は維持するため、案 A で包含 |

案 A はドライバが少数しかないこの現段階で実装漏れを最小化できる。ドライバの recon 選択ロジックは `flat_plate_main` と将来の非構造ドライバで同じヘルパ（`make_default_recon(mesh)`）を使う形にまとめる。

### 6.4 metric-aware 再構成

| 案 | 採用 |
|---|---|
| 案 A: 既存 MUSCL（LS 勾配＋実幾何 r）を非構造既定化し、手組み HEXA_8 Gate で検証 | ✅ 採用 |
| 案 B: 4 次 Lagrange 重みの幾何依存化（非等間隔幾何から重みを計算） | 不採用（別ラウンド候補） |

### 6.5 Line-SGS 検出緩和

| 案 | 採用 |
|---|---|
| 案 A: 現状検出（ymin 行のセル数 + nx 割り算 + 添字算術）を維持、それ以外は自動フォールバック | 不採用（本設計の対象外化と合意。曲ぎられた構造格子の回収は要件） |
| 案 B: 壁法線方向の鎖検出 + per-cell (col, y_slot) リマッピング。セル id が任意でも「壁法線方向の鎖」を構成でき、全鎖長が一致すれば構造とみなす | ✅ 採用（v2 スコープ。成否判定は Gate） |

案 B が扱えるもの：
- 曲ぎられた構造格子（平面に曲がった平板/壁法線方向の非直交含む。x-fast 行優先 id でなくてもよい）
- 任意セル id 順（ビルダ順）だが壁法線鎖が一貫している格子（2D 矩形・曲ぎられた矩形配置、3D 構造格子）

案 B が扱えないもの（anti-goal として明示）：
- O グリッド（アジムス周期境界・z リング）— 周期アジムス鎖は壁法線鎖の「1 本」構造を壊す
- 任意非構造（arbitrary cells）— 壁法線鎖の一貫性を確認できないセルは chain に載らない（= フォールバック側）

**壁法線鎖の定義**（2026-11-26 人間決定）：
- 壁法線方向の鎖（column）＝壁法線面（面法線が壁法線方向に近い面）で直接結合されたセルの連結成分
- 鎖の「下端（y_slot=0）」は壁に最も近い端：各セル中心の壁距離（または静止壁法線方向への投影）を比較し、最小のセルを y_slot=0 として順に並べる。壁距離が得られない場合は centroid 距離の y 平均を使う
- 鎖の「列 index（col）」は各鎖の平均 centroid x 昇順（col=0 が最下流側・左側）とし、既存構造格子での既存実装の `i=0`（最左=最下流側）と一致させる
- 既存構造格子では上記規則が既存の `i = x column`・`j = y slot` と一致するよう配列を並べるため、**ビット一致は維持**

案 B のアルゴリズム（ensure_line_cache の再定義）：
1. 各面の法線 n から**壁法線面**（面法線が壁法線方向に近い面）を判定する。実装は builder 判断（§10 の Builder decisions）：平板問題では法線の y 成分が支配的（`|n_y| = max(|n_x|, |n_y|, |n_z|)`）な面を壁法線面とみなすのが既定。座標系が平行移動・回転した構造格子も同様に、法線比の最大軸が「壁法線軸」の候補となる（x 軸＝ストリームワイズ、z 軸＝スパン。実装で壁法線軸が複数候補になった場合は最短壁距離の方を選ぶ）。検出失敗（分岐・周期鎖混入・鎖長不一致・各セルが 1 鎖に属さない）はフォールバック側
2. 壁法線面で結合されたセルを連結成分として構築（各セルはちょうど 1 本の壁法線鎖に属する。頂点の混在・鎖の分岐・鎖のループ（アジムス周期）は検出失敗 = フォールバック側）
3. 全成分が同じ長さ ny で `nc == nchains * ny` なら構造確定（nchains = nx 相当）
4. 各セルに `(cell_col, cell_y_slot)` を付与：cell_col = 鎖の平均 centroid x 昇順、cell_y_slot = 鎖底（最小壁距離）からの順番（0=bottom）
5. 各列（col）の Block-Thomas は鎖内（cell_y_slot）の y 方向三重対角として組み立てる（現行の `c = i + nx*j` 算術を廃止し `(cell_col[c], cell_y_slot[c])` 直接参照に切り替え）
6. 周期ペア・境界面は `mesh.faces` そのままを使い、壁法線鎖の構築時でも周期 face は鎖から除外する（現行も face インデックスから cf_ に登録済みなので同じ扱い）

**フォールバック意味論の維持**（2026-11-26 人間決定）：現行 2 層をそのまま維持する。
- (a) 検出失敗（鎖不整合・分岐・周期鎖の混入）→ mesh 全体 `block_jacobi_fallback`（scheme_name が block_jacobi_fallback）
- (b) 検出成功後、列ごとに line_ok_[i]==0 ならその列のみ bdiag_inv_＋Block-Jacobi へフォールバック

**適用範囲**（2026-11-26 人間決定）：2D 矩形/曲ぎられた矩形配置・3D 構造格子（BoxMeshGenerator の 3D 格子）の両方に新検出を適用する。3D 構造格子は現行検出（底層行セル数 + `c=i+nx*j`）でも自然に動作するため、新検出に替えても回帰 Gate（`line_sgs_*`）でビット一致を維持することを要件とする。

## 7. 設計

### 7.1 Mesh::structured（案 A・新設）

- `include/rans/mesh/mesh.hpp`：`struct Mesh` に `bool structured = true;` を追加（既定 true。Box/FlatPlate 経由の既存ビルダは Mesh を明示的に `false` に変えないため自動的に true を維持）
- `UnstructuredMeshBuilder::build()` の末尾で `mesh.structured = false;` を設定
- `FlatPlateGenerator`（内部で BoxMeshGenerator を使う想定）も未変更のまま true を維持

### 7.2 Upwind4 fail-fast（案 A・新設ガード）

- `include/rans/recon/reconstructor.hpp` の `Upwind4Reconstructor` 不変条件に明記：「メッシュの `structured == false` のとき、`reconstruct_faces` は `SolverError`（`InvalidParameter`）を投げる」
- `src/recon/reconstructor.cpp` の `Upwind4Reconstructor::reconstruct_faces` 入口でのガード（例：
  `if (!mesh.structured) { throw SolverError(ErrCode::InvalidParameter, "Upwind4 requires a structured mesh (4th order Lagrange weights assume equispaced layout)"); }`）
- 例外は例外ペイロード（`SolverError`）で、ドライバはそのまま伝播する。ガードは例外の退避経路（parallel_for 例外保持）に入る直前に行う

### 7.3 recon 既定値のヘルパ（新設）

- `include/rans/recon/recon_factory.hpp` に `std::unique_ptr<Reconstructor> make_default_recon(const Mesh& mesh)` と `std::string recon_auto_name(const Mesh& mesh)` を追加（または同じ名前空間のヘルパヘッダ）
- 構造格子 → `Upwind4Reconstructor`（現状の既定）／ 非構造 → `MusclReconstructor`（VenkatakrishnanLimiter 1.0、κ=0.0）
- 明示指定は `--recon`（`flat_plate_main`）のまま（構造格子は upwind4 を維持、非構造 + upwind4 はガードで例外）
- ヘルパは flat_plate_main・将来の非構造ドライバ・検証ツールで共通化

### 7.4 metric-aware 再構成（MUSCL 既定化・Gate）

- 本設計では既存の `MusclReconstructor`（LS 勾配＋実幾何 r）がそのまま非構造に使える
- Gate（`s6_scalar_recon_gate` または新設 `s6_unstructured_recon_gate`）：手組み HEXA_8 格子（直交 4×4、平行四辺形 2×2、曲ぎられた 3×3）で
  - FirstOrder は全セル描画・全面で finite・正の体積
  - MUSCL は全 5 成分 finite・体積正・face state に非負
  - Upwind4 は例外で中断（fail-fast の確認）
  - 手組み非構造（非直交四角形セル）で MUSCL が NaN を出さない
- 本 Gate は 2D の手組み HEXA_8 を使い、s6 壁距離 Gate と同じビルダ（BoxMeshGenerator→手組み直交六面体 or UnstructuredMeshBuilder）

### 7.5 Line-SGS 検出緩和（案 B・v2）

**大要**:
- `ensure_line_cache` を壁法線鎖検出に置き換え（案 B、§6.5 の 6 ステップ）
- セル id は元のまま保持し、`cell_col[c] = 列 index`、`cell_y_slot[c] = 鎖内 index (0=bottom)` の配列を別途保持
- `build_col` / `solve_col` / `apply_*` / `rbgs_sweep` / `gs_col_full` は `c = col_of[cell] + nx_ * y_slot[cell]` 算術の代わりに `(cell_col[c], cell_y_slot[c])` 直接参照に変更
- 周期ペア・境界面は `mesh.faces` そのままを使い、壁法線鎖の構築時でも周期 face は鎖から除外（現行は面インデックスから `cf_` に登録済みなので同じ扱いでよい）
- 既存構造格子（rectangle/bend + x-fast id）は回帰 Gate（`line_sgs_*`）でビット一致を維持（人間決定：2D/3D 共通に新検出を適用。既存 Gate が失敗したら新検出の規則を直す。既存 Gate を緩めない）
- リスク: build の対称 5×5 組立・Block-Thomas の丸め順序は維持。並列列（thread_local scratch + 列並列）も構造を変えない。**列並列の ON/OFF でビット一致は不変**
- 検証: 構造格子（現行 Gate `line_sgs_*`）はビット一致・ALL PASS。非矩形配置の手組み HEXA_8 で wall_distance + 5×5 陰解が変わらないことを Gate で確認
- **anti-goal**: 非構造格子全般（O グリッド・arbitrary）で Line-SGS を使うことはしない。フォールバックは現行 2 層を維持（検出失敗 → mesh 全体 block_jacobi_fallback、列ごと line_ok_==0 → その列のみ bdiag_inv_＋Block-Jacobi）

### 7.6 受入・検証

- Gate: 上記 7.1〜7.5
- ビット一致: 既存構造格子の受入は変更しない（MUSCL 既定化は勾配版で existing 10 桁を維持）
- 文書化: `STATUS.md` / `docs/s6_implementation.md` に「非構造対応範囲」を記録
- 受入記録: `results/S6/unstructured_recon.json`（上記 Gate の結果）

## 8. リスクと非目標

| リスク | 緩和 |
|---|---|
| Upwind4 fail-fast がテスト経路を発見せず漏れる | Gate で fail-fast を確認し、`Upwind4Reconstructor` の direct call テストを追加 |
| recon 既定化で S3/S4/S5 の既定挙動を変える | 構造格子は現状維持（unstructured=false のみで切り替え） |
| Line-SGS 緩和で既存ビット一致を壊す | v1 では触れず（Mesh::structured / Upwind4 / recon 既定 / MUSCL Gate に限定）、v2 は回帰 Gate（`line_sgs_*` + `s5_navier_gate`）通してから既定 ON |
| 非構造検出が誤検出する | 案 A（フラグ）採用でヒューリスティックを外す。案 B でも「全鎖同長 + nc == nchains*ny」の厳しさを維持 |

## 10. Builder decisions（実装で確定する事項）

設計は明示的に builder 裁量とする事項。**迷ったら §6.5 の既定規則を採り、Gate で検証する**。

1. 壁法線面の判定（§6.5 ステップ 1）：面法線の最大軸が壁法線軸の候補となる。複数候補（平行・直交ペア・壁法線とスパン軸の混同）になったら、セル重心距離から「最も短い軸＝壁法線」を採る。Gate で確定。
2. 壁距離の算出：壁距離 Gate（s6_wall_distance）同様、面・セル重心幾何から壁距離を計算できたときのみ壁距離を優先（`cell_y_slot=0` の基準）、できなければ centroid 平均距離にフォールバック。
3. Gate の対象：`s6_scalar_recon_gate` を拡張するか `s6_unstructured_recon_gate` を新設するか、手組み HEXA_8 の形（直交 4×4 / 平行四辺形 2×2 / 曲ぎられた 3×3）をいずれかに限定するか。
4. 曲ぎられた格子の wall_distance・5×5 陰解の Gate：既存の `s6_wall_distance_gate` をベースに新設するか、既存 Gate に 2D 手組み HEXA_8 ケースを追加するか。

## 11. 進め方

1. **v1（最小単位）**: 7.1（Mesh::structured）、7.2（Upwind4 fail-fast）、7.3（recon 既定ヘルパ）、7.4（MUSCL Gate）。**承認 → 実装 → Gate → 記録**
2. **v2（Line-SGS 緩和）**: 7.5。**別判定**（大規模 2 次元変更なので v1 と別ラウンド）

本設計は未承認。承認後、`docs/superpowers/plans/` に実装計画を書く（作成日プレフィックスなし・トピック名）。
