# メッシュ読み込み経路のギャップ調査（2026-11-21）

## 目的と範囲
S6 の検証 4 ID（`bump2d` / `flatplate2d` / `backstep2d` / `coflowingjet2d`）と S6b の `bump3d` を実格子で走らせるのに必要な読み込み経路について、**現状の実装・仕様の要求・実データの 3 種類**を突き合わせて記録する。壁距離の実格子比較（tasks 2.2 の BLOCKED）を解除する判断材料であり、本ファイルは調査記録のみ（実装は行わない）。

行番号はこの worktree（branch `s6-qwen`、コミット `15f1c23`）のもの。サブエージェントによる読み取り調査と、追記者の実データ走査を合わせている。

## ① 現行 C++ 読み込み経路の制約
`programs/src/mesh/cgns_reader.cpp`（CGNS 4.5.0 / ADF のみ、`programs/CMakeLists.txt:9-24`）:

| 制約 | 箇所 |
|---|---|
| Zone type は **`Unstructured` のみ**。`Structured` は例外で拒否 | `cgns_reader.cpp:176-178` |
| 要素型は `HEXA_8`/`TETRA_4`/`QUAD_4`/`TRI_3` のみ。**体積セルは HEXA_8 / TETRA_4 からだけ収集**し、QUAD_4 / TRI_3 は境界要素として扱う | `:220-224`、`:281-289` |
| `GridConnectivity` は一切読まず、全ゾーンを**単一の census に融合**する | `:272-279` |
| BC は名前・型・点集合・点数を読むが、**`BCType_t` を保持しない**（読んだ値が未使用）。`GridLocation` は読まない。patch 名は `bc_map_`（boco 名→patch 名）か CGNS の boco 名そのまま | `:231-251`、`:402-441` |
| patch への面紐付けは `ElementRange` / `ElementList` のみ。`PointList` / `PointRange` の boco は面が 0 枚になり `Mesh::validate()` の全境界被覆チェックで落ちる | `:437-438`、`mesh.cpp:178-186` |
| 周期（`periodic_pairs`）を生成するのは `box_generator.cpp` のみ。CGNS 経由の生成経路は無い。内部 `Mesh` にハロー/ゴースト層の概念は存在しない | `mesh.hpp:36-42` |
| base は 1 個目固定。座標は `CoordinateX/Y/Z`・RealDouble/RealSingle のみ | `:268`、`:182-203` |

`CgnsMeshReader` の実呼び出し元は `programs/tests/gates/s1_mesh_gate.cpp` のみ（unit cube をその場で書いて→読む）。**TMR 実ファイルを現行リーダで開いた証拠はリポジトリ内に存在しない。**

## ② 実データの種別（2026-11-21 追記・実測）
`datasets/benchmarks/nasa_tmr/` の生データについて、ADF ノード名が ASCII で入ることを利用して `zcat | strings` でゾーン種別と要素名を走査した結果:

| ファイル | ゾーン種別 | 要素 | 現行リーダでの見込み |
|---|---|---|---|
| `bump2d/Grids/bump_quad_89x41_vol.cgns.gz` | `Unstructured` | **`QUAD_4_`**（32 個の要素名ノード） | 体積セル **0 個**（QUAD_4 は境界要素扱い）→ 使えない |
| `bump2d/Grids/bump_struct_89x41_vol.cgns.gz` | `Structured` | — | `:176-178` で拒否 |
| `bump2d/Grids/bump_*_vol.b8.ugrid.gz` | （UGRID） | — | 読取コード無し |
| `bump2d/Grids/bump_*levelsdown_*.p3dfmt.gz` / `.p2dfmt.gz` + `.nmf` | （Plot3d） | — | 読取コード無し |
| `coflowingjet2d/Grids/shear_*.cgns.gz` / `.nmf` / `.p3dfmt` / `.p2dfmt` | 未確認 | 未確認 | 同上 |

**要点: bump2d の CGNS も 2D の QUAD_4 セルなので、現行リーダでは「読み込める」対象にならない。** したがって壁距離のためだけでなく、S6 の実格子検証そのものがメッシュ経路の決定に依存する。

**未実施（推測でなく未実施として記録）**: CGNS ライブラリで実際に開いて ZoneType・要素セクション・点数を確認していない（上記は ADF ノード名の文字列走査まで）。`coflowingjet2d` の CGNS 版ゾーン構成（3 zone か否か）も未確認。

`coflowingjet2d/mindist.dat` は節点ごとの `X, Y, MinDistancetoNearestWall`（Tecplot BLOCK 形式・3 zone）。現行 `Mesh` は節点座標を持たないため、**節点値との 1 対 1 比較はそのままでは経路が作れない**（criteria `turbulence_2d.toml:148` の「節点値か重心値か確認のうえ適用」も未解決）。

## ③ 候補経路（未決定・次回の判断対象）
1. **A: Python で 2D 格子→厚み 1 押し出しの HEXA_8（内部形式）へ変換**。現行リーダと `nz=1` の 2D 運用（S5 の `flat_plate_generator` と同じ `zmin`/`zmax` patch 慣習）をそのまま使える。スキル方針「テキスト形式変換は Python 側、C++ は内部形式のみ」（`.opencode/skills/cfd-mesh-io/SKILL.md:11-13`）とも整合
2. **B: リーダに 2D 要素（QUAD_4 / TRI_3）を体積として扱う経路を追加**。面積を体積とする定義が変わり、面 census・`cell_h`・`validate()` の見直しが必要
3. **C: `Structured` zone + `GridConnectivity` を仕様どおり実装**。S6b の bump3d にも効くが作業量が最も大きい

いずれかを選ぶ際、A は「格子に厚み方向 1 層を足す」前処理を伴うので、`zmin`/`zmax` の BC 既定（すべり壁／対称）と壁距離の扱い（非壁に含める）を先に決める必要がある。

## ④ s1-mesh-io 仕様との乖離（未アーカイブ change が要求）
`openspec/changes/s1-mesh-io/specs/mesh-io/spec.md`（`openspec/specs/` へは未昇格）が要求し、現行コードが満たしていない項目:

- 多ゾーン／GridConnectivity 入力はゾーンとインタフェースの同一性を維持し**単一 census に融合しない**（L35-39）← 現行は融合
- 物理 BC 対応は設定のみが正本で `bc_name > family > bc_type` の優先順、構造化エラー語彙（L49-55）← 現行は name→name 置換のみ
- 構造化ゾーンは宣言次元で検証する（L65-68）← 現行は Structured を拒否
- 承認済み criteria `programs/tests/criteria/mesh_io.toml`（`closure_rel = face_rel = analytical_rel = 1e-12`、人間承認 2026-11-06）

さらに **S1 の受け入れ装置（`s1_mesh_cli` / `tests/s1/acceptance.py`）は現ビルド（`programs/CMakeLists.txt`）に登録されておらず**、R1〜R10 の回帰は現在のツリーでは再現できない（`s1_mesh_cli` 非在は grep で確認。acceptance 実行時の挙動は未確認）。

## ⑤ 再利用できる資産
- double-double 補償演算カーネルと面 census（`cgns_reader.cpp:34-125`）、面キー規約（S1 設計と一致）
- bump3d 8 ファイルの実測凍結値 `programs/tests/s1/fixtures/tmr_expected.json`
- Plot3d→Gmsh 変換の外部参照実装（`.nmf` の対応パーサ付き）: `datasets/benchmarks/ls89/repo/p3d2gmsh.py`
- bump2d の PLOT3D / UGRID / CGNS 一式と境界対応 `bump_quad_all_vol.mapbc`
- 参考: bump3d は 2026-11-04 に CGNS 体積格子を受け入れ済み（頂点配置 `idx = iy·(nx·nz) + ix·nz + iz`、BC family 6662/6663=Symmetry、7011=Inflow、5051=Outflow、4000=Wall）。当時の実測記録は `PROGRESS.md:281-311`、`docs/s1_review.md:93-99`

## ⑥ 確認コマンド（本調査で使ったもの）
```
# ADF ノード名の ASCII 走査（ライブラリは使わない簡易確認）
cd datasets/benchmarks/nasa_tmr
zcat bump2d/Grids/bump_quad_89x41_vol.cgns.gz | strings -n 3 \
  | grep -aoE "ZoneType_t|Structured|Unstructured|HEXA_[0-9]+_[a-z]?|QUAD_[0-9]+_[a-z]?" \
  | sort | uniq -c
```
