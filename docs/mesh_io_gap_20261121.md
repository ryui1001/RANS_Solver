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


---

## ⑦ A 案の実装（2026-11-21：Python 側完了、C++ 側は未着手）

人間承認（2026-11-21 chat）どおり TMR 2D 格子の変換経路を A 案で作った。**Python が形式を読む**
ことで、C++ ソルバは内部バイナリ `.rmesh` だけ読む形にできる（C++ 側に形式パーサを増やさない）。

### 追加ファイル
| ファイル | 責務 |
|---|---|
| `programs/tools/processing/mesh_reader.py` | Tecplot FEQuadrilateral（`mindist.dat` 系）・PLOT3D 2D（`.p2dfmt(.gz)`）・V2k `.nmf` の形式 reader。幾何計算はしない |
| `programs/tools/processing/grid2d.py` | .nmf の one-to-one 宣言に沿ったゾーン融合と、境界エッジへのパッチ対応づけ(宣言のない一致節点は統合しない) |
| `programs/tools/processing/rmesh.py` | 厚み 1 層 HEXA_8 への押し出し、`.rmesh` 入出力、品質検査(正体積・内部面 1 対 1・境界面 1 回・被覆) |
| `programs/tools/scripts/tmr_grid_to_rmesh.py` | 上記を束ねる CLI。JSON レポートと壁距離ファイルとの突き合わせを出す |
| `programs/tests/verification/test_mesh_reader.py` | 合成格子 13 検査 + 実データ 4 検査（`datasets/` が無い環境は skip） |

`.rmesh` は little-endian 固定レイアウト（magic `RMESH1` / version 1 / ノード座標 / HEXA_8 接続 /
パッチ名 / 境界面 4 頂点 + patch index）。**接続と境界面の対応づけだけを渡し、重心・体積・
面法線は C++ 側の補償演算で計算する**（二重実装を避けるため）。境界面の 4 頂点は正準順で
書くため winding は外向きを保証しない — C++ 側は owner セルの節点順から法線を決める。

### .nmf の面番号対応（実測で確定）
寸法を `(A, B, C) = (退化次元 = 2, ni, nj)` と書くと、面 (1,2) は **C 軸に垂直**（面内の範囲順 A,B）、
面 (3,4) は **A 軸に垂直**（範囲 B,C）、面 (5,6) は **B 軸に垂直**（範囲 C,A）。PLOT3D 標準の
I/J/K 通し番号とはズレていた。`datasets/` 配下の .nmf 26 本の語形式を全走査して
判別式を作り、そのうち 3 グリッド（coflowingjet2d / bump2d / backstep2d）で座標と壁位置を突き合わせて確定した。
TMR の 2D 格子は**平面の鉛直軸を z、面法線を y** と呼ぶ（`symmetry_y_strong` = 前後面）。当方の
押し出しは平面を (x, y)、厚みを z にするので、ラベル名は軸名として当方と対応しない。元名は
そのまま保持し、押し出し前後の面だけ既存 `box_generator` の慣習で `zmin`/`zmax` に改名した。

検証（coflowingjet2d 3levelsdown）: .nmf の 17 面すべてが融合後メッシュの実境界エッジに一致
（`not_on_boundary = 0`、取りこぼし 0、重複 0）。**.nmf が `viscous_solid` とする面は x∈[-10,0],
y=0.5** で、その全 17 節点の壁距離は `2.003073692e-03`（= mindist.dat の床値）だった。壁でない面
の中央値は遠方対称 99.5 / 入口 0.225 / 出口 201.5 で、壁とは 2 桁以上離れている。

### 融合方針（座標一致だけでは作れない）
ノズル壁（y=0.5, x<0）は上下ゾーンで**節点座標が完全に一致する**が、両側とも壁（内部接続では
ない）。よって無条件に座標統合すると壁が消えて内部面になる。融合は **.nmf の one-to-one 宣言
だけで**行い、宣言のない一致節点は別節点のまま残す。接続面の節点は座標で 1 対 1 対応づけ、
対応が取れない・範囲長が違う・融合後に内部面へ変わらない場合はすべて raise する。

### 実測（変換 3 例。`results/S6/mesh/*.report.json` に全量）
| 格子 | ゾーン | 節点（融合後） | セル | 内部面 | 境界面 | Σ体積 | 備考 |
|---|---|---|---|---|---|---|---|
| coflowingjet2d 3levdn | 3 → 1 | 5281（66 統合） | 5120 | 10080 | 10560 | 21000 | 接続 2 件とも節点差 0.0・32/32 内部面化 |
| bump2d 1levdn | 1 | 226305 | 225280 | 449536 | 452608 | 257.4831254 | bump 面 320 枚。最小体積 1.607e-09 |
| backstep2d 3levdn | 4 → 1 | 20297（243 統合） | 19968 | 39608 | 40592 | 1490 | 段差面 48 枚（block3 F5 の部分範囲） |

いずれも全セル正体積・内部面 1 対 1・境界面 1 回だけ・パッチ被覆完了を検査して通した。
境界面数 = 側面 + 2×セル数 でも一致することを確認（例 backstep: 656 + 2×19968 = 40592）。

### .nmf 配付の変種（reader 側で吸収・必ず報告に出す）
- **backstep2d**: `Block#` 列が全行 `1`。1..n の順列でない場合のみ出現順へ振り替え、CLI は
  warning を出して **exit 1**（黙って直さない）。振替元は JSON に残す
- **LS89**: 境界名がクォート無し（`bottom` / `ONE_TO_ONE`）→ クォート有り/無し両対応
- **bump2d / backstep2d**: 同一面番号を範囲分割で複数行に書く（bump 下面 1-193 / 193-513 / 513-705、
  backstep の段差面など）。範囲は節点を共有するがエッジは重複しない
- 全 .nmf の全行末にバックスラッシュが付く。**論理行連結として解釈すると全テーブルが 1
  レコードに潰れる**ので、飾りとして落とす（1 行 1 レコード）

### 残るギャップ（ここから先が必要）
- ~~C++ 側に `.rmesh` リーダ（`native_mesh_reader`）とダンプ CLI が無い~~ → **2026-11-22 解決（⑧）**
- **flatplate2d には格子が添付されていない**（`FlatPlate/` は結果 .dat と .nml のみ）。平板検証は
  自作格子（既存 `flat_plate_generator`）か別途入手が必要。criteria の「flatplate=quad 545x385」は
  まだ満たしていない
- ~~`mindist.dat` との比較キー（TMR は節点値・当方はセル中心。TMR は壁面の**分節限定距離**で
  当アルゴリは面の**平面上距離**）は未解決~~ → **2026-11-22 実測完了（⑧）。判定は壁直上のみ・
  遠方は報告専用の設計で解決**

### 再現コマンド（リポジトリ直下）
```bash
export PYTHONPATH=programs/tools
D=datasets/benchmarks/nasa_tmr
python3 programs/tools/scripts/tmr_grid_to_rmesh.py \
  --grid  $D/coflowingjet2d/Grids/shear_3levelsdown.p2dfmt \
  --nmf   $D/coflowingjet2d/Grids/shear_3levelsdown.nmf \
  --out   results/S6/mesh/jet2d_3levdn.rmesh \
  --report results/S6/mesh/jet2d_3levdn.report.json \
  --mindist $D/coflowingjet2d/mindist.dat
bash programs/tools/scripts/test_python.sh -q     # 合成 13 + 実データ 4
```

---

## ⑧ C++ `.rmesh` 経路と mindist 定義差の実測（2026-11-22・tasks 2.6 完了）

⑦ の残ギャップ 1・3 を解決した。詳細な数式・実測表は `docs/s6_implementation.md`
「2026-11-22: tasks 2.6 完了」節にまとめ、ここでは経路側のみ記録する。

### 追加した C++ 部品
| ファイル | 責務 |
|---|---|
| `programs/{include/rans/mesh,src/mesh}/unstructured_builder.*` | 共有ビルダ（DD 補償幾何・面 census・patch 割当・validate 閉合・`face_radius` 算出）。CGNS と `.rmesh` が同一経路 |
| `programs/{include/rans/mesh,src/mesh}/native_mesh_reader.*` | `.rmesh` リーダ。magic/version/nnpe・寸法と残余バイト・id 範囲・末尾残余の破損をすべて `SolverError` で拒否 |
| `programs/src/mesh/cgns_reader.cpp` | CGNS API 解析専用に縮小（幾何は共有ビルダ）。回帰は `s1_mesh_gate` が継続して見る |
| `programs/main/rmesh_field_dump.cpp` | `--mesh x.rmesh --out stem.csv [--wall 名] [--json meta.json]` で セル重心・体積・h・壁距離 d を CSV ダンプ |
| `programs/tests/gates/s6_rmesh_gate.cpp` | 合成箱格子の正常系 + 破損 8 種拒否 + 宣言不整合 2 種。`ctest` **10/10** |
| `programs/tools/scripts/mindist_compare.py` | TMR 節点値(4 節点平均)と当方セル重心値の 1 対 1 診断(判定ではなく定義差実測) |

### 実測（jet2d_3levdn・`results/S6/mesh/` に保存・Git 非登録）
- 重心の 1 対 1 対応は最大ズレ **4.475e-08**（格子スケール ~200 に対し 2e-10）で Python 変換と C++ 補償演算の幾何は一致。
- `mindist.dat` との壁距離は**壁直上(n=288)で p95 比 1.0000000003（機械精度）**。遠方(n=4832)は
  median 0.99224・p95 1.0000000000141・min 0.1224 で、ズレは TMR の zone 別壁集合・分節限定距離との
  **定義差**として再現した（判定キーは壁直上のみに限定する案を 2026-11-22 提示・承認待ち）。
- 遠方の d→0 潰れ（旧定義の欠陥）は壁距離の**面実寸クランプ**で解消。修正の経緯・式・Gate
  （`s6_wall_distance_gate` の `finite_wall_clamp` と `nozzle_plate_backface`）は `docs/s6_implementation.md`。
- **2026-11-22 追加判明（参照側の節点値の定義）**: `mindist.dat` は**壁面上の節点に 0 でなく床値
  （= その zone の第一セル高さ Δ）を入れる**。zone0 で節点 d の最小値 2.003074e-03 を持つ節点
  33 個の y が 0.497997（第一内側列）と 0.5（壁面列）の両列にまたがることで確認。よって壁に接する
  第一層セルは 4 節点平均が Δ、当方の重心値は Δ/2 で ratio=0.5（jet2d の壁接 32 セルが全員そう）。
  壁接/非接の分類は `rmesh_field_dump` の新列 `n_wall_faces`（そのセルが持つ壁 patch 面数）で機械的に
  行う。分布の内訳と第 4 回承認案は `docs/s6_implementation.md` 2026-11-22 節。

### 再現コマンド（追加分）
```bash
./build/rmesh_field_dump --mesh results/S6/mesh/jet2d_3levdn.rmesh \
  --out results/S6/mesh/jet2d_3levdn.cells.csv --wall viscous_solid \
  --json results/S6/mesh/jet2d_3levdn.dump.json
python3 programs/tools/scripts/mindist_compare.py \
  --mindist datasets/benchmarks/nasa_tmr/coflowingjet2d/mindist.dat \
  --csv results/S6/mesh/jet2d_3levdn.cells.csv \
  --out results/S6/mesh/jet2d_3levdn.mindist_compare.json
```
