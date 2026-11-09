# S1 設計: CGNS メッシュ入出力(読み取り・幾何・接続・ゾーン境界)

状態: **PLAN 成果物(S1-PLAN)**。本ドキュメントは実装仕様の凍結であり、S1 生産ライブラリ
(`programs/src/rans/mesh/`) の実装自体は S1-IMPLEMENT の責任とする。
承認済み基準は `programs/tests/criteria/mesh_io.toml`(本文ハッシュ
`f31877ef63ba2518d9b654710e3a6d49a465297b6ada8731587496e2955ad6bf`、R1〜R10)で、
本設計は当該基準の改変を一切行わない。数値閾値はすべて当該ファイルから読み取る
(設計文書・テスト側に閾値を複製しない)。

本書の「実測」は、設計時に `/reference/tmr` の原本 8 ファイルと CGNS 4.5.0
(ADF バックエンド)に対して実施した設計 probe(`s1probe`、リポジトリ非所属のスクラッチ)
の出力である。再実行コマンドと結果は `PROGRESS.md` に記録した。

---

## 1. 範囲

| 含む | 含まない |
| --- | --- |
| CGNS 3D 非構造化ゾーン(HEXA_8 / TETRA_4)の読み取り | S2 以降の流体方程式・数値流束・時間進行 |
| 座標(RealDouble)・要素セクション・ゾーン寸法の検証 | 書込み(検証用 fixture 生成ツールを除く) |
| 接続(topology)・face 所有関係・多ゾーン接続子の保持 | 適応メッシュ生成・平滑化・再分割 |
| 符号付き体積・face 面積ベクトル・閉塞性指標・Jacobian サンプリング | 全局 Jacobian 正値性の証明(サンプル範囲のみ報告) |
| ゾーン単位 BC_t / Family_t / PointSet / GridLocation の保持と物理 BC 写像 | BC 名や数値 ID からの物理量推測(禁止) |
| 解析 fixture・負の fixture・TMR 実メッシュ受け入れ駆動 | GPPS 等の非公開データ、他ベンチマーク |

設計の到達点: **テストマトリクスと受け入れ駆動(`programs/tests/s1/`)を凍結する**。
凍結後、後続ワーカーはテスト側を書き換えられないため、プロトコルと独立期待値の正確さが
本フェーズの成果物になる。

---

## 2. 入力の実測事実(設計の前提)

### 2.1 対象ファイルと backend 実測

`/reference/tmr` の 8 ファイルはすべて先頭 4 バイトが `c0 a8 a3 a9`(ADF マジック、
ビッグエンディアン)であり、続く 8 バイトは `41 44 46 20`("ADF ")。つまり **CGNS/ADF
形式**で HDF5 は不要。TASK.md の「入力のシグネチャを実測して backend を選ぶ」要求に対し、
実測で ADF と確定した(決定 §3)。

| ファイル | size(B) | nodes | cells | 要素 | BC 数 | bbox x / y / z |
| --- | --- | --- | --- | --- | --- | --- |
| grid5x45x21_vol.cgns | 557 056 | 4 725 | 3 520 | HEXA_8 | 8 | [-25, 26.5] / [-1, 0] / [0, 5] |
| grid9x89x41_vol.cgns | 3 702 784 | 32 841 | 28 160 | HEXA_8 | 8 | 同上 |
| grid17x177x81_vol.cgns | 27 320 320 | 243 729 | 225 280 | HEXA_8 | 8 | 同上 |
| grid33x353x161_vol.cgns | 210 067 456 | 1 875 489 | 1 802 240 | HEXA_8 | 8 | 同上 |
| tetgrid5x45x21_vol.cgns | 802 816 | 4 725 | 21 120 | TETRA_4 | 8 | 同上 |
| tetgrid9x89x41_vol.cgns | 5 578 752 | 32 841 | 168 960 | TETRA_4 | 8 | 同上 |
| tetgrid17x177x81_vol.cgns | 42 029 056 | 243 729 | 1 351 680 | TETRA_4 | 8 | 同上 |
| tetgrid33x353x161_vol.cgns | 326 574 080 | 1 875 489 | 10 813 440 | TETRA_4 | 8 | 同上 |

- 全ゾーンは `Unstructured`、CGNS 2.53、座標は RealDouble、1 base / 1 zone。
- 節点・要素数は公式公開メタデータ `reference_sa/force_convergence_sa.dat` の
  hex 系列(4 725 / 32 841 / 243 729 / 1 875 489 節点)と一致。
- 同一レベルの hex と tet は節点数が等しく、tet 要素数は hex の **ちょうど 6 倍**
  (比は 8 レベルすべてで厳密に 6.000000、実測)。
- `/reference/tmr/CHECKSUMS.sha256` の 22 エントリは `reference_sa/` 配下のみを扱い、
  実測で 22/22 が一致した(**上流配布そのまま**であることの独立証拠)。CGNS 原本 8 ファイル
  の公開ハッシュは存在しないため、`fixtures/tmr_expected.json` に設計時実測値を記録し、
  駆動プログラムが実行時に照合する(§12)。
- `grid65x705x321.nmf` は存在するが対応 `.cgns` は不存在。5 段目の公開レベルは
  本 S1 の対象外(欠損は limitation §15 に記録)。

### 2.2 face 帰属の実測(接続検証の基準値)

face は「ソート済み節点 ID 集合」を鍵に厳密照合した(§7.3)。全 8 メッシュで

- 3 人以上の所有者を持つ face: **0**
- 単一所有者(境界)face 数 == BC_t が宣言する face 数、**未宣言 0 件**
- 外部 face は 1 回ずつのみ計数(§7.3 の重複排除)

| レベル | hex 単一所有者 | hex 二人所有者 | tet 単一所有者 | tet 二人所有者 |
| --- | --- | --- | --- | --- |
| 5×45×21 | 2 272 | 9 424 | 4 544 | 39 968 |
| 9×89×41 | 9 088 | 79 936 | 18 176 | 328 832 |
| 17×177×81 | 36 352 | 657 664 | 72 704 | 2 667 008 |
| 33×353×161 | 145 408 | 5 334 016 | 290 816 | 21 481 472 |

**負の対照(実測)**: face 鍵をループ順に依存する 64 bit mixer で作ると、
tetgrid9x89x41 で境界 face が **18 212**(真値 18 176、+36 = 誤分離 18 件)になり、
二人所有者が 328 832 → 328 814 に減る。鍵はソート済み集合から構成し、さらに全頂点集合を
厳密比較しなければならないことが実データで裏付けられる(受け入れテストは真値を要求)。

### 2.3 幾何の実測(設計 choice の根拠)

同一カーネル(§6 の補償演算)で全 cell・全 face を対象に測定:

| ファイル | ΣV | 負/零 V | min|V| | η_c max | η_f max | 非有限 |
| --- | --- | --- | --- | --- | --- | --- |
| grid5x45x21 | 257.48322844920295 | 0 | 1.23884e-07 | 9.42966e-17 | 0 | 0 |
| grid9x89x41 | 257.48315130728190 | 0 | 1.38117e-08 | 9.96735e-17 | 0 | 0 |
| grid17x177x81 | 257.48313159842257 | 0 | 1.65148e-09 | 8.40017e-17 | 0 | 0 |
| grid33x353x161 | 257.48312665302234 | 0 | 2.02566e-10 | 9.08015e-17 | 0 | 0 |
| tetgrid5x45x21 | 257.48322844920307 | 0 | 1.93420e-08 | 9.39387e-17 | 0 | 0 |
| tetgrid9x89x41 | 257.48315130728787 | 0 | 2.20158e-09 | 8.84106e-17 | 0 | 0 |
| tetgrid17x177x81 | 257.48313159839108 | 0 | 2.68754e-10 | 9.03921e-17 | 0 | 0 |
| tetgrid33x353x161 | 257.48312665303933 | 0 | 3.33953e-11 | 9.66702e-17 | 0 | 0 |

- **naive 実装では R7 を満たせない**(実測): 素朴な double 三重積・素朴な face 対で
  計算すると tet メッシュの η_f 最大値が **2.20e-12 > face_rel(1e-12)**。TMR tet は
  強い異方性(sliver)を持つため。補償演算カーネルでは **η_f = 0.0**、η_c ≤ 9.7e-17。
  → 実装は §6 の補償カーネルが必須。閾値の緩和は行わない(§6.4)。
- 座標を先にアンカーへ平行移動してから外積を作る実装は **避ける**(実測で
  5.7e-14〜2.2e-12 の相対誤差)。float64 の近接値差は精确(Sterbenz)なので、
  辺ベクトルは元の座標から直接作る。
- ねじれ quad face の三角化則を変えた(短対角 fan ↔ 補対角 fan)全 8 メッシュ再計算で、
  ΣV・η_c・総 face 面積は **ビット単位で同一(差 0)**。vector area は数学的に三角化
  非依存であり、三角化則が効くのはスカラー面積合計だけである(§5.3 で記録)。
- Jacobian 正値性(hex: 27 点 tensor サンプリング、tet: 線形勾配で全 cell)は全サンプル
  正。hex 最小 detJ 1.45e-08(5×45×21)/ 2.50e-11(33×353×161)、
  tet 最小 detJ 1.32e-08(9×89×41)/ 2.00e-10(33×353×161)。**これはサンプル上の話**で
  全域正値の主張にはしない(R2)。

### 2.4 節点対応・分割対応の実測(R8 の前提)

- 同一系列の細密化(hex→hex、tet→tet)は、粗い側の全節点が細い側に
  **ビット単位で同一座標として存在**(全 9 組を全数照合、不一致 0、
  最大対応距離 0、L_ref = 両者 bbox の対角 51.751811562495085)。
- 同一レベルの hex と tet は座標配列が **インデックス順にビット単位一致**。
- 6 tet = 1 hex の対応は文件名から仮定せず、**全 cell で構造検証**して確立した:
  hex c の 6 個の tet(要素番号 6c..6c+5)は 4 頂点すべてが hex c の 8 頂点の部分集合、
  局所頂点パターンは **6 种のみ**({0,1,3,5},{0,3,4,5},{1,2,3,5},{2,3,5,6},{3,4,5,7},
  {3,5,6,7}、0 バased。本体対角 3–5 を共有する Freudenthal 型分割)で各 ncell 回出現、
  hex 体積合計と tet 体積合計の相対差は 2.6e-15〜4.4e-16(別経路の公式による独立照合)。
- 細密化により閉領域体積そのものは変化する(257.483228 → 257.483126、相対 4e-7)。
  したがって `nesting_rel` は **対応節点距離にのみ**用いる(閾値コメントと同じ読み方)。
  体積の一致を持ち込むと誤りになる。

以上より R8 の条件節(nesting / six-tets-per-hex は「対応が順序と分割から確立した場合のみ」)は
本データで **測定により成立**しており、§9 の手順で再現する。対応が確立できない場合は
「不明」として記録し、成否の証拠にしない。

---

## 3. CGNS バックエンドとビルド構成の決定

**決定: CGNS 4.5.0 を ADF のみでビルドし、静的リンクする(HDF5 依存なし)。**

根拠(実測):

1. 8/8 ファイルが ADF マジック `c0a8a3a9` + "ADF "(§2.1)。HDF5 シグネチャ
   (`\x89HDF\r\n\x1a\n`)は 1 件も無し → HDF5 は不要。TASK.md の「HDF5 が必須なら
   欠損依存を報告」は発動しない。
2. CGNS 側は `CGNS_ENABLE_HDF5=OFF`(既定)、`CGNS_ENABLE_FORTRAN=OFF`、
   **`CGNS_ENABLE_64BIT=ON`**(`cgsize_t == int64_t`)でビルド済みである。tet33 の
   境界要素番号は 1.1e7 を超えるため 64 bit 版を使う。
3. 64 bit ビルドの生成物を使う場合、消費者側は **`-DCG_BUILD_64BIT=1` が必須**
   (未定義だと `cgsize_t` が 32 bit になり ABI が合わず破綻する)。
   CMake の `INTERFACE_COMPILE_DEFINITIONS` で強制する。
4. 公式ビルドが吐く `cgns-config.cmake` は `/usr/local` を指すため `find_package` は使わない。
   `programs/CMakeLists.txt` 内に **own imported target** を定義する:

```cmake
# CGNS はシステム導入しない。展開済みツリー(リポジトリ非所属)を指す。
set(S1_CGNS_SRC "${CMAKE_CURRENT_SOURCE_DIR}/../build/CGNS-4.5.0/src" CACHE PATH "")
set(S1_CGNS_BLD "${CMAKE_CURRENT_SOURCE_DIR}/../build/cgns-bld/src"   CACHE PATH "")
add_library(CGNS::cgns STATIC IMPORTED GLOBAL)
set_target_properties(CGNS::cgns PROPERTIES
  IMPORTED_LOCATION "${S1_CGNS_BLD}/libcgns.a"
  INTERFACE_INCLUDE_DIRECTORIES "${S1_CGNS_SRC};${S1_CGNS_BLD}"
  INTERFACE_COMPILE_DEFINITIONS "CG_BUILD_64BIT=1")
```

   実装者は `S1_CGNS_SRC` / `S1_CGNS_BLD` をキャッシュ変数で上書きできること。
   configure 時に `libcgns.a` と `cgnslib.h` の存在を検証し、無ければ
   **即座に `FATAL_ERROR`**(ビルド途中で意味不明なリンクエラーにしない)。
   生成物(`libcgns.a`・ビルドツリー)は Git に入れず、`/work/build/**`(ignore 済)に置く。

- 必要ライブラリは `CGNS::cgns` と `m` のみ(`dl`/`z`/`hdf5` 不要、設計 probe で実測)。
- 対象データは 1 zone だが、API は base/zone を反復する設計にし、複数 base/zone を
  構造的に許す(§4)。TMR 以外の CGNS を丸ごと拒否する実装は禁止(非対応要素型だけを
  明示的に拒否する)。

---

## 4. モジュール構成と公開インターフェース

`programs/src/` 配下に `rans::mesh` 名前空間を追加する(依存方向は ソルバー → mesh、
逆は禁止)。

```
programs/src/include/rans/mesh/
  Version.hpp        // backend 情報(§10 の JSON と同じ内容を返す)
  Error.hpp          // ErrorCode / MeshError / Expected<T>
  Types.hpp          // ZoneType, ElementType, PhysicalBc, BcRecord, ...
  Mesh.hpp           // Mesh, Zone, 座標・接続アクセッサ(SoA)
  BcConfig.hpp       // BC 設定ファイルの読込み(base/zone/name|family → 物理 BC)
  CgnsReader.hpp     // openMesh / openMeshWithBcConfig
  Topology.hpp       // FaceTable(所有関係・外部 face・多ゾーン接続子)
  Geometry.hpp       // 補償カーネル・体積・面積ベクトル・η_c/η_f・Jacobian
programs/src/rans/mesh/
  CgnsReader.cpp  Topology.cpp  Geometry.cpp  BcConfig.cpp  Error.cpp
  cli/s1_mesh_cli.cpp       // §10 の受け入れ CLI(単一バイナリ・サブコマンド)
  cli/s1_fixture_tools.cpp  // fixture 生成(CGNS writer API + byte patch)。テスト専用
programs/tests/s1/          // 本 PLAN で凍結(§10〜§13)
programs/CMakeLists.txt     // CGNS imported target + S1 targets + CTest 登録
```

### 4.1 エラー体系(R9 の「構造化エラー」の定義)

```cpp
enum class ErrorCode {
  Ok,
  FileNotFound,               // open 失敗(OS/ADF を問わず)
  NotAnAdfFile,               // マジック/バージョン不一致(実測 "ADF file version incompatible")
  TruncatedFile,              // ADF "Disk boundary tag bad"(実測)
  UnsupportedElement,         // HEXA_8/TETRA_4 以外の cell 型(NGON_n/MIXED 等含む)
  UnsupportedZoneType,        // 読み取り不能なゾーン種別
  UnsupportedCoordinateType,  // RealDouble 以外の座標(変換読み取りはしない)
  CountMismatch,              // Zone_t / セクション範囲 / 実配列長の不一致(R5)
  IndexOutOfRange,            // 接続 Index が 1..nnode の外(R9)
  NonFiniteCoordinate,        // NaN/Inf(R2/R9)
  RepeatedVertex,             // 同一 cell 内の重複頂点(R3/R9)
  DuplicateCell,              // 同一接続の重複 cell(R3)
  NonManifoldFace,            // 3 人以上の所有者を持つ face(R3)
  DegenerateCell,             // 体積 0 以下 / 退化 face(R2/R9)
  BcMatchesNoFace,            // BC 宣言がどの face にも対応しない(R3/R4)
  BcUnmapped,                 // 必須 BC が設定ファイルに無い(R4)
  BcAmbiguousMapping,         // 同一 BC に異なる物理型が 2 つ以上写る(R4)
  BcUnusedConfigEntry,        // どの BC にも一致しない設定エントリ(R4、黙殺しない)
  BcRangeOutOfBounds,         // BC の範囲が ncell + 境界 face 数の continuation index 空間外(R4)
  GeometryInconsistent,       // η_c / η_f が閾値超過(R6/R7)
  Internal,                   // 上記に分類できない実装バグ
};

struct MeshError {
  ErrorCode code;
  std::string message;   // 人間向け英語 1 行(接頭辞 "S1 mesh:")
  std::string context;   // file/base/zone/section/element/bc 番号を必ず含む
  std::string cause;     // cg_get_error()/ADF 文言をそのまま保持(消さない)
};
```

- 読み取りは例外を投げず `Expected<T>`(`std::expected` 相当)で返す。
- CLI は `MeshError` を
  `{"ok":false,"error":{"code":"...","message":...,"context":...,"cause":...}}`
  として出力し **exit 1** で終える(exit 語彙は §10.3)。
- 非対応型を弾くときは型名(公開 API `cg_ElementTypeName()` の返す文字列)を必ず添える。
  黙って無視し件数を合わせるのは禁止。

### 4.2 データモデル

- 座標は **SoA**(`std::vector<double> x,y,z`、長さ n_nodes)で保持し、
  **読み取り時のビットパターンを一切変更しない**(引き算・正規化・型変換をしない)。
  RealDouble 以外は読まずに `UnsupportedCoordinateType`(R1 の bit-pattern 保存を
  平凡に満たす設計。TMR は全ファイル RealDouble を実測)。
- 接続は 1-based CGNS Index を **保持したまま** `std::vector<cgsize_t>` に写す
  (0-based 変換はアクセッサ `node(cell,k)` の返値だけに行う。R1 の connectivity 保存)。
- `Zone` は要素セクション境界(どの cell がどのセクションに属すか)を保持し、
  `Mesh` は zone-scoped な `BcRecord`(CGNS 側の名前・BC_t 型・PointSet・GridLocation・
  Family 索引)と、ユーザー設定で決まる `PhysicalBc` を分離保持する(§8)。
- `GridConnectivity_t` / `GridConnectivity1to1_t` は `Mesh::interfaces()` として
  **元の索引順・元の名前・type・ABC/DBC 頂点リスト**をそのまま保持する。
  S1 は接続を解釈して face を統合しない(R3 の "preserve explicit multizone/interface
  identities" 対応)。TMR は単一ゾーンなので、この節は fixture(2 zone + GC_t)で検証する。

---

## 5. 幾何の定義(文書化された数式)

以下は **実装が守らなければならない規約**であり、受け入れテストはこの規約を前提に
期待値を凍結する。規約を変えれば期待値も変わるため、変更は OpenSpec 変更＋基準影響の
レビューを要する。

### 5.1 要素トポロジと向き

CGNS SIDS の node ordering に従う(CGNS SIDS Grid Elements、
<https://cgns.org/standard/SIDS/grid.html>)。**局所 index は 0-based** で書く。

- `HEXA_8` 頂点: 1=(000), 2=(100), 3=(110), 4=(010), 5=(001), 6=(101), 7=(111), 8=(011)
  → 0-based では `v0=(000) v1=(100) v2=(110) v3=(010) v4=(001) v5=(101) v6=(111) v7=(011)`。
- `HEXA_8` の外向き face(頂点ループは外向き法線に対し反時計回り):

  | face | 0-based ループ |
  | --- | --- |
  | f0 | (0,4,7,3) |
  | f1 | (0,1,5,4) |
  | f2 | (1,2,6,5) |
  | f3 | (2,3,7,6) |
  | f4 | (0,3,2,1)  ← 底面 |
  | f5 | (4,5,6,7)  ← 上面 |

- `TETRA_4` は正向き(行列 `[v1-v0, v2-v0, v3-v0]` の det > 0)を前提に、外向き face:
  (1,2,3), (0,3,2), (0,1,3), (0,2,1)(0-based)。
- 単位立方体・直角四面体で上記表が向き正しいことを、fixture 生成前に
  **厳密有理演算で検証**し、期待値を `fixtures/analytical.json` に凍結する(§11)。

### 5.2 面積ベクトルと体積

face `f = (p_0 … p_{n-1})` の **vector area**

  S_f = 1/2 · Σ_i (p_i − a) × (p_{i+1} − a)  … 任意の基準点 a(実装は a = cell の先頭頂点)

cell の符号付き体積(発散定理)

  V_c = (1/3) · Σ_{f ∈ ∂c} S_f · (p_{f,0} − a)

- `Σ_f S_f = 0`(閉曲面の恒等式)なので基準点 a の選びで V_c は変わらない(厳密には
  補償演算で 1e-16 オーダー)。平面 face に対し V_c は多面体体積の **厳密値**。
- R2 の「符号付き体積が正」は上記規約で **abs() を使わず**判定する。負・零は
  `DegenerateCell` として報告し、絶対値を採って救済しない。
- **validity(折り畳み)の判定は体積符号だけでは足りない**(R2)。そこで
  (a) 全 face の向きが face 所有関係と整合すること(§7.2: 共有 face で両所有者の
  外向きベクトルが逆向き)、(b) 参照マップの Jacobian が検証サンプルで正であることを
  要求し、サンプリング範囲を数値で報告する。全局正値は主張しない。

### 5.3 三角化則と「triangulation 非依存」の実測根拠

ねじれ quad を含む polygon face は、**2 対角のうち短いほうを含む頂点から fan 三角化**する
(向きの回転に依存しない決定則。同長なら index 最小の頂点)。R6/R7 が使うのは vector area
であり、これは数学的に三角化に依存しない:

  Σ_tri 1/2 (p_b − a) × (p_c − a) = 1/2 Σ_i p_i × p_{i+1}   (fan の選び方によらない)

実測でも、短対角 fan ↔ 補対角 fan に切替えて全 8 メッシュを再計算すると ΣV・η_c・
総 face 面積が **ビット単位で一致(差 0.0)**。つまり三角化則の選択は
受け入れ数値を左右しない(左右するのはスカラー面積の合計だけ)。この事実は
「consistent documented triangulation of shared warped faces」(R6)の独立確認として
fixture `warped_hex` で検証する(§11)。

### 5.4 Jacobian の検証サンプル

- `HEXA_8`: 三線形写像 `x(ξ) = Σ N_i(ξ) x_i` の `det J`。ξ は各軸 `{−1, 0, +1}` の
  **27 点 tensor grid**、全 cell で評価(既定は full coverage)。
  `det J` は各軸について 2 次以下の多項式なので、3 点サンプリングは 2 次多項式の
  端点・頂点を含む標準的な十分サンプリングだが、**厳密な全域判定ではない**。
  報告は「27×ncell サンプルで最小 detJ = …、非正 0 件」であり、
  全域正値の定理として提示しない(R2 の禁止事項)。
- `TETRA_4`: 線形 4 点要素では `J` は cell ごとに定数。よって **全 cell 100 % カバレッジ**
  で厳密判定になる(`det J = 6 V_c`)。
- 参考: Frey & Alauzet, "On the validity of elements for continuous and discrete
  simulations", CMAME 199 (2010) 43–66(Jacobian 正値性と要素妥当性)。
  Geuzaine & Remacle, *Grid Generation*, Springer (2013)(三線形 hex の Jacobian 実務)。

### 5.5 指標(acceptance で比較する量)

- cell 閉塞性(R6): `η_c = ‖Σ_f S_f‖ / Σ_f ‖S_f‖`。分母は有限かつ正を要求
  (0 や非有限は `DegenerateCell`)。閾値 `closure_rel`。
- 共有 face 整合(R7): 内部共有 face の 2 所有者 A, B について
  `η_f = ‖S_A + S_B‖ / max(‖S_A‖, ‖S_B‖)`。各所有者の S は **独立に**
  (自分の cell 頂点ループから)導出する。片方を保存して符号反転するのは
  独立検証ではない(R7)。閾値 `face_rel`。
- 解析 fixture の正規化(R10): `L_ref =` cell の頂点間最大ペアワイズ距離(正)。
  体積誤差は `|V−V_ref| / L_ref³`、面積ベクトル誤差は `‖S−S_ref‖ / L_ref²`。
  閾値 `analytical_rel`。
- 節点対応距離(R8): `L_ref =` 比較する 2 グリッド bbox 共通の正の対角長
  (TMR 実測 51.751811562495085)。最大対応距離をこれで割る。閾値 `nesting_rel`。

---

## 6. 数値カーネル(補償演算)の設計

### 6.1 なぜ必要か(実測で決まった仕様)

R6/R7 の閾値 1e-12 は TMR tet の sliver 要素に対して naive float64 では届かない:
素朴な外積・素朴な.face 対では **η_f 最大 2.20e-12**(>1e-12、実測)。原因は

1. 座標を先に平行移動してから外積を作る実装: 移動後の成分が 1 桁以上大きく、
   差の cancellation で 5.7e-14〜2.2e-12 の相対誤差(実測)。
2. sliver 要素: 2 つのほぼ平行な面がほぼ打ち消し合い、`‖S_A+S_B‖` が分子で
   cancellation を起こす。絶対値が 1e-12 を超えると閾値 breach。

### 6.2 採用する演算(決定)

- **辺ベクトルは元の座標から直接**作る: `e1 = p_b − p_a`, `e2 = p_c − p_a`。
  float64 で近接値の差は精确(Sterbenz の補題)なので `e1, e2` は誤差 0。
- **精确な 2 項演算**で double-double(DD)を構成する:
  `two_sum` (Knuth) / `two_diff`、`two_prod` = FMA 使用 (Kahan)。
  DD 加算は `fast_twosum` 付きの `dd_add`、DD×スカラーは hi/lo を分开。
- face vector area: 各三角形の 1/2·(e1×e2) を **DD の外積**(`dd_from_exact_edges`:
  边は精确、積は two_prod + Kahan 相当の精确和)でDD 累計し、最後に double へ丸める。
- cell 体積・Σ_f S_f・分母 `Σ_f ‖S_f‖` は **Kahan compensated summation**
  (補正項を保持する `Kahan` 型)。
- 参照実装(独立確認)として、同じ式を **厳密有理演算(Python `fractions`)** で
  解析 fixture に評価した値を凍結する(§11)。実装との差は `analytical_rel` で比較する。

文献(実装コメントに引用を明記する):

- W. Kahan, "Further Remarks on Reducing Truncation Errors", CACM 8(1), 1965.
- D. E. Knuth, *The Art of Computer Programming* vol. 2 (3rd ed.), §4.2.2.
- J. R. Shewchuk, "Adaptive Precision Floating-Point Arithmetic and Fast Robust
  Geometric Predicates", Discrete & Computational Geometry 18 (1997) 305–363.
- M. E. Sterbenz, *Floating-Point Computation*, Prentice-Hall, 1974(精确減算)。
- J.-M. Muller et al., *Handbook of Floating-Point Arithmetic*, 2nd ed., Birkhäuser, 2018
  (double-double・補償評価の総説)。
- P. Thebaud, C.-P. Jeannerod, "Error analysis of the sum of floating-point numbers and
  applications", IEEE Trans. Computers 71(10), 2022(補償合計の誤差評価)。

### 6.3 実装上の制約

- DD 演算は **`-ffast-math` 等の再結合を禁止**したコンパイル単位に置く
  (`target_compile_options(... PRIVATE -fno-fast-math)` とし、
  `std::fp_contract` に依存しないため FMA は `std::fma` を明示使用)。
  このファイルのテストは **`-O0` と `-O2` でビット一致**することを確認する(CTest に登録)。
- カーネルは `Geometry.hpp` に公開し、CLI だけでなく単体テストからも直接叩けること。
- 性能: 補償演算入りでも full coverage で hex33 ≈ 12.2 s / tet33 ≈ 23.1 s(単一スレッド、
  設計 probe 実測)。受け入れ実行全体で数十秒規模に収まるため並列化はしない
  (並列化は S2 の候補。決定論性を保つため単一スレッドを既定とする)。

### 6.4 閾値との関係(禁止事項の明文化)

- 補償カーネルは **精度の実装**であり、閾値緩和の代用品ではない。基準の閾値
  (`closure_rel = face_rel = analytical_rel = 1e-12`、`nesting_rel = 64·eps`)は
  `mesh_io.toml` から読み取り、**上書き・再調整しない**。
- 数値が収束しない・閾値を超える場合は `GeometryInconsistent` として失敗させ、
  実測値と cell/face index を報告する。スキップ・除外・`abs()` 救済は禁止。

---

## 7. 接続(topology)アルゴリズム(R3)

### 7.1 face 鍵の作り方(重要: 実測で裏付けた必須事項)

- face の鍵は **所有者のループ順に依存しない**、ソート済みの頂点 ID 列(3 または 4 要素)。
- 鍵の一致は候補の必要条件にすぎない。**必ずソート済み頂点列の完全一致**で同一視する。
  (§2.2 の負の対照: ループ順に依存する mixer だと tetgrid9x89x41 で境界が
  18 212 / 真値 18 176 になり、内部 face が 18 件失われる。)
- 実装方針: `(key, cell, face)` を key でソートし、隣接グループ化(外部ソート)。
  1.8M cell(4.3e7 face 実例)でも線形、メモリは face 実例 × 16 B 程度。

### 7.2 検査と拒否条件

face 構築中に以下を検出し、すべて **構造化エラー**(§4.1)として報告する:

| 検査 | ErrorCode | 備考 |
| --- | --- | --- |
| cell 内の頂点重複 | `RepeatedVertex` | face 退化より先に検出(context に cell index) |
| 同一接続の重複 cell | `DuplicateCell` | 完全一致の接続を持つ 2 cell |
| 3 人以上の face 所有者 | `NonManifoldFace` | 実測: TMR では 0 件 |
| 向き不整合(face が両所有者で同じ向き) | `NonManifoldFace` | 共有 face で S_A・S_B が逆向きでなければならない |
| 外部 face が BC 宣言と一致しない | `BcMatchesNoFace` | 宣言過不足・範囲が要素セクション外を指す場合を含む |
| 1 所有者 face と BC 宣言の厳密一致 | — | 実測: TMR は全件一致(§2.2)。件数だけでなく **集合一致**で照合 |

- 外部 face は **1 回ずつ**だけ計数する(所有関係から決める。名前でなく幾何)。
- 内部/外部の区別は頂点集合の所有人数で決め、`FaceTable` に
  `{owner_a, owner_b, sorted_verts}` として保持する(owner_b = −1 なら外部)。
- ゾーン間接続子(`GridConnectivity_t`)で明示された面は **統合せず**、
  `Mesh::interfaces()` の元データと対応づけて保持する(R3)。

### 7.3 順序と再現性

- すべて決定論的(並列・乱数なし)。報告する最大値・最小値は index 昇順で先に発見した
  件を添える(同一値が複数ある場合は最小 index)。再現性は受け入れ再実行の前提。

---

## 8. 境界(BC)の保持と物理 BC 写像(R4)

### 8.1 CGNS 側の構造をそのまま保持する

`BcRecord` は zone-scoped で以下を保持する(改名・並び替え・統合をしない):

- CGNS の BC 名(例: `6662_QUAD_4_Bdy   1`。**名前の末尾数字は物理種別と無関係**)
- `BC_t` 型(`BCSymmetryPlane` / `BCTunnelInflow` / `BCTunnelOutflow` / `BCWallViscous`)
- `PointSetType_t` と点集合。TMR はすべて `ElementRange` で `[start, end]`
  (境界要素セクションは cell の後に番号付けされる。実測: hex 5×45×21 は
  cell 1–3520、BC セクション 3521–5792)
- `GridLocation`(TMR は zone レベルで `Vertex`)、`Family_t` 参照(TMR は
  `FamilyName` 子ノード無し・`nfamilies = 0` を実測)
- 対応する境界要素セクション名と要素型(`QUAD_4` / `TRI_3`)

TMR の BC 一覧(実測・設計時に凍結。`fixtures/tmr_expected.json` に全 8 ファイル分):

| # | BC 名(hex / tet) | CGNS 型 | 5×45×21 hex face 数 | 幾何 |
| --- | --- | --- | --- | --- |
| 1 | `6662_QUAD_4_Bdy   1` / `6662_TRI_3_Bdy    1` | BCSymmetryPlane | 880 | y = 0 対称面 |
| 2 | `6662_QUAD_4_Bdy   2` / `6662_TRI_3_Bdy    2` | BCSymmetryPlane | 880 | y = −1 対称面 |
| 3 | `7011_QUAD_4_Bdy   3` / `7011_TRI_3_Bdy    3` | BCTunnelInflow | 80 | x = −25 入口 |
| 4 | `5051_QUAD_4_Bdy   4` / `5051_TRI_3_Bdy    4` | BCTunnelOutflow | 80 | x = 26.5 出口 |
| 5 | `6663_QUAD_4_Bdy   5` / `6663_TRI_3_Bdy    5` | BCSymmetryPlane | 48 | z = 0 |
| 6 | `4000_QUAD_4_Bdy   6` / `4000_TRI_3_Bdy    6` | BCWallViscous | 80 |  bump 面(z ≈ 0.05) |
| 7 | `6663_QUAD_4_Bdy   7` / `6663_TRI_3_Bdy    7` | BCSymmetryPlane | 48 | z = 0(下流側) |
| 8 | `6663_QUAD_4_Bdy   8` / `6663_TRI_3_Bdy    8` | BCSymmetryPlane | 176 | z = 5 |

- 8 BC の face 数合計 = 単一所有者 face 数(§2.2)と厳密一致。tet では各 face 数が
  hex の 2 倍(quad → 2 tri)で一致。
- データの欠陥として記録しておくべき実測値: BC 6 の x 最小は 2.78e-16(0 でない)、
  BC 7 の z 最大は 1.02e-65(denormal)。ゼロ判定や整数比較を要求する実装は失敗する。
  期待値は実測値そのものを凍結する。
- NMF(`.nmf`)は hex のみに存在し(5 レベル分)、ブロック寸法 `5 45 21` 等と
  FUN3D 系 BC 名を持つ。R5 のとおり **任意の補強材料**であり、CGNS 汎用ヘッダではない。
  欠けている tet では使用しない。

### 8.2 物理 BC への写像(ユーザー設定が正本)

`BcConfig` は TOML(テストでは `fixtures/tmr_bc_config.toml`)で読み、
**(base, zone, BC 名 or Family 名) → 物理 BC 型** の全単射でない写像を定義する:

```toml
[[bc]]
base = "Base"; zone = "Zone"; bc_name = "6662_QUAD_4_Bdy   1"; physical = "symmetry_xz"
[[bc]]
base = "Base"; zone = "Zone"; bc_name = "6662_QUAD_4_Bdy   2"; physical = "symmetry_xz"
[[bc]]
base = "Base"; zone = "Zone"; bc_type = "BCWallViscous";       physical = "no_slip_wall"
```

規則(R4 の実装解釈):

- 照合キーの優先度は **`bc_name` > `family` > `bc_type`**。最も具体的なキーが勝つ。
  1 つの BC に複数のルールがあたり得る場合、写先が同じなら決決 (decisive) でなく単に
  **合意**として扱ってよい(暗黙の上書き失敗にしない)。写先が食い違った場合のみ
  `BcAmbiguousMapping` とし、衝突したルール番号と両方の physical 名を診断に出す。
- **どの BC にも一致しない設定エントリは `BcUnusedConfigEntry`**(黙殺しない)。
  設定の打ち漏らし・改名を見付ける唯一の検査である。
- 照合キーは `bc_name`(完全一致)または `bc_type`(CGNS の BC_t 型)または `family`。
  **裸の数値 ID からの推測は禁止**(例: 名前の末尾 "6" を wall と解釈しない)。
  `mapbc`(AFLR3 用)を要求もしない・期待もしない。
- 多くの BC を 1 つの物理型へ写してよい(上の symmetry が例)。
  同一キーが異なる物理型へ写る場合は `BcAmbiguousMapping`。
- 必要な物理型(例: inlet / outlet / symmetry / wall の 4 種)が 1 つも対応しない、
  または CGNS 側に存在する BC が設定に無い場合は `BcUnmapped`。**診断**として
  「ファイル中に存在するが未定義の BC 名・型・face 数」をすべて列挙する。
- 物理 BC の語彙(文字列集合)は設定ファイル側が定義する。S1 ライブラリは既知
  物理型の列挙を持たない(S2 で使う型を追加できる形にする)。
- BC 宣言がどの face にも対応しない(単有境界 face のうち未宣言分が残る等)は
  `BcMatchesNoFace`(fixture `neg_undeclared_boundary` で検証)。
- BC の `[start, end]` は **continuation index 空間**(cell の後に境界要素セクションが
  続く)で解釈する。有効範囲は `ncell + 1 .. ncell + n_boundary_faces`。
  これを超える範囲を宣言する BC は `BcRangeOutOfBounds`(切り詰めは禁止)。
  実測: hex 5×45×21 は ncell = 3520・境界 face 2272 で BC 範囲は 3521–5792 (ちょうど上限)。
  fixture `neg_bc_range_out_of_bounds` は 1 cell(有効上限 7)に対し [1, 99] を宣言する。
- `family` キーの実データ供給元は base スコープの `Family_t` / `FamilyName_t`
  (`cg_nfamilies` + `cg_family_name_read` で読む (_zone/BC 名 → family 名_))。
  **CGNS 4.5.0 には `cg_boco_family_read` / `cg_boco_family_write` は存在しない**(実測)。
  TMR は `nfamilies = 0` なので family キーは一致せず、照合は `bc_name` / `bc_type` で行う
  (`fixtures/tmr_bc_config.toml` が実際に使うのもこの 2 种)。family 経路の検証は
  `fixtures/analytical.json` の `bc_family` fixture(書き手側は `cg_family_write` +
  `cg_family_name_write`)で行う。

---

## 9. R8 の手順(メタデータ検証は无条件、対応性検査は条件付き)

R8 の文面は「各 hex / tet の分解能を**それぞれの**メタデータ/参照と照合」を无条件、
「nesting・6 tet per hex は source ordering と decomposition が対応を成立させた場合のみ」
を条件付きとする。対応が不明な場合、それを nesting 成立の証拠にしてはならない。

### 9.1 无条件チェック(全 8 ファイル)

1. `nodes / cells / element type / nbocos` を `fixtures/tmr_expected.json` の凍結値と照合。
2. hex 系列の節点・要素数を公式公開メタデータ
   `reference_sa/force_convergence_sa.dat` と照合(§2.1)。
3. BC 構成(名前一覧・型・face 数・合計)を凍結値と照合。
4. 元ファイルの SHA256 を記録し、設計時凍結値と比較(§12.4)。
   上流 `CHECKSUMS.sha256` は `reference_sa/` の 22 件を実測 22/22 一致 =
   データセットが改変されていないことの独立証拠として evidence に載せる。

### 9.2 条件付きチェック(対応 **検証**を伴うときだけ)

- **細密化の対応**: 粗い側の全節点をハッシュ表に載せ、細かい側で**全数照合**する
  (bitwise 完全一致 → 距離 0。次に 1e-6·L_ref 以内の最近傍一致 → 実距離を記録。
  どちらも無い場合は「対応不明」)。
  - 全節点に対応が存在し、最大対応距離 / L_ref ≤ `nesting_rel` → **nesting 確立**として報告。
  - 対応が一部でも不明なら `correspondence = "unknown"` とし、**nesting 成否を主張しない**
    (「対応を仮定しなかったこと」を R8/nesting_not_assumed として検証し、対応不明の事実は
    evidence の `pairs_not_applicable` に理由付きで記録する。check 状態に `not_applicable`
    は無い — §10.4)。
  - 設計時実測: 9 組すべて(hex 5→9, 5→17, 9→17, 17→33, 5→33、tet 5→9, 9→17, 17→33, 5→33)で
    bitwise 全一致・最大距離 0・L_ref = 51.751811562495085。
- **6 tet per hex の対応**: §2.4 の 5 条件(比 6、全 cell で部分集合、局所パターン 6 种、
  各 ncell 回、体積合計の相対差が丸めオーダー)を全て満たしたときだけ確立とする。
  1 つでも外れたら `correspondence = "unknown"`。
- 対応が確立した場合のみ、`nesting_rel` を**対応節点距離**に適用する。
  体積・面積の系列間一致には一切適用しない(§2.4 で細密化により体積が 4e-7 変化することを
  実測済み。混同は誤りの元)。

### 9.3 報告語彙(evidence に必ず入れる)

```
nesting: {family, coarse, fine, nodes_coarse, matched_bitwise, matched_near, unmatched,
          max_matched_distance, L_ref, distance_over_Lref, correspondence, threshold_applied}
decomposition: {hex_cells, tet_cells, ratio, cells_subset_ok, distinct_patterns,
                pattern_counts_ok, hex_volume, tet_volume, rel_diff, correspondence}
```

---

## 10. 受け入れプロトコル(CLI とドライバの契約)

凍結後に関係ファイルを書き換えられないため、**コマンド・JSON・exit code をここで確定**する。
実装(S1-IMPLEMENT)はこの契約どおりに `s1_mesh_cli` を提供しなければならない。
契約に合わない出力は受け入れ失敗になる(テスト側は変更不能)。

### 10.1 ビルドされる実行物(CTest タスクも兼ねる)

| target | 種別 | 内容 |
| --- | --- | --- |
| `rans_mesh` | 静的ライブラリ | `programs/src/rans/mesh/*.cpp`、`CGNS::cgns` に依存 |
| `s1_mesh_cli` | 実行ファイル | §10.2 のサブコマンド(受け入れ駆動が呼ぶ唯一の口) |
| `s1_mesh_unit` | CTest | DD/Kahan カーネル・face 鍵・型名の単体テスト(§13) |
| `s1_fixture_builder` | 実行ファイル | fixture の CGNS 生成と読み戻し検証(`programs/tests/s1/tools/build_fixture_cases.cpp`。テスト専用。生産コードから呼ばない) |

テスト用スクリプト(ビルド不要・Python 標準ライブラリのみ):
`programs/tests/s1/tools/make_negative.py`(バイト単位破損)、
`programs/tests/s1/tools/export_msh.py`(解析 fixture → `.msh`)、
`programs/tests/s1/tools/gen_analytical_fixture.py`(厳密期待値の再生成)。
ネガティブ fixture の**駆動は `acceptance.py`** が行う(C++ 側に期待値を持たせないため、
`negative.json` を読むのは Python 側だけ。§10.2 の `negative` サブコマンドは
この駆動を C++ に移した場合の代替であり、受け入れ契約では Python 駆動を正本とする)。

`ctest` は `s1_mesh_unit`(高速)のみを登録し、TMR 8 メッシュの受け入れは
`acceptance.py` が `s1_mesh_cli` を直接呼ぶ(§12)。理由は実行時間(§14)と evidence 整形の
単純化。**ただし `--no-tests=error` のゲート要件を満たすため、S1 由来の CTest を
最低 1 件(実挙動を検証する `s1_mesh_unit`)登録する**(空のビルドで通すための dummy は禁止)。

### 10.2 サブコマンド(すべて stdout に JSON 1 個)

```
s1_mesh_cli backend
s1_mesh_cli info        --mesh PATH
s1_mesh_cli counts      --mesh PATH
s1_mesh_cli topology    --mesh PATH
s1_mesh_cli geometry    --mesh PATH [--bc-config FILE] [--jacobian full|N]
s1_mesh_cli bc          --mesh PATH --bc-config FILE
s1_mesh_cli match       --coarse A --fine B
s1_mesh_cli decompose   --hex A --tet B
s1_mesh_cli analyze     --spec fixtures/analytical.json [--only inputs]
s1_mesh_cli roundtrip   --workdir DIR
s1_mesh_cli negative    --spec fixtures/negative.json --workdir DIR
s1_mesh_cli kernel-selftest
```

- `--bc-config` を付けないと BC 写像は行わず、CGNS 側の構造報告のみ(§8.1)を返す。
- `--jacobian` 既定は `full`(全 cell)。`N` を指定した場合は **必ずサンプリング率を
  JSON に報告**し、coverage に実評価 cell 数を入れる(R2 の
  "report sampling coverage" 対応)。既定の受け入れ実行は full。
- `analyze` / `roundtrip` / `negative` が生成する一時ファイルは `--workdir` 直下に
  サブディレクトリを作り、そこだけに書く(ゲート実行後も `/tmp` に残してよい)。
- `analyze` は spec の `inputs` のみを読む(**`expected` は読まない**)。
  期待値比較は常に Python 側(§12)が行い、C++ 側に期待値を埋め込まない。

共通 JSON 外形:

```json
{"ok": true, "cmd": "geometry", "tool": "s1_mesh_cli", "version": "1.0",
 "inputs": {"mesh": "/reference/tmr/grid5x45x21_vol.cgns"},
 "measured": { ... 実測のみ ... },
 "errors": []}
```

失敗時は `ok=false`、`errors=[{code,message,context,cause}]`(§4.1 の語彙)。

### 10.3 exit code 語彙

| code | 意味 |
| --- | --- |
| 0 | 正常完走(JSON 妥当)。数値が基準外でも **exit 0 + `measured` に数値**を返す(判定は Python) |
| 1 | 入力読込み失敗・構造化エラー(ネガティブ fixture では **期待される結果**) |
| 2 | CLI 用法エラー(引数不足・未知のサブコマンド) |
| 3 | `negative` で期待した構造化エラーが出なかった(= 実装の検出漏れ) |
| 4 | 実行環境エラー(書込み不能・メモリ確保失敗) |
| 5 | 未実装(pending)。PLAN 段階・部分実装でここを返す。**pass として扱わない** |

数値判定を CLI に持たせない理由: 閾値を `mesh_io.toml` から読む責任を 1 箇所
(acceptance.py)に集約し、CLI 側に閾値が漏れて緩和される経路を作らないため。

### 10.4 `measured` の必須フィールド(判定・evidence が読む)

| cmd | 必須フィールド(抜粋) |
| --- | --- |
| `backend` | `cgns_version`, `backend`("CGNS/ADF"), `hdf5`(false), `size_bit`(64), `cgns_src`, `cgns_lib` |
| `info` | `bases[]`(name, cell_dim, phys_dim, nzones)、`zones[]`(name, type, n_nodes, n_cells, n_boundary, element_sections[], coordinates_datatype, bbox, node_range, element_range) |
| `counts` | 各 zone の宣言値と実配列長(座標 x/y/z、cell、境界要素)、セクション範囲と要素型の一致、`declared_vs_actual_ok` |
| `topology` | `face_instances`, `unique_faces`, `owned_once`, `owned_twice`, `owned_more`(=0 期待), `nonmanifold_groups`, `orientation_bad`, `duplicate_cells`, `cells_repeated_vertices`, `undeclared_boundary`, `bc_declared_faces`, `bc_declared_sets`, `bc_declared_not_found`, `interfaces[]` |
| `geometry` | `cells`, `volume_sum`(符号つき合計), `volume_sum_abs`(abs 合計。R2 の abs 修復検出に使い、両者は厳密一致が要求される), `negative_or_zero_volume_cells`, `min_abs_volume`, `nonfinite_values`, `eta_c_max`, `eta_c_argmax_cell`, `denominator_bad`, `eta_f_max`, `eta_f_argmax_face`, `face_pairs`, `jacobian_evaluated_cells`, `jacobian_samples`, `jacobian_coverage`, `min_detJ`, `jacobian_nonpositive`, `total_face_area`, `elapsed_s` |
| `bc` | `nbocos`, 各 BC の `name/bc_type/pointset_type/range/face_count/family/grid_location/section_name/element_type/bbox`, `mapped`(物理型 → 面数), `unmapped[]`, `ambiguous[]` |
| `match` | `nodes_coarse`, `nodes_fine`, `matched_bitwise`, `matched_near`, `unmatched`, `max_matched_distance`, `L_ref`, `distance_over_Lref`, `bitwise_identical_arrays` |
| `decompose` | `hex_cells`, `tet_cells`, `ratio`, `cells_all_subset`, `distinct_patterns`, `pattern_counts`, `hex_volume_sum`, `tet_volume_sum`, `rel_diff` |
| `analyze` | fixture ごと `L_ref`, `volume`(fixture 合計), `cell_volumes[]`(**全 cell の符号つき体積**。R2 が「文書化された順序」の照合に使い、`sum(cell_volumes)` と `volume` の一致を `analytical_rel` で要求する), `faces[]`(vector area 成分), `min_detJ`, `eta_c`, `eta_f`, `pairs[]`(`area_vector_a`/`area_vector_b`/`eta_f`。**同一 face を保存して符号を反転させたものは不可** — 各 owner から独立に導出), `nodes`, `cells`, `zones`, `interfaces[]`(`name`/`donor`/`type`/`npnts`/`points`), `family_name`, `declared_dimensions`, `triangulation_rule` |
| `roundtrip` | 元 spec と読取り結果の `bitwise_coord_equal`, `components_compared`(ビット比較した float64 成分数。0 以外), `mismatching_components`(通常は空配列), `connectivity_equal`, `element_types_equal`, `bc_fields_equal`, `tags_equal`, `n_zones`, `nan_preserved` |
| `negative` | case ごと `expect_code`, `got_code`, `got_message`, `passed`(検出できたか) |
| `kernel-selftest` | `naive_eta_f_max`, `compensated_eta_f_max`, `naive_eta_c_max`, `compensated_eta_c_max`, `mesh`("sliver_fixture"), `o0_vs_o2_bit_identical` |

`geometry` は必ず **全 cell・全内部 face** を対象に計算する(標本化は省略ではなく
`--jacobian N` のときだけ。η_c/η_f の標本化は禁止 — 実測で全数計算が feasible)。

**この表は提案ではなく拘束力を持つ**: `matrix.json` の `requirements[].commands[].evidence`
が同一のフィールド名を保持し、`acceptance.py` が (イ) 呼んだサブコマンドの応答から
宣言フィールド(`bocos[].name` のような `[]` 経路も含む)が欠けていれば
**その要求の判定を失敗にする**、(ロ) check は driver が evidence を 1 つも記録しなければ
`pending` のまま(**暗黙の pass は存在しない**)、(ハ) カバレッジ用の一覧・件数が空なら
**失敗**(空の比較集合は合格ではない)、という 3 段の検査で「何も報告しない実装」が
緑になる経路を塞ぐ。check 状態は `pass`/`fail`/`pending` の 3 つのみで、
**`not_applicable` という状態は無い**(スキップ不可。R8 の対応未確立ペアは
*evidence のデータ* として `pairs_not_applicable` に記録する)。

---

## 11. 受け入れ fixture の設計(独立期待値)

fixture は 3 系統。**期待値は常に C++ 側の外**にある(§10.2)。生成物(CGNS ファイル)は
Git におらず、実行時に `--workdir` へ生成する(§13.3)。

### 11.1 解析 fixture(`fixtures/analytical.json`、R10 / R2 / R6 / R7)

座標はすべて **2 進で精确な二進小数**(dyadic有理数)に限定する。これにより
(イ) 読み取りビットパターンの期待値が一意、(ロ) 期待値を **厳密有理演算**
(Python `fractions`)で生成できる。生成スクリプト
`programs/tests/s1/tools/gen_analytical_fixture.py` をリポジトリに置き、
期待値の導出根拠を再現可能にする。

| id | 形状 | 厳密期待値(式) | 検証する条項 |
| --- | --- | --- | --- |
| `unit_cube` | 単位立方体 | V = 1、S_f = ±e_i(1)、L_ref = √3 | R10 基本、R2 向き |
| `translated_cube` | 一辺 2、原点 (2^20, −2^19, 2^17) | V = 8、S_f = ±4 e_i | 平移対照(§6.1 の pre-shift 禁止) |
| `scaled_cube_small` | 一辺 2^-20 | V = 2^-60、S_f = 2^-40 | 極小スケール |
| `scaled_cube_large` | 一辺 2^20 | V = 2^60、S_f = 2^40 | 極大スケール |
| `shear_hex` | 単位立方体 A = [[1,½,¼],[0,1,⅛],[0,0,1]] | V = det A = 1、S_f = det(A)A^{-T} S_f^unit(余因子) | 歪み・異方性、面積ベクトル |
| `right_tet` | (000),(100),(010),(001) | V = 1/6、S = (−½,0,0),(0,−½,0),(0,0,−½),(½,½,½) | R10 直角四面体 |
| `sliver_tet` | 高さが高さ 2^-30 のほぼ共面 4 点 | V を厳密有理で評価 | sliver の η_c / detJ |
| `warped_hex` | 単位立方体の v7 を z+1/8 | vector area による厳密 V、f5 の非平面 quad | ねじれ face・三角化則(§5.3) |
| `interior_pair_tets` | 共有 face を持つ 2 tet を**独立に**記述 | S_A = −S_B、η_f = 0 | R7(独立導出) |
| `interior_pair_hexes` | x=1 を共有する 2 立方体 | unique_faces=11, owned_once=10, owned_twice=1 | R3 内部 face・所有 |
| `two_zone_gc` | 2 zone + `GridConnectivity_t`(PointList) | 接続子の名前・donor・型・頂点リストが保存される | R3 多ゾーン同一性 |
| `structured_box` | Structured zone 3×2×2 node / 2×1×1 cell | 宣言寸法から節点・cell 数を導出 | R5 構造化ゾーンの経路 |
| `bc_family` | BC + `Family_t` 関連付け(base) | 名前・BC_t 型・点集合・family が保存 | R4 family 経路 |
| `extreme_doubles` | denormal 5e-324、−0.0、1.7976931348623157e308、1+2^-52 | ビット一致 | R1 bit pattern 保存 |

各 fixture の spec レイアウト(`inputs` は C++ が読む / `expected` は Python のみ):

```json
{"id":"shear_hex","element":"HEXA_8",
 "inputs":{"vertices":[[0,0,0],[1,0,0],...],
           "faces":[[0,4,7,3],[0,1,5,4],[1,2,6,5],[2,3,7,6],[0,3,2,1],[4,5,6,7]],
           "triangulation":"short_diagonal_fan"},
 "expected":{"volume":"1","faces":[{"loop":[0,4,7,3],"area_vector":["-1","-0.5","0"]}],
             "L_ref_sq":"3","L_ref":"1.732050807568877293527446",
             "formula":"V = (1/3) sum_f S_f.(p_f0 - a); S_f = 1/2 sum_i p_i x p_{i+1}; exact rational"}
}
```

- 期待値は **有理数の 10 進展開(25 有効数字)の文字列**。无理量(√3 など)は
  `L_ref_sq`(精确)と 25 桁の `L_ref` を併記し、比較は相対 `analytical_rel`(1e-12)で
  行う(binary64 の √3 丸め ≈1e-16 ≪ 1e-12)。
- `analyze` が返した値を Python が `expected` と比較し、
  `|ΔV|/L_ref³`、`‖ΔS‖/L_ref²` を evidence に数値で残す。

### 11.2 ラウンドトリップ fixture(R1)

`roundtrip` は (1) 上記 spec の `inputs` を **CGNS writer API** で一時ファイル化
(自前シリアライザは使わない)、(2) S1 リーダで読み、(3) spec の精确値(16 進ビット列)と
比較する。照合項目:

- 座標: 全ノード全成分の **ビット一致**(`-0.0` と `+0.0` を区別、denormal 保持)
- 接続: 1-based Index の完全一致、要素セクション名・型・範囲
- 要素型: `HEXA_8` / `TETRA_4` の識別子と未知型の判別
- ゾーン スコープのメタデータ: zone 名、座標名と data type、要素セクション名/型/範囲、
  BC 記録(名前・BC_t 型・PointSetType・点集合)、Family 参照、base スコープの
  `UserDefinedData_t` 名前、`CGNSLibraryVersion`
- 「roundtrip だけでは不十分」(R1)への対応: 同じ spec の `expected` を使う
  §11.1 の解析 fixture 検証を **別チェックとして必須**化する(writer→reader の往復は
  writer の誤り相殺を通すため、独立期待値照合と分離して報告する)。

### 11.3 負の fixture(R9 / R3 / R4 / R5)+ 設計時検証済みの構成手段

`negative.json` は case ごとに `construct`(方法)と `expect_code`(§4.1 の ErrorCode)を
宣言する。下表の **構成可否は設計時に probe で実測**済み(`NEG-C` = CGNS writer API、
`NEG-B` = byte patch、`NEG-I` = cgns_io.h 経由)。

| id | 内容 | 期待 ErrorCode | 実測した構成手段 |
| --- | --- | --- | --- |
| `neg_trunc` | 有効ファイルを 2/3 で切り詰め | `TruncatedFile` | NEG-B ✅(ADF 17 "Disk boundary tag bad") |
| `neg_magic` | 先頭バイト破損 | `NotAnAdfFile` | NEG-B ✅("ADF file version incompatible") |
| `neg_nan` | 座標 1 値を NaN | `NonFiniteCoordinate` | NEG-C ✅(ADF は NaN を保存・読返実測) |
| `neg_inf` | 座標 1 値を +Inf | `NonFiniteCoordinate` | NEG-C ✅ |
| `neg_idx0` / `neg_idxhi` | 接続 index 0 / nnode+1 | `IndexOutOfRange` | NEG-C ✅(読返し 99 を確認) |
| `neg_short_coord` | 宣言節点数 > 実配列長 | `CountMismatch` | NEG-C **不可**(読取り成功してしまう)→ **NEG-I**(`cgio_set_dimensions` で縮小。libcgns.a に記号ありと実測) |
| `neg_cellcount` | Zone_t 宣言 5 cell / セクション [1,4] | `CountMismatch` | NEG-C ✅(ファイルに不整合が残り実測) |
| `neg_penta` | cell 型を `PENTA_6` | `UnsupportedElement` | NEG-C ✅ |
| `neg_dupcell` | 同一接続の 2 cell | `DuplicateCell` | NEG-C ✅ |
| `neg_nonmani` | 1 face を 3 cell が共有 | `NonManifoldFace` | NEG-C ✅ |
| `neg_repvertex` | cell 内頂点重複 | `RepeatedVertex` | NEG-C ✅ |
| `neg_zerovol` | 8 頂点共面の hex | `DegenerateCell` | NEG-C ✅ |
| `neg_sliver` | 厚さ 2^-30 の極小正体積 | **成功** + quality 情報 | NEG-C ✅ |
| `neg_bcnoface` | BC の ElementRange が cell 要素範囲 | `BcMatchesNoFace` | NEG-C ✅(書き込み・読返し実測) |
| `neg_bcunmapped` | 有効メッシュ + BC 設定から 1 件削除 | `BcUnmapped` | 設定側 ✅(コード不要) |
| `neg_bcambiguous` | 同一 BC に 2 物理型 | `BcAmbiguousMapping` | 設定側 ✅ |

`neg_sliver` は R9 の後段「極小正体積は品質情報として報告し、機械 epsilon との比較で
拒否しない」を検証する **positive 側ケース**である。品質指標は
`quality_min_abs_volume_over_Lref_cubed`(L_ref は cell 頂点間最大距離、§5.5)で報告し、
拒否条件には一切使わない。

### 11.4 実測した CGNS 4.5.0 ビルドの制約(実装時の落とし穴回避)

設計時に実測した制限。受け入れ fixture と実装はこれに従う。

- `cg_goto(fn, B, Z, 0)` は **セグメンテーションフォールト**(読み取り・書き込み両モードで
  実測。base レベル `cg_goto(fn,B,0)` は rc=0 で正常)。→ **リーダは `cg_goto` を
  使わない**(ゾーン単位は `cg_nbocos`/`cg_boco_info`/`cg_nsections`/`cg_conn_info` 等の
  zone-scoped API のみ)。zone スコープ `UserDefinedData_t` / `DataArray_t` の往復は
  このビルドでは検証不能 → fixture は base スコープ `UserDefinedData_t` と zone-scoped
  公開 API で到達できるメタデータで R1 のタグ保存を検証し、制約を evidence に明記する
  (黙って項目を落とさない)。
- `cg_boco_gridlocation_write` は rc=1(要 cg_goto)。→ GridLocation は
  **読み取り専用**の検証対象(TMR 実データで `Vertex` を読めることを実測済み)。
  異なる GridLocation を持つ fixture は作れないので、この制限を limitation に記録する。
- `cg_conn_write_short` の `ptset_type = ElementRange` は拒否される(実測 "Invalid input:
  ptset_type=6")。多ゾーン fixture は `PointList` を使う(rc=0・往復確認済み)。
- 宣言長より短い座標配列は writer では作れない(§11.3 `neg_short_coord` 参照)。

---

## 12. `programs/tests/s1/acceptance.py`(受け入れドライバ)仕様

凍結済み。**テスト側ファイルは以後の変更対象外**なので、ここで決めた挙動が正典になる。

### 12.1 実行環境と引数

- 環境変数(ゲートが設定する): `TMR_ROOT`(既定 `/reference/tmr`)、
  `S1_BUILD_DIR`(既定 `/tmp/s1-validation-build`)。
  実行ファイルは `${S1_BUILD_DIR}/s1_mesh_cli`(Ninja 既定出力は build ルート直下)。
  無ければ **pending**(§12.5)。`TMR_ROOT` 配下の 8 ファイルが無い場合は **fail**
  (入力欠損を skip にしない)。
- 引数: `--output PATH`(必須)、`--collect-only`、`--only R1,R5`(局所実行用。
  ゲートでは使われない)、`--criteria PATH`(既定
  `programs/tests/criteria/mesh_io.toml`)、`--matrix PATH`(既定
  `programs/tests/s1/matrix.json`)、`--timeout SEC`(既定 1800 / コマンド)。
- 標準ライブラリのみ(`tomllib` は Python ≥ 3.11。ゲート環境は 3.12 を実測済み)。

### 12.2 `--collect-only`

実装が無くても動くこと(ゲート前の自己点検)。`matrix.json` を読み、
`{"collected":["R1","R2",...,"R10"]}` を `--output` に書いて **exit 0**。
収集対象は matrix の `requirements` キーの全集(R1〜R10 が揃っていなければ
その場で exit 2。欠損要件を黙って通さない)。

### 12.3 基準ハッシュと閾値の読込み

- 基準本文ハッシュは `programs/tools/scripts/validation_runner.py` と **同一規則**
  (`content_sha256 = ...` 行を除去した本文の sha256、改行含む UTF-8 バイト列)で計算し、
  承認値 `f31877ef63ba2518d9b654710e3a6d49a465297b6ada8731587496e2955ad6bf` と照合する。
  不一致なら **即 fail**(evidence に計算値・期待値・ファイルサイズを記録)。
- 閾値は `[thresholds]` から読む(`closure_rel`, `face_rel`, `analytical_rel`,
  `nesting_rel`)。ドライバ・CLI どちらにもハードコードしない。

### 12.4 出力 JSON(ゲート固定スキーマ)

```json
{
  "criteria_hash": "f31877ef…",
  "status": "pass|fail|pending",
  "checks": {
    "R1":  {"status": "pass|fail|pending", "evidence": …},
    …
    "R10": {"status": "pass|fail|pending", "evidence": …}
  },
  "source_hashes": {"grid5x45x21_vol.cgns": "<sha256>", … 8 件すべて}
}
```

- `source_hashes` は 8 個の `*.cgns` 原本の SHA256(ストリーム計算)。**書込みは一切しない**
  (`/reference` は read-only)。設計時凍結値(`fixtures/tmr_expected.json`)と比較し、
  一致/不一致を各 R の evidence に記録する。
- `evidence` は **測定値・実行コマンド・終了コード・fixture id・比較式を含む構造体**。
  文字列のみの汎用コメント(例: "OK")を禁止し、ドライバは
  「pass なのに evidence に数値が無い」检查を self-check として実装する
  (満たさなければ fail に落とす)。
- 各 R の evidence には必ず: 実行コマンド配列、各コマンドの exit code と経過秒、
  比較した期待値出所(analytical / tmr_expected)、超過した場合は **どの cell/face/BC で
  いくら超過したか**を入れる。

### 12.5 状態決定と exit code

| 条件 | status | exit |
| --- | --- | --- |
| 全 R が pass(条件付き check は確立時のみ pass。不明時は「仮定しなかったこと」を PASS 相当の根拠として明示し、不明事実は evidence に記録) | `pass` | 0 |
| いずれかの R が fail(閾値超過・期待エラー未検出・入力欠損・ハッシュ不一致) | `fail` | 1 |
| driver が要求を評価できない(criteria/matrix/fixture が読めない、未知の要件 ID、driver 例外) | `fail` | 2 |
| 環境の前提が崩れている(`TMR_ROOT` が読み取れない、`--build-dir` が不正) | `fail` | 4 |
| 実装欠落(実行ファイル不在・unknown subcommand=CLI exit 2・CLI が exit 5 を返す) | `pending` | 5 |

- **skip という語も `not_applicable` 状態も使わない**(§10.4)。入力が該当しない場合は
  evidence のデータとして理由を記録し、check 自身は `pass`/`fail`/`pending` のいずれか。
  pass に混ぜて隠さない。driver は「evidence を 1 つも記録しなかった check」を
  `pending` のまま残すので、実行されなかった検証が緑に見えることはない。
- 1 つのコマンド失敗で打ち切らず、**全コマンドを実行してから**判定する
  (部分的失敗で後続が走らないと evidence が薄くなるため)。

### 12.6 各要求へのマッピング(実行計画)

| R | 実行 | 判定 |
| --- | --- | --- |
| R1 | `roundtrip`(extreme doubles + 全 fixture) + `analyze`(独立期待値) + `s1_fixture_builder --mesh` が作る**外部作成 CGNS 10 件**の `counts`/`roundtrip` | ビット一致・全項目一致 + §11.1 の照合 + リーダー経路の網羅 |
| R2 | 8 メッシュ `geometry`(full) + `analyze shear_hex`(`cell_volumes[]`) | 非有限 0・負/零 0・向き整合 0・min detJ>0・coverage 報告・全 cell 体積の和=合計 |
| R3 | 8 メッシュ `topology` + `analyze interior_pair_hexes`/`two_zone_gc` + `negative`(dupcell/nonmani/bcnoface) | §2.2 の凍結値と一致、拒否条件が構造化エラー |
| R4 | 8 メッシュ `bc --bc-config fixtures/tmr_bc_config.toml` + `bc --bc-config fixtures/tmr_bc_missing.toml` + `bc_family` fixture | 保持項目一致・写像件数一致・未対応は `BcUnmapped` |
| R5 | 8 メッシュ `counts` + `analyze structured_box` + `neg_cellcount`/`neg_short_coord` | 宣言=実=凍結値、NMF は補強報告のみ |
| R6 | 8 メッシュ `geometry` + `analyze`(warped_hex) | `max η_c ≤ closure_rel`、分母良質、全 cell |
| R7 | 8 メッシュ `geometry` + `analyze interior_pair_tets` | `max η_f ≤ face_rel` + 独立解析照合 |
| R8 | 8 メッシュ `counts`/`bc`(メタデータ) + `match` 9 組 + `decompose` 4 組 | §9 の手順(无条件/条件付き) |
| R9 | `negative` 全 case | 期待 ErrorCode と一致、`neg_sliver` は成功 + quality 報告 |
| R10 | `analyze` 全 fixture | `analytical_rel` 内の正規化誤差、公式・出所を記録 |

`kernel-selftest` は R6/R7 の evidence に必ず載せる(naive と補償の実測差、
`-O0`/`-O2` ビット一致)。これは「閾値を緩めていない」ことの独立証拠になる。

---

## 13. CMake / CTest 統合(S1-IMPLEMENT が実装)

### 13.1 `programs/CMakeLists.txt`

- §3 の `CGNS::cgns` imported target + 存在チェック。
- `add_subdirectory(tests/s1)` を追加(既存 `tests/smoke` はそのまま残す)。
- `S1_MESH_ENABLE_TMR` オプション(既定 ON)。OFF にすると TMR を読む CTest が
  登録されない(**受け入れドライバ側は影響しない**。ゲートは常に ON で実行する)。

### 13.2 CTest 登録(高速なものだけ)

| test | 内容 |
| --- | --- |
| `s1_mesh_unit` | DD/Kahan カーネル、face 鍵(ループ順非依存)、型名表、エラー分類 |
| `s1_kernel_opt_bit_identical` | 同一 kernel を `-O0` と `-O2` でビルドした 2 executable の出力ビット一致 |
| `s1_fixture_analytic_small` | 解析 fixture を生成→読み→`analytical_rel` 内(小規模・秒内) |
| `s1_negative_small` | `negative.json` の軽量 case 群(ファイル生成込み) |
| `harness_smoke` | 既存(変更しない) |

`ctest --test-dir … --output-on-failure --no-tests=error` が 1 件以上で通ることが
ゲート要件なので、上記のうち少なくとも `s1_mesh_unit` は**実挙動**を検証する
(dummy echo は禁止)。TMR 8 メッシュの受け入れは §12 のドライバ経由(§10.1)。

### 13.3 生成物の扱い

- fixture による一時 CGNS ファイルは `--workdir`(既定 `${TMPDIR:-/tmp}/s1-fixtures-<pid>`)
  に書き、リポジトリに置かない。**生成バイナリの vendoring 禁止**(TASK.md)。
- 生成は決定論的(同じ spec → 同じバイト列)こと。ただし ADF のタイムスタンプ領域の
  可否は実装時に確認し、異なれば「決定論的でない項目」を limitation に明記する
  (隠さない)。

---

## 14. 資源・実行時間の実測見込み

設計 probe(単一スレッド、CGNS 4.5.0 ADF、`-O2`)で実測:

| ファイル | 経過 | peak RSS | 備考 |
| --- | --- | --- | --- |
| grid33x353x161 | 12.2 s | 711 MB | geometry full(27 点 Jacobian 含む) |
| tetgrid33x353x161 | 23.1 s | 2.54 GB | 同上(4.3e7 face 実例) |
| 最小 2 ファイル | 0.03 s / 0.28 s | < 100 MB | 5×45×21 / 9×89×41 |

受け入れ 1 巡の概算(コマンドはファイルを再読込みする前提):

- 8 メッシュ × (`info`+`counts`+`topology`+`geometry`+`bc`) ≈ **6〜9 分**
- `match` 9 組(うち 3 組は 1.87M 節点のハッシュ表)≈ 2〜3 分
- `decompose` 4 組 ≈ 1〜2 分
- 解析/負の fixture ≈ 10 秒未満

合計 **≈ 10 分以内**(単一スレッド)。メモリは tet33 が主因で 2.6 GB。ゲート環境の空きは
数十 GB を実測済みなので問題ない。`-j4` ビルド制限は守る(ビルド時間 ≈ CGNS 済みなら 1 分)。
`elapsed_s` は全 `geometry` 出力に含め、ドライバが evidence に転記する。
並列化は行わない(決定論性優先。S2 での候補)。

---

## 15. 既知の限界とスコープ外(受け入れ時に正直に伝えるべき点)

1. **全領域 Jacobian 正値は証明しない**。hex は 27 点 tensor サンプル、tet は全 cell 厳密。
   hex の全域判定は含意しない(R2 の要求どおり、coverage を数値で報告する)。
2. **`cg_goto` ゾーンレベルが本ビルドでセグフォ**(実測)。zone スコープ
   `UserDefinedData_t`/`DataArray_t`、および BC の `GridLocation` 書き込みは
   fixture で検証できない。制約を evidence と本節に明記し、項目を黙って落とさない。
3. 公開メタデータ(`CHECKSUMS.sha256`)は `reference_sa/` のみ(22/22 一致を実測)。
   CGNS 原本 8 ファイルの配布側ハッシュは存在しないため、`tmr_expected.json` の
   設計時実測値が照合基準になる(配布元ハッシュではない)。
4. **5 段目(`grid65x705x321`)はデータ無し**(`.nmf` のみ存在)。4 レベルのみを検証する。
5. 対象は CGNS 2.53 / ADF / 単一 base / 単一 zone の実データ。`NGON_n`/`MIXED`/
   高次元要素・粒子・Zones 複数・HDF5 は**未対応を明示エラー**(暗黙対応なし)。
6. 構造化ゾーンは TMR に存在しないため、合成 fixture(`structured_box`)でのみ検証する。
7. tet グリッドの sliver は物理的に妥当な要素であり、`min |V|` は 3.3e-11(tet33)まで
   下がる。品質情報として報告するが拒否根拠にしない(R9)。
8. データ側の数値ノイズ(BC6 の x 最小 2.78e-16、BC7 の z 最大 1.02e-65)は
   「幾何的に厳密な対称面」を仮定する実装を壊す。期待値は実測値で凍結する。
9. S1 はメッシュ入出力の契約であり、**解の精度・収束の証拠は含まない**。
   R6/R7 は幾何閉塞性であって離散解の保存性テストではない。
10. 並列・ストリーミング読み(部分読み)は作らない。tet33 相当(2.5 GB)が上限の想定。
11. **ADF はペイロードのチェックサムを持たない**。`grid5x45x21_vol.cgns` の
    offset 9 / 1024 / 102400 / 末尾-4 を 1 バイト書き換えたコピーは、いずれも
    `cg_open` と全読み取りが**エラーなく通る**(実測)。よって座標・接続の
    1 バイト破損はリーダでは検出できない。検出はドライバ側の責任であり、
    `fixtures/tmr_expected.json` の SHA256 を読み取り前に照合する(R8/source_identity)。
12. **どのバイト破損が検出されるかは位置依存**である(実測: offset 64 → ADF 16
    "Memory boundary tag bad"、offset 100 → "Error reading CGNS-Library-Version"、
    末尾付近は検出されず)。したがって負の fixture には**検出を実測した破損のみ**を
    採用し、検出できない破損は §15.11 として明記する(検出できると書かない)。
13. **書き手が作った CGNS ファイルはビット再現しない**。ADF タグブロックが作成・更新
    時刻を持つため、同一内容の 2 回生成で 6 バイト(1-based 51,53,54,83,85,86)が
    異なる(実測)。よって `s1_fixture_builder` 生成物の SHA256 は凍結せず、
    凍結するのは語義特性(節点数・要素型・NaN 数・face 所有数など)である。

---

## 16. 参考文献(実装コメントに引用を残す)

- CGNS Standard SIDS — Grid Elements / Grid Coordinates / Zone / Boundary Conditions,
  <https://cgns.org/standard/SIDS/grid.html>, <https://cgns.org/standard/SIDS/boundary.html>
  (承認済み基準 `[approval].basis` と同じ出典)。
- CGNS ADF Dataset Format Specification v1.0(CGNS/ADF のレイアウトとマジック)。
- TMBWG, *3D Bump-in-Channel (Bump3d) grids*,
  <https://tmbwg.github.io/turbmodels/bump3d_grids.html>(入力メッシュの公開出典)。
- W. Kahan, "Further Remarks on Reducing Truncation Errors", CACM 8(1):40, 1965.
- D. E. Knuth, *The Art of Computer Programming*, Vol. 2, 3rd ed., §4.2.2(two-term 演算)。
- J. R. Shewchuk, "Adaptive Precision Floating-Point Arithmetic and Fast Robust Geometric
  Predicates", Discrete & Computational Geometry 18:305–363, 1997.
- M. E. Sterbenz, *Floating-Point Computation*, Prentice-Hall, 1974(精确減算の条件)。
- J.-M. Muller et al., *Handbook of Floating-Point Arithmetic*, 2nd ed., Birkhäuser, 2018.
- P. Thebaud, C.-P. Jeannerod, "Error analysis of the sum of floating-point numbers and
  applications", IEEE Transactions on Computers 71(10), 2022.
- W. H. Frey, F. Alauzet, "On the validity of elements for continuous and discrete
  simulations", Computer Methods in Applied Mechanics and Engineering 199:43–66, 2010.
- C. Geuzaine, J.-F. Remacle, *Grid Generation*, Springer, 2013(要素品質・Jacobian)。

---

## 17. 要求 ↔ テスト対応(概要)

詳細は `programs/tests/s1/matrix.json`(機械可読の正本)に凍結する。要旨:

| R | 主テスト | 独立期待値 | 閾値 |
| --- | --- | --- | --- |
| R1 | roundtrip + analyze(bit 照合) | analytical.json / spec の 16 進ビット | 完全一致 |
| R2 | geometry(8)+ analyze | 符号規約・detJ>0・非有限 0 | 閾値なし(件数 0) |
| R3 | topology(8)+ fixture + negative | tmr_expected.json .face_census | 完全一致 |
| R4 | bc(8)+ 設定 negative | tmr_expected.json.bc + bc_config | 完全一致 |
| R5 | counts(8)+ structured + negative | tmr_expected.json.counts | 完全一致 |
| R6 | geometry(8)+ warped fixture | analytical.json | `closure_rel` |
| R7 | geometry(8)+ interior_pair_tets | analytical.json | `face_rel` |
| R8 | counts/bc 无条件 + match/decompose 条件付き | tmr_expected.json + 公式メタデータ | `nesting_rel`(距離のみ) |
| R9 | negative 全 case | negative.json.expect_code | エラー型一致 |
| R10 | analyze 全 fixture | analytical.json(厳密有理) | `analytical_rel` |

**S1 完了条件**(criteria `[draft_notes].completion と同じ): 全 R1〜R10 の該当テストが
収集され合格し、関連スキップが無く、原本ハッシュとリーダ backend が記録されていること。
Ralph の通過やパイプライン成功だけでは完了としない。







