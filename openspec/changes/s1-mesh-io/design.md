## Context

S1 は「CGNS メッシュを読み、検証し、書き出す」層だけを扱う。数値計算(S2 以降)は一切含めない。
実装契約の正本は `docs/s1_design.md` であり、この文書はPLAN として凍結済みの
判断根拠と実測データを要約する。検収の合否基準の正本は
`programs/tests/criteria/mesh_io.toml`(R1〜R10、承認済みハッシュ
`f31877ef63ba2518d9b654710e3a6d49a465297b6ada8731587496e2955ad6bf`)で、
本変更ではその本文を 1 バイトも変更しない。

## Goals / Non-Goals

**Goals:**
- `lib/s1_mesh` が TMR 実メッシュ 8 ファイル(hex 4 + tet 4)を破損なく読める
- 読み書き対称性・不変条件・一貫性の自检を持つ
- 計測可能で反証可能な受け入れ条件(R1〜R10)を、**実装が無くても実行できる
  駆動スクリプト**として確定させる

**Non-Goals:**
- 流動ソルバ、離散化、並列ソルバ、ソルーション層
- HDF5 バックエンド(CGNS-LINK-03 により PLAN 範囲外)
- 最適化、キャッシュ機構

## Decisions

### D1: バックエンドは CGNS 4.5.0 ADF のみ
`/reference/tmr` の 8 ファイルはいずれも ADF(`Fortran Unstructured` / 1 つは
`Structured`)であり、ハッシュも既知。HDF5 を入れると externals とランタイム
依存が増えるため、ADF のみ。静的リンクのみで、消費側は
`CGNS::cgns`(IMPORTED, static)だけを見る。

### D2: `CG_BUILD_64BIT=1` を全コンシューマで定義
ゾーンヘッダの `n_cells` が 64bit 境界(`2^31`)を越える巨大ゾーンを扱うため。
未定義のビルドは環境チェック(`S1_ENV`)で失敗させる。

### D3: API 呼び出し規約は §5.3 の表に固定(実測で確定した事項を含む)
- `cg_base_read(fn, B, name, &cell_dim, &phys_dim)` — **サイズ引数はない**
- `CGNS_SCOPE_ENUMS` は未定義ビルドが既定なので素の名前(`GridStructure` 等)を使う。
  `CG_Null` / `CG_UserDefined` はマクロ(整数)なので `(DataClass_t)` 等のキャストが必要
- `cg_nzones` の `nzones` は `int*`
- `cg_zone_read` の `size[]` は `gn_size_t*`(CG 型ではない)
- `cg_nsections` の `SectionType` は `int*`
- `cg_coord_read` は `rmin` / `rmax` に**非 NULL**を渡す必要があり、欠けると
  `"NULL range value."` を返す。**範囲値そのものは検証に使わない**
- `cg_elements_read(fn, B, Z, S, elems, parent)` の `elems` は `double*`(座標値がある場合)
- `cg_goto` はゾーン指定あってもゾーン階層で segfault した実測があり、
  **ベース階層のみで `cg_gofile` を使う**(§15-1)

### D4: 組み立て型 negative ケースは Python 側が駆動する(§10.1)
初期案では C++ の `negative <case.json> <out>` が期待値付き JSON を受け取る形にしていたが、
実装検討で「C++ 側が期待値を知る」構造は自己検証に弱いと分かったため、**期待値の判定は
acceptance.py だけに持たせ**、C++ 側はメッシュを組み立てて読むだけの
`s1_fixture_builder --negative <case.cpg> --mesh out.cgns --verify` に変更した。
これにより negative.json の各ケースは「builder が実際に読み返して観測した値」
(`content_verified`)を凍結できる。

### D5: 解析的フィクスチャは 2 形態
1. **JSON 期待値**(`fixtures/analytical.json`): 単位立方体、平行移動、スケール、せん断、
   ひずみ、直角四面体、スリバー、内部ペアなど、体積・面積・重心が**厳密有理数**で既知のケース
2. **`.msh` テキストメッシュ**(`fixtures/meshes/*.msh` + `meshes_index.json`): 上のケースを
   S1 行形式のメッシュ記述(`nodes N` / `vertex id x y z` / `cells ELEMENT_TYPE n` /
   `cell id v1..vk`)で書き出し、**リーダー経路を通してから**ライタで CGNS に変換する。
   10 ファイルすべてで往復座標のビット一致を確認済み。
   目的は「ライタが生成した CGNS しか読まない」状態を防ぐこと。

### D6: BC 規則は設定のみが正本(§8.2)
`bc_name` > `family` > `bc_type` を単一 BC 内の優先順として定義し、複数ルールが同じ対象に
合意する場合は許容、**異なる対象を主張した場合のみ** `BcAmbiguousMapping`。
未使用のエントリは `BcUnusedConfigEntry`、必須 BC が無い場合は `BcUnmapped`。
範囲は**継続インデックス空間**で解釈し、上は `ncell + n_boundary_faces` まで許す
(実 TMR の `bc_farfield` は `[3, 38913]` で 4 階層すべてこの形)。
ファイル名や数値名からの推論はしない。

### D7: 面キーと面積は §4.1 の型で固定
`VertexKey{double p[3]}` は世界座標のビット一致で同一視し、境界面ソートキーは
頂点インデックスの**整列集合**。面積は `½Σ p_i × p_{i+1}` を**補償二重精度**で計算する
(素朴 binary64 はスリバー四面体を厳密に 0 と誤差し、`neg_sliver_cells` で落ちる)。
しきい値は criteria からしか読まない。

### D8: 検収 CLI は単一バイナリ + 構造化 JSON
`s1_mesh_cli` はサブコマンド(`backend info / counts / topology / geometry / bc / match /
decompose / analyze / roundtrip / negative / kernel-selftest`)を持ち、
常に `{ok, cmd, tool, version, inputs, measured, errors[]}` を出力する。
**終了コードは 6 値で凍結**: `0` 正常 / `1` 構造化エラー / `2` usage /
`3` 期待エラー未検出 / `4` 環境エラー / `5` 未実装(pending)。
`analyze` は `inputs` しか読まない(期待値を見ると検証が空洞になる)。

### D9: ライタ生成 CGNS は非再現、TMR 生ファイルは再現
ADF ヘッダのタイムスタンプで同一内容でも 6 バイト変わる(1-based offset
51,53,54,83,85,86)。よって**自作 CGNS のハッシュは凍結しない**(§15-8)。
生ファイルのコピーはバイト再現なので R6 では SHA256 一致を凍結する。

### D10: ADF が検出しない破損種別がある(§15-11〜13)
実測で、稀疏化による末尾延長と特定のオフセットパッチ(9 / 1024 / 102400 / 末尾-4 / 最後)は
**open/read が成功した**。そのため negative.json に `known_limits` として記録し、
「検出できた破損だけを必須化し、検出できなかったものは要求しない」方針を明示した。

## Risks / Trade-offs

- **`cg_goto` ゾーン階層の segfault**: ベース階層限定に逃がした。将来 CGNS を上げる場合は
  再検証が必要。
- **PointRange / ElementRange**: `cg_boco_write` は ADF2 以外のファイル形式で
  `ElementRange` を `PointRange` に変換する。よって BC の範囲比較は「読み返した値」と
  「設定値」の対応表を凍結し、生 TMR では `cg_boco_read` の生の範囲を使う。
- **面キーの浮動小数比較**: 座標が 1bit でも違えば別頂点になる。`.nmf` との照合では
  同一ファイルからの読みを前提とし、変換を挟まない。
- **しきい値の硬直化**: すべて criteria から読むので、基準の変更は再承認として扱う。

## Migration Plan

1. **PLAN(この変更)**: 設計凍結 + 受け入れマトリクス + 駆動スクリプト + フィクスチャ。
   実装が無い状態で `--collect-only` は exit 0、フル実行は全 R が `pending` で exit 5。
2. **IMPLEMENT**: `programs/src/s1_mesh` を matrix.json の順(R1→R10)で実装し、
   各 R の実測 evidence を commit message に残す。
3 **ロールバック**: S1 は S2 以降に依存しないため、`lib/s1_mesh` とテストを消せば原状復帰。

## Open Questions

- `.nmf` パーサのトークン仕様: 実ファイル 4 種の注釈行をすべて受け付けるまで凍結しない(R2 の実装時に確定)
- 巨大メッシュでのメモリ上限: 4 階層同時ロードで足りることは実測済み(§12)だが、上限制限は未定義
