# Proposal: s1-mesh-io

## Why

S1(メッシュ入出力)は全後段(S2 以降のソルバー)が依存する契約であり、CGNS 実データ
(NASA TMR bump3d の hex/tet 4 レベル計 8 ファイル)に対して、幾何・接続・境界タグの
**どこまでを保証しどこからを保証しないか**を数値で固定しておく必要がある。承認済みの
数量基準 `programs/tests/criteria/mesh_io.toml`(R1〜R10、closure/face/analytical 1e-12、
nesting 64ε)は 2026-11-06 の人間承認で確定済みだが、**実装・fixture・受け入れドライバは
未整備**であり、基準だけが残っている状態。この状態のまま実装に入ると、(イ) 期待値を実装
側が後付けして閾値を緩める経路、(ロ) face 鍵や三角化の規約違いを「合格」で見逃す経路、
(ハ) 非対応型を黙って無視して件数を合わせる経路が構造的に開いてしまう。

そこで本変更は、**実装を書く前に契約と検証装置を凍結する**ことを目的とする(S1-PLAN)。
設計時に対象データと pinned ビルド(CGNS 4.5.0 / ADF / static)を実測し、期待値・負の
ケース・検出限界まで文書に落とすことで、実装作業者は「通すこと」以外に自由度を持たない。

## What Changes

- `docs/s1_design.md`(新規・正本): 後端選択(ADF のみ・HDF5 非依存)、データモデル、
  面・体積・閉塞性の規約(外向き face 表、vector area、補償加算カーネル)、face 鍵の定義
  (world vertex のソート集合)、BC continuation index 空間、R8 の対応性確立プロトコル、
  CLI と exit code と `measured` フィールド名の契約、CGNS 4.5.0 ビルドの実測制約
  (`cg_goto` ゾーンレベルセグフォ等)、既知の限界 13 項。
- `programs/tests/s1/acceptance.py`(新規): 受け入れドライバ。基準ハッシュ照合
  (`validation_runner.HASH_LINE` と同一規則)、閾値は criteria からのみ読み、ライブラリ
  側に閾値を渡さない。`--collect-only` は実装なしで R1〜R10 を列挙して exit 0、フル実行は
  実装欠落時に全要求を `pending` として exit 5(= pass 扱いしない)。skip という状態を持たない。
- `programs/tests/s1/matrix.json`(新規): 要求 R1〜R10 ↔ サブコマンド・fixture・evidence
  フィールドの対応表。各要求は「何を実行し、どの数値を残す」まで決まっている。
- **空洞な合格を許さない機構をドライバ側に凍結**(実装が何も報告しなくても緑になる経路を塞ぐ):
  (イ) `matrix.json` の `commands[].evidence` に挙げた契約フィールド(`bocos[].name` 型の `[]` 経路も含む)
  が応答 `measured` から欠ければ、その応答を使った check をすべて失敗にする、
  (ロ) check は生成時 `pending` で、ドライバが evidence を 1 つでも記録して初めて `pass` になる
  (実行されなかった検証が緑に見えない)、(ハ) 「全 8 ファイル」「全 negative ケース」を要求する
  check が空の一覧・0 件なら失敗。さらに matrix が宣言した evidence キーをドライバが記録して
  いなければ失敗させ、契約と実装の乖離をその場で落とす。check 状態は pass/fail/pending のみで
  `not_applicable` は存在しない。
- `programs/tests/s1/fixtures/`(新規): 独立期待値
  - `analytical.json` + `meshes/*.msh`: 厳密有理で期待値を出した解析メッシュ 14 件
    (単位/平移/2^±60 スケール/せん断/ねじれ hex、直角・sliver tet、共有 face 対、
    2 zone + GridConnectivity、Structured zone、BC+Family、極端な double)。
    `.msh` はリーダ経路も通すための入力(生成器 `tools/export_msh.py`)。
  - `tmr_expected.json`: 8 ファイルの凍結実測(SHA256、節点/要素/face 総数、BC 名・型・
    範囲・face 数、face census、対応性を確立した nesting 9 ペア、hex→tet 6 分割 4 レベル、
    負の対照(ループ順キーだと 18212 になる)など)。
  - `negative.json`: 23 件の負・境界ケース(NaN/Inf、index 0/99、PENTA_6、重複 cell、
    3 所有者 face、零体積、未宣言境界 face、BC 範囲外、空 base、Structured zone、
    切り詰め 3 種、タグ破損、拡張ファイル、スリバー=成功、BC 設定の欠落/曖昧/未使用)。
    **各期待値は設計時に実際に動かして得た観測値**を添える。
  - `tmr_bc_config.toml` / `tmr_bc_missing.toml` / `tmr_bc_ambiguous.toml` / `tmr_bc_unused.toml`:
    物理 BC 写像の設定正本と、その負の変種。
- `programs/tests/s1/tools/`(新規・テスト専用): `build_fixture_cases.cpp`
  (`s1_fixture_builder`: .msh→CGNS 変換と負のケース生成・読み戻し検証)、
  `make_negative.py`(バイト単位破損)、`gen_analytical_fixture.py`(`fractions` による厳密期待値)、
  `export_msh.py`。
- **生産コード(`programs/src/**`)と `programs/CMakeLists.txt` は本変更では変更しない**。
  実装(S1-IMPLEMENT)が §10 の契約どおりに追加する先として、追加内容を設計に固定する。

## Impact

- Affected specs: `mesh-io`(新規 capability)
- Affected code: なし(PLAN 段階)。追加されるのは `docs/`、`programs/tests/s1/**`、`openspec/` のみ。
- 危険边界: 参照データ `/reference` は読み取り専用(書き込みテストは作業ディレクトリ内の
  複製のみ)。CGNS・HDF5 のダウンロードも、承認済み criteria の変更も行わない。
- 後続: S1-IMPLEMENT は `matrix.json` と `negative.json` を変更不能の契約として実装し、
  `acceptance.py` が exit 0 を返すことでだけ S1 完了を主張できる。
