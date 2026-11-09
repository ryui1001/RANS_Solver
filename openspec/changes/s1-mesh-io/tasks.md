# tasks: s1-mesh-io

PLAN(この変更)は **設計凍結と受け入れ装置の確定**まで。`programs/src/s1_mesh` の実装は
§6 以降に回す(TASK.md が明示的に許可するまで着手しない)。各チェックの実測値は
`PROGRESS.md` と `programs/tests/s1/fixtures/*.json` に残す。

## 1. 設計凍結(docs/s1_design.md)

- [x] §2 入力データの凍結: TMR 8 ファイル(hex/tet 4 階層)の実在パス・SHA256・ゾーン属性・
      BC 一覧・face census・体積・L_ref を `fixtures/tmr_expected.json` に記録
      (`grid65x705x321_vol.cgns` は存在しないので要求から除外)
- [x] §3 バックエンド決定: CGNS 4.5.0 **ADF のみ**、静的 `libcgns.a`、`CG_BUILD_64BIT=1`、
      HDF5 依存なし。imported target `CGNS::cgns`。ヘッダは
      `/work/build/CGNS-4.5.0/src` + ビルドディレクトリ(生成 `cgnstypes.h`)
- [x] §4 公開型とエラー語彙: `VertexKey`/`FaceKey`/`ErrorCode`
      (`BcAmbiguousMapping`/`BcUnusedConfigEntry`/`BcRangeOutOfBounds` を追加)
- [x] §5 CGNS API 呼び出し規約を実測で確定: `cg_base_read` にサイズ引数なし、
      `CGNS_SCOPE_ENUMS` 未定義では素の enum 名 + `CG_Null`/`CG_UserDefined` はキャスト、
      `cg_coord_read` は rmin/rmax 必須("NULL range value.")、`cg_goto` はゾーン階層で
      segfault するためベース階層のみ
- [x] §6 数値規約: 面キーは世界座標ビット一致・頂点インデックス整列集合、
      vector area `S_f=½Σ p_i×p_{i+1}`、**補償二重精度必須**(素朴 binary64 は sliver を
      厳密に 0、eta_f 2.2e-12 と誤差 — §12 実測)
- [x] §8.2 BC 規則: `bc_name > family > bc_type`、合意は許容・矛盾のみ
      `BcAmbiguousMapping`、未使用は `BcUnusedConfigEntry`、範囲は継続インデックス空間
      (`ncell + n_boundary_faces` まで可)、数値名からの推論禁止
- [x] §10 検収 CLI 契約: 単一 `s1_mesh_cli` + JSON envelope + exit 0/1/2/3/4/5、
      `analyze` は `inputs` のみ読む、`measured` 必須フィールド表(§10.4)を拘束力ありで凍結
- [x] §15 既知の限界 13 件(ADF が検出しない破損種別・タイムスタンプ由来の非再現 等)

## 2. 受け入れマトリクスと駆動スクリプト

- [x] `programs/tests/s1/matrix.json`: R1〜R10 × 5±1 check、各 check に assert /
      evidence / commands[].evidence(CLI 契約フィールド)を凍結
- [x] `programs/tests/s1/acceptance.py`: `--collect-only` は実装なしで exit 0、
      フル実行は `{criteria_hash, status, checks, source_hashes}` を書き、
      閾値は `programs/tests/criteria/mesh_io.toml` からのみ読む(content_sha256 検証付き)
- [x] 空洞合格の防止機構(3 段): 宣言フィールド欠落で fail / evidence 無しは pending のみ /
      空のカバレッジ集合は fail。check 状態は pass/fail/pending のみ(`not_applicable` 廃止)
- [x] 実行証跡: collect-only exit 0、実装なしフル実行は全 46 check pending で exit 5、
      張替え用スタブ CLI に対する実行で driver 例外 0・契約ギャップ検出 25 件(PROGRESS.md)

## 3. 独立フィクスチャ

- [x] `fixtures/analytical.json`: 14 fixture の厳密有理期待値(`fractions` 導出、
      `tools/gen_analytical_fixture.py` で再現)
- [x] `fixtures/meshes/*.msh`: 10 件の S1 行形式メッシュ記述 → `s1_fixture_builder --mesh`
      で CGNS 化し、リーダー経路を独立に検証(設計時 10 件とも座標ビット一致)
- [x] `fixtures/negative.json`: 23 ケース(構造破損・非有限・範囲外・重複 cell・sliver・
      非対応要素型 等)と `known_limits`。C++ 側は期待値を読まない(§10.1)
- [x] 破損ファイル生成 `tools/make_negative.py`(バイトレベル)と
      `tools/build_fixture_cases.cpp`(`--mesh` / `--negative` / `--verify`)
- [x] BC 設定の正本と negative 派生: `tmr_bc_config.toml`(7 rule)/
      `tmr_bc_missing.toml`(3)/ `tmr_bc_ambiguous.toml`(8)/ `tmr_bc_unused.toml`(8)、
      4 件とも `tomllib` で parse 確認済み
- [x] ADF が検出しない破損 2 種(稀疏延長・特定オフセット patch)は open/read 成功を実測し
      §15.11〜13 と `negative.json:known_limits` に記録(検出できた破損だけ必須化)

## 4. OpenSpec・手順書

- [x] proposal.md / design.md(凍結判断 D1〜D10)
- [x] specs/mesh-io/spec.md(ADDED Requirements + Scenario)
- [x] programs/tests/s1/README.md: 作業者向け手順(ビルド・環境変数・exit code・
      空洞合格を防ぐ 3 段・外部作成メッシュの文法・/reference 読取り専用・生成 CGNS を Git に入れない)

## 5. 検証(PLAN 段階で実行したもの)

- [x] `python3 -m py_compile programs/tests/s1/acceptance.py`
- [x] `python3 programs/tests/s1/acceptance.py --collect-only --output …` → exit 0
- [x] `TMR_ROOT=/reference/tmr S1_BUILD_DIR=/tmp/opencode/nobuild python3 … --output …` → exit 5
- [x] `python3 programs/tests/s1/tools/…` ビルド確認: `g++ -std=c++17 -Wall -Wextra` で
      `build_fixture_cases.cpp` を `libcgns.a` にリンクし `--verify` で読み返し一致
- [ ] 実装後の正式ゲート: `cmake -S programs -B /tmp/s1-validation-build -G Ninja` /
      `cmake --build … -j4` / `ctest --test-dir … --output-on-failure --no-tests=error` /
      `python3 programs/tests/s1/acceptance.py --output /client/s1_acceptance.json`

## 6. IMPLEMENT(次変更。TASK.md の許可後に着手)

- [ ] R1: `backend info` / `counts` / `roundtrip`(extreme doubles + 外部作成全 10 件)
- [ ] R2: `geometry --jacobian full`(全 cell・全 face) + `analyze shear_hex`
- [ ] R3: `topology`(面 census・重複 cell/頂点反復/非多様体拒否) + `analyze` 内部 pair
- [ ] R4: `bc`(§8.2 の優先順と错误語彙、FamilyName_t 往復)
- [ ] R5: 宣言値と実配列長の一致、Structured zone の宣言次元、NMF は補強のみ
- [ ] R6: η_c 全数 + triangulation_rule `short_diagonal_fan` + warped_hex
- [ ] R7: η_f 独立導出(`pairs[].area_vector_a/b`) + sliver/極端スケール
- [ ] R8: SHA256 一致、各ファイル固有メタデータ、`match`/`decompose` の確立対応のみ
- [ ] R9: `negative.json` 23 ケースの構造化エラー + 極小正体積は品質情報
- [ ] R10: 全 fixture の厳密有理照合(`analytical_rel`)と公式・出所の記録
- [ ] `programs/CMakeLists.txt` に `s1_mesh` / `s1_mesh_cli` / `s1_fixture_builder` を追加
      (既存ターゲットとテスト登録のスタイルに合わせる)
