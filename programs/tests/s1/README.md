# S1 メッシュ IO 受け入れテスト

このディレクトリは **受け入れ条件の実行装置** である。S1 の実装
(`programs/src/s1_mesh` と `s1_mesh_cli`)が無い時点でも動作し、その場合は全 check が
`pending` になる(**緑にしない**)。設計の正本は `docs/s1_design.md`、
合否基準の正本は `programs/tests/criteria/mesh_io.toml`(承認済み本文ハッシュ
`f31877ef63ba2518d9b654710e3a6d49a465297b6ada8731587496e2955ad6bf`)。

## 配置

| パス | 内容 |
| --- | --- |
| `acceptance.py` | 受け入れ駆動スクリプト(標準ライブラリのみ。Python ≥ 3.11 の `tomllib` を使う) |
| `matrix.json` | 要求 R1〜R10 ⇄ サブコマンド ⇄ fixture ⇄ evidence の対応表(**凍結契約**) |
| `fixtures/tmr_expected.json` | TMR 8 ファイルの凍結記録(SHA256、ゾーン属性、BC、face census、各設計時 reference) |
| `fixtures/analytical.json` | 14 fixture の厳密有理期待値(`fractions` で導出) |
| `fixtures/meshes/*.msh` | 外部作成メッシュ 10 件(S1 行形式のメッシュ記述)。**リーダー経路を検証するため**の入力 |
| `fixtures/negative.json` | negative / edge 23 ケースと `known_limits`(ADF が検出しない破損) |
| `fixtures/tmr_bc_*.toml` | BC マッピングの正本 `tmr_bc_config.toml` と negative 派生 3 件 |
| `tools/build_fixture_cases.cpp` | `s1_fixture_builder`: `.msh`→CGNS 変換、negative CGNS の組み立て、`--verify` 読み返し |
| `tools/make_negative.py` | TMR のバイトコピーからの破損ファイル生成(内容が**変わる**ケースのみ) |
| `tools/export_msh.py` | `analytical.json` の inputs を S1 行形式(`nodes`/`vertex`/`cells`/`cell`)へ書き出す |
| `tools/gen_analytical_fixture.py` | `analytical.json` の期待値を厳密有理で再生成する |

## 外部作成メッシュの形式(`fixtures/meshes/*.msh`)

`s1_fixture_builder --mesh IN.msh --out OUT.cgns` が読む **S1 行形式**である(Gmsh 等の外部
ツールは使わない。依存を増やさないため)。`acceptance.py` は宣言値と実際の
`vertex`/`cell` 行の数を突き合わせ、不一致なら fixture の破損として失敗させる。

```
# コメント行(# 始まり)。先頭に note / zone / family を置く
zone unit_cube                 # ゾーン名(1 ファイル 1 ゾーン)
family unit_cube_family        # FamilyName_t として書き出される名前
nodes 8                        # 宣言。以降の vertex 行の実数と一致必須
vertex 1 0 0 0                 # id x y z(id は 1 始まり、座標は analytical.json と同じ10進表記)
cells HEXA_8 1                 # 要素型と宣言個数。以降の cell 行の実数と一致必須
cell 1 1 2 3 4 5 6 7 8         # id と 1 始まりの頂点インデックス(CGNS 接続順)
```

## 実行手順

```sh
# 1) 実装とテストをビルド(実装後は)
cmake -S programs -B /tmp/s1-validation-build -G Ninja
cmake --build /tmp/s1-validation-build -j4
ctest --test-dir /tmp/s1-validation-build --output-on-failure --no-tests=error

# 2) フィクスチャ生成ツールをビルド(CGNS の静的ライブラリにリンクする)
g++ -std=c++17 -Wall -Wextra -O2 \
    -DCG_BUILD_64BIT=1 \
    -I/work/build/CGNS-4.5.0/src -I/work/build/cgns-bld/src \
    programs/tests/s1/tools/build_fixture_cases.cpp \
    /work/build/cgns-bld/src/libcgns.a -lm -o /tmp/s1-fixture-builder

# 3) 受け入れ実行(報告書は Git 不入りの場所へ)
TMR_ROOT=/reference/tmr S1_BUILD_DIR=/tmp/s1-validation-build \
  python3 programs/tests/s1/acceptance.py --output /client/s1_acceptance.json

# 実装が無くても動く:要求の列挙のみ(exit 0)
python3 programs/tests/s1/acceptance.py --collect-only --output /tmp/collect.json
```

主な引数: `--only R3,R9`(一部のみ)、`--workdir DIR`(既定は一時ディレクトリ。
**`/reference` 配下に書かない**)、`--timeout SEC`、`--reference-dir` / `--build-dir`
(環境変数の代替)。報告書には実行された全コマンドの exit code・経過秒・
`cli_contract_gaps`(契約フィールド欠落)が記録される。

## 終了コード(`docs/s1_design.md` §10.1 / §12.5)

| exit | 意味 |
| --- | --- |
| 0 | 対象 R すべて pass |
| 1 | いずれかの R が fail(閾値超過、期待エラー未検出、入力欠損、ハッシュ不一致) |
| 2 | driver が要求を評価できない(criteria / matrix / fixture が読めない、未知の要件 ID、driver 例外) |
| 3 | (CLI 側)期待された構造化エラーが出力されなかった |
| 4 | 環境の前提が崩れている(`TMR_ROOT` が読めない、`--build-dir` が不正) |
| 5 | 全 check が `pending`(未実装)。**成功として扱わない** |

check 状態は `pass` / `fail` / `pending` の 3 つだけ。**skip も `not_applicable` も無い。**

## 空洞な合格を許さない 3 段の仕組み

1. **契約フィールド**: `matrix.json` の `requirements[].commands[].evidence` に列挙した
   フィールド(`bocos[].name` のような `[]` 経路も含む)が応答 `measured` に無ければ、
   その応答を使った check はすべて fail。欠落は `environment.cli_contract_gaps` に残る。
2. **evidence の無い pass は存在しない**: check は生成時に `pending`。driver が evidence を
   1 つでも記録して初めて `pass` になる。どのコード経路も実行されなければ `pending` のまま
   (exit 5)。
3. **空の比較集合は失敗**: 「8 ファイル全部」「全 negative ケース」を要求する check が
   空の一覧・0 件しか持たなければ fail。

さらに、`matrix.json` が宣言した evidence キーを driver が記録していなければ fail とする
(契約と実装の乖離をその場で落とす)。閾値は criteria ファイルからのみ読み、
**CLI 側には一切閾値を置かない**(判定は Python に集約)。

## negative ケースの扱い(重要)

`fixtures/negative.json` を駆動するのは **acceptance.py(Python)** であり、C++ 側は
期待値を一切読まない。C++ 側の `s1_fixture_builder --negative --out DIR --verify` は
ケースを組み立てて読み返し、**実際に何が観測されたか**だけを返す。
各ケースの `content_verified` はその観測値の凍結であり、`expect_error` / `expect_ok` の
判定は Python が行う。`known_limits` は「ADF が検出できない」と実測された破損で、
**ここを合格条件にしない**ことが設計上の正直さの担保である(§15.11〜13)。

## 触ってよいもの・といけないもの

- `/reference` は**読み取り専用**。生成物・一時ファイルをここに書かない
  (`--workdir` は常にリポジトリ内または `/tmp` 配下)。
- 実行時に生成される CGNS / 破損ファイルは Git に入れない。ADF はタイムスタンプを持つため
  **自作 CGNS のハッシュは凍結しない**(§15.8)。凍結するのは意味プロパティと、
  生ファイルのコピーに関する SHA256 のみ。
- `programs/tests/criteria/mesh_io.toml` の本文・閾値は変更しない(変更は人間の再承認が必要)。
- 閾値を合格させるために fixture の期待値をいじらない。期待値は
  `tools/gen_analytical_fixture.py` の厳密有理導出から再現できなければならない。
