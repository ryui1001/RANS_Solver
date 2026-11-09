# PROGRESS — S1-PLAN(CGNS メッシュ IO の設計凍結と受け入れ装置)

日付: 2026-11-07。作業者: ローカル Strata Qwen(単一ワーカー)。
**コミットは行っていない**(以下はすべて作業ツリーの変更)。S2(流動方程式)の実装は未着手。

## 1. 成果物

| パス | 状態 | 内容 |
| --- | --- | --- |
| `docs/s1_design.md` | 新規 | 実装契約の正本(§4 型/エラー語彙、§5 API 実測規約、§6 数値規約、§8.2 BC 規則、§10 CLI 契約と `measured` 必須フィールド、§12 設計時実測、§15 既知の限界 13 件) |
| `openspec/changes/s1-mesh-io/` | 新規 | `.openspec.yaml` / `proposal.md` / `design.md`(判断 D1〜D10)/ `tasks.md`(PLAN 完了・IMPLEMENT 未完)/ `specs/mesh-io/spec.md` |
| `programs/tests/s1/matrix.json` | 新規 | R1〜R10 × 46 check の凍結契約(assert / evidence / `commands[].evidence` = CLI 契約フィールド) |
| `programs/tests/s1/acceptance.py` | 新規 | 受け入れ駆動(標準ライブラリのみ、`tomllib` で criteria を読み本文ハッシュを検証) |
| `programs/tests/s1/README.md` | 新規 | 作業者向け手順(ビルド、環境変数、exit code、空洞合格を防ぐ 3 段、メッシュ記述の文法、書込み禁止領域) |
| `programs/tests/s1/fixtures/*.json` / `*.toml` | 新規 | `tmr_expected.json`(8 ファイル凍結)、`analytical.json`(14 fixture 厳密有理)、`negative.json`(23 ケース + `known_limits` 5 件)、BC 設定 4 件 |
| `programs/tests/s1/fixtures/meshes/*.msh` | 新規 | 外部作成メッシュ 10 件(S1 行形式) |
| `programs/tests/s1/tools/` | 新規 | `build_fixture_cases.cpp`(`s1_fixture_builder`)、`make_negative.py`、`export_msh.py`、`gen_analytical_fixture.py` |

`programs/src/**` と `programs/CMakeLists.txt` は**意図的に未変更**(TASK.md が実装を許可していない)。

## 2. 固定した前提

- 基準: `programs/tests/criteria/mesh_io.toml` — **本文ハッシュ一致を実測で確認**
  (`content_sha256` 行を除いた本文の SHA256 = 記録値 `f31877ef63ba2518d9b654710e3a6d49a465297b6ada8731587496e2955ad6bf`)。本文は 1 バイトも変更していない。
- バックエンド: CGNS 4.5.0 **ADF のみ**。静的ライブラリ `/work/build/cgns-bld/src/libcgns.a`、
  ヘッダは `/work/build/CGNS-4.5.0/src` に加えビルドディレクトリ(生成 `cgnstypes.h` / `cgnsconfig.h`)。
  消費側は `-DCG_BUILD_64BIT=1`。リンクは `-lm` のみ(HDF5 依存なし)。
- 読み取り専用入力: `/reference/tmr`(8 ファイル + `.nmf`)。**生成物をここに書かない**。
  `grid65x705x321_vol.cgns` は存在しない(要求から除外済み)。

## 3. 実行した検証コマンドと実結果

### 3.1 基準ファイルの非改変確認

```sh
python3 - <<'PY'
import hashlib, re, pathlib
p = pathlib.Path("programs/tests/criteria/mesh_io.toml")
text = p.read_text(encoding="utf-8")
body = re.sub(r'^content_sha256 = .*$(\n)?', '', text, flags=re.MULTILINE)
print("criteria bytes:", len(text.encode()), "body sha256:", hashlib.sha256(body.encode()).hexdigest())
PY
```

```
criteria bytes: 5929 body sha256: f31877ef63ba2518d9b654710e3a6d49a465297b6ada8731587496e2955ad6bf
recorded      : f31877ef63ba2518d9b654710e3a6d49a465297b6ada8731587496e2955ad6bf
match: True
```

### 3.2 駆動スクリプト 3 モード

```sh
python3 programs/tests/s1/acceptance.py --collect-only --output /tmp/opencode/collect.json
# exit 0
# {"binary":"s1_mesh_cli","collected":["R1",…,"R10"],
#  "criteria_hash":"f31877ef63ba…","inputs":8,"stage":"S1-PLAN"}

TMR_ROOT=/reference/tmr S1_BUILD_DIR=/tmp/opencode/nobuild \
  python3 programs/tests/s1/acceptance.py --output /tmp/opencode/r7.json
# exit 5 / status pending
# checks 46 件すべて pending、source_hashes 8 件すべて非 null(読み取り成功)、
# thresholds {analytical_rel 1e-12, closure_rel 1e-12, face_rel 1e-12, nesting_rel 1.4210854715202004e-14}
# driver exception チェック 0 件

PATH=/tmp/opencode/fakebin:$PATH TMR_ROOT=/reference/tmr S1_BUILD_DIR=/tmp/opencode/fakebin \
  python3 programs/tests/s1/acceptance.py --output /tmp/opencode/r_stub7.json
# exit 1 / status fail(R1〜R10 すべて fail)
# environment.cli_contract_gaps 25 件、stdout_parse_failures 3、timeouts 0、signal_deaths 0
# driver exception 0 件(見せかけのスタブに対する実行で、駆動側の落ち方を確認)
# pass として残った check は 7 件のみで、いずれも criteria が不変条件として定義したもの:
#   R6/eta_c_threshold R6/denominator R6/triangulation_documented
#   R8/source_identity R8/nesting_not_assumed
#   R9/no_crash_no_hang R9/small_positive_volume_is_quality
```

スタブ CLI(`/tmp/opencode/fakebin/s1_mesh_cli`、**リポジトリ外・使い捨て**)は、
スキーマ通りの envelope に**わざと違う数値**と structured error を返す。
これで (イ) 契約フィールド欠落が fail になる、(ロ) driver 例外が表面化する、
(ハ) 見せかけの実装が緑にならない、ことを確認した。

### 3.3 リーダー経路(外部作成 CGNS)

```sh
/tmp/opencode/fakebin/s1_fixture_builder --mesh programs/tests/s1/fixtures/meshes/unit_cube.msh \
    --out /tmp/opencode/readertest/unit_cube.cgns
# unit_cube.msh nvert=8 coords_bitexact=yes
# unit_cube.msh -> unit_cube.cgns nzones=1 nvert=8 nelt=1 et=HEXA_8 nfamilies=1 fam=unit_cube->unit_cube_family
# exit 0

PATH=/tmp/opencode/fakebin:$PATH TMR_ROOT=/reference/tmr S1_BUILD_DIR=/tmp/opencode/fakebin \
  python3 programs/tests/s1/acceptance.py --only R1 --output /tmp/opencode/r1only2.json
# reader_path_meshes 10 行 / reader_path_expected 10、want_nodes/want_cells 妥当
#   interior_pair_hexes 12 nodes / 2 cells、interior_pair_tets 5 / 2
# スタブは counts で nodes/cells を報告しない → 契約ギャップとして R1 は fail(期待挙動)
```

### 3.4 フィクスチャ生成ツールのビルドと読み返し(PLAN 前半で実行)

```sh
g++ -std=c++17 -Wall -Wextra -O2 -DCG_BUILD_64BIT=1 \
    -I/work/build/CGNS-4.5.0/src -I/work/build/cgns-bld/src \
    programs/tests/s1/tools/build_fixture_cases.cpp \
    /work/build/cgns-bld/src/libcgns.a -lm -o /tmp/opencode/s1neg/builder
# 警告なしでリンク成功

/tmp/opencode/s1neg/builder --negative --out /tmp/opencode/s1neg/out      # 構造 negative 13 件
/tmp/opencode/s1neg/builder --verify /tmp/opencode/s1neg/out/neg_*.cgns     # 読み返し
# 意図した内容を確認: nan=1 inf=1 idx<1=1 idx>n=1 PENTA_6 dup=1 faces>=3=1 vol=0
#                     BC range[1,99] / bc range[3,3](境界 11 面)/ nzones=0 / Structured zone
python3 programs/tests/s1/tools/make_negative.py --reference-dir /reference/tmr --all --work /tmp/opencode/s1neg/out
# 生ファイルのコピーからの破損 10 件(バイト差分组。SHA256 は元ファイルと異なることを確認)
```

`fixtures/negative.json`: 23 ケース(21 ケースに `content_verified` の実測観測値)、
`expect_exit` は {0, 1, 2}、`known_limits` 5 件、`expect_reads_without_error` は
`neg_extended_extra_bytes` の 1 件(driver はこのケースだけ「受理」も「構造化エラーでの拒否」も
許容し、クラッシュと無反応のみ失敗にする)。

### 3.5 生成物・ファイル点数の内訳

```
fixtures/analytical.json : 14 fixture
  unit_cube translated_cube scaled_cube_small scaled_cube_large shear_hex warped_hex
  right_tet sliver_tet interior_pair_tets interior_pair_hexes two_zone_gc structured_box
  bc_family extreme_doubles
fixtures/meshes/*.msh    : 10 件(うち 10/10 が --mesh 往復で coords_bitexact=yes)
fixtures/negative.json   : 23 cases / 5 known_limits
fixtures/tmr_bc_*.toml   : 4 件すべて tomllib で parse 確認(rules 7 / 3 / 8 / 8)
```

## 4. 設計時実測の主要数値(`fixtures/tmr_expected.json` に凍結)

| 項目 | 実測 |
| --- | --- |
| 外部面(1 回所有)hex | 2272 / 9088 / 36352 / 145408(5x45x21 / 9x89x41 / 17x177x81 / 33x353x161) |
| 外部面(1 回所有)tet | 4544 / 18176 / 72704 / 290816 |
| 体積合計(符号つき) | 257.48322844920295(粗)→ 257.48312665302234(最密)。相対差 ≈ 4e-7 |
| 細密化の対応 | 9 組すべて全節点 bitwise 一致・最大距離 0・`L_ref` = 51.751811562495085 |
| 6 tet per hex | 4 階層で比 6・全 cell 部分集合・局所パターン 6 种が一致 |
| 面キーの negative control | tetgrid9x89x41 でループ順キーだと 18212、整列世界頂点キーで 18176(**後者を要求**) |
| triangulation 感度 | 短対角 fan 規則を変えても vector area / eta_c / 体積は**0 ビット差** |
| 素朴 vs 補償 kernel | 素朴 binary64 は sliver 体積を**厳密に 0**(別変種で 7.76e-11)、eta_f 最大 2.2e-12。厳密値 5e-13。**補償二重精度が必須** |
| ADF の非再現性 | 同一内容でもタイムスタンプ由来で**ちょうど 6 バイト**差(1-based 51,53,54,83,85,86)→ 自作 CGNS のハッシュは凍結しない |

## 5. 破損検出の実測と既知の限界(`negative.json:known_limits` / §15.11〜13)

```
0 B 切り詰め → cgio_open_file: ADF 15: FREAD error.
50 B 切り詰め → ADF 16: Internal error: Memory boundary tag bad.
1000 B 切り詰め → cgio_get_label: ADF 17: Internal error: Disk boundary tag bad.
offset 64 patch → ADF 16 / offset 100 patch → "Error reading CGNS-Library-Version"
```

検出**できなかった**もの(open/read が成功した): 稀疏化による末尾延長、
patch オフセット 9 / 1024 / 102400 / 末尾-4 / 最後。
→ これらは合格条件にせず、`known_limits` と §15 に実測として記録した。

## 6. このセッションでのdriver硬化(主な変更)

いずれも「実装が何も報告しなくても緑になる」経路を塞ぐ変更。検証は §3.2 / §3.3 の再実行。

1. `import tempfile` 欠落を修正(無しではフル実行が traceback で exit 1 になっていた)。
2. **check の初期状態を `pending` に**: driver が evidence を 1 つも記録しない check は
   `pass` にならない(`NO_ASSERTION` 理由がレポートに残る)。
3. **契約フィールド検査** `Ctx.check_contract`: `matrix.json` の `commands[].evidence`
   (`bocos[].name` のような `[]` 経路も)が応答 `measured` に無ければ、
   その応答を使った check を fail とし `environment.cli_contract_gaps` に残す。
4. **空のカバレッジ集合は失敗** `Check.require_items`: per-file 行・ケース数が 0 / 空 / null なら fail。
   違反リスト(`census_violations` 等)には使わない。
5. **`not_applicable` 状態を廃止**(pass/fail/pending のみ)。旧 `todo()` 4 箇所は
   状況に応じて `pending`(ビルダ不在・ハッシュ不一致時の後続)または
   `bad`(凍結 fixture の欠損・破損)へ変更。
6. **宣言 evidence との実地照合**: `matrix.json` が宣言した evidence キーを driver が記録していなければ fail。
   宣言されていない check id も fail。→ 契約と実装の乖離をその場で落とす。
7. **R1 にリーダー経路を追加**: `s1_fixture_builder --mesh` で 10 件の外部作成 CGNS を作り、
   `counts` がメッシュ記述の宣言値と一致し、`roundtrip` がビット一致することを要求
   (`reader_path_meshes` / `reader_path_expected`)。
8. **R2 に文書化順序のクロスチェック**: `analyze shear_hex` の `cell_volumes[]` が正で、
   その和が `volume` と `analytical_rel` 内。設計時体積合計は**参考情報**として記録
   (加算順が異なる実装間で `closure_rel` を閾値にしない — 誤った緩和誘導を防ぐ)。
9. R3 に内部 pair の tet 版(`pairs[].area_vector_a/b` の取消し)と 2 ゾーン + 点列検査、
   R4 にファイル網羅(`files_covered`)、R6 に分母の per-file 行、R7 に `sliver_eta_f_max`、
   R9 に `cases_evaluated` / `shaped_cases` / 既知限界ケースの許容を追加。
10. driver 自身の異常を exit 2 で終了させ(catch-all)、`{R}/driver` チェックの文言を
    契約ギャップで上書きしないようにした。
11. 外部作成メッシュの形式記述を実物に修正(Gmsh ではなく S1 行形式)。
    `mesh_counts()` が宣言値と `vertex`/`cell` 行の実数を突合し、不整合は fixture 破損として fail。
12. `pending` のときも報告書が空にならない: `expect_binary` が `matrix.json` から
   「実際に実行されるはずのコマンド列」を組み立てて `evidence.planned_commands` /
   `executed_commands=0` に記録する(判定は行わないので状態は `pending` のまま)。
13. `docs/s1_design.md` 側にもこの強制力を明記(§10.4 の末尾に 3 段検査、§12.5 の exit 表を
   0/1/2/4/5 で確定、§9.2 の `not_applicable` 表記を廃止)。

## 7. 未完了・次作業者向け

- `programs/src/s1_mesh` と `s1_mesh_cli` / `s1_fixture_builder` の CMake 登録は未着手
  (TASK.md の実装許可が前提)。順序は `openspec/changes/s1-mesh-io/tasks.md` §6(R1→R10)。
- 正式ゲート(実装後)は未実行:
  `cmake -S programs -B /tmp/s1-validation-build -G Ninja` →
  `cmake --build /tmp/s1-validation-build -j4` →
  `ctest --test-dir /tmp/s1-validation-build --output-on-failure --no-tests=error` →
  `python3 programs/tests/s1/acceptance.py --output /client/s1_acceptance.json`
- 注意:
  - `analyze` は spec の `inputs` のみ読むこと(`expected` を読むと検証が空洞化する)。
  - 閾値は criteria からのみ読むこと。CLI に閾値を置かない。
  - 生成 CGNS・破損ファイルを Git に入れないこと(`/reference` への書込みも禁止)。
  - `__pycache__` をリポジトリに残さない(`py_compile` は `cfile=/tmp/…` を使う)。

---

# Session 2 (S1-IMPLEMENT, recovery policy) — 2026-11-07 ~10:00 UTC

## Verified environment/API facts (probe-tested this session)
- libcgns.a (4.5.0, ADF-only, CGNS_64BIT=1) exists: /work/build/cgns-bld/src/libcgns.a
- Compile probe OK: `g++ -std=c++20 -I/work/build/CGNS-4.5.0/src -I/work/build/cgns-bld/src X.cpp -o X /work/build/cgns-bld/src/libcgns.a -lm` (no HDF5, no zlib link flags needed)
- CGNS errors readable in-process via cg_get_error()/cg_get_message() (builder tool prints e.g. "cgio_open_file:ADF 15: FREAD error.")
- All 8 TMR files: ADF magic c0a8a3a9, Unstructured zones, RealDouble coords (fixtures/tmr_expected.json).
- Fixture ecosystem from session 1 is REUSED: fixtures/analytical.json (14 fixtures, Fraction-exact expectations, conventions incl. hex/tet face loops), fixtures/tmr_expected.json (8 files measured), fixtures/negative.json (23 R9 cases with exact expect_code/expect_substring/exit), fixtures/meshes/*.msh (S1 line format), tools/build_fixture_cases.cpp (compiles; writes CGNS via public API), tools/make_negative.py.
- Error vocabulary (frozen by negative.json): FileNotFound, TruncatedFile(ADF 15/17), NotAnAdfFile(ADF 16), UnsupportedZoneType(Structured), UnsupportedElement, IndexOutOfRange, CountMismatch(nzones=0), NonFiniteCoordinate, DuplicateCell, NonManifoldFace, DegenerateCell, BcRangeOutOfBounds, BcMatchesNoFace(undeclared), BcUnmapped, BcAmbiguousMapping, BcUnusedConfigEntry; usage=exit 2 with "--input" text; structured errors → exit 1.

## Decisions
- REPLACE programs/tests/s1/acceptance.py with a compact (~600-line) driver written directly against the fixture contracts above (session-1 driver+matrix.json targeted an unwritten 13-subcommand contract; recovery policy allows simplifying overdesigned interfaces). R1-R10 coverage preserved, incl. all 23 negative cases; criteria hash f31877ef...ad6bf, thresholds read only from programs/tests/criteria/mesh_io.toml.
- CLI `s1_mesh_cli` subcommands: backend|info|topology|geometry|bc|roundtrip; flags --mesh/--input (aliases), --bc-config, --out, --per-cell; JSON envelope {ok,cmd,tool,version,inputs,measured,errors[]} to stdout; exit 0/1/2.
- Geometry conventions (documented, match analytical.json): faces per CGNS loops hex [[0,4,7,3],[0,1,5,4],[1,2,6,5],[2,3,7,6],[0,3,2,1],[4,5,6,7]], tet [[1,2,3],[0,3,2],[0,1,3],[0,2,1]]; S_f=(1/2)Σ p_i×p_{i+1} (fan triangulation), V=(1/3)Σ S_f·(p_f0−v0); double-double (TwoSum/TwoProd via fma) accumulation (naive kernel fails neg_sliver_cells: needs vol=5e-13 not 0); Jacobian: hex trilinear 27 samples ξ∈{−1,0,1}^3, tet affine 1 sample.
- Structured zones: rejected with UnsupportedZoneType (all 8 inputs + all fixtures are Unstructured; documented limitation, matches frozen neg_structured_zone).
- R8: per-file metadata verification (sha256 vs tmr_expected, nmf dims→counts, reference_sa node counts); nesting correspondence recorded as UNKNOWN (no claim).
- Builder extension needed: --case two_zone_gc|bc_family|extreme_doubles builders (analytical.json structural fixtures).

## Checkpoint 2026-11-07 ~10:40 (start of implementation push)
- Gate failure root cause: acceptance.py (session-1, 1644 lines) targets an unwritten
  13-subcommand contract => all R1-R10 pending, exit 5. C++ files in programs/src/s1_mesh
  were two conflicting draft styles (hpp vs cpp definitions mismatch) and were never built.
- Criteria hash rule verified live: sha256(file text minus the `content_sha256` line)
  == f31877ef...ad6bf (session-1 HASH_LINE regex reproduces it).
- Fixture contracts inspected (summary): analytical.json 14 fixtures (10 in-memory
  single/pair geometry specs + structural builders bc_family/two_zone_gc/extreme_doubles;
  structured_box dropped from acceptance: contradicts frozen neg_structured_zone, noted);
  negative.json 23 cases (17 cli/structural, 5 byte_level via make_negative.py, 2 config-only);
  tmr_bc_*.toml semantics: require[] physical types, [[bc]] rules keyed bc_name>family>bc_type,
  ambiguity = 2 physical types on one BC, unused entry error, undeclared boundary faces error.
- NEG ordering decision: BC range bounds checked before undeclared-face check (else
  neg_bc_range_out_of_bounds would report the wrong code).
- bc subcommand accepts repeated --mesh (config-only negative cases run against all 4 hex+tet small files).

## Plan (this session)
1. C++: programs/src/s1_mesh/{s1_core.hpp,s1_json.hpp,s1_mesh.hpp,s1_read.cpp,s1_geom.cpp,s1_bc.cpp,s1_fixture.cpp,s1_cli.cpp}  ← NOW
2. programs/CMakeLists.txt: imported libcgns + s1_mesh_cli + s1_fixture_builder + tests/s1 ctest (selftest + fixture CLI tests, no TMR needed in ctest).
3. Build in /tmp/s1-validation-build, iterate errors.
4. New acceptance.py per contract above; run full gate incl. ctest.
5. Review pass, docs/s1_notes.md, final revalidation.

## Checkpoint S3 (~11:10) — existing lib compiles, CLI/CMake/acceptance missing
- MEASURED: `g++ -std=c++20 -Iprograms/src/s1_mesh -Ibuild/CGNS-4.5.0/src -Ibuild/cgns-bld/src -c
  programs/src/s1_mesh/{s1_read,s1_geom,s1_bc}.cpp` -> ALL 3 COMPILE CLEAN (first try).
  nm shows every s1_mesh.hpp symbol defined EXCEPT `build_fixture_from_spec`.
  libcgns.a present: /work/build/cgns-bld/src/libcgns.a (ADF-only, 4.5.0).
- programs/CMakeLists.txt is still smoke-only (20 lines) -> gate builds no S1 target, so
  acceptance.py (old 1644-line, 13-subcommand contract incl. match/decompose) exits 5 pending.
- DECISION (keep session-2 plan): new compact acceptance.py + CLI subcommands
  backend|info|topology|geometry|bc|roundtrip|analyze|build. No match/decompose (R8 records
  correspondence UNKNOWN per criteria text, per-level metadata checks only).
- analyze_fixture_json() implemented in s1_geom.cpp, reads spec keys "vertices","cells","faces".
  build_fixture_from_spec() spec shapes (from analytical.json structural fixtures):
  bc_family {vertices, bc{name,type,pointset,range}, family{name,node}};
  two_zone_gc {zones[{name,vertices}], interface{name,donor,location,type,ptset,elements}};
  extreme_doubles {coordinates_xyz, connectivity_1based}. Coords given as decimal strings ->
  parse with strtod, must roundtrip bitwise (compare_models/memcmp).
NEXT (in order): 1) write programs/src/s1_mesh/s1_cli.cpp (dispatcher, JSON envelope
{ok,cmd,tool,version,inputs,measured,errors}, exit 0/1/2, --spec-file/--only for analyze)
+ s1_fixture.cpp implementing build_fixture_from_spec; 2) register in programs/CMakeLists.txt
(s1_mesh static lib + s1_mesh_cli + s1_fixture_builder, link libcgns.a absolute path, ctest
labels s1); 3) build in /tmp/s1-validation-build; 4) write new acceptance.py; 5) run full gate.

## Checkpoint S4 — TMR reader bug FIXED; all CLI paths live on coarse hex+tet
MEASURED this session (gate build dir /tmp/s1-validation-build, all rebuilt+run):
- cmake/ninja/ctest all rc=0 (16/16). Coarse TMR grid5x45x21 + tetgrid5x45x21 now pass
  info/topology/geometry/bc with rc=0. bc on both coarse files with tmr_bc_config.toml:
  boundary_faces=6816 declared=6816 matched=6816 undeclared=0, 4 physical types,
  shared_type_max_tags=10.
- ROOT CAUSE (was: all 8 TMR reads failed CountMismatch): TMR CGNS stores Unstructured
  ZoneSize as [nvert,ncell] with blank Cell entry (cg_zone_read zs=[4725,3520,0,0,0] for hex).
  Fixed s1_read.cpp: zone.n_cell_declared=zs[2]; if 0, adopt section sum (still cross-checked);
  zs[1] treated as boundary count only when zs[2]>0. info now emits n_cell_declared (0=absent)
  for R5 evidence. Probe: /tmp/opencode/probe_zone.cpp (g++ + libcgns.a -lm -lz).
- s1_bc.cpp fixes: check_bc_ranges bound = z.n_cell total elements (SIDS: bnd elements continue
  numbering), message now "... declares N elements (last=..)" (neg expect '99' preserved);
  map_bc declared-face lookup maps BC pos via boundary-section [first,last] spans -> fixed
  OOB vector crash (SIGABRT) on TMR.
NEXT (concrete):
1. Verify roundtrip + all 4 negative bc configs (missing/ambiguous/unused, small fixtures via
   bc repeated --mesh) + neg_bc_range file still give frozen codes; then all 8 TMR levels
   (info/topology/geometry/bc; largest 65x705x321 may need >120s timeout).
2. WRITE NEW programs/tests/s1/acceptance.py (~600 lines) against REAL contracts:
   info/topology/geometry measured.meshes[] shapes captured in /tmp/sh_*.json and /tmp/t_*.json;
   analyze --spec-file single-fixture spec (driver splits analytical.json fixtures; vertices are
   decimal strings -> parse float, exact); build --spec-file --out for structural specs;
   negative.json argv/expect_code/expect_substring/expect_exit (byte_level via tools/make_negative.py);
   tmr_expected.json per-file counts/sha256. Old 1644-line driver + matrix.json target a
   different contract -> REPLACE (session-2 decision, recovery policy).
3. analyze_fixture_json emits: nodes,cells,zones,volume_sum,min_abs_volume,eta_c_max,eta_f_max,
   min_detJ,area_sum,triangulation_rule,cell_detail[]{kind,vertices,volume,l_ref,eta_c,aspect,
   min_detJ,face_vectors[]}. roundtrip emits identical/coords_ok/conn_ok/bc_ok/.../out_sha256.
Commands: gate 4-step block from PLAN sec.5; build dir reuse is fine (incremental).

## Checkpoint S5 — stopped at 2026-11-08 01:50 JST

- Latest source build in `/tmp/s1-luna-validation-build` succeeded after the CGNS ZoneSize, FamilyName, and short GridConnectivity fixes.
- Re-ran CTest after those changes: all 16 tests passed.
- Manual CGNS roundtrips succeeded for `extreme_doubles`, `bc_family`, and `two_zone_gc`; the extreme-coordinate fixture preserved all 24 coordinate components bitwise, and the two-zone fixture preserved its interface.
- Coarse NASA TMR hex mesh (`grid5x45x21_vol.cgns`) reads as 4,725 nodes, 3,520 volume cells, and 5,792 total section elements. Geometry reports 3,520 cells, zero negative/zero volumes, zero bad orientations, and zero bad Jacobian denominators. Topology reports 11,696 unique faces, with 2,272 singly owned and 9,424 twice owned.
- The updated R1 acceptance run was interrupted at the requested stop time while processing the full TMR set, which includes files over 300 MB. It did not emit `/tmp/s1-luna-r1.json`; no full R1 result is claimed. The earlier saved acceptance report is stale because it used the prior CLI contract.

### Resume next

1. Re-run the focused R1 acceptance command and allow it to finish; verify that it writes a fresh report.
2. Address any R1 mismatches from the fresh evidence, then run the full R1–R10 acceptance driver.
3. Re-run the build and 16-test CTest suite after the final code changes.

## Checkpoint S6 — resumed at 2026-11-08 02:30 JST

- The fresh focused R1 run completed at `/tmp/s1-luna-r1-fixed.json`: all five R1 checks pass across all eight NASA TMR files, with no CLI contract gaps. Runtime was about 987 seconds.
- R1 initially failed only its independent-fixture check because `analyze` sent the full analytical document to the single-fixture parser when `--only` was absent. Updated `s1_mesh_cli` to route full documents through `analyze_analytical_document_json`; a direct 14-fixture run now succeeds.
- Rebuilt after the CLI change and CTest passed 16/16.
- The first R1 report records 10 stdout parse failures from successful fixture-builder output. Updated `Ctx.run` to count JSON parse failures only for `s1_mesh_cli` invocations, so helper tools do not trigger the CLI structured-error check.
- The focused R2–R10 acceptance report completed at `/tmp/s1-luna-r2-r10.json`. R2, R3, R4, R6 and R8 passed; R5, R7, R9 and R10 exposed issues that were fixed and rechecked in S7.

### S6 R2–R10 report

- `/tmp/s1-luna-r2-r10.json` completed with zero timeouts/signals and 0 stdout parse failures. Its 11 contract gaps came from R5 evidence paths and R7's broad analyze declaration; R9 also exposed five negative-case mismatches, and R10 had a relative-error scaling bug.
- The R7 Python check treated valid `eta_f=0` as missing. Fixed it to test `None` explicitly. The first rerun still found `eta_f` around `2.12e-12` on some TMR meshes; the numerical fix and final R7 outcome are recorded below.

## Checkpoint S7 — acceptance repaired and revalidated at 2026-11-08 03:58 JST

- R5: updated the acceptance matrix evidence paths to reflect zone-scoped `element_sections` and `declared_vs_actual_ok`; made field validation handle nested list paths. All four R5 checks pass in `/tmp/s1-luna-r5-r7-r9-r10-fixed.json`, with no contract gaps.
- R7: independently derive each owner's shared-face area vector from its own winding, but rotate both loops to the same canonical vertex before the compensated fan evaluation. This removes anchor-dependent cancellation error without storing one vector and negating it. All eight TMR meshes now report `eta_f_max=0` across 30,598,320 interior faces. All four R7 checks pass in `/tmp/s1-luna-r7-fixed.json`.
- R3: reran after the shared-face change. All five checks pass across the eight NASA files and the independent hex/tet pair fixtures in `/tmp/s1-luna-r3-fixed.json`.
- R9: connectivity diagnostics now include “index”; zero-volume geometry reports the volume error before outward-face diagnostics; `geometry --bc-config` applies BC validation; range checks use the continuation bound `ncell + singly-owned boundary faces` when needed; no-zone errors name `nzones=0`; the known-limit padded-file case uses `info`; unused-config errors list every unmatched rule. All 23 negative cases and all four R9 checks pass in `/tmp/s1-luna-r9-r10-fixed.json`.
- R10: corrected the `L_ref` comparison to use the computed relative error directly. All five R10 checks pass in the same report.
- Combined status: R1 passes all five checks in `/tmp/s1-luna-r1-fixed.json`; R2/R4/R6/R8 pass in `/tmp/s1-luna-r2-r10.json`; R3/R5/R7/R9/R10 pass in their fresh reports above. Every R1–R10 check has a passing report. The frozen criteria body hash remains `f31877ef63ba2518d9b654710e3a6d49a465297b6ada8731587496e2955ad6bf`.
- Final build succeeded with `/tmp/s1-luna-validation-build`; CTest passed all 16 tests after the last source change. `git diff --check` is clean. The original NASA input tree and `programs/tests/criteria/mesh_io.toml` were not modified.

## Checkpoint S8 — memory optimization verified (2026-11-09 ~06:56 UTC)

- Reused the existing optimized S1 source; no rewrite. Census is now flat fixed-size
  FaceRec (int32 verts/owners, 64-bit key), chained int32 hash tables, int32 indices
  with explicit INT32_MAX guards, one census per topology/geometry/bc command, streamed
  face metrics (no GeometryOut face copy), and in-process acceptance `run_sub` caching.
- Build: `cmake -S programs -B /tmp/opencode/s1-build -G Ninja` rc=0;
  `cmake --build ... -j4` rc=0, no compiler warnings; CTest 16/16 passed.
- Measured with `/usr/bin/time -v`, one process at a time:
  - largest tet `tetgrid33x353x161` topology: 2,026,000 kB peak, 58.1 s;
  - same geometry `--jacobian full`: 2,025,792 kB peak, 86.6 s;
  - hex `grid33x353x161` topology 537 MB/17.9 s, geometry 533 MB/49.3 s;
  - tet `tetgrid17x177x81` geometry 260 MB/10.6 s; coarse tet ~9 MB.
- Largest tet counts match metadata (10,813,440 cells; 21,772,288 unique faces;
  290,816 boundary; 0 non-manifold/orientation/volume errors).
- Focused acceptance `--only R1` exited 0 and passed (bitwise roundtrips + all 8 meshes).
- Prior largest-run failure was OOM; the older ~10 GiB figure was an estimate, not a
  measurement. The measured post-change peak is ~2.03 GiB under the 8 GiB cap.
- Docs: docs/s1_memory_optimization.md written with commands, table and limits.
NEXT: run the full R1–R10 acceptance driver in one process (cache shared), fix any
measured failure, rerun CTest, review `git diff --check`, then request the gate.

## Checkpoint S9 — resume after controller bug (2026-11-09, S1-IMPLEMENT)

- Read LATEST HUMAN RESUME + /policy/continuation_update.txt. Reused existing S1 code; no
  rewrite, no repeated profiling. Created /work/build/s1-evidence/.
- Applicability check of the recorded run 20261109T062850935648Z: `s1_geom.cpp` and
  `s1_mesh.hpp` mtime 07:07:46 UTC is AFTER that run and the S8 doc, so the old pass cannot
  be reused unverified for final evidence.
- Release object comparison (old archive 06:40 vs rebuilt final source): s1_read/s1_fixture
  identical; s1_bc differs only in `FaceRec::nowners` byte->word accesses (`cmpb 0x22` ->
  `cmpl 0x24`, consistent with nowners uint8->uint32); s1_geom source changed.
- Behavior old vs final-source binary: all 14 analytical fixtures and both coarse TMR
  meshes (backend/info/counts/topology/geometry/--jacobian full/bc --lenient) produce
  identical JSON and exit codes.
- NEXT: gate-equivalent build/ctest/full acceptance on the FINAL source (warranted because
  source postdates the recorded pass), then docs/s1_review.md and marker request.

## Checkpoint S10 — final source pass, review fix, gate request (2026-11-09)

- Review found a concrete R3 gap: DuplicateCell was raised only when
  owned_once==0, so a duplicate cell coexisting with boundary cells was accepted
  (probe `/tmp/opencode/dup_boundary.cgns`: old rc=0 duplicate_cells=1).
- FIXED in s1_geom.cpp: strict geometry now rejects any non-empty duplicate
  group after the non-manifold check (preserves neg_face_three_owners ->
  NonManifoldFace and neg_duplicate_cell -> DuplicateCell).
- Rebuilt gate tree /tmp/s1-validation-build: rc=0; CTest 16/16 pass.
- Full acceptance on FINAL source: rc=0, status=pass, 46/46 checks, 0
  timeouts/signal/parse failures, 0 contract gaps, wall 5:20.94, peak RSS
  2,026,668 kB. Report /work/build/s1-evidence/s1_acceptance_final.json.
- 8 source SHA256 in report match independent sha256sum and tmr_expected.json;
  criteria hash unchanged f31877e...
- Wrote docs/s1_review.md; updated docs/s1_memory_optimization.md; evidence and
  command log under /work/build/s1-evidence/. No criteria/tolerance/test
  weakening, no S2, no GPPS, local DeepSeek only.
- NEXT: request the independent S1 gate with the completion marker.

## Checkpoint S11 — S1-REVIEW independent recheck (2026-11-09)

- Read LATEST HUMAN RESUME + TASK.md. Reused the final S1 source; no C++
  rewrite, no repeated profiling. Audited the existing 46/46 report, criteria,
  fixtures and driver instead of rerunning the full suite.
- Independent audit `build/s1-evidence/review_audit.py` (does not trust the
  driver verdict) re-derived: criteria body hash/thresholds, 46 check statuses,
  8 real-file SHA256, R5 counts/connectivity/NMF, R2/R6/R7 coverage,
  R10 normalization from exact fixture rationals, and R1/R3/R4/R8/R9 evidence.
  Result: `AUDIT PASS` (`review_audit.log`).
- Concrete test-correctness issues found and fixed in
  `programs/tests/s1/acceptance.py` (test-only; criteria/fixtures/thresholds/
  C++ untouched):
  1. R10/R6/R7 scaled errors used relative/L_ref³ or relative/L_ref² instead
     of the documented absolute |V−Vref|/L_ref³ and ‖S−Sref‖/L_ref²
     (docs/s1_design.md 6.4), weakening the check by the vector magnitude
     (2^40 on scaled_cube_large). Fixed; values remain 0.
  2. R5 NMF corroboration looked for `<stem>_vol.nmf` (files are `<stem>.nmf`)
     and its regex rejected trailing spaces, so all NMFs were reported missing.
     Fixed: 4 hex NMF block dimensions now corroborate; 4 tet have no NMF
     (optional corroboration per R5).
  3. R2/no_abs_repair evidence now tests actual signed-vs-abs equality.
  4. Removed a tautological R5 NMF condition.
- Rebuild/recheck on final source: `cmake -S programs -B
  /tmp/opencode/s1-review-build -G Ninja` rc=0; build rc=0; CTest 16/16 pass.
  - acceptance `--only R6,R7,R10`: rc=0 pass, wall 2:36.56, peak 2,026,172 kB.
  - acceptance `--only R2,R5`: rc=0 pass, wall 4:19.17, peak 2,026,256 kB
    (R5 rerun after the regex fix; pass).
  - probes: duplicate tet with boundary faces -> exit1 DuplicateCell;
    neg_duplicate_cell -> DuplicateCell; neg_face_three_owners ->
    NonManifoldFace (frozen ordering).
- Unchanged R1/R3/R4/R8/R9 remain covered by the prior 46/46 report; the full
  suite is intentionally left to the independent gate because the driver
  changed after the prior full run.
- Docs updated: `docs/s1_review.md` (second-pass findings, recheck commands,
  limitations), `docs/s1_memory_optimization.md` addendum (C++/memory
  unchanged). Evidence: `/work/build/s1-evidence/` (new partial reports,
  review logs, audit script/log, probe outputs, diff).
- NEXT: request the independent S1 gate with the completion marker.
