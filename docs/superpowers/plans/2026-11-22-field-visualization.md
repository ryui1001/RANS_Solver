# 流れ場可視化と criteria 超過度マップ 実装計画

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** 各解析ケースの終了時に、流れ場 7 種＋壁面量の PNG と、criteria 閾値に対する超過度マップ（全体＋壁直上ズームの 2 様式）を必ず自動生成する。

**Architecture:** ソルバ側は保存量・格子・壁距離・壁面量を**列指向二進ダンプ**に書き出すだけにする。Mach・Cp・|grad p|・渦度などの導出、criteria 閾値の読み込み、超過度の計算、PNG 描画はすべて Python 側（`programs/tools/`）に置き、閾値の正本 `programs/tests/criteria/turbulence_2d.toml` だけを参照する。`validation_runner` はケースマニフェスト方式で、ケースの exit code に関わらず図を生成し、期待図集合の欠けを fail として記録する。

**Tech Stack:** C++20（既存 `rans_solver_lib`）、CMake、Python 3.12 + numpy + matplotlib（Agg）、pytest、既存 `validation_runner.py`。新規依存パッケージは追加しない。

**Spec:** `docs/superpowers/specs/2026-11-22-field-visualization-design.md`（2026-11-22 人間承認済み。Spec と本計画は必ず対で読む）

## Global Constraints

- 閾値の数値を Python・C++ のどちらにも書かない。正本は `programs/tests/criteria/turbulence_2d.toml`（`content_sha256 = 85ace1398f6aaebbe834d95b897ca135f19a280fd88c450c9ecba21164eeffb5`）。**criteria ファイルその物は本計画で変更しない**。
- 空欄（未承認）キーは skip、閾値はあるが該当ケース未実行は「未実施」として出し、pass と混ぜない。skip を pass にしない。
- 合否判定（measured・limit・pass/fail）は導入前後で**ビット単位で同じ**。図生成のために数値を補正・間引かない。
- `include/rans/<module>/<name>.hpp` と `src/<module>/<name>.cpp` は 1 対 1。全 `.hpp`/`.cpp` の冒頭に ①役割 ②主な公開 API・数式 ③対応する設計書セクション。1 ファイル 400〜500 行以内。
- ループ内分岐ゼロ（Batch-Loop Polymorphism）: 部品選択の仮想呼び出しはループ外 1 回。面・セルループ内に `if` を増やさない。
- `datasets/`・`results/`・原本 PDF の Git 登録禁止。`force push` 禁止。コミットはタスクごとに 1 回以上。
- Python の図は `matplotlib.use("Agg")`・`dpi=150`・`Noto Sans CJK JP`（`fm.fontManager.addfont("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")` を明示。解決できなければ図中に「フォント未解決」と書く）。既存 `programs/tools/plot_blasius_field.py` の流儀に従う。
- 人間が読む文書（docs・STATUS・コミットメッセージ）は自然な日本語。識別子・パス・コマンドは原語。中文混入（簡体字形・中国語語彙・構造助詞）を混ぜない。
- コマンド（リポジトリ直下で実行）:
  - ビルド `bash programs/tools/scripts/build.sh`
  - C++ 検査 `uvx --from cmake ctest --test-dir build`
  - Python 検査 `bash programs/tools/scripts/test_python.sh -q`（部分実行は `-k <expr>`）
  - 静的検査 `uvx ruff@latest check --config programs/tools/pyproject.toml` / `uvx mypy@latest --ignore-missing-imports <files>` / `uvx clang-tidy -p build <files>`
  - 中文混入走査 `python3 /tmp/opencode/s6acq/check_jp3.py . <相対パス...>`（指摘 0 件を要求）
- 既知失敗: `programs/tests/verification/test_checksums_format.py` の 3 件（トップレベル台帳不在）**のみ** fail のまま許容する。それ以外の fail を増やさない。既存テストを書き換えて緑にしない。
- Python の import 規約（既存 `mindist_compare.py` に倣う）: 共有部品は `programs/tools/processing/`（実パッケージ）に置き、`from processing.<mod> import ...` で読む。`scripts/` の下にある物を読むときだけ、モジュール先頭で `sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))` する。**測り方（判定量の計算）を 2 系統作らない** — 既存の判定コードを関数へ抽出して両方から呼ぶ。図を描くコマンドは matplotlib が入った `.venv/bin/python` で実行する（システムの `python3` には matplotlib が無い）。
- ダンプのメタ JSON は **strict JSON として読む**（`json.load(..., parse_constant=...)` で `NaN` / `Infinity` / `-Infinity` リテラルを拒否し、UTF-8 復号失敗・JSON 構文エラーも含めてすべて `FieldDumpError` に統一する）。非有限値は `null` でしか来ない、という契約を外部から守らせるため。読む側が `NaN` を黙って受理すると、書き手が null 化を忘れたバグが図の中に取り込まれる。
- **`.rmesh` を読んで流れを解くケースドライバは本計画で作らない**（Spec 3 章・9 章）。実証は `flat_plate_main` の実解と `jet2d_mesh`（壁距離のみケース）の 2 系統。`--field-out` の列定義と壁面量の正本契約をここで固定し、3 章以降は予約列（`k` / `omega`）に場を足すだけで図が出る状態にする。

## Review Focus

本計画の各タスクのテストが直接は追わないが、人がこれを使うときに最初に刺さる入力クラスと期待挙動:

1. **発散・途中停止した実行**でもダンプと図が出る（図が無い＝原因調査不能になる）。→ Task 3 Step 3・3b の CLI 実測（未収束・残差増大では出る／評価前の例外では作れない限界）と、Task 4 の回帰テスト 2 本で固定。
2. **場を持たないケース**（`rmesh_field_dump` だけの壁距離ケース）に 7 場を要求せず、「該当場なし」と印字し、超過度マップだけは出る。→ Task 6・7 のテストで固定。
3. **基準データが存在しない判定キー**で、近似曲線を差し替えず「基準なし」と出す。→ Task 7 のテストで固定。
4. **破損・不完全なダンプ**（magic 不一致・行数不符・checksum 不一致・必須列に NaN）を黙って読まない。→ Task 2・4 のテストで固定。
5. **閾値が空欄のキー**と**未実行のキー**を一覧図で pass と区別する（緑の本数で安全そうに見えない）。→ Task 6 のテストで固定。

---

## ファイル構成

| ファイル | 責務 |
|---|---|
| Create `programs/include/rans/io/field_dump.hpp` / `programs/src/io/field_dump.cpp` | 3 表（cell / wall / face）の列指向二進ダンプの書き手と、Gate 検証用の読み手 |
| Modify `programs/include/rans/terms/viscous_term.hpp` | `mu_mol()` / `mu_t()` accessor（ダンプが solver の実使用値をそのまま書けるようにする） |
| Modify `programs/main/flat_plate_main.cpp` | `--field-out <stem>` 追加。全出口（収束・未収束・aborted・例外）でダンプ |
| Modify `programs/CMakeLists.txt` | `src/io/field_dump.cpp` を lib へ、`s6_field_dump_gate` を gate list へ |
| Create `programs/tests/gates/s6_field_dump_gate.cpp` | 統合 Gate（書式・件数・checksum・残差自己整合・壁表面・発散時も書く） |
| Create `programs/tools/processing/field_io.py` | ダンプ読み（`read_field_dump`）、テスト用書き手（`pack_field_dump`）、`fnv1a64` |
| Create `programs/tools/processing/field_derived.py` | Green-Gauss 勾配と導出場（mach・cp・speed・grad_p_norm・vorticity_z・nu_ratio） |
| Create `programs/tools/processing/case_violations.py` | criteria キー → 場の写像 registry、閾値読み、期待図集合 |
| Create `programs/tools/processing/mindist_pairs.py` | mindist 参照との最近傍対応と壁接/非接・近傍/遠方分類（`mindist_compare.py` からの抽出） |
| Modify `programs/tools/scripts/mindist_compare.py` | 対応付けを `mindist_pairs` へ移して import（判定量・判定式はここに置いたまま） |
| Create `programs/tools/plot_case.py` | 1 ケース分の図を全部描く CLI（`--plan` で期待図一覧） |
| Create `programs/tools/cases/s6_visualization.toml` | ケースマニフェスト（`flatplate_laminar` / `jet2d_mesh`） |
| Modify `programs/tools/scripts/validation_runner.py` | `--cases <manifest>` モード、期待図集合の欠けを checks 化 |
| Create `programs/tests/verification/test_field_io.py` / `test_field_derived.py` / `test_case_violations.py` / `test_plot_case.py` | Python 検証 |
| Modify `programs/tests/verification/test_validation_runner.py` | manifest モードの追加分（既存ケースは変更しない） |

---

## Task 1: ViscousTerm に mu_mol / mu_t accessor を足す

**Files:**
- Modify: `programs/include/rans/terms/viscous_term.hpp:39-41`
- Test: `programs/tests/gates/s6_field_dump_gate.cpp`（Task 2 で本格化するが、ここでは accessor の存在だけ Gate の骨格で確認する）

**Interfaces:**
- Consumes: 既存 `ViscousTerm::accumulate()` が埋める `mu_mol_` / `mu_t_`
- Produces: `const std::vector<double>& ViscousTerm::mu_mol() const`、`const std::vector<double>& ViscousTerm::mu_t() const`（Task 2 の `FieldDumpInputs` が受け取る `std::span<const double>` の供給元）

- [ ] **Step 1**: `viscous_term.hpp` の公開セクション（`mu_eff()` の隣）に 2 つの accessor を追加する

```cpp
  const std::vector<double>& mu_mol() const { return mu_mol_; }
  const std::vector<double>& mu_t() const { return mu_t_; }
```

- [ ] **Step 2**: ヘッダ冒頭 ② の公開 API 行に `mu_mol(), mu_t()` を追記する
- [ ] **Step 3**: `bash programs/tools/scripts/build.sh` → ビルド成功（既存テストに影響なし）
- [ ] **Step 4**: `uvx clang-tidy -p build programs/src/terms/viscous_term.cpp` 指摘 0 件
- [ ] **Step 5**: commit `feat(s6): ViscousTerm に mu_mol / mu_t accessor を追加`

---

## Task 2: 列指向二進ダンプ `FieldDump`（書き手・読み手・Gate）

**Files:**
- Create: `programs/include/rans/io/field_dump.hpp`, `programs/src/io/field_dump.cpp`
- Create: `programs/tests/gates/s6_field_dump_gate.cpp`
- Modify: `programs/CMakeLists.txt:67`（`src/solver/grid_sequencing.cpp)` の直前に `src/io/field_dump.cpp,` を追加）、`:92`（foreach に `s6_field_dump_gate` を追加）

**Interfaces:**
- Consumes: `rans::Mesh`, `rans::IdealGas`, `rans::StateField`, `rans::WallDistanceField`, `rans::WallMeasure`, Task 1 の `mu_mol()` / `mu_t()`
- Produces:

```cpp
namespace rans {
inline constexpr std::string_view kFieldDumpMagic = "RSFLD001";
inline constexpr int kFieldDumpVersion = 1;
inline constexpr int kFieldDumpHeaderBytes = 60;      // 下記レイアウト固定
inline constexpr int kFieldDumpNameBytes = 32;        // 列名 1 本あたりの固定長

struct FieldDumpFreestream {
  double p_inf = 0.0, T_inf = 0.0, rho_inf = 0.0, q_inf = 0.0;
  double gamma = 1.4, R = 287.05, mu_inf = 0.0, nu_inf = 0.0;
  double U_inf[3] = {0.0, 0.0, 0.0};
};
struct FieldDumpRun {
  long long steps = 0;
  double initial_residual_l2 = 0.0, final_residual_l2 = 0.0;
  bool converged = false, aborted = false;
  std::string abort_detail;
};
struct FieldDumpSpec {
  std::string case_name, mesh_name;
  std::vector<std::string> wall_patch_names;
  FieldDumpFreestream fs;
  FieldDumpRun run;
};
struct FieldDumpInputs {
  const Mesh* mesh = nullptr;
  const IdealGas* gas = nullptr;
  const StateField* states = nullptr;
  const WallDistanceField* wall = nullptr;
  std::span<const double> mu_mol;                 // n_cells
  std::span<const double> mu_t;                   // n_cells
  std::span<const Flux5> residual;                // n_cells
  std::span<const WallMeasure> wall_measures;     // 壁 patch の面ぶん
};

// 列順はここで固定（Python `field_io.CELL_COLUMNS` と 1:1）
inline constexpr std::array<std::string_view, 20> kFieldDumpCellColumns = {
    "cell_id", "x", "y", "z", "volume", "h", "d", "d_defined", "n_wall_faces",
    "rho", "u", "v", "p", "T", "a", "mu_mol", "mu_t", "residual_density", "k", "omega"};
inline constexpr std::array<std::string_view, 10> kFieldDumpWallColumns = {
    "face_id", "cell_id", "x", "y", "z", "tau_w", "u_tau", "y_plus", "cf", "d"};
inline constexpr std::array<std::string_view, 5> kFieldDumpFaceColumns = {
    "owner", "neighbour", "area_x", "area_y", "area_z"};

// <stem>.rsfld と <stem>.rsfld.meta.json を書く。必須列に NaN があれば SolverError。
void write_field_dump(const std::string& stem, const FieldDumpSpec& spec, const FieldDumpInputs& in);

// Gate 検証用の読み手。magic / version / 件数 / checksum 不一致は SolverError。
struct FieldDumpFile {
  std::string meta_json;
  long long n_cells = 0, n_wall_rows = 0, n_face_rows = 0;
  std::vector<std::string> cell_columns, wall_columns, face_columns;
  std::vector<std::vector<double>> cell_data;   // [column][row]
  std::vector<std::vector<double>> wall_data;
  std::vector<std::vector<double>> face_data;
};
FieldDumpFile read_field_dump(const std::string& stem);

std::vector<long long> count_wall_faces(const Mesh& mesh, const std::vector<std::string>& patches);
std::uint64_t fnv1a64(const char* data, std::size_t n);
}  // namespace rans
```

**二進レイアウト（小端、`kFieldDumpHeaderBytes = 60`）**

| 範囲 | 型 | 意味 |
|---|---|---|
| 0-7 | char[8] | magic `RSFLD001` |
| 8-11 | uint32 | version = 1 |
| 12-15 | uint32 | flags（bit0 = `n_wall_rows > 0`。読み手は bit0 と実件数を突き合わせて検査する） |
| 16-23 | int64 | n_cells |
| 24-31 | int64 | n_wall_rows |
| 32-39 | int64 | n_face_rows |
| 40-43 | uint32 | n_cell_cols = 20 |
| 44-47 | uint32 | n_wall_cols = 10 |
| 48-51 | uint32 | n_face_cols = 5 |
| 52-59 | uint64 | payload の FNV-1a 64 |

payload = 列名ブロック（cell → wall → face の順、各 32 バイト NUL 埋め ASCII）＋ 列指向 float64 データ（cell 全列 → wall 全列 → face 全列）。全列 float64（id も float64。2^53 未満で厳密）。

**メタ JSON（`<stem>.rsfld.meta.json`）** は**常に妥当な JSON であること**（発散・aborted 時も読む側が壊れない）。数値が非有限（NaN / ±Inf）になったキーは **`null` として書く**（`nan`・`inf`・`NaN`・`Infinity` のリテラルをメタに一切出さない）。表の列の NaN ポリシー（予約列は NaN のまま、セル表の必須 18 列は NaN を拒否）とは別物として扱う。必須キー: `schema_version=1`, `case`, `mesh`, `wall_patches`, `n_cells`, `n_wall_rows`, `n_face_rows`, `columns = {cell:[...], wall:[...], face:[...]}`, `freestream = {p_inf,T_inf,rho_inf,q_inf,gamma,R,mu_inf,nu_inf,U_inf}`, `run = {steps,initial_residual_l2,final_residual_l2,converged,aborted,abort_detail}`, `dump = {residual_l2_of_field, d_min, d_max, n_undefined, n_wall_faces}`。

**数式（ダンプ内で確定するもの）**
- `u_tau = sqrt(tau_w / rho_owner)`、`tau_w = WallMeasure::tau_t`（壁面接線応力）
- 壁表の `d` 列は **owner セルの A1 壁距離 `WallDistanceField::distance[owner]`**（`WallDistance` が compute 時に cache した結果をそのまま借りる）。`FaceGeom::d_owner`（面の内法線方向の射影距離）は使わない — 壁距離の定義を 2 本立てないため。よって壁表の `d` は同じセルのセル表 `d` と**ビット単位で一致**する（Gate が検査）。owner の壁距離が未定義（`kWallDistanceUndefined`）の壁面行は設定不整合として `SolverError`（`-1` を壁面量表に混ぜない）
- `y_plus = d * u_tau * rho_owner / mu_mol_owner`（上の `d` と同じ値。分子粘性のみ。`mu_eff` を使わない）
- `cf = tau_w / q_inf`
- `residual_density[c] = ||R_c / V_c||_2`（5 成分）。`sum_c V_c * d_c^2 == ResidualWorkspace::l2_norm(mesh)^2` と一致する定義。
- 予約列 `k` / `omega` は `quiet_NaN()`（未使用の明示。必須列の NaN 検査は `k`/`omega` を除外）

- [ ] **Step 1**: Gate の失敗するテストを書く `programs/tests/gates/s6_field_dump_gate.cpp`（既存 Gate と同じ書式: `check(...)` ヘルパ、`--json` で結果 JSON、全 pass なら exit 0、1 件でも fail なら exit 1）。まず 3 ケース:

```cpp
// 1) 書式 roundtrip: 12x8 の FlatPlateGenerator + LaminarModel で 5 step 走らせ
//    write_field_dump -> read_field_dump が n_cells=96, 列名が kFieldDumpCellColumns と一致
// 2) 残差の自己整合: sqrt(sum V_c * residual_density^2) が solver.workspace().l2_norm(mesh) と
//    相対 1e-12 以内
// 3) checksum 改ざん検出: .rsfld の payload 1 バイトを反転 -> read_field_dump が SolverError
```

- [ ] **Step 2**: `bash programs/tools/scripts/build.sh` → 失敗することを確認（`field_dump.hpp` が無い）
- [ ] **Step 3**: `field_dump.hpp` / `field_dump.cpp` を実装する。分離方針: `write_field_dump` は「表を作った後に 1 回 fwrite」、`read_field_dump` は検証付き読み。列名・件数・checksum・行数の検査は読み手側で `SolverError(ErrCode::InvalidMesh, ...)` を投げる。NaN 検査はセル表の必須 18 列のみ。
- [ ] **Step 4**: `bash programs/tools/scripts/build.sh` → 成功、`./build/s6_field_dump_gate` が ALL PASS
- [ ] **Step 5**: Gate に残りを足して拡張する（各ステップで再ビルド・再実行）
  - 壁表: 行数 = 壁 patch の面数の総和、全行で `y_plus > 0` と `cf > 0`（断熱平板・はがれた流れで正値）、`face_id` が壁 patch の id 集合と一致、`flags` の bit0 が `n_wall_rows > 0` と一致、壁表の `d` は同じ owner セルのセル表 `d` と**ビット単位一致**（`==` で比較。壁距離の定義を 2 本立てていないことの検査）
  - 面表: 内部面の `owner`/`neighbour` 両方 >= 0、`sum |ΔS|` が格子の全面積と一致（既存 Gate の合算を流用）
  - 層流: `mu_t` が全セル 0、`mu_mol > 0`
  - 予約列: `k`/`omega` が全セル NaN
  - 異常値拒否: `states` に NaN を 1 つ入れて `write_field_dump` → `SolverError`
  - 未定義壁距離: 壁 patch 指定なし → `d = kWallDistanceUndefined`（-1）と `d_defined = 0` が全セル（例外にしない）
- [ ] **Step 6**: `uvx --from cmake ctest --test-dir build` → `100% tests passed`（11 件に増える）
- [ ] **Step 7**: `uvx clang-tidy -p build programs/src/io/field_dump.cpp programs/tests/gates/s6_field_dump_gate.cpp` 指摘 0 件
- [ ] **Step 8**: commit `feat(s6): 解場ダンプ FieldDump（3 表・列指向二進）と Gate`

---

## Task 3: `flat_plate_main` に `--field-out`（全出口で書く）

**Files:**
- Modify: `programs/main/flat_plate_main.cpp`
- Test: 実行確認はこのタスクの Step 2・3（CLI を実際に走らせる）。同じ条件の回帰テストは Task 4 の `test_field_io.py` に入れる（Gate はライブラリレベルの書式・整合のみを検証し、CLI は検証しない）

**Interfaces:**
- Consumes: `write_field_dump` / `count_wall_faces`（Task 2）、`solver.workspace().residual`、`solver.equation().viscous()->wall_measures() / mu_mol() / mu_t()`、`WallDistance`
- Produces: CLI 契約 `flat_plate_main [...] --field-out <stem>` → `<stem>.rsfld` + `<stem>.rsfld.meta.json`（Task 4 以降の Python が読む入力）

- [ ] **Step 1**: `flat_plate_main.cpp` に `--field-out` を追加する。`WallDistance`（`wall_patch_names = {"plate"}`）を組み立て、`solver.run()` の**後**に `write_field_dump` を呼ぶ。`run()` が `SolverError` を投げた場合も catch して、その時点の `states` と `report` 相当（`aborted = true`, `abort_detail = e.what()`）で書き出してから exit 3 で抜ける（**例外経路でも図の元を残す**のが本タスクの目的）。`report.aborted` の場合も通常どおり書き、exit code は従来どおり 1。
- [ ] **Step 2**: 収束ケースで実行して 2 ファイルが出ることを確認

```bash
./build/flat_plate_main --nx 96 --ny 48 --steps 120 --field-out /tmp/opencode/s6run/flatplate/field
ls -l /tmp/opencode/s6run/flatplate/field.rsfld /tmp/opencode/s6run/flatplate/field.rsfld.meta.json
```
Expected: 終了コード 0、両ファイルが存在し、`.rsfld` が 96×20×8 バイト + 60 + 列名ブロックより大きい

- [ ] **Step 3**: 壊れた実行（未収束・残差増大）でも図の元が揃うことを実測する

```bash
./build/flat_plate_main --nx 48 --ny 24 --steps 200 --field-out /tmp/opencode/s6run/diverge/field; echo "exit=$?"
```
Expected: `diverge/field.rsfld` と `.meta.json` が存在し、件数は `48*24`。stdout の `final_res` が `init_res` より大きい（＝収束していない実行）ことを受領の証として記録する。`converged=false` を失敗と混ぜない（今回の範囲の目的は「壊れた実行でも図の元が残る」ことであって発散の再現ではない）。

> **発散の再現を試みない理由（2026-11-22 実測で確定）**: `--cfl` は local time の LU-SGS 経路で実効を持たない（`--nx 24 --ny 16 --steps 60` で `--cfl` を 1e4・1e5・1e6・1e8 に振っても `init_res=613.70919 / final_res=20969.256` がビット一致）。よって `--cfl` で発散を強制する当初手順は成立しない。発散強制は今回の範囲の要求から外す（既存 CLI のこの挙動は今回の範囲の範囲外として記録）。

- [ ] **Step 3b**: 例外経路の限界を実測して記録する（捏造しないこと）

```bash
./build/flat_plate_main --nx 8 --ny 8 --steps -1 --field-out /tmp/opencode/s6run/exception/field; echo "exit=$?"
```
Expected: `exit=3` と元の例外文が stderr に出る。このケースでは**まだ粘性配列が初期化されておらず**、`write_field_dump` は件数不一致で拒否する。**空配列を書いてダンプが出たことにしない**（ダンプが存在しないことが正しい振る舞い）。stderr にダンプ失敗の理由が出ることを確認し、この限界（評価前の例外では図の元は作れない）を報告書に記録する。aborted レコード（`aborted=true`・残差 NaN）で 2 ファイルが揃うことは Task 2 の Gate が library レベルで検証済み。

- [ ] **Step 4**: `bash programs/tools/scripts/build.sh && uvx --from cmake ctest --test-dir build` → 既存 11 件 pass（`flat_plate_main` の既存出力は変えない）
- [ ] **Step 5**: commit `feat(s6): flat_plate_main に --field-out（全出口で解場ダンプ）`

---

## Task 4: Python 側ダンプ読み取り `field_io.py`

**Files:**
- Create: `programs/tools/processing/field_io.py`
- Test: `programs/tests/verification/test_field_io.py`

**Interfaces:**
- Consumes: `write_field_dump` が書いた `<stem>.rsfld` / `<stem>.rsfld.meta.json`（Task 2・3）
- Produces:

```python
MAGIC: bytes = b"RSFLD001"
HEADER_FMT: str = "<8sIIqqqIIIQ"
CELL_COLUMNS: tuple[str, ...]   # C++ kFieldDumpCellColumns と同一順（20 本）
WALL_COLUMNS: tuple[str, ...]   # 10 本
FACE_COLUMNS: tuple[str, ...]   # 5 本

class FieldDumpError(RuntimeError): ...

@dataclass(frozen=True)
class FieldDump:
    meta: dict[str, Any]
    cells: dict[str, np.ndarray]   # 列名 -> (n_cells,) float64
    wall: dict[str, np.ndarray]
    faces: dict[str, np.ndarray]
    @property
    def n_cells(self) -> int: ...

def fnv1a64(payload: bytes) -> int: ...
def read_field_dump(stem: Path) -> FieldDump          # stem.rsfld と stem.rsfld.meta.json を読む
def pack_field_dump(stem: Path, meta: dict, cells: Mapping[str, np.ndarray],
                    wall: Mapping[str, np.ndarray],
                    faces: Mapping[str, np.ndarray]) -> None    # テスト・診断用の同じ書式の書き手
```

- [ ] **Step 1**: 失敗するテストを書く `programs/tests/verification/test_field_io.py`

```python
def test_pack_read_roundtrip(tmp_path: Path) -> None:
    """pack -> read で列名・件数・値が往復する（C++ と同じ書式の契約）。"""
    fd = fi.read_field_dump(stem)          # pack_field_dump で書いたもの
    assert fd.n_cells == 6
    assert fd.cells["x"].dtype == np.float64
    assert fd.cells["n_wall_faces"][2] == 1.0
    assert np.isnan(fd.cells["k"]).all()          # 予約列は NaN で往復する

def test_magic_mismatch_raises(tmp_path: Path) -> None: ...        # 先頭バイト改変 -> FieldDumpError
def test_checksum_mismatch_raises(tmp_path: Path) -> None: ...     # 末尾 1 バイト反転 -> FieldDumpError
def test_row_count_mismatch_raises(tmp_path: Path) -> None: ...    # ヘッダ n_cells を 1 増やす -> FieldDumpError
def test_column_name_order_matches_cpp_contract() -> None:
    """列順は C++ と Python で二重定義。ヘッダの列名ブロックが定数と一致することを見る。"""
```

- [ ] **Step 2**: `bash programs/tools/scripts/test_python.sh -k field_io -q` → FAIL（import 不可）
- [ ] **Step 3**: `field_io.py` を実装（`numpy.frombuffer` で列を張る。メタ JSON が無い・読めないは `FieldDumpError`）
- [ ] **Step 4**: `bash programs/tools/scripts/test_python.sh -k field_io -q` → PASS
- [ ] **Step 5**: C++ が書いた実ファイルを Bite 単位で突き合わせるテストを追加する（**書き手 2 系のドリフト検出**）

```python
BUILD = REPO / "build"
@pytest.mark.skipif(not (BUILD / "flat_plate_main").is_file(), reason="build/flat_plate_main が無い（build.sh を先に実行）")
def test_native_dump_matches_python_format(tmp_path: Path) -> None:
    """C++ が書いた .rsfld を Python が読み、列名・件数・checksum が契約通り通ること。"""
    subprocess.run([str(BUILD / "flat_plate_main"), "--nx", "24", "--ny", "16", "--steps", "5",
                    "--field-out", str(tmp_path / "field")], check=True, capture_output=True)
    fd = fi.read_field_dump(tmp_path / "field")
    assert fd.n_cells == 24 * 16
    assert tuple(fd.cells) == fi.CELL_COLUMNS
    assert fd.meta["run"]["steps"] >= 1
    assert np.all(fd.cells["mu_t"] == 0.0)          # 層流なので渦粘性は厳密 0
```

- [ ] **Step 6**: `bash programs/tools/scripts/build.sh && bash programs/tools/scripts/test_python.sh -k native_dump -q` → **1 passed**（skipped ではなく passed。これが Task 2 の C++ 書き手との結合証跡）
- [ ] **Step 7**: 壊れた実行でもダンプが出ることを回帰テスト化する（Review Focus #1 の担保）

```python
@pytest.mark.skipif(not (BUILD / "flat_plate_main").is_file(), reason="build/flat_plate_main が無い（build.sh を先に実行）")
def test_unconverged_run_still_writes_complete_dump(tmp_path: Path) -> None:
    """収束していない実行（残差が増大）でも、セル数ぶんのダンプが読める（図の元を失わない）。"""
    proc = subprocess.run([str(BUILD / "flat_plate_main"), "--nx", "24", "--ny", "16",
                           "--steps", "200", "--field-out", str(tmp_path / "field")],
                          capture_output=True, text=True, check=True)
    res = {k: float(v) for k, v in re.findall(r"(init_res|final_res)=([0-9.eE+-]+)", proc.stdout)}
    assert res["final_res"] > res["init_res"]        # 壊れた実行であること（前提の検査）
    fd = fi.read_field_dump(tmp_path / "field")
    assert fd.n_cells == 24 * 16                     # 件数が欠けていない
    assert np.all(np.isfinite(fd.cells["mu_mol"]))   # 供給元は揃っている
    assert fd.meta["n_wall_rows"] > 0

@pytest.mark.skipif(not (BUILD / "flat_plate_main").is_file(), reason="build/flat_plate_main が無い（build.sh を先に実行）")
def test_pre_evaluation_exception_exits_3_without_fabricating_dump(tmp_path: Path) -> None:
    """評価前の例外では図の元を作れない。空配列を書いて出たことにしない（限界の固定）。"""
    proc = subprocess.run([str(BUILD / "flat_plate_main"), "--nx", "8", "--ny", "8",
                           "--steps", "-1", "--field-out", str(tmp_path / "field")],
                          capture_output=True, text=True)
    assert proc.returncode == 3
    assert "StepControl" in proc.stderr or "must be" in proc.stderr
    assert not (tmp_path / "field.rsfld").exists()   # 捏造ダンプを置かない
```

- [ ] **Step 8**: `bash programs/tools/scripts/test_python.sh -k field_io -q` → 全件 PASS（skipped が無いことを確認）
- [ ] **Step 9**: `uvx ruff@latest check --config programs/tools/pyproject.toml` と `uvx mypy@latest --ignore-missing-imports programs/tools/processing/field_io.py programs/tests/verification/test_field_io.py` → 0 件
- [ ] **Step 10**: commit `feat(s6): Python 側解場ダンプ読み（field_io）と C++ 書式突き合わせ`

---

## Task 5: 導出場 `field_derived.py`（Green-Gauss 勾配と 7 場）

**Files:**
- Create: `programs/tools/processing/field_derived.py`
- Test: `programs/tests/verification/test_field_derived.py`

**Interfaces:**
- Consumes: `FieldDump`（Task 4）。面表 `owner/neighbour/area_x/area_y/area_z` を使う
- Produces:

```python
def green_gauss_gradient(fd: FieldDump, values: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """内部面のみで Green-Gauss: grad(phi)_c = (1/V_c) sum_f phi_f * dS_f, phi_f = 両セル平均。
    境界面は寄与ゼロ（境界値を仮定しない）。線形場に対して厳密に一致する。"""

def derived_cells(fd: FieldDump) -> dict[str, np.ndarray]:
    """mach, cp, speed, grad_p_norm, vorticity_z, nu_ratio を返す（すべて Python 側導出）。"""
```

**数式（meta の `freestream` を使う。自由流はダンプの正本から読むだけで、Python 側に数値を書かない）**
- `speed = sqrt(u^2 + v^2)`、`mach = speed / a`
- `cp = (p - p_inf) / q_inf`
- `grad_p_norm = |grad p|`
- `vorticity_z = dv/dx - du/dy`
- `nu_ratio = mu_t / mu_mol`

- [ ] **Step 1**: 失敗するテストを書く `programs/tests/verification/test_field_derived.py`（`pack_field_dump` で合成格子を作る）

```python
def test_green_gauss_exact_for_linear_field(cart_dump: FieldDump) -> None:
    """一様直交格子で phi = 2x + 3y -> grad = (2, 3)（全内部セル、相対 1e-12）。"""
    gx, gy = green_gauss_gradient(cart_dump, 2.0 * cart_dump.cells["x"] + 3.0 * cart_dump.cells["y"])
    assert np.allclose(gx, 2.0, rtol=1e-12, atol=1e-12)
    assert np.allclose(gy, 3.0, rtol=1e-12, atol=1e-12)

def test_vorticity_of_rigid_rotation(cart_dump: FieldDump) -> None:
    """u = -y, v = x -> vorticity_z = 2（線形なので厳密）。"""

def test_cp_uses_freestream_from_meta(cart_dump: FieldDump) -> None:
    """p が自由流と等しい場 -> cp は全セル厳密 0。p_inf/q_inf は meta 由来であること。"""

def test_nu_ratio_is_zero_for_laminar(cart_dump: FieldDump) -> None:
```

- [ ] **Step 2**: `bash programs/tools/scripts/test_python.sh -k field_derived -q` → FAIL
- [ ] **Step 3**: `field_derived.py` を実装（セルループを Python で書かず、`np.add.at` で面寄与をセルへ散らす。境界面は `neighbour < 0` で除外）
- [ ] **Step 4**: `bash programs/tools/scripts/test_python.sh -k field_derived -q` → PASS
- [ ] **Step 5**: ruff / mypy 0 件 → commit `feat(s6): 導出場（mach/cp/grad p/渦度/nu 比）を Python 側 Green-Gauss で実装`

---

## Task 6: 判定量 → 場の registry `case_violations.py`

**Files:**
- Create: `programs/tools/processing/case_violations.py`
- Create: `programs/tools/processing/mindist_pairs.py`（既存 `mindist_compare.py` の対応付けを**移すだけ**の抽出）
- Modify: `programs/tools/scripts/mindist_compare.py`（`main()` 内の最近傍対応と近傍/遠方分類を `mindist_pairs` へ移し、呼び出す側だけ残す）
- Test: `programs/tests/verification/test_case_violations.py`

**Interfaces:**
- Consumes: `programs/tests/criteria/turbulence_2d.toml`（変更しない）、`FieldDump`（Task 4）、`processing.mindist_pairs.{tmr_cells, ours_cells, pair_cells, classify_pairs}`（Task 6 時点で `mindist_compare.py` から移した関数）と `mindist_compare.{read_mindist_criteria, mindist_verdict}`（**対応付け・判定量を複製せず import して使う**。測り方を 2 本立てない）
- Produces:

```python
@dataclass(frozen=True)
class ViolationSpec:
    key: str          # "<section>.<key>"（criteria の完全キー）
    scope: str        # "cell" | "wall" | "line" | "global"
    quantity: str     # local 量の識別名（例 "mindist_floor_ratio_dev"）。数値は含まない
    reduce: str       # "max" | "p95" | "mean" | "location"
    figure: str       # "map_both" | "map_margin" | "diagnostic" | "none"

REGISTRY: dict[str, ViolationSpec]     # criteria 全キーを過不足なく 1 回ずつ

@dataclass(frozen=True)
class CaseSpec:
    name: str
    kind: str                       # "flow" | "mesh"
    stem: Path                      # <stem>.rsfld（flow）または cells CSV（mesh）
    criteria: Path
    references: dict[str, Path]     # 参照データ（mindist.dat など）。無ければ空

def criteria_sections(criteria: Path) -> dict[str, dict[str, object]]
    # `[thresholds.*]` 配下だけを返す（24 キー。`[approval]`・`[comparison_protocol]` などは判定キーでないので対象外）
def load_thresholds(criteria: Path) -> dict[str, float | None]   # 空欄キーは None
def status_of(key: str, thresholds: dict[str, float | None], measured: float | None) -> str
    # "pass" | "fail" | "skip"（閾値 None）| "not_run"（閾値あり・measured None）
def local_field(fd: FieldDump | None, key: str, *, mindist_pairs: pd.DataFrame | None = None
                ) -> np.ndarray | None      # 超過度マップの元（local/limit を掛ける前の local 量）
def planned_figures(case: CaseSpec, thresholds: dict[str, float | None]) -> list[str]
```

`processing/mindist_pairs.py` へ移す関数（`mindist_compare.py:200-266` の該当塊を**そのまま**移す。数式・丸め・分類順を変えない）:

```python
def tmr_cells(zone: TecplotZone) -> list[dict[str, float]]         # 現行のまま移動
def ours_cells(csv_path: Path) -> list[dict[str, float]]           # 現行のまま移動
def pair_cells(tmr: list[dict[str, float]], ours: list[dict[str, float]]
               ) -> list[tuple[dict[str, float], dict[str, float], float]]
    # 重心の最近傍 1 対 1 対応（used / gap_max の扱い含む。現行 main() のループをそのまま）
def classify_pairs(pairs, near_limit: float) -> tuple[list[dict[str, Any]], list[dict[str, Any]],
                                                      list[dict[str, Any]], str]
    # (壁接, 非接近傍, 遠方, 分類メモ)。行辞書は x, y, d_tmr_mean, d_tmr_floor, d_ours,
    # n_wall_faces, ratio, ratio_vs_floor_half, rel_gap を持つ（現行 main() と同一のキー・丸め）
```

`REGISTRY` の割り当て方針（Spec 3 章・6 章の決定どおり）:
- 場その物（壁距離・mindist 系・y+）→ `figure = "map_both"`（Task 7 で 2 様式）
- 積分系スカラー（`cf_x097_rel_tol`・`cd_rel_tol`・`cl_rel_tol`・`cd_p_rel_tol`・`cd_v_rel_tol`）→ `figure = "diagnostic"`（**超過の寄与分解はしない**）
- 位置系（`reattach_vs_exp_abs_tol`・`reattach_vs_same_model_ref_abs_tol`）→ `figure = "diagnostic"`（`Cf = 0` 位置を公差帯つきで）
- 比較プロトコル・MMS・判定に未使用（`mindist_nearwall_p95_rel_err` など不使用キー）→ `figure = "none"`（一覧図にのみ載る）

**ケース種別で計画する図の族**（`planned_figures` の規定。field/mesh のどちらでも一覧図 `00_criteria_overview.png` と `violations.csv` は必ず作る）:
- `kind = "mesh"`（場を持たない）: 壁距離・mindist 系のマップ（`map_both`）だけ。7 場・壁面量・diagram は作らない
- `kind = "flow"`: 7 場＋壁面量＋mindist 系以外のマップ。mindist 系は `references` に参照データが無ければ図を作らず、一覧で `not_run`（参照欠落と skip／未実施の区別は一覧の `status` と `note` で出す）
- 閾値が空欄のキー → 図を作らず一覧のみ（`status = "skip"`）
- y+ 系（`flatplate2d.yplus_max_sst` / `yplus_max_sa`）はモデル別キー。層流実行（乱流モデル無し）では measured を対応させず `not_run`＋`note = "層流実行のため乱流 y+ 判定は未実施"`（**層流の y+ を SA/SST 限度と比較しない**）

`mindist_pairs.py` があわせて提供する供給元（**判定量の供給元を 1 本にするため**）:

```python
def scope_frame(pairs) -> pd.DataFrame
    # classify_pairs の近傍行（壁接＋非接）だけを、当方セルの重心位置つきで 1 枚にまとめる。
    # 列: x, y, d_ours, d_tmr_mean, d_tmr_floor, n_wall_faces, ratio, ratio_vs_floor_half,
    #     rel_gap, wall_adjacent(bool)。遠方行は含めない（合否未使用なので図では淡色背景で表す）
```

`case_violations.py` は measured を 1 回だけ計算する関数を持つ（`plot_case` も runner もこれを読み、各自で計算し直さない）:

```python
def mindist_measurements(case: CaseSpec) -> dict[str, float]
    # mindist 判定 3 キーの measured を mindist_compare.mindist_verdict 経由で返す。
    # 母集団が空など「判定不能」は SystemExit を握らず JudgmentError(RuntimeError) に変げて送出する
    # （判定不能を not_run や pass にしない。実行自体の失敗として扱う）
```

- [ ] **Step 1**: `mindist_compare.py` の対応付けを `processing/mindist_pairs.py` へ抽出する（**数式・丸め・キー名を変えない pure move**）。`tmr_cells` / `ours_cells` は丸ごと移し、`main()` にインラインで書いてある最近傍 1 対 1 対応と近傍/遠方・壁接/非接の分類を `pair_cells()` / `classify_pairs()` に移す。`mindist_compare.py` 側は `from processing.mindist_pairs import ...` で読み、`mindist_verdict()` への引数の作り方だけ残す（`read_mindist_criteria` と `mindist_verdict` は `mindist_compare.py` に置いたまま = 判定の正本の場所を変えない）。
- [ ] **Step 2**: 抽出で数値が動いていないことを実データで確認する（このタスクの合格条件）

```bash
.venv/bin/python programs/tools/scripts/mindist_compare.py \
  --mindist datasets/benchmarks/nasa_tmr/coflowingjet2d/mindist.dat \
  --csv results/S6/mesh/jet2d_3levdn.cells.csv \
  --out /tmp/opencode/s6run/jet2d_after_refactor.json \
  --criteria programs/tests/criteria/turbulence_2d.toml
```
Expected: `verdict=pass`、measured が `3.808e-14 / 2.914e-10 / 2.914e-10`（`results/S6/mesh/jet2d_3levdn.mindist_compare.json` の 2026-11-22 記録と同一）。`bash programs/tools/scripts/test_python.sh -k mindist -q` も全件 PASS。違えば抽出が挙動を変えている = このタスクは失敗。

- [ ] **Step 3**: commit `refactor(s6): mindist の対応付けを processing/mindist_pairs へ抽出（挙動不変）`
- [ ] **Step 4**: 失敗するテストを書く `programs/tests/verification/test_case_violations.py`

```python
def test_registry_covers_every_criteria_key() -> None:
    """criteria 全キーが REGISTRY に 1 回だけある（図に出ないキーを作らない）。"""
    keys = {f"{s}.{k}" for s, t in criteria_sections(CRITERIA).items() for k in t}
    assert set(REGISTRY) == keys

def test_blank_threshold_is_skip_not_pass() -> None:
    th = load_thresholds(CRITERIA)
    assert th["backstep2d.reattach_vs_same_model_ref_abs_tol"] is None      # 第 4 回承認でも空欄
    assert status_of("backstep2d.reattach_vs_same_model_ref_abs_tol", th, 0.4) == "skip"

def test_measured_none_with_threshold_is_not_run() -> None:
    assert status_of("flatplate2d.cd_rel_tol", load_thresholds(CRITERIA), None) == "not_run"

def test_pass_and_fail_status() -> None:
    th = load_thresholds(CRITERIA)
    limit = th["wall_distance.mindist_near_interior_p95_rel_err"]
    assert status_of("wall_distance.mindist_near_interior_p95_rel_err", th, limit / 10) == "pass"
    assert status_of("wall_distance.mindist_near_interior_p95_rel_err", th, limit * 10) == "fail"

def test_mesh_case_does_not_plan_field_figures() -> None:
    """場を持たないケースに 7 場の図を要求しない（Review Focus #2）。"""
    planned = planned_figures(MESH_CASE, load_thresholds(CRITERIA))
    assert not [p for p in planned if "mach" in p or "cp" in p]
    assert [p for p in planned if "violation_" in p and "_margin" in p]
    assert [p for p in planned if "violation_" in p and "_mask" in p]

def test_local_field_matches_mindist_compare(tmp_path: Path) -> None:
    """壁接セルの local 量は mindist_compare.py の判定量と同一（測り方を 2 本立てない）。"""
```

- [ ] **Step 5**: `bash programs/tools/scripts/test_python.sh -k case_violations -q` → FAIL
- [ ] **Step 6**: `case_violations.py` を実装。**閾値は `load_thresholds` 経由のみ**（定数として数値を書かない）。`local_field` の mindist 系は `processing.mindist_pairs.pair_cells/classify_pairs` で組んだ行ぶん床値 Δ 式・節点平均比を使い、measured は `mindist_compare.mindist_verdict` を呼ぶ（`scripts/` を読む bootstrap はモジュール先頭に 1 行だけ置く）。
- [ ] **Step 7**: `bash programs/tools/scripts/test_python.sh -k case_violations -q` → PASS（`-k mindist` も引き続き PASS）
- [ ] **Step 8**: ruff / mypy 0 件 → commit `feat(s6): criteria キーから場への写像 registry と期待図集合`

---

## Task 7: `plot_case.py`（7 場＋壁面量＋超過度 2 様式＋診断図＋一覧）

**Files:**
- Create: `programs/tools/plot_case.py`
- Create: `programs/tools/cases/s6_visualization.toml`
- Test: `programs/tests/verification/test_plot_case.py`

**Interfaces:**
- Consumes: `field_io.read_field_dump`、`field_derived.derived_cells`、`case_violations.{REGISTRY, load_thresholds, local_field, planned_figures, status_of}`
- Produces:

```python
FIGURE_FIELDS: tuple[str, ...]     # case_violations から import する（plot_case 側で再定義しない）
def planned(case: str, manifest: Path) -> list[str]                     # --plan が印字するもの（planned_figures の薄いラッパ）
def plot_case(case: str, manifest: Path, *, stem: Path | None = None,
              out: Path | None = None) -> dict[str, Any]
    # 図を書き、fig/manifest.json（後述）を返す。
    # stem / out のオーバレイは「マニフェストと同じ入力で別の場を描く」ためのもので、
    # Task 9 の発散チェック（同じダンプ書式・別ディレクトリ）が使う。
def main(argv: list[str] | None = None) -> int
    # --case <name> --manifest <toml> [--stem <差し替え stem>] [--out <差し替え out dir>] [--plan]
```

> **出力先再利用時の契約（2026-11-23 裁定）**: 保存完了後、`out/fig/*.png` の実ファイル集合が `planned()` の期待図集合（`fig/` 配下の PNG 分）と**一致しない場合は非 0 を返す**（stderr に過不足を印字）。既存の余剰ファイルを plot_case が**無断で削除するのは禁止** — 前回の計画に残っていた図が今回消えた状態は「1 枚も黙って欠けない」の裏返しであり、run 間で図集合が揺れたことを exit code で検知できるようにする。テスト: 計画に無い `fig/diagnostic_obsolete.png` をあらかじめ置いた出力先で `main()` を実行すると非 0 になり、そのファイルが残っていること。

**出力（`results/S6/<case>/`）**
- `fig/00_criteria_overview.png`（全キーの `measured/limit` 対数軸。skip と未実施は灰色で別に描く）
- `fig/NN_<field>.png`（`FIGURE_FIELDS`。flow ケースのみ）＋ `fig/80_wall_cf.png`（壁面 Cf 分布、基準があれば公差帯）
- `fig/violation_<key>_margin.png`（案 A: `log10(local/limit)` を TwoSlopeNorm、0 が閾値。全体＋壁直上ズームの 2 パネル、判定対象外は淡色背景）
- `fig/violation_<key>_mask.png`（案 B: 閾値内は緑輪郭、`local/limit > 1` を赤。両面ズーム）
- `fig/diagnostic_<key>.png`（1D プロット＋基準曲線＋公差帯。基準が無い場合は図中に「基準なし」と書く）
- `fig/manifest.json`: `[{"path": ..., "kind": "field|violation_margin|violation_mask|diagnostic|overview", "status": "written|no_field|no_reference|skip", "note": ...}]`
- `violations.csv`: `key, scope, measured, limit, ratio, status, n_cells, note`（2026-11-23 裁定で `note` 列を正式採用。`not_run` の理由が参照欠落とモデル不一致で違うことを区別するため。`status` が `pass`/`fail` の行は空文字）

**マニフェスト `programs/tools/cases/s6_visualization.toml`（2 ケース）**

```toml
schema_version = 1
[[case]]
name = "flatplate_laminar"
kind = "flow"
stem = "results/S6/flatplate_laminar/field"
criteria = "programs/tests/criteria/turbulence_2d.toml"
cmd = ["./build/flat_plate_main", "--nx", "96", "--ny", "48", "--steps", "120",
       "--field-out", "results/S6/flatplate_laminar/field"]
timeout_s = 600
[[case]]
name = "jet2d_mesh"
kind = "mesh"
stem = "results/S6/mesh/jet2d_3levdn.cells.csv"
criteria = "programs/tests/criteria/turbulence_2d.toml"
cmd = ["./build/rmesh_field_dump", "--mesh", "results/S6/mesh/jet2d_3levdn.rmesh",
       "--out", "results/S6/mesh/jet2d_3levdn.cells.csv", "--wall", "viscous_solid",
       "--json", "results/S6/mesh/jet2d_3levdn.dump.json"]
timeout_s = 300

[case.references]
mindist = "datasets/benchmarks/nasa_tmr/coflowingjet2d/mindist.dat"
```

> **TOML の並びに注意**: `[case.references]` はケースブロックの**最後**に置く。間に `cmd = ...` を置くと、そのキーは `case` ではなく `case.references` の下位キーとして読まれてしまい、実行コマンドが失われる（TOML は以降の key を直前のテーブルへ帰属させる）。ローダは `case["cmd"]` を読み、`case["references"]` に `cmd` が混ざっていないことをテストで固定する。

- [ ] **Step 1**: 失敗するテストを書く `programs/tests/verification/test_plot_case.py`（`pack_field_dump` の合成ダンプを使う。ビルド不要で回る）

```python
def test_plan_matches_written_figures(tmp_path: Path) -> None:
    """--plan が印字する期待図集合と、実際に書かれたファイルが完全一致（Review Focus #2/#5）。"""
    planned = pc.planned("tiny_flow", manifest)
    written = sorted(p.relative_to(out).as_posix() for p in (out / "fig").glob("*.png"))
    assert sorted(planned) == written

def test_mesh_case_marks_no_field(tmp_path: Path) -> None:
    """場が無いケース: 7 場の図を作らず manifest.json に status=no_field（Review Focus #2）。"""
    man = json.loads((out / "fig" / "manifest.json").read_text(encoding="utf-8"))
    assert {m["status"] for m in man if m["kind"] == "field"} == {"no_field"}
    assert any(m["kind"] == "violation_margin" for m in man) and any(m["kind"] == "violation_mask" for m in man)

def test_missing_reference_is_not_replaced(tmp_path: Path) -> None:
    """基準データが無いキーは近似を差し替えず status=no_reference（Review Focus #3）。"""

def test_overview_keeps_skip_and_not_run_distinct(tmp_path: Path) -> None:
    """一覧図の元データ（violations.csv）で skip / not_run が pass と混ざらない（Review Focus #5）。"""
    rows = list(csv.DictReader((out / "violations.csv").open(encoding="utf-8")))
    assert {"skip", "not_run"} <= {r["status"] for r in rows}
    assert all(r["status"] in ("pass", "fail", "skip", "not_run") for r in rows)

def test_violation_mask_red_only_where_ratio_above_one(tmp_path: Path) -> None:
    """local/limit <= 1 のセルを赤に塗っていないこと（緑/赤の分界は閾値 1）。"""
```

- [ ] **Step 2**: `bash programs/tools/scripts/test_python.sh -k plot_case -q` → FAIL
- [ ] **Step 3**: `plot_case.py` とマニフェストを作成。描画は既存 `plot_blasius_field.py` に倣い `matplotlib.use("Agg")`・`dpi=150`・`Noto Sans CJK JP`。ポリゴンは `PolyCollection`（セル実寸で塗る）。**縮尺の壁**への対処として、壁接セル（`n_wall_faces >= 1`）の bbox から後端基準のズーム窓（x 方向は壁後端から 3 単位相当、y 方向は壁法線 ±0.1 相当。格子寸法で自動スケーリング）を作り、`x 方向と y 方向の縮尺が等しくない旨を図中に印字する。
- [ ] **Step 4**: `bash programs/tools/scripts/test_python.sh -k plot_case -q` → PASS
- [ ] **Step 5**: `python3 /tmp/opencode/s6acq/check_jp3.py . programs/tools/plot_case.py` → 指摘 0 件
- [ ] **Step 6**: commit `feat(s6): ケース図生成 plot_case（7 場・超過度 2 様式・診断図・一覧）`

---

## Task 8: `validation_runner` のケースマニフェストモード

**Files:**
- Modify: `programs/tools/scripts/validation_runner.py`
- Modify: `programs/tests/verification/test_validation_runner.py`（**既存テストは変更せず追加のみ**）

**Interfaces:**
- Consumes: `programs/tools/cases/s6_visualization.toml`（Task 7）、`plot_case.planned()`
- Produces: `validation_runner.py --cases <manifest.toml> [--out results/validation]`、checks に `figures_<case>`（pass / fail / skip）と `steps/<case>`

- [ ] **Step 1**: 失敗するテストを `test_validation_runner.py` に追加する

```python
def test_missing_figures_is_fail_not_skip(tmp_path: Path, monkeypatch) -> None:
    """ケースが exit 0 でも、期待図が揃わなければ figures_<case> は fail（Review Focus #1 の担保）。"""
    # 図を作る plot_cmd を差し替え、1 枚消して実行 -> status == "fail"

def test_case_exit_nonzero_still_checks_figures(tmp_path: Path, monkeypatch) -> None:
    """計算が失敗しても plot_cmd は走る（壊れた実行ほど図が要る）。"""

def test_manifest_case_skip_makes_no_figures(tmp_path: Path, monkeypatch) -> None:
    """宣言済み inputs が無ければ case は skip で figures_<case> も skip（図を作らない）。"""

def test_summary_lists_figure_paths(tmp_path: Path) -> None:
    """summary.md に図への相対パスが並ぶ。"""
```

skip の起動条件は「宣言済み外部入力（後述の `inputs` / `references`）の不在」だけである。
stem 生成物（flow: `<stem>.rsfld`、mesh: `stem` の CSV）は `cmd` が作る出力なので
実行前に存在検査してはならず、`cmd` に埋まったパスを文字列探索して入力を推定してもならない。

- [ ] **Step 2**: `bash programs/tools/scripts/test_python.sh -k manifest -q` および `-k figures -q` → FAIL
- [ ] **Step 3**: manifest ローダと `run_cases()` を追加する（既存 STEPS 実行経路は触らない）。skip は宣言済み外部入力（`inputs` / `references`）が無い場合だけとし、`cmd` が作る stem 生成物は実行前に見ない。`inputs` は `[[case]]` 表内の任意キー（文字列パスの配列）で、`[case.references]` より前に置く（後ろに置くと references 側のキーとして解釈される。Task 7 の並び退行の教訓）。`cmd` 実行後（失敗・タイムアウトを含む）は従来どおり無条件に `plot_cmd` を走らせ、図検査の直前で stem 生成物を検査する。生成物が無ければ `figures_<case>` を fail（detail に「計算コマンド実行後も解場生成物 … が無い」を明記。図欠け fail とは別枠）、`cmd` がマニフェストに無いケースは生成手段が無いので skip（生成物も無い場合は detail にその旨を明記。`plot_case.planned()` 自体も `cmd` を要する）。`plot_cmd` は manifest 側で上書き可能にしてテストから差し込めるようにする（既定は `[sys.executable, "programs/tools/plot_case.py", "--case", <name>, "--manifest", <manifest>, "--out", <out>/<case>]`。`--out` を付けないと図検査が見る `out/<case>/` に図が置かれず実モードで常に fail になるため、既定に含めるのが正しい。Task 8 実装時の裁定）。checks の ID は `figures_<case>`。
- [ ] **Step 4**: `bash programs/tools/scripts/test_python.sh -q` → 追加テスト PASS、既存 PASS、既知 3 件のみ FAIL
- [ ] **Step 5**: ruff / mypy 0 件 → commit `feat(s6): validation_runner にケースマニフェストモード（図の欠けを fail 化）`

---

## Task 9: 実データ 2 系統の end-to-end 実証と記録

**Files:**
- Modify: `docs/s6_implementation.md`（新節「可視化・超過度（2026-11-22）」）
- Modify: `STATUS.md`、`openspec/changes/s6-turbulence-2d/tasks.md`

**Interfaces:**
- Consumes: Task 2〜8 のすべて
- Produces: 実測記録（図の枚数、ダンプサイズ、生成時間、判定値不変の実証）

- [ ] **Step 1**: 数値不変の証跡を先に取る（可視化導入前の判定値を保存したものと比較）

```bash
.venv/bin/python programs/tools/scripts/mindist_compare.py \
  --mindist datasets/benchmarks/nasa_tmr/coflowingjet2d/mindist.dat \
  --csv results/S6/mesh/jet2d_3levdn.cells.csv \
  --out results/S6/mesh/jet2d_3levdn.mindist_compare.json \
  --criteria programs/tests/criteria/turbulence_2d.toml
```
Expected: `verdict=pass`、`measured=3.808e-14 / 2.914e-10 / 2.914e-10`（2026-11-22 の記録と同一。違えば可視化側が数値に干渉している = 失敗として扱う）

- [ ] **Step 2**: 実解ケースを走らせて図を出す

```bash
.venv/bin/python programs/tools/scripts/validation_runner.py --cases programs/tools/cases/s6_visualization.toml --results-dir results/S6
ls -d results/S6/*/flatplate_laminar/fig results/S6/*/jet2d_mesh/fig
ls results/S6/*/flatplate_laminar/fig/*.png | wc -l && ls results/S6/*/jet2d_mesh/fig/*.png | wc -l
```
Expected: 両ケースの `fig/` に期待図集合が揃い、run.json の `figures_flatplate_laminar` と `figures_jet2d_mesh` が pass

- [ ] **Step 3**: 壊れた実行（未収束・残差増大）でも図が出ることを確認（Review Focus #1 の実データ実証）

```bash
./build/flat_plate_main --nx 48 --ny 24 --steps 200 --field-out results/S6/diverge_check/field; echo "exit=$?"
.venv/bin/python programs/tools/plot_case.py --case flatplate_laminar --manifest programs/tools/cases/s6_visualization.toml --stem results/S6/diverge_check/field --out results/S6/diverge_check
ls results/S6/diverge_check/fig/*.png | wc -l
```
Expected: 図が出る（1 枚も欠けない）。stdout の `final_res > init_res`（収束していない実行）を記録に添える。`--stem` / `--out` のオーバレイは Task 7 の CLI 契約どおり

- [ ] **Step 4**: 実測を記録（`docs/s6_implementation.md`）: ケース別セル数、`.rsfld` / メタ JSON のサイズ、ダンプ時間、図生成時間、図の枚数、`--plan` と実ファイルの一致、発散ケースで出た図の枚数。再現コマンドをそのまま載せる。`effect_yplus.dat` の y+ 刻みと当方定義（`y_plus = d * u_tau * rho / mu_mol`）の違いを**別記**し、図は当方定義で描いていることを明記する。
- [ ] **Step 5**: `STATUS.md` に可視化基盤の完了状態（図の種別、既知の未対応: 実格子 flow driver 不在で bump2d 級の図は未生成）と criteria 空欄キーのまま変わっていないことを反映。`tasks.md` に今回の範囲のチェックと、「`--field-out` 契約を 3 章以降の載せ台として固定」を記載。
- [ ] **Step 6**: 全検査

```bash
bash programs/tools/scripts/build.sh
uvx --from cmake ctest --test-dir build
bash programs/tools/scripts/test_python.sh -q
uvx ruff@latest check --config programs/tools/pyproject.toml
uvx mypy@latest --ignore-missing-imports programs/tools/processing/field_io.py programs/tools/processing/field_derived.py programs/tools/processing/case_violations.py programs/tools/plot_case.py programs/tools/scripts/validation_runner.py
python3 /tmp/opencode/s6acq/check_jp3.py . docs/s6_implementation.md STATUS.md openspec/changes/s6-turbulence-2d/tasks.md programs/tools/plot_case.py programs/tools/processing/case_violations.py
```
Expected: ctest 全 pass、pytest は既知 3 件のみ fail、静的検査 0 件、混入走査 0 件

- [ ] **Step 7**: commit `docs(s6): 可視化・超過度マップの実測記録と STATUS 反映`
