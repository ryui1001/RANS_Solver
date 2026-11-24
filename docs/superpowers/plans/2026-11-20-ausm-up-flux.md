# AUSM⁺ᵘᵖ 数値流束（AusmFlux）実装計画

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `InviscidFlux` の将来拡張枠 `AusmFlux` を Liou (2006) AUSM⁺ᵘᵖ として実体化し、交換可能な数値流束部品として Gate 合格・ファクトリ配線・Blasius 参考計測まで完了させる。

**Architecture:** 新部品は `ausm_flux.hpp` / `ausm_flux.cpp` の 1対1ペア。`compute_faces` は `roe_flux.cpp` と同一の 2-pass 並列形状（内面 `parallel_for` → 周期ペア → `accumulate_interior_to_cells`）。Gate は新規ファイルを作らず `s2_s3_euler_gate.cpp` に AUSM ケース群として追加する。本番既定（L2Roe + MUSCL/VA）は変更しない。

**Tech Stack:** C++20、OpenMP（`rans/core/parallel_for.hpp` 経由）、CMake / CTest、テストは `GATE_CHECK` マクロ（GoogleTest 不使用）。

**Spec:** `docs/superpowers/specs/2026-11-20-ausm-up-flux-design.md`（合格ライン・非目標・決め打ちはすべてここに確定済み。この計画はそこから逸脱しない）

## Global Constraints

- Batch-Loop polymorphism: 面・セルループ内に仮想呼び出しと `if` 分岐を作らない（部品選択はループ外 1 回）
- `include/rans/<module>/<name>.hpp` と `src/<module>/<name>.cpp` は 1対1・1 ファイル 400〜500 行以内・冒頭に ①役割 ②公開 API・数式 ③設計書対応 の 3 項目ヘッダコメント
- 数値 PASS 優先（2026-11-19 方針）: ビット一致は要求しない。判定は Gate の相対許容差
- 依存ライブラリ追加禁止。本番既定変更禁止。`datasets/`・`results/` は Git 登録しない
- `git commit -m` の引用符内にバックティックを使わない（シェル展開で消える）
- cmake / ctest 実行前に必ず `export PATH=/home/inui/.cache/uv/archive-v0/3VmYCotJrdoJu7qt/lib/python3.12/site-packages/cmake/data/bin:$PATH`
- 検証コマンド: ビルド `cmake --build build -j"$(nproc)"`、対象 Gate `ctest --test-dir build -R s2_s3_euler_gate`、全 suite `ctest --test-dir build`

## Review Focus

仕様書が暗黙に要求するが各タスクの主テストが直接は叩かない境界条件。各行は後続タスクのステップに検査を紐付ける。

1. **負密度・負圧・非有限状態** → Roe / Rusanov と同じ `SolverError(ErrCode::NonPositiveState)` を送出し、スレッド内では `exception_ptr` に退避してループ後再送出する（Task 1 §1）
2. **完全静止一様場（v=0）での除算安全** → `M̄=0` でも `f_a` 下限 `M_coaf` により除算が発散せず、質量流束は 0、圧力流束のみ残る（Task 1 §2 + Task 2 静止接触）
3. **静止接触の定義特性**（v=0・p_L≠p_R・ρ jump）→ 質量流束は Liou 2006 の圧力拡散項の閉形式と一致し
   面圧は (p_L+p_R)/2 に連続（2026-11-20 人間承認の訂正: 機械ゼロではなく連成項の設計値。Task 2(c)）
4. **超音速での連成項オフ**（`M̄>1` で `max(1−σM̄²,0)=0`）→ 質量流束が素の AUSM+ 多項式和と一致する（Task 2）
5. **周期メッシュ経路**（周期ペアループは本流束にも存在）→ 周期 box で自由流厳密保存が非周期と同じ `== 0.0` で成立する（Task 1 §2）

---

### Task 1: AusmFlux 部品実装 + Gate 基本ケース（逆対称・静止安全・自由流保存）

**Files:**
- Create: `programs/include/rans/flux/ausm_flux.hpp`
- Create: `programs/src/flux/ausm_flux.cpp`
- Modify: `programs/include/rans/flux/inviscid_flux.hpp`（`AusmFlux` スタブ宣言を削除。`ShusFlux` とヘッダコメント②は「将来拡張枠: ShusFlux」に更新）
- Modify: `programs/src/flux/inviscid_flux.cpp`（`AusmFlux` スタブ定義 41-51 行相当を削除。ヘッダコメント②の「未実装例外送出」記述更新）
- Modify: `programs/CMakeLists.txt:40` 直後（`src/flux/ausm_flux.cpp` を源列へ追加）
- Test: `programs/tests/gates/s2_s3_euler_gate.cpp`（`#include "rans/flux/ausm_flux.hpp"` 追加、既存 §1・§2 の拡張）

**Interfaces:**
- Consumes: `InviscidFlux`（`compute_faces(mesh, gas, qL, qR, wL, wR, ws) const` / `evaluate_single(gas, qL, qR, n[3], area, spec_rad_out) const`）、`physical_inviscid_flux`、`face_convective_spec_rad`、`parallel_for`、`Flux5`、`Primitive{rho,u,v,w,p}`、`Conservative`、`IdealGas::gamma()`、`SolverError(ErrCode::NonPositiveState, msg)`
- Produces:

```cpp
// include/rans/flux/ausm_flux.hpp（namespace rans）
struct AusmParams {
  double Kp = 0.25;      // 圧力-速度連成（質量流束）係数
  double Ku = 0.75;      // 圧力-速度連成（圧力流束）係数
  double sigma = 1.0;    // 連成項の M̄ 減衰
  double M_coaf = 1e-2;  // M̄ 下限（Liou 2006 の M∞ 相当。f_a=0 除算ガードを兼ねる）
};

class AusmFlux final : public InviscidFlux {
 public:
  explicit AusmFlux(AusmParams params = {});
  void compute_faces(const Mesh& mesh, const IdealGas& gas,
                     std::span<const Conservative> qL, std::span<const Conservative> qR,
                     std::span<const Primitive> wL, std::span<const Primitive> wR,
                     ResidualWorkspace& ws) const override;
  Flux5 evaluate_single(const IdealGas& gas, const Conservative& qL, const Conservative& qR,
                        const double n[3], double area,
                        double* spec_rad_out = nullptr) const override;
 private:
  AusmParams params_;
};
```

- 内部カーネル（.cpp 内無名 namespace、`roe_kernel` と同型）:
  `Flux5 ausm_up_kernel(const IdealGas& gas, const Conservative& qL, const Conservative& qR, const Primitive& wL, const Primitive& wR, const double n[3], double area, const AusmParams& p, double* spec_out);`
- `evaluate_single` は `to_primitive(gas, qL/qR)` してから同一カーネルを呼ぶ（Roe の `evaluate_single` と同じ足場）

- [ ] **Step 1: Gate 失敗テストを書く（まだ存在しない API を使うのでビルド失敗＝赤）**

`s2_s3_euler_gate.cpp` に以下を追加して実行する。

§1（逆対称・負状態拒否のループ）の流束オブジェクト一覧に `AusmFlux ausm;` を追加（L2Roe と同一ケース構造で `1e-13` 相対 tol を流用）。加えて Review Focus 1 の検査を追加:

```cpp
// AUSM: 負圧入力は NonPositiveState を送出（既存 Roe 検査と同契約）
{
  AusmFlux ausm;
  const Conservative qL = gas.to_conservative(Primitive{1.0, 0.0, 0.0, 0.0, 1.0});
  const Conservative qR = gas.to_conservative(Primitive{1.0, 0.0, 0.0, 0.0, -1.0});  // 負圧
  const double n[3] = {1.0, 0.0, 0.0};
  bool caught = false;
  try { ausm.evaluate_single(gas, qL, qR, n, 1.0); }
  catch (const SolverError& e) { caught = e.code() == ErrCode::NonPositiveState; }
  GATE_CHECK(caught);
}
```

§2（自由流厳密保存）の `scheme` 分岐に `else if (scheme == 3) flux_ptr = std::make_unique<AusmFlux>();` を追加し、box 駆動を scheme=3 でも 1 回まわす（既存 0/1/2 と同一ハーネス、`GATE_CHECK(ws.linf_norm(box) == 0.0)`）。周期 box variant（`box_generator` の `periodic_axes = {false, false, true}`）でも scheme=3 で `== 0.0` を追加（Review Focus 5）。

Run: `cmake --build build -j"$(nproc)"` → 期待: `rans/flux/ausm_flux.hpp` not found で FAIL（赤の確認）。

- [ ] **Step 2: `ausm_flux.hpp` / `ausm_flux.cpp` を実装する**

ヘッダは冒頭 3 項目コメント（設計書対応は `docs/architecture_design.md §4.2 §7.1` + `Liou (2006) JCP 214:137–170` + 仕様書パス）と上記インターフェース通り。`.cpp` のカーネル算法（符号は n̂ = owner→neighbour、Flux5 は面積スケーリング済みで返す）:

```text
ρ,v,p ← wL, wR が有限かつ ρ>0, p>0 でなければ SolverError(NonPositiveState)。
vn_L = v_L·n, vn_R = v_R·n
H_L = ½|v_L|² + γ p_L/((γ−1) ρ_L)   （H_R も同様）
cs² = (γ−1)(H_L + H_R)/(γ+1)
cL = cs²/max(cs, vn_L);  cR = cs²/max(cs, −vn_R);  C = min(cL, cR)   // 音速トランケーション
M_L = vn_L/C;  M_R = vn_R/C
M̄ = sqrt((|v_L|² + |v_R|²)/2)/C                                      // Liou 2006: 全速度 rms
M_o = sqrt(min(1, max(M̄², M_coaf²)));  f_a = M_o(2 − M_o)
α_c = 3(−4 + 5 f_a²)/16
θ(M) = max(0, 1 − floor(|M|))                                          // |M|<1 で 1、それ以外 0
Ma⁺(M) = ½(1+sgn M)(1−θ)M + θ[¼(1+M)² + ⅛(M²−1)²]
P⁺(M)  = ½(1+sgn M)(1−θ) + θ[¼(1+M)²(2−M) + α_c(M²−1)²M]
Ma⁻(M) = −½(1−sgn M)(1−θ)M + θ[−¼(1−M)² − ⅛(M²−1)²]                   // = −Ma⁺(−M)（2026-11-20 符号訂正: 旧記述 +⅛ は反射対称性と非整合だった。実装・台帳 Ruling は当初から −Ma⁺(−M) 定義で正しい）
P⁻(M)  = ½(1−sgn M)(1−θ) + θ[¼(1−M)²(2+M) − α_c(M²−1)²M]              // = P⁺(−M)
Ṁ = Ma⁺(M_L) + Ma⁻(M_R) − 2Kp·max(1−σM̄², 0)(p_R−p_L)/(f_a(ρ_L+ρ_R)C²)
ṁ = C · (Ṁ>0 ? ρ_L : ρ_R) · Ṁ · area
p̄ = P⁺(M_L)p_L + P⁻(M_R)p_R − Ku P⁺(M_L)P⁻(M_R)(ρ_L+ρ_R) f_a C (vn_R−vn_L)
F = [ṁ, ṁu_L|R, ṁv_L|R, ṁw_L|R, ṁH_L|R] + [0, p̄·n·area]  （upwind は Ṁ の符号）
spec_out = area · max(|vn_L| + a_L, |vn_R| + a_R)   // a_L,R は wL,wR の局部音速（face_convective_spec_rad と同一式）
```

`compute_faces` は `roe_flux.cpp::compute_faces_impl` と同型で書く: ①内面 `parallel_for`（try/catch + `std::atomic_flag failed` + `exception_ptr eptr`、`ws.face_flux[idx]` / `ws.face_spec_rad[idx]` へ書込む）②`if (eptr) std::rethrow_exception(eptr);` ③周期ペア（`ausm_up_kernel(gas, qL[ia], qR[ia], wL[ia], wR[ia], faces[ia].normal, faces[ia].area, params, &spec)` → `ws.face_flux[ia]`、`ws.face_spec_rad[ia] = ws.face_spec_rad[ib] = spec`）④`ws.accumulate_interior_to_cells(mesh);`。ループ内に分岐を作らない。

- [ ] **Step 3: スタブ除去とビルド登録**

`inviscid_flux.hpp` から `class AusmFlux final ... };` ブロックを、`inviscid_flux.cpp` から `AusmFlux::` 定義 3 件を削除。両ファイル冒頭コメント②の AusmFlux 言及を更新。`programs/CMakeLists.txt` の `src/flux/roe_flux.cpp` の直後へ `src/flux/ausm_flux.cpp` を追加。

- [ ] **Step 4: Gate が通ることを確認**

Run: `cmake --build build -j"$(nproc)" && ctest --test-dir build -R s2_s3_euler_gate --output-on-failure`
Expected: `1/1 Test #2: s2_s3_euler_gate ... Passed`

- [ ] **Step 5: コミット**

```bash
git add programs/include/rans/flux/ausm_flux.hpp programs/src/flux/ausm_flux.cpp \
        programs/include/rans/flux/inviscid_flux.hpp programs/src/flux/inviscid_flux.cpp \
        programs/CMakeLists.txt programs/tests/gates/s2_s3_euler_gate.cpp
git commit -m "feat(flux): implement AusmFlux as Liou 2006 AUSM+-up

- 将来拡張枠スタブを実体化（ausm_flux.hpp/.cpp 1対1、roe_flux と同型 2-pass 並列）。
- Gate s2_s3_euler_gate に AUSM 逆対称・負状態拒否・自由流厳密保存（非周期/周期）。
- 本番既定は変更なし。"
```

---

### Task 2: Gate 精度・低マッハ・静止接触・超音速極限ケース

**Files:**
- Test: `programs/tests/gates/s2_s3_euler_gate.cpp`（新セクション「5. AusmFlux 定義特性と精度」を既存 §4 の後に追加）

**Interfaces:**
- Consumes: Task 1 の `AusmFlux` / `AusmParams`、既存 §4 のハーネス関数・ヘルパー（`total_conserved`、Sod 初期化、advected-sine 初期化、`SspRk2Integrator`、`UniformTimeTerm`）

- [ ] **Step 1: 静止場・一様速度の定義特性ケースを書く（Review Focus 2・3。2026-11-20 人間承認の基準訂正済み）**

(a) 完全静止一様（両側 `v=0, p=101325, ρ=1.225`）、面法線 x・面積 1 で `evaluate_single`:
  質量流束 `F.mass == 0.0`（厳密ゼロ）、運動量 x `F.mx == p·area`（相対 1e-13）。`M̄=0` でも `f_a` 下限で除算安全（Review Focus 2）
(b) 一様速度平衡（両側同一 `v=(30,0,0)`・`Δp=0`、面積 0.5）: 質量流束 == `ρ·v_n·area`（相対 1e-13）。
    亜音速で `Ma⁺+Ma⁻ = M`・連成項は `Δp=0` で静まり、対流が厳密に通る（AUSM⁺ᵘᵖ の低マッハ整合の検証）
(c) 静止接触（`ρ_L=1, p_L=1` / `ρ_R=0.125, p_R=0.1`、法線 x・面積 1）: 面圧 `p̄=(p_L+p_R)/2`（絶対 1e-15）、
    質量流束が Liou 2006 の連成閉形式 `C·ρ_L·[−2Kp·max(1−σM̄²,0)(p_R−p_L)/(f_a(ρ_L+ρ_R)C²)]·area` と
    1e-12 相対で一致（符号は高圧→低圧）、反転入力 `F(qR, qL, −n)` の全成分が逆符号同値（1e-13）。
    注: v=0・Δp≠0 で質量流束が非ゼロなのは AUSM⁺ᵘᵖ の設計（FEST-3D・SU2 と突合済み）

- [ ] **Step 2: 超音速極限ケースを書く（Review Focus 4）**

`M_L=2.5, M_R=1.8`（`M̄>1`・a=1 無次元状態）の跳躍で、`AusmParams{.Kp=0.0}` の `AusmFlux`（=連成項オフの AUSM+ 極限）の質量流束と既定 `Kp=1/4` の質量流束がビット一致（`max(1−σM̄²,0)` が厳密 0 になることの直接検査。公式の再実装を避け、部品差分で検証）。

- [ ] **Step 3: Sod 保存 + M=0.1 2 次精度 + M=1e-3 健全性ケースを書く**

既存 §4（LowMachRoe 用）の 3 ケースを `AusmFlux` に置き換えてミラーする:
1. Sod 型 Riemann + `SspRk2Integrator` 10 step → 全保存量 `1e-13` 相対保存
2. 滑らか M=0.1 音波（MUSCL κ=1/3 + VenkatakrishnanLimiter、既存と同じ格子 2 段加密）→ 観測次数 `p_obs >= 1.9`
3. 低マッハ音波: M=1e-3 の声学波（振幅 eps=1e-3・nx=64・MUSCL+VK）、dt 固定 **0.005・dx/a0**・100 step → `!aborted`、全有限、かつ `‖p−p∞‖∞ <= 2 ×` 初期振幅。`AusmFlux` を `AusmParams{.M_coaf = 1e-3}` で生成し、`M_coaf` の境界（M̄==M_coaf）での連続性を兼ねる。**実測（2026-11-20）**: 圧力拡散項 Mp∝1/f_a の明示安定包絡が dt ∝ f_a・dx²（音響 CFL よりはるかに小。CFL 0.015 で発散・CFL 0.005 で安定）→ dt は包絡内。docs 記録対象

- [ ] **Step 4: 接触線解像度の参考出力（合否なし）**

Sod を t=0.2 s まで SspRk2・dt 固定（λmax≈564 m/s に対し CFL 0.2）で進め、接触周辺の密度断面プロファイルの跳び幅セル数（`|Δρ| > 0.5max|Δρ|` のセル数）を Roe と並べて印字する。帯幅自体には合否を付けない（参考）。進行の `!aborted` はソルバ健全性として検査する。

- [ ] **Step 5: Gate 実行して合格確認・コミット**

Run: `ctest --test-dir build -R s2_s3_euler_gate --output-on-failure` → Expected: `Passed`

```bash
git add programs/tests/gates/s2_s3_euler_gate.cpp
git commit -m "test(gates): AUSM+-up 定義特性・2次精度・低マッハ健全性を Gate 化

- 2a 完全静止一様の質量流束厳密ゼロ / 2b 一様速度平衡 ṁ=ρvS / 2c 静止接触の圧力拡散閉形式
  （2b・2c は人間承認済みの基準訂正版）、超音速極限の連成項ゼロ、Sod 保存、M=0.1 p_obs>=1.9、
  M=1e-3 音波の非発散。接触線解像度は参考出力（合否なし）。"
```

---

### Task 3: ファクトリ配線（flat_plate_main / perf_bench / blasius_verification）

**Files:**
- Modify: `programs/main/flat_plate_main.cpp`（`--flux` 分岐 ~117-121 行、`ausm` 追加・usage 文字列更新）
- Modify: `programs/tests/verification/perf_bench.cpp`（`make_flux` ~153-156 行に `if (mode == "ausm") return std::make_unique<AusmFlux>();`、`#include "rans/flux/ausm_flux.hpp"`）
- Modify: `programs/tests/verification/blasius_verification.cpp`（`make_flux` ~53-58 行に同分岐、`#include` 追加）

**Interfaces:**
- Consumes: Task 1 の `AusmFlux`
- Produces: 3  executable での `--flux ausm` 選択肢。既定値（`l2roe` / `roe`）は不変

- [ ] **Step 1: 3 ファクトリへ `ausm` 分岐を追加**（各所 1〜2 行 + include + usage/ヘルプ更新。既存の `--mach-cut` 等の流束パラメータは AUSM では無視でよいが、usage に「ausm は mach_cut 無効」と 1 行コメント）

- [ ] **Step 2: ビルド + 全 suite 1 回**

Run: `cmake --build build -j"$(nproc)" && ctest --test-dir build`
Expected: `100% tests passed out of 8`

- [ ] **Step 3: スモーク実行（合否なし・非有限が出ないことだけ見る）**

```bash
./build/perf_bench --mode newton --nx 48 --ny 36 --warm 10 --steps 3 --repeats 1 \
  --flux ausm --recon muscl_va --out /tmp/opencode/ausm_smoke.json
python3 -c "import json; d=json.load(open('/tmp/opencode/ausm_smoke.json')); print(d['residual_l2_last'], d['ms_per_unit'])"
```
Expected: 残差・ms/step ともに有限（NaN/Inf なし）

- [ ] **Step 4: コミット**

```bash
git add programs/main/flat_plate_main.cpp programs/tests/verification/perf_bench.cpp \
        programs/tests/verification/blasius_verification.cpp
git commit -m "feat(cli): wire --flux ausm into flat_plate_main, perf_bench, blasius_verification

- 既定（roe / l2roe）は不変。mach_cut は AUSM で無効。"
```

---

### Task 4: Blasius 参考計測 + docs 記録

**Files:**
- Create: `results/S5/ausm/`（計測 JSON。Git 登録しない）
- Modify: `docs/s5_implementation.md`（追記セクション）
- Modify: `STATUS.md`（部品棚の 1 行）

**Interfaces:**
- Consumes: Task 3 の `--flux ausm`
- Produces: 参考数値（本番既定 L2Roe と比較表）。合否判定は行わない

- [ ] **Step 1: 参考計測 2 本（1 回ずつ）**

```bash
# 本番構成 Blasius（既定 grid_seq + newton）で l2roe と ausm の比較（参考）
./build/blasius_verification --flux l2roe --out results/S5/ausm/blasius_l2roe_ref.json
./build/blasius_verification --flux ausm  --out results/S5/ausm/blasius_ausm.json
# 128×96 新ton 本番流路の ms/step
taskset -c 18-23,42-47 ./build/perf_bench --mode newton --nx 128 --ny 96 --warm 20 --steps 5 \
  --gmres-max 120 --repeats 2 --flux ausm --recon muscl_va --out results/S5/ausm/perf_ausm128.json
```
（`blasius_verification` の出力フラグは `--out` で確認済み。既存 `l2roe` 既定の実行済み JSON が手元にあれば再実行せず流用可）

- [ ] **Step 2: `docs/s5_implementation.md` へ記録**

セクション「2026-11-20: AusmFlux（AUSM⁺ᵘᵖ）部品追加」に、仕様・Gate 合格結果、Blasius 比較は**参考値（合否なし）**であることを明示した表（d1_cf / p_obs / 残差 history と ms/step）、`M_coaf` 感度の気づき、再現コマンドを書く。

- [ ] **Step 3: `STATUS.md` の部品棚行へ追記**

「数値流束: Roe / L2Roe / Rusanov / Central / **AUSM⁺ᵘᵖ（2026-11-20、Gate pass・本番既定は l2roe 維持）**」の 1 行。

- [ ] **Step 4: コミット + push**

```bash
git add docs/s5_implementation.md STATUS.md
git commit -m "docs: record AUSM+-up flux addition with Blasius reference numbers

- Gate 合格（s2_s3_euler_gate）。Blasius 比較は参考値で合否判定なし。
- 本番既定 l2roe 維持。計測 JSON は results/S5/ausm/（非登録）。"
git push origin s5-dev
```

---

## 自己レビュー結果（本書作成時に実施）

- Spec 網羅: 設計書の Gate 1–10 → Task 1（1,3,4,5,9 + Review Focus 5）/ Task 2（2,6,7,8,10）に分散して対応。目標の配線・参考計測 → Task 3/4。非目標（本番既定変更なし・素 AUSM+ 実装なし）は全タスクで明示遵守。
- 型整合: `AusmParams` / `AusmFlux` シグネチャは Task 1 Interfaces が正本で Task 2–4 の参照と一致。
- 粒度: 各 Step は 1 行為 + 確認可能結果。算法ブロックは署名とテストが決めていない部分のみ（AUSM 多項式の係数）。
