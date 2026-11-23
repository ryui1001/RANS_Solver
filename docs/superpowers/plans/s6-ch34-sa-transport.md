# S6 3 章＋4 章（乱流輸送系骨格＋SA 実装）Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** 平均流 5×5 離散を一切変更せず、スカラー n 本（**記憶 layout は n=2 対応〔スカラー主〕、輸送 step は現状スカラー 0 のみ**）の乱流輸送系を既存ソルバに載せ、SA 1 式モデルを `s6_sa_gate` 通過まで実装する。

**Architecture:** 分離解（design.md D1）。乱流場 `TurbField` を新設し、対流（1 次上流）・拡散（LS 勾配＋算術面平均）・源項（SA のみ新設、破壊項は陰線形化）をスカラー部品として組み立て、線形ソルバは既存 LU-SGS の sweep 構造を double へ置き換えたスカラー版。閉包は `TurbulenceModel` 注入のまま（`SaModel` が `TurbField` を参照して `mu_t` を出すので `ViscousTerm` は不変）、外側連成は `CoupledSolver` が平均流 run と輸送 step を往復する。

**Tech Stack:** C++20（`rans::`）、既存 `rans_solver_lib`、Gate は `int main` + `GATE_CHECK` 様式、CMake 明示列挙。

**Spec:** `openspec/changes/s6-turbulence-2d/design.md`（D1〜D9）・`openspec/changes/s6-turbulence-2d/tasks.md` §3〜§4・方針記録 `docs/s6_implementation.md`。SA 式・定数の一次資料は `datasets/knowledge/tmr_equations/temp1.tex`（根拠 PDF: knowledge 001/002/007、`datasets/knowledge/tmr_pages/README.md` §3 の Pr_t=0.90）。

## Global Constraints

- 平均流 5×5 離散（`block_linalg.*` / `newton_preconditioner.*` / `line_sgs_preconditioner.*` の `M5` 44 箇所）と `ViscousTerm` の `mu_t_/mu_eff_` 配線より下流（BC・前処理器・スペクトル半径）を**変更しない**（D1）。既存閉包コードへ入れてよい変更は **T6 の `compute_eddy_viscosity` への `grad_v` 追加 1 箇所のみ**（Ω 計算に必要。`LaminarModel` の挙動は不変）。
- **層流既定の出力はビット一致**。`LaminarModel` 既定の `ctest`・`blasius_verification` がそのまま回帰ゲートになる（既定を層流に保つ）。
- 負値対策は**クリップ形 1 種類のみ**（D4・4.3）。負許容形を併置しない、実行時切替を作らない。
- SA 定数は `temp1.tex` から逐語: `c_b1=0.1355`, `σ=2/3`, `c_b2=0.622`, `κ=0.41`, `c_w1=c_b1/κ²+(1+c_b2)/σ`, `c_w2=0.3`, `c_w3=2`, `c_v1=7.1`, `c_t3=1.2`, `c_t4=0.5`。乱流熱伝導 `κ_t = c_p·μ_t/Pr_t`、`Pr_t=0.90`（tmr_pages README §3）。式番号・出典をコメントへ対応付ける（4.1）。
- 壁距離は `WallDistanceField` を唯一の供給元とし、閉包・源項組立前に `check_all_defined()` を 1 回通す（sentinel `-1.0` を源項へ混ぜない。tasks.md 2.4）。
- 対流の高次化（Upwind4 スカラー版）は今回の段階では**行わない**。1 次上流で受け、空間次数目標は 5 章で人間相談（design.md Open Questions）。
- `programs/tests/criteria/turbulence_2d.toml` を変更しない。Gate は幾何・物理検査であり criteria 判定ではない。
- AGENTS 規約: `.hpp`/`.cpp` 1対1・1 ファイル 400〜500 行以内・冒頭 3 項目ヘッダ（役割／公開 API と数式／設計参照）・面・セルループ内に `if` 分岐を作らない（部品選択はループ外）。
- `datasets/`・`results/`・原本 PDF を git に追加しない。`git add -f` 禁止。コミットメッセージは自然な日本語（中文・ハングル混入なし。走査: `python3 /tmp/opencode/s6acq/check_jp3.py . <相対パス>` 指摘 0 件）。
- 検査基準（リポジトリ直下 `/home/inui/.local/share/opencode/worktree/775ca8/S6-Qwen`）:
  `bash programs/tools/scripts/build.sh` → `uvx --from cmake ctest --test-dir build --output-on-failure`（11/11 → 12/12 → 13/13）→ `bash programs/tools/scripts/test_python.sh -q`（既知失敗は `programs/tests/verification/test_checksums_format.py` の 3 件のみ）→ 変更・新規 .cpp の clang-tidy の新規指摘 0 件（リポジトリ全体の baseline は大きい（実測 148 件）ため基準にしない。判定は差分ファイル単位。uvx 環境の `omp.h` 未解決は許容）。

## Review Focus

1. **層流既定の無変更**: 乱流場を注入しない実行（既定）で `mu_eff` 以降の出力が 1 ビットも変わらないこと。期待: 既存 ctest 全通過＋Blasius JSON の一致（T4・T5 で固定）。
2. **ν̂≡0 不動点（conformability）**: 均一流＋ν̂=0 初期＋入口強制なしで、輸送 step を何度繰り返しても ν̂ が機械精度（1e-14 相対）で 0 のまま。源項の捏造生産がないことの検査（T6・T9 で固定）。
3. **負 ν̂ を閉包へ渡さない**: 輸送 step 直後にクリップし、`mu_t = ρν̂f_v1 ≥ 0` が常に成立。負値が `mu_eff`・前処理器・BC まで到達しないこと（T7 で固定）。
4. **壁距離 sentinel の混入**: 未定義壁距離（`-1.0`）の格子で `SaModel` 構築時（組立前）に `SolverError` となり、`1/d²` に sentinel が渡らないこと（T6 で固定）。
5. **外側ループの非収束を隠さない**: `max_outer` 到達時は `converged=false` と輸送残差履歴を報告する。例外でも黙った pass でもない（T4 で固定）。

---

### Task 1: TurbField・スカラー LS 勾配・輸送 Gate 骨格（tasks 3.1/3.2）

**Files:**
- Create: `programs/include/rans/turb/turb_field.hpp`、`programs/src/turb/turb_field.cpp`
- Modify: `programs/include/rans/grad/gradient_evaluator.hpp`、`programs/src/grad/gradient_evaluator.cpp`（`LeastSquaresGradient` へスカラー 1 本版を追加）
- Create: `programs/tests/gates/s6_turb_transport_gate.cpp`
- Modify: `programs/CMakeLists.txt`（lib ソース列 `:29-68` に 2 行、gate foreach `:93` に `s6_turb_transport_gate`）

**Interfaces:**
- Consumes: `build_ls_stencils(mesh)`（`grad/ls_stencil.hpp:41`）、`LsStencil{neighbours, offsets, inv(9), rank}`
- Produces:

```cpp
// turb_field.hpp — n 本スカラー場（スカラー主: values[s*n_cells + c]。2026-11-23 裁定:
// scalar(s) が連続 span を返す契約と両立するこちらを正本とする。元記述のセル主は span と両立しない）。
// n=2 記憶 layout（スカラー主）の本体。輸送 step は現状スカラー 0 のみ。
class TurbField {
 public:
  void resize(std::size_t n_cells, int n_scalars);   // 0 埋め。n_scalars ∈ {0,1,2}（それ以外は SolverError）
  int n_scalars() const;
  std::size_t n_cells() const;
  std::span<double> scalar(int s);                   // 連続 n_cells。範囲外 s は SolverError
  std::span<const double> scalar(int s) const;
  void clip_min(int s, double floor);                // クリップ形のみ（D4）。values = max(values, floor)
  double max_chi(std::span<const double> nu) const;  // max ν̂/ν（異常値検知用。nu<=0 のセルは SolverError）
};
// gradient_evaluator.hpp 追加（LeastSquaresGradient のメンバ）:
//   既存 Primitive 4 本と同じ stencils_・同じ丸め順でスカラー 1 本の勾配を出す。
void compute_scalar_gradients(std::span<const double> q, std::span<double> grad3) const;
```

- Gate 様式は `s6_field_dump_gate.cpp` に倣う（`GATE_CHECK` / `report(name)` / `--json <path>` / 末尾 `s6_turb_transport_gate: ALL PASS` / exit 0、`SolverError` catch で exit 1）。
- **tasks 3.2 の統合について（設計判断）**: `ResidualWorkspace` は変更せず、`TurbField` を独立部品として保持し、driver が `Solver` 構築と同じ箇所で `resize` する（分離解 D1。平均流の確保・破棄手順その物には手を入れない）。この対応は本計画書の Task 9 の driver 配線で完成する。

- [ ] **Step 1**: Gate を書く（この時点でビルド不可＝RED）。ケース: `field_resize_zero_fill`（resize 後全 0・`n_scalars()==2`）、`field_scalar_span_layout`（`scalar(1)[c]` が `values[c*2+1]` と同一ポインタ／`clip_min(0,0)` がスカラー 1 を触らない）、`field_max_chi`（既知配列で `max_chi` が期待値）、`field_invalid_rejected`（`n_scalars=3` と範囲外 `s` で `SolverError`）、`scalar_gradient_linear_exact`（一様直交格子で `q = 2x − 3y + 1` → 勾配 `(2,−3,0)` を 1e-12、`q` 定数 → 勾配 0 を機械精度）
- [ ] **Step 2**: `bash programs/tools/scripts/build.sh` → 失敗確認（RED）
- [ ] **Step 3**: `TurbField`・`compute_scalar_gradients`・Gate を実装。`compute_scalar_gradients` は `gradient_evaluator.cpp:26-61` の Primitive 版と同じ `stencils_`・同じ `inv` 適用順（`grad3[3c+k] = Σ inv[k*3+j]·Σ Δq·offsets[j]`）で書く
- [ ] **Step 4**: `bash programs/tools/scripts/build.sh && uvx --from cmake ctest --test-dir build --output-on-failure` → **12/12**（`s6_turb_transport_gate` 含む）
- [ ] **Step 5**: 混入走査 0 件を確認しコミット: `feat(s6): 乱流場 TurbField とスカラー最小二乗勾配・輸送 Gate の骨格`

### Task 2: スカラー対流・拡散組み立てとスカラー LU-SGS（tasks 3.1）

**Files:**
- Create: `programs/include/rans/turb/scalar_transport.hpp`、`programs/src/turb/scalar_transport.cpp`
- Create: `programs/include/rans/turb/scalar_line_sgs.hpp`、`programs/src/turb/scalar_line_sgs.cpp`
- Modify: `programs/tests/gates/s6_turb_transport_gate.cpp`（ケース追加）、`programs/CMakeLists.txt`（lib 2 行）

**Interfaces:**
- Consumes: `TurbField`（T1）、`compute_scalar_gradients`（T1）、`FaceGeom{owner, neighbour, area_vec, area, d_owner, d_neighbour}`（`mesh.hpp:20-28`）、`Primitive{rho,u,v,w,p,T,a}`
- Produces:

```cpp
// scalar_transport.hpp
struct TransportCellContext {   // 源項フックへ渡すセル量（T6 の SaModel が消費）
  double nu_hat, d_wall, nu, rho, omega, grad_nu_hat2;
};
class TransportSource {         // 源項の差し替え口（ループ外で 1 回束縛）
 public:
  virtual ~TransportSource() = default;
  // s_out = 生成 + c_b2/σ·|∇ν̂|² の明示寄与（残差加算）。**破壊項を s_out に含めない**。
  // d_implicit_out = 破壊項の陰線形化係数 Λ ≥ 0（残差へ +Λ·ν̂_new、対角へ +Λ）。
  // 破壊項は陰項 −Λ·ν̂_new で完全に表現する（2026-11-24 裁定。元記述の「生成 − 破壊」は
  // s_out の破壊の主項と対角の +Λφ で定常不動点で破壊を二重計上し、
  // 有効源が P − 2×(破壊の主項) になる（D は Eq.(1) の括弧全体を指す）。
  // 発見経緯は台帳 Task 7 参照。陰化の対照テストが原理的に成立しなかったのが兆候）
  virtual void evaluate(const TransportCellContext& ctx,
                        double& s_out, double& d_implicit_out) const = 0;
};
struct ScalarTransportSpec { double cfl = 5.0; int line_sweeps = 2; };
class ScalarTransport {
 public:
  ScalarTransport(const Mesh& mesh, const IdealGas& gas, const WallDistanceField& dist);
  void set_source(const TransportSource* src);   // nullptr = 源項なし
  void set_bc(const class TurbBcSet* bc);        // nullptr = 全境界 preserve（T3 で実装）
  // 陰 Euler 1 step。dt_c = cfl·V_c/(Σ_f|u_f·n_f|A_f + Σ_f (ν+ν̂_f)/σ·A_f/δ_f)、δ_f=d_owner+d_neighbour
  // （対流寄与は ρ なし。2026-11-23 裁定: ν̂ の CFL は速度基準。流束の mdot_f は ρ 付きのまま）。
  // 対流は 1 次上流（mdot_f = ρ_f ū_f·ΔS_f、面値は算術平均）、拡散は 2 点面差分 coef·(ν̂_n−ν̂_o)
  // （2026-11-23 裁定: 残差と LU-SGS 線形化で同一作用素とする。元記述の「LS 勾配の算術面平均」は
  // 陰化と不整合になるため不採用。LS 勾配は源項の |∇ν̂|² のみに使う）。
  // step 直後に clip_min(0.0)（クリップ形のみ・D4）。
  // （2026-11-23 Task 4 での観測・裁定: 既定 cfl=5 では面別対流 CFL が約 cfl/2 で、
  // 非一様摂動に対し 2 sweep の対称 GS が発散し得る。Task 9（--turb sa 平板）は対流優勢で
  // 必ず当たるため、Task 9 着手前にスカラー LU-SGS の sweep 分割を修正し、一様流 u=100 の
  // Gate ケースで有界性を示すこと。暗黙作用素 A=D+L+U その物は変えない（分割のみ変更））
  void step(TurbField& field, std::span<const Primitive> prim,
            std::span<const double> mu_mol, const ScalarTransportSpec& spec);
  // 体積重み L2（workspace.cpp:137-156 と同じ重み・スカラー版）。収束判定が読む。
  std::vector<double> residual_l2(const TurbField& field, std::span<const Primitive> prim,
                                  std::span<const double> mu_mol) const;
};
// scalar_line_sgs.hpp — lusgs_integrator.cpp:199-240 の forward/backward sweep 構造を
// M5 → double へ置き換えたもの。隣接列挙は build_ls_stencils と同一順。
class ScalarLineSgs {
 public:
  explicit ScalarLineSgs(const Mesh& mesh);
  // (D+L)x=rhs → (D+U)x=Dx* を sweeps 回。lower/upper はセル別・stencil 隣接順の凍結係数。
  void solve(std::span<const double> diag, std::span<const double> rhs,
             const std::vector<std::vector<double>>& lower,
             const std::vector<std::vector<double>>& upper,
             std::span<double> x, int sweeps) const;
};
```

- [ ] **Step 1**: Gate ケースを追加（RED）: `uniform_field_zero_residual`（一様流＋一様 ν̂＋内部面のみ → 対流・拡散残差が機械精度 0）、`linear_field_diffusion_exact`（一様直交格子・ν 一定・流束 0 で線形 ν̂ → 拡散残差 1e-10 以内）、`decay_uniform_implicit`（源項フックに `s=0, d=Λ` を与え単一値場を 1 step → `ν̂_new = ν̂_old/(1+Λ·dt_c)` に 1e-12）、`line_sgs_diag_dominant`（対角優位の合成連立を solve → 残差 1e-12）
- [ ] **Step 2**: ビルドして失敗確認（RED）
- [ ] **Step 3**: 実装。対流・拡散・源項の面／セルループは 1 本ずつ（`TransportSource*` の仮想呼び出しはセルループ内だが**モデル選択の分岐はループ外**＝nullptr チェックは組み立て前に 1 回。ループ内は `src_->evaluate(...)` のみ）。境界面は T3 まで `face_value = owner 値`（preserve 固定）
- [ ] **Step 4**: `ctest` → 12/12
- [ ] **Step 5**: 混入走査 0 件・コミット: `feat(s6): スカラー対流・拡散の組み立てとスカラー LU-SGS を追加`

### Task 3: 乱流スカラーの境界条件セット（tasks 3.1 の境界 API）

**Files:**
- Create: `programs/include/rans/turb/turb_bc.hpp`、`programs/src/turb/turb_bc.cpp`
- Modify: `programs/src/turb/scalar_transport.cpp`（`set_bc` の実配線）、`programs/tests/gates/s6_turb_transport_gate.cpp`、`programs/CMakeLists.txt`（lib 1 行）

**Interfaces:**
- Consumes: `BoundaryPatch`（`mesh.hpp:34`）の patch 名、`FaceGeom`、`TurbField`
- Produces:

```cpp
// turb_bc.hpp — 既存 BoundaryCondition（平均流 5 変数）とは並設の、スカラー専用 BC。
class TurbBc {
 public:
  virtual ~TurbBc() = default;
  // 境界面の外部側値。interior = owner セル値、nu = owner セルの分子動粘性係数。
  virtual double face_value(double interior, double nu) const = 0;
};
class TurbBcSet {   // patch 名 → BC。未登録 patch は preserve（face=interior）
 public:
  void add(std::string patch_name, std::unique_ptr<TurbBc> bc);  // 同名再登録は SolverError
  const TurbBc* find(std::string_view patch_name) const;         // 未登録は nullptr
};
class TurbWallZeroBc final : public TurbBc { ... };      // 0
class TurbInletRatioBc final : public TurbBc {           // ratio·ν（既定 ratio=3.0）
 public: explicit TurbInletRatioBc(double ratio = 3.0);
};
class TurbPreserveBc final : public TurbBc { ... };      // interior
```

- [ ] **Step 1**: Gate ケース追加（RED）: `bc_wall_zero` / `bc_inlet_ratio`（ν=2 → 6.0）/ `bc_preserve`、`bc_set_lookup`（未登録 patch は nullptr・同名再登録は `SolverError`）、`bc_inlet_upwind`（1×N 直交メッシュ・入口 face で `mdot<0` のとき BC 値が対流流束へ使われ、owner セル残差の符号が期待どおり）
- [ ] **Step 2**: 失敗確認（RED）
- [ ] **Step 3**: 実装。`ScalarTransport` の境界面処理は「patch 名 → `find()` → face_value」を**面マスタ構築時に 1 回**解決し、step 内ループは解決済み face 値配列を読むだけ（ループ内 `find()`／文字列比較禁止）
- [ ] **Step 4**: `ctest` → 12/12
- [ ] **Step 5**: 混入走査 0 件・コミット: `feat(s6): 乱流スカラーの境界条件セット（壁 0・入口固定・保存）を追加`

### Task 4: CoupledSolver 外側連成ループと閉包配線（tasks 3.3/3.4）

**Files:**
- Create: `programs/include/rans/solver/coupled_solver.hpp`、`programs/src/solver/coupled_solver.cpp`
- Modify: `programs/tests/gates/s6_turb_transport_gate.cpp`、`programs/CMakeLists.txt`（lib 1 行）

**Interfaces:**
- Consumes: `Solver::run(StateField&, const StepControl&) -> StepReport`（`solver.hpp:28`）、`ScalarTransport`（T2/T3）、`TurbField`、`TurbulenceModel` 注入（`ViscousTerm` コンストラクタ `viscous_term.hpp:30-32`）
- Produces:

```cpp
// coupled_solver.hpp
struct OuterControl { int max_outer = 20; double transport_rel_tol = 1e-3;
                      int transport_steps_per_outer = 20; };
struct CoupledReport { StepReport mean_flow; std::vector<double> transport_l2;
                       int outer_iterations = 0; bool converged = false; };
class CoupledSolver {
 public:
  CoupledSolver(Solver& mean_flow, ScalarTransport& transport);
  // 外側: 平均流 run（mu_t は残差評価ごとに現在の ν̂ から再計算される既存配線）→
  // 輸送 step × transport_steps_per_outer（平均流凍結）→ 両残差で収束判定。
  // 収束条件: 平均流収束済み かつ |L_k − L_{k−1}|/max(|L_1|, ε) < transport_rel_tol。
  // （2026-11-23 裁定: 分母は初回外側反復の残差 L_1。前回値を分母にすると残差の
  // 幾何減衰で変化率がほぼ定数になり判定が機能しない）
  // field.n_scalars()==0 は平均流のみ（層流パス）。収束しなくても例外は投げず
  // converged=false と履歴を返す（Review Focus #5）。
  CoupledReport run(StateField& states, TurbField& field,
                    const StepControl& mean_ctrl, const OuterControl& outer);
};
```

- 閉包配線の検証は Gate 内テスト部品として `FieldNuTModel final : public TurbulenceModel`（保持 span へ `mu_t = k·ρ·ν̂`、`kappa_t = 0` を書く。製品コードにしない）を使い、`ViscousTerm::accumulate` → `EquationSystem::cell_mu_eff()` までを合成メッシュで通す
- [ ] **Step 1**: Gate ケース追加（RED）: `closure_mu_eff_bitexact`（`FieldNuTModel` で `mu_eff[c] == mu_mol[c] + k·ρ·ν̂[c]` を全セル 1e-15 以内＋同一入力の 2 回評価がビット一致）、`laminar_passthrough_bit_identical`（`n_scalars()==0` の `CoupledSolver::run` の `states` が素の `Solver::run` と**ビット一致**、`transport_l2` は空）、`coupled_test_model_converges`（合成源項で `converged==true`・`transport_l2` が単調減少）、`coupled_not_converged_honest`（`max_outer=1` → `converged==false`・履歴 1 件・例外なし）
- [ ] **Step 2**: 失敗確認（RED）
- [ ] **Step 3**: 実装。`StepReport` の収束フィールドは `solver.hpp` の実型に従う（読まずに発明しない）
- [ ] **Step 4**: `ctest` → 12/12
- [ ] **Step 5**: 混入走査 0 件・コミット: `feat(s6): CoupledSolver 外側連成ループと閉包への乱流場配線を追加`

### Task 5: 3 章回帰（tasks 3.5）

**Files:**
- Modify: `docs/s6_implementation.md`（新節「3 章 乱流輸送系骨格（2026-11-23）」）
- Modify: `STATUS.md`（S6 節の現在状態更新。100〜150 行以内運用）

- [ ] **Step 1**: `bash programs/tools/scripts/build.sh && uvx --from cmake ctest --test-dir build --output-on-failure` → **12/12**
- [ ] **Step 2**: `bash programs/tools/scripts/test_python.sh -q` → 既知 3 件のみ fail
- [ ] **Step 3**: Blasius 検証を再実行（約 85 分・background で可）: `./build/blasius_verification --acceptance --no-field --steps 300 --out results/S6/blasius_regression.json`
- [ ] **Step 4**: `results/S6/blasius_regression.json` と `results/S5/blasius.json` を比較（`steps`・`ratio`・`bc_max`・`e_max_u`・`e_max_cf`・格子収束次数）。層流パス不変なので**完全一致**を期待。違う場合は数値をいじらず差分をそのまま記録し DONE_WITH_CONCERNS で報告
- [ ] **Step 5**: `docs/s6_implementation.md` へ新節（構成・ファイル一覧・Gate 12 件のケース表・Blasius 比較表と再現コマンド）を書き、`STATUS.md` の S6 節へ「3 章完了・次は 4 章」を 1 行追記（他 Stage の事実・criteria 判定は書き換えない）
- [ ] **Step 6**: 混入走査 0 件・コミット: `test(s6): 3 章回帰（層流既定ビット一致・Blasius 再実行）の記録`

### Task 6: SA 閉包と源項（tasks 4.1）＋ s6_sa_gate 開始

**Files:**
- Create: `programs/include/rans/turb/sa_model.hpp`、`programs/src/turb/sa_model.cpp`
- Create: `programs/tests/gates/s6_sa_gate.cpp`
- Modify: `programs/include/rans/model/turbulence_model.hpp`、`programs/src/model/turbulence_model.cpp`、`programs/src/terms/viscous_term.cpp:78`（`compute_eddy_viscosity` へ `grad_v` 追加。Global Constraints の唯一の既存閉包変更）
- Modify: `programs/CMakeLists.txt`（lib 1 行、gate foreach に `s6_sa_gate`）

**Interfaces:**
- Consumes: `TransportSource`（T2）、`WallDistanceField::at()/check_all_defined()`（`wall_distance.hpp:46-92`）、`IdealGas` の cp アクセサ（`ideal_gas.hpp` を読んで使用。発明しない）
- Produces:

```cpp
// turbulence_model.hpp — 既存仮想関数に grad_v を追加（Ω 計算に必要。呼び出し元は viscous_term.cpp:78 の 1 箇所、
// LaminarModel は新引数を無視して挙動不変。T4 の Gate 内 FieldNuTModel もこの新署名に追従させる）:
virtual void compute_eddy_viscosity(
    const Mesh& mesh, const IdealGas& gas, std::span<const Primitive> prim,
    std::span<const double> grad_u, std::span<const double> grad_v,
    std::span<const double> mu_mol,
    std::span<double> mu_t_out, std::span<double> kappa_t_out) const = 0;

// sa_model.hpp — 式対応は temp1.tex（TMR SA 頁 LaTeX）。コメントに出典式番号を書く。
class SaModel final : public TurbulenceModel, public TransportSource {
 public:
  SaModel(const TurbField& field, const WallDistanceField& dist);  // 構築時に dist.check_all_defined()
  // μ_t = ρ·ν̂·f_v1(χ)、χ = ν̂/ν（ν = mu_mol/ρ）。κ_t = c_p·μ_t/Pr_t。
  void compute_eddy_viscosity(const Mesh&, const IdealGas&, std::span<const Primitive>,
      std::span<const double> grad_u, std::span<const double> grad_v,
      std::span<const double> mu_mol,
      std::span<double> mu_t_out, std::span<double> kappa_t_out) const override;
  // Ŝ = Ω + ν̂·f_v2/(κ²d²)、P = c_b1(1−f_t2)Ŝν̂、D = [c_w1 f_w − c_b1/κ²·f_t2](ν̂/d)²
  // （2026-11-24 裁定: temp1.tex Eq.(1) の破壊括弧は f_t2 項つき。元記述の c_w1 f_w のみは
  // 一次資料と不一致。f_t2 は χ≈1 で 0.73 と無視できず、5 章の参照実装比較で誤差源になる。
  // 陰化は破壊の主項のみ: Λ = c_w1 f_w ν̂_old/d²。+c_b1/κ²·f_t2·(ν̂_old/d)² は生成側なので
  // 明示（ν̂_old 凍結）で s_out に加算し、対角には入れない）、
  // s_out = P + c_b1/κ²·f_t2·q + c_b2/σ·|∇ν̂|²（q=(ν̂_old/d)²。破壊の主項は s_out に入れない —
  // 陰項 −Λ·ν̂_new が全権表現。不動点で temp1.tex Eq.(1) と一致）、
  // Λ = c_w1 f_w ν̂_old/d²（f_w・ν̂_old は前反復凍結）。
  // Ω は grad_u/grad_v から 2D の |∂v/∂x − ∂u/∂y|（layout は gradient_evaluator.cpp:26-61 で確認）。
  // **Ŝ ≤ 0 のとき r = 0 とする**（r = ν̂/(Ŝκ²d²) の 0/0 回避。均一流+ν̂=0 で NaN を出さないため。
  // 根拠は tmr_pages の noteonrunning 趣旨・コメントに記録）。
  void evaluate(const TransportCellContext& ctx, double& s_out, double& d_out) const override;
  static double f_v1(double chi); static double f_v2(double chi); static double f_w(double r);
  static constexpr double kCb1 = 0.1355, kSigma = 2.0 / 3.0, kCb2 = 0.622, kKappa = 0.41;
  static constexpr double kCw2 = 0.3, kCw3 = 2.0, kCv1 = 7.1, kCt3 = 1.2, kCt4 = 0.5;
  static constexpr double kCw1 = kCb1 / (kKappa * kKappa) + (1.0 + kCb2) / kSigma;
  static constexpr double kPrT = 0.90;
};
```

- `grad_nu_hat2` 以外の context 値の供給（Ω・d_wall・nu・rho）は `ScalarTransport::step` 側が既に持つ（T2）。`SaModel` は `grad_u` span を `compute_eddy_viscosity` 経由で受け取る側のみ実装し、源項側は context を読むだけ
- [ ] **Step 1**: `s6_sa_gate.cpp` を書く（RED。様式は s6_turb_transport_gate と同一、`--json` 付き）。ケース: `sa_golden_values`（`f_v1(1)=1/(1+7.1³)`、`f_v2(1)`、`f_w(g)` を temp1.tex 式から Python で算出した定数リテラルへ 1e-14。定数算出コマンドを Gate ファイル冒頭コメントに残す）、`sa_mu_t_nonnegative`（ν̂≥0 任意配列 → `mu_t ≥ 0`・有限）、`sa_conformability_zero`（一様流・ν̂≡0・壁距離定義済み → `evaluate` の s・Λ が機械精度 0）、`sa_undefined_wall_distance_throws`（未定義壁距離の `WallDistanceField` で `SaModel` 構築時 `SolverError`）
- [ ] **Step 2**: 失敗確認（RED）
- [ ] **Step 3**: 実装（`temp1.tex` の式をコメント対応で。ループ内分岐なし＝`std::min`/`std::max` は可）
- [ ] **Step 4**: `ctest` → **13/13**
- [ ] **Step 5**: 混入走査 0 件・コミット: `feat(s6): SA 閉包と源項（生成・破壊・c_b2）を実装`

### Task 7: SA 破壊項の陰線形化・負値クリップ・CFL 下限実測（tasks 4.2/4.3）

**Files:**
- Modify: `programs/src/turb/sa_model.cpp`（Λ の凍結係数化が T6 で未完なら完成させる）、`programs/tests/gates/s6_sa_gate.cpp`
- Modify: `docs/s6_implementation.md`（CFL 実測表）

**Interfaces:**
- Consumes: `ScalarTransport::step`（T2・陰 Euler と clip_min 実装済み）、`SaModel::evaluate`（T6）
- Produces: なし（挙動の完成と実測記録）

- [ ] **Step 1**: Gate ケース追加（RED）: `sa_destruction_implicit_stable`（単一セル・d=2e-3・ν̂=1・流束 0 で `cfl=1e3` の大 dt を 10 step → ν̂ は有限かつ単調減少。明示処理版（Λ=0 のテスト用源項）は同じ dt で発散または負化することを確認し、陰化の効きをケース 2 本で対照）、`sa_clip_no_negative`（負へ押す合成源項でも step 後 `ν̂ ≥ 0`・`mu_t ≥ 0`）。**D4（クリップ 1 種類のみ）の遵守はゲートではなくレビュー検査**（`src/turb/` に負許容形・実行時切替が無いことを diff で確認）
- [ ] **Step 2**: 失敗確認（RED）
- [ ] **Step 3**: 実装。Λ の凍結は step 入口で ν̂_old から 1 回算す（T2 の `d_implicit_out` 経路）
- [ ] **Step 4**: CFL 下限の実測: 同一合成セルで `cfl ∈ {1, 5, 20, 100, 1000}` × 陰化 on/off の残差増大・発散を記録し、`docs/s6_implementation.md` の 4 章節へ表として書く（4.2「発散時の挙動」）。実測値のみ（推定を書かない）
- [ ] **Step 5**: `ctest` → 13/13・混入走査 0 件・コミット: `feat(s6): SA 破壊項の陰線形化と負値クリップ・CFL 下限実測`

### Task 8: SA の乱流境界条件（tasks 4.4）

**Files:**
- Modify: `programs/tests/gates/s6_sa_gate.cpp`
- Create: `programs/main/` 配下は変更しない（driver 配線は Task 9）

**Interfaces:**
- Consumes: `TurbBcSet`・`TurbWallZeroBc`・`TurbInletRatioBc(3.0)`・`TurbPreserveBc`（T3）
- Produces: `TurbBcSet make_sa_bc_set(const Mesh&)` は作らない（patch 名は呼び出し側の知識。Gate と driver が直接 `add` する）

- [ ] **Step 1**: Gate ケース追加（RED）: `sa_bc_wall_zero_face`（壁 patch の face 外部値が 0 → 壁接セルの拡散残差が ν̂>0 で符号正＝壁へ引かれる向き）、`sa_bc_inlet_ratio_3`（入口 patch・ν=1.5 → 外部値 4.5）、`sa_bc_farfield_preserve`（遠方・流出 patch の外部値が owner 値とビット一致）、`sa_flatplate_channel_smoke`（小直交チャネルメッシュ（自作 20×10・下面 wall・左 inlet・右/上 farfield）で CoupledSolver なしの輸送 step 20 回 → 全セル有限・壁接セル ν̂ < 入口 ν̂・単調性）
- [ ] **Step 2**: 失敗確認（RED）
- [ ] **Step 3**: 必要なら `ScalarTransport` の境界面マスタへ BC 解決済み値を流し込む配線を完成させる（T3 の仕組みの範囲内。新 API を増やさない）
- [ ] **Step 4**: `ctest` → 13/13
- [ ] **Step 5**: 混入走査 0 件・コミット: `feat(s6): SA の乱流境界条件（壁 0・入口 ν̂/ν=3・遠方保存）を配線`

### Task 9: s6_sa_gate 完成と flat_plate_main --turb sa（tasks 4.5）

**Files:**
- Modify: `programs/tests/gates/s6_sa_gate.cpp`（残ケース＋JSON 完成）
- Modify: `programs/main/flat_plate_main.cpp`（`--turb {laminar,sa}` オプション。既定 `laminar` は現行コードパスをそのまま通す）
- Modify: `programs/include/rans/turb/scalar_transport.hpp`、`programs/src/turb/scalar_transport.cpp`
  （2026-11-24 裁定: `sa_conservation_identity` はセル別残差が必要だが公開 API は `residual_l2`（L2 のみ）で検証不能。
  公開アクセサ `residual_cells()`（セル別残差を返す診断用。`residual_l2` はそれを再利用するようリファクタし、
  数式・既存挙動は不変）を追加する。恒等式の右辺（面正味流束）を Gate が独立計算するには流束ループの複写が
  必要になるため、必要なら診断用アクセサ `net_boundary_flux_sum()`（境界面流束の符号付き合計）も同じく追加してよい。
  Gate 内での流束組み立てループの再実装はロジック複写の缺陷として不採用。追加アクセサは診断専用と明記すること）
- Modify: `docs/s6_implementation.md`（4 章節の確定）、`STATUS.md`、`openspec/changes/s6-turbulence-2d/tasks.md`（3.1〜3.5・4.1〜4.5 のチェックと完了記録）

**Interfaces:**
- Consumes: 全 Task の成果物。`flat_plate_main` の既存 `WallDistance` 呼び出し（`flat_plate_main.cpp:167-168`）を `--turb sa` 時に共有する
- Produces: `--turb sa` 実行で `CoupledReport` の要約（外側反復数・輸送残差）を stdout に印字。`--field-out` 併用時は既存書式のまま（ν̂ 列の追加は**しない** — 5 章で相談）

- [ ] **Step 1**: Gate 残ケース追加（RED）: `sa_finite_after_coupled_run`（Task 8 のチャネルメッシュで CoupledSolver を 5 外側反復 → 全場有限）、`sa_chi_outlier_detected`（ν̂=1e6·ν を注入した場で `TurbField::max_chi > 3e4` を検知。閾値 3e4 は既知の落とし穴（スキル cfd-sa-turbulence））、`sa_conservation_identity`（任意の場で Σ_c R_c·V_c と（面正味流束＋源項合計）の恒等式が機械精度 — 組み立ての自己整合検査）、`sa_json_written`（`--json` 出力に gate 名・全ケース名・`ALL PASS` が揃う）。**final review 裁定（2026-11-24）**: `sa_input_guards`（final review 指摘のガード 3 件〔sweeps / ρ / 入口比〕）を追加し 16 ケース
- [ ] **Step 2**: 失敗確認（RED）
- [ ] **Step 3**: `flat_plate_main` に `--turb sa` を追加（`WallDistanceField` → `TurbField`（ν̂ 初期 = 3ν∞ 一様）→ `SaModel` → `ScalarTransport`（BC: plate=wall、inlet=ratio3、farfield/outflow=preserve）→ `CoupledSolver`）。既定 laminar は現行の `LaminarModel` 経路のまま 1 行も意味を変えない
- [ ] **Step 4**: `ctest` → **13/13**
- [ ] **Step 5**: 実機スモーク: `./build/flat_plate_main --nx 48 --ny 24 --steps 100 --turb sa` を走らせ、終了コード・外側反復数・最終残差・輸送残差・全場有限を記録（`results/S6/` へログ、git 非登録）。`--turb sa` なし実行の stdout が変更前と一致することも確認
- [ ] **Step 6**: `docs/s6_implementation.md` 4 章節（実装対応表: 式 ↔ temp1.tex ↔ 関数、CFL 実測表、スモーク実測、不採用=負許容形の理由）、`STATUS.md` S6 節、`tasks.md` §3〜§4 のチェック更新
- [ ] **Step 7**: 全検査（build → ctest 13/13 → test_python.sh 既知 3 件のみ → clang-tidy の新規指摘 0 件 → 混入走査 0 件）→ コミット: `feat(s6): s6_sa_gate 完成と flat_plate_main --turb sa 配線`

---

## 今回の明示的対象外（5 章ラウンドへ）

- 乱流 MMS・Couette/Poiseuille 極限・ZPG 平板の壁則適合（tasks 5.1〜5.4）。**MMS の空間次数目標は人間相談事項**（design.md Open Questions）
- `--field-out` への ν̂ 列追加（ダンプ書式バージョン変更を伴うため 5 章で決める）
- 対流の高次化（Upwind4 スカラー版）、SST（6 章以降）
