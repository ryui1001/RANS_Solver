// ============================================================================
// ① 役割 (Role):
//    汎用スカラー輸送方程式（SA / SST 等）の有限体積残差評価・陰的時間推進インターフェースを提供する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - rans::ScalarTransportSolver / ScalarTransportConfig / ScalarResidualDiagnostics
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §3.5, docs/roadmap.md §S6
// ============================================================================
#pragma once
// ============================================================================
// ① 役割 (Role):
//    乱流スカラー 1 本の対流・拡散・源項を組み立て、陰 Euler を 1 ステップ進める
//    部品。平均流 5×5 離散・ViscousTerm・ResidualWorkspace は変更しない（分離解 D1）。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - struct rans::TransportCellContext: 源項フックへ渡すセル量。
//    - class rans::TransportSource: evaluate(ctx, s_out, d_implicit_out)。
//      s_out は残差への明示加算、d_implicit_out は破壊項の陰係数 Λ（対角 +Λ）。
//    - struct rans::ScalarTransportSpec: cfl。LU-SGS は 1 sweep 固定（5 章 Step 6:
//      旧 line_sweeps>=2 は数学的に no-op だったため API から削除）。
//    - class rans::ScalarTransport: set_source / set_bc / step / residual_l2、
//      および診断・検証専用の residual_cells / net_boundary_flux_sum。
//      dt_c = cfl·V_c / (Σ_f |ū_f·ΔS_f| + Σ_f (ν_f+ν̂_f)/σ·A_f/(d_o+d_n))、
//      陰行列は 1 次上流の線形化のまま、対流の 2 次差分は deferred correction
//      ΔF = F2_conv − F1_conv として既知値（現反復の場から計算）で右辺へ載せる。
//      step() は増分量 LU-SGS を使う。陰行列へ入れた対角安定化 ½Σλ は、
//      右辺を rhs = Aφ − R₂ と暗黙に定義することで同じラグ項 ½Σλ(φ_o−φ_nb)
//      が打ち消され、線形系残差 R = rhs−Aφ は補正込み 2 次残差の −R₂ になる。
//      R=0 なら増分は厳密に零。
//      拡散は 2 点面差分 coef·(ν̂_n−ν̂_o)（LU-SGS 線形化と同一作用素）、
//      LS 勾配は源項の |∇ν̂|² と再構成の両方で使う。step 後に clip_min(0)（D4）。
//      クリップ発動数は step 末にブール加算で計測するだけ（解への影響なし・D4 は 1 形のみ）。
//      境界面は patch 名 → TurbBcSet::find() → face_value() を step 入口で 1 回解決し、
//      面ループ内には find()・文字列比較・分岐を置かない。未登録 patch は preserve。
//    - residual_l2: workspace.cpp:137-156 と同じ体積重みのスカラー版。補正込み残差を読む。
//    - residual_cells / net_boundary_flux_sum: 診断・検証専用（Gate の保存則収支検査）。
//      face_flux_at() の対流 2 次補正込みの残差を返す（1 次残差を読ませない）。
//      residual_cells[c] は prepare() 後の凍結係数で組み立てたセル別残差。
//      net_boundary_flux_sum は境界面流束の符号付き合計（内部面は active=1 で寄与しない）。
//      恒等式 Σ_c R_c = net_boundary_flux_sum + Σ_c V_c(Λ_c φ_c − s_c)。
//    - cell_balance(): 診断・検証専用。1 セルの離散収支を対流／拡散／明示源／陰源へ
//      分け、源項は TransportSourceTerms（生成・f_t2・勾配・破壊・Ŝ・f_v1…）で返す。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/superpowers/plans/s6-ch34-sa-transport.md Task 2 / Task 3
//    - openspec/changes/s6-turbulence-2d/design.md D1 / D2
// ============================================================================
#include <cstddef>
#include <memory>
#include <span>
#include <vector>

#include "rans/core/ideal_gas.hpp"
#include "rans/grad/gradient_bank.hpp"
#include "rans/grad/gradient_evaluator.hpp"
#include "rans/grad/ls_stencil.hpp"
#include "rans/mesh/mesh.hpp"
#include "rans/mesh/wall_distance.hpp"
#include "rans/turb/scalar_line_sgs.hpp"
#include "rans/turb/scalar_reconstructor.hpp"
#include "rans/turb/turb_field.hpp"

namespace rans {

class TurbBcSet;  // 乱流スカラー専用 BC セット（turb_bc.hpp）。set_bc の引数型。

struct TransportCellContext {
  double nu_hat = 0.0;
  double d_wall = 0.0;
  double nu = 0.0;
  double rho = 0.0;
  double omega = 0.0;
  double grad_nu_hat2 = 0.0;
  // セル添字（末尾に置くことで既存の 6 項集約初期化を壊さない）。
  // Gate のセル別明示源などから参照する。
  long long cell = -1;
};

// 診断専用: 源項の内訳。evaluate() と同じ式・同じ丸め順で作り、
// 製品経路（evaluate）はここから s_out / d_implicit を組み立てるため二重実装にならない。
struct TransportSourceTerms {
  double production = 0.0;    // c_b1(1−f_t2)·Ŝ·ν̂
  double ft2 = 0.0;           // c_b1/κ²·f_t2·(ν̂/d)²（符号上は生成側）
  double grad = 0.0;          // c_b2/σ·|∇ν̂|²
  double destruction = 0.0;   // c_w1·f_w·(ν̂/d)²（陰項 −Λ·ν̂_new の明示形）
  double lambda = 0.0;        // Λ = c_w1·f_w·ν̂_old/d²（evaluate の d_implicit と同一）
  double s_tilde = 0.0;       // Ŝ（raw。上限クリップ前の値）
  double s_tilde_clipped = 0.0;  // r の分母に使った max(Ŝ, tiny)
  double r = 0.0;             // min[ν̂/(Ŝκ²d²), 10]（active 適用後）
  double chi = 0.0;
  double f_v1 = 0.0;
  double f_v2 = 0.0;
  double f_t2 = 0.0;
  double f_w = 0.0;
};

class TransportSource {
 public:
  virtual ~TransportSource() = default;
  virtual void evaluate(const TransportCellContext& ctx, double& s_out,
                        double& d_implicit_out) const = 0;
  // 診断専用。既定は全 0（内訳を持たない源項）。製品経路は呼ばない。
  virtual void evaluate_terms(const TransportCellContext&, TransportSourceTerms&) const {}
  // SA-neg 向け拡張フック: 拡散係数補正 f_n(ν̂/ν)（既定 1.0）と下限クリップ値（既定 0.0）。
  virtual double diffusion_factor(double /*nu_hat*/, double /*nu*/) const { return 1.0; }
  virtual double clip_floor() const { return 0.0; }
};

// 2 変数乱流モデル（k-ω SST 等）向けのセル単位コンテキストと源項・拡散係数インタフェース。
struct MultiTransportCellContext {
  double phi[2] = {0.0, 0.0};
  double d_wall = 0.0;
  double nu = 0.0;
  double mu_mol = 0.0;
  double rho = 0.0;
  double du_dx = 0.0;
  double du_dy = 0.0;
  double dv_dx = 0.0;
  double dv_dy = 0.0;
  double omega_vort = 0.0;              // 3D 渦度大きさ |∇ × u|
  double grad_phi0_dot_grad_phi1 = 0.0; // ∇k·∇ω
  long long cell = -1;
  // 3D 速度勾配テンソル追加成分（末尾配置で既存集約初期化と後方互換）。
  double du_dz = 0.0;
  double dv_dz = 0.0;
  double dw_dx = 0.0;
  double dw_dy = 0.0;
  double dw_dz = 0.0;
  // SST ln(ω) 変換の拡散変換源項 (μ + σ_ω μ_t)|∇ω̃|² 用（末尾配置で後方互換）。
  double grad_phi1_sq = 0.0;
};

struct MultiTransportCellResult {
  double diffusivity[2] = {0.0, 0.0};  // 動的拡散係数 μ + σ_k μ_t, μ + σ_ω μ_t
  double s_explicit[2] = {0.0, 0.0};   // 明示源項（単位体積あたり）
  double d_implicit[2] = {0.0, 0.0};   // 陰化対角係数 Λ ≥ 0（破壊項・負の交差拡散）
};

class MultiTransportSource {
 public:
  virtual ~MultiTransportSource() = default;
  virtual int n_scalars() const = 0;
  virtual void evaluate_cell(const MultiTransportCellContext& ctx,
                             MultiTransportCellResult& out) const = 0;
  virtual double clip_floor(int scalar_idx) const = 0;
};

struct ScalarTransportSpec {
  double cfl = 5.0;
  // true のとき壁法線三重対角ライン陰解法（ScalarLineSgs::solve_line）を使用する。
  // 既定 false は既存の点ベース増分量 LU-SGS（1 sweep 固定）とビット一致。
  bool line_implicit = false;
  int line_implicit_sweeps = 2;
};

class ScalarTransport {
 public:
  // 既定の再構成部品は κ=0 の MUSCL + Venkatakrishnan(k=1)（2 次系・5 章）。
  // 1 次系が必要な場合は呼び出し側が FirstOrderScalarReconstructor を明示注入する。
  explicit ScalarTransport(
      const Mesh& mesh, const IdealGas& gas, const WallDistanceField& dist,
      std::unique_ptr<ScalarReconstructor> recon =
          std::make_unique<MusclScalarReconstructor>(
              std::make_unique<ScalarVenkatakrishnanLimiter>()));

  void set_source(const TransportSource* src) { src_ = src; }
  void set_multi_source(const MultiTransportSource* src) { multi_src_ = src; }
  void set_bc(const TurbBcSet* bc) {
    bc_ = bc;
    bc_per_scalar_[0] = bc;
  }
  void set_bc(int scalar_idx, const TurbBcSet* bc);
  // 外部計算済みの 3D 速度勾配バンクを共有し、重複勾配計算を省く（nullptr で自己計算）。
  void set_shared_gradients(const GradientBank* bank) { shared_grad_ = bank; }

  // 診断専用: 直近 step / 全 step 累計で下限へクリップされたセル数と、
  // クリップが 1 回でも発動した step 数。収束判定や係数値は読まない。
  std::size_t clip_cells_last_step() const { return clip_cells_last_step_; }
  std::size_t clip_cells_total() const { return clip_cells_total_; }
  std::size_t clip_steps() const { return clip_steps_; }

  void step(TurbField& field, std::span<const Primitive> prim,
            std::span<const double> mu_mol, const ScalarTransportSpec& spec);

  std::vector<double> residual_l2(const TurbField& field, std::span<const Primitive> prim,
                                  std::span<const double> mu_mol) const;

  // 以下 2 つは診断・検証専用。製品の収束判定は residual_l2 のみが読む。
  // セル別残差（面流束の owner/neighbour 打消し込み・源項 V(Λφ−s) 込み）。
  // scalar_idx は 2 変数（SST）時に 0=k, 1=ω を選択する（既定 0 で SA と後方互換）。
  std::vector<double> residual_cells(const TurbField& field,
                                     std::span<const Primitive> prim,
                                     std::span<const double> mu_mol,
                                     int scalar_idx = 0) const;
  // 境界面流束の符号付き合計。内部面は active=1 で寄与しない。
  double net_boundary_flux_sum(const TurbField& field, std::span<const Primitive> prim,
                               std::span<const double> mu_mol,
                               int scalar_idx = 0) const;

  // 診断・検証専用（外部照合 2026-11-25 §6）: 1 セルの離散収支を項ごとに分けて返す。
  // convection / diffusion は面流束の正味「流出」（owner + / neighbour −active）、
  // source_explicit = V·s、source_implicit = V·Λ·φ。residual は accumulate_residual()
  // と同じ総残差で、convection + diffusion + source_implicit − source_explicit と
  // 浮動小数の結合法則の差（相対 1e-15 程度）で一致する。
  struct CellBalance {
    std::vector<double> convection;
    std::vector<double> diffusion;
    std::vector<double> source_explicit;
    std::vector<double> source_implicit;
    std::vector<double> omega;
    std::vector<double> residual;
    std::vector<TransportSourceTerms> terms;
  };
  CellBalance cell_balance(const TurbField& field, std::span<const Primitive> prim,
                           std::span<const double> mu_mol) const;

 private:
  // 面 1 枚の接続情報。境界面は neighbour=owner・active=0 として配列外の
  // ダミースロットへ書き、ループ内の境界判定分岐をなくす。
  struct FaceConn {
    long long owner = -1;
    long long neighbour = -1;
    std::size_t owner_k = 0;
    std::size_t neighbour_k = 0;
    double area_vec[3]{};
    double area = 0.0;
    double d_owner = 0.0;
    double d_neighbour = 0.0;
    double active = 0.0;  // 内部・周期面 = 1、境界面 = 0
  };

  // 診断アクセサと残差組み立てで共有する 1 面の流束（prepare() 後の凍結係数を読む）。
  double face_flux_at(std::size_t face_index, std::span<const double> phi) const;
  // prepare() 済みの凍結係数から補正込み 2 次残差を cell 別に溜める。
  // step() と residual_cells() が同じ経路を通るため、LU-SGS へ渡す残差は
  // 診断アクセサの値とビット単位で一致する（prepare() の再呼び出しはしない）。
  void accumulate_residual(std::span<const double> phi, std::span<double> residual) const;
  // prepare() の源項評価と cell_balance() が同じコンテキストを作るためのヘルパー。
  // nu_ / omega_ / grad_nu_ は prepare() 済みであることが前提。
  TransportCellContext make_context(std::size_t cell, std::span<const double> phi,
                                    std::span<const Primitive> prim) const;

  std::size_t stencil_slot(long long cell, long long other) const;
  void validate_inputs(const TurbField& field, std::span<const Primitive> prim,
                       std::span<const double> mu_mol) const;
  void prepare(const TurbField& field, std::span<const Primitive> prim,
               std::span<const double> mu_mol, const ScalarTransportSpec& spec) const;
  void prepare_multi_fields(const TurbField& field, std::span<const Primitive> prim,
                            std::span<const double> mu_mol) const;
  void prepare_multi_scalar(int scalar_idx, const TurbField& field,
                            std::span<const Primitive> prim,
                            const ScalarTransportSpec& spec) const;
  // 陰行列 A = D − lower − upper のみを組み立てる（平坦 CSR 配列、ジャグ配列ゼロ）。
  // NOLINTBEGIN(bugprone-easily-swappable-parameters): lower/upper は前進・後退で別役割
  void assemble_system(std::vector<double>& diag, std::vector<double>& lower,
                       std::vector<double>& upper,
                       std::span<const double> rho_weight = {});
  // NOLINTEND(bugprone-easily-swappable-parameters)

  const Mesh& mesh_;
  // 署名は計画書固定。γ はスカラー輸送の離散には現れないため保持のみ
  // （T6 の乱流熱伝導 κ_t で使用する）。
  [[maybe_unused]] const IdealGas& gas_;
  const WallDistanceField& dist_;
  const TransportSource* src_ = nullptr;
  const MultiTransportSource* multi_src_ = nullptr;
  const TurbBcSet* bc_ = nullptr;  // nullptr または未登録 patch は preserve。
  const TurbBcSet* bc_per_scalar_[2] = {nullptr, nullptr};
  const GradientBank* shared_grad_ = nullptr;

  LeastSquaresGradient grad_;
  ScalarLineSgs sgs_;
  // スカラー対流の面値再構成部品（ループ外で 1 回だけ仮想呼び出し）。
  std::unique_ptr<ScalarReconstructor> recon_;
  LsStencilCsr stencil_csr_;
  std::vector<FaceConn> faces_;
  // faces_ と 1 対 1。周期面は owner 側・neighbour 側で面中心が異なるため
  // ScalarFaceGeom の centroid / centroid_nb へ夫々を入れる。
  std::vector<ScalarFaceGeom> face_geom_;

  // 1 ステップ中は freeze する作業領域（平坦 CSR、ジャグ配列ゼロ）。
  mutable std::vector<double> diag_spatial_;
  mutable std::vector<double> off_coef_;
  mutable std::vector<double> lam_off_;
  mutable std::vector<double> lam_sum_;
  mutable std::vector<double> dt_c_;
  mutable std::vector<double> face_mdot_;
  mutable std::vector<double> face_coef_;
  // 境界面の BC 解決結果（prepare() で 1 回だけ更新、面ループ内では読むだけ）。
  mutable std::vector<double> face_ext_;      // 外部 ν̂。未登録 patch は owner 値。
  mutable std::vector<double> face_bc_;       // BC 登録面 = 1、内部・preserve = 0。
  std::vector<std::size_t> bnd_face_conn_;    // mesh 面 ID → faces_ 添字（境界面のみ）。
  mutable std::vector<double> u_scalar_;
  mutable std::vector<double> v_scalar_;
  mutable std::vector<double> w_scalar_;
  mutable std::vector<double> nu_;
  mutable std::vector<double> omega_;
  mutable std::vector<double> grad_nu_;
  mutable std::vector<double> grad_phi1_;
  mutable std::vector<double> grad_u_;
  mutable std::vector<double> grad_v_;
  mutable std::vector<double> grad_w_;
  mutable std::vector<double> grad_rho_;
  mutable std::vector<double> grad_diff_;
  mutable std::vector<double> s_src_;
  mutable std::vector<double> lam_src_;
  mutable std::vector<double> multi_diff_[2];
  mutable std::vector<double> multi_s_[2];
  mutable std::vector<double> multi_lam_[2];
  mutable std::vector<double> rho_buf_;
  // 面ごとの deferred correction ΔF = F2_conv − F1_conv（prepare() で 1 回計算）。
  mutable std::vector<double> face_conv_corr_;
  mutable std::vector<double> phi_L_;
  mutable std::vector<double> phi_R_;
  // step / prepare で使い回す作業バッファ（毎 step のヒープ確保を排除）。
  mutable std::vector<double> dt_denom_;
  mutable std::vector<double> face_flux_buf_;
  // セル→隣接面 CSR（faces_ 添字昇順）。
  std::vector<std::size_t> cell_face_ptr_;
  std::vector<std::size_t> cell_face_idx_;
  std::vector<unsigned char> cell_face_is_owner_;
  std::vector<double> step_diag_;
  std::vector<double> step_residual_;
  std::vector<double> step_lower_;
  std::vector<double> step_upper_;
  // ΔF は face_conv_corr_ から残差経由で右辺へ載るため、独立した RHS 配列は持たない。
  // クリップ発動数の診断カウンタ（step 末尾で更新するだけ）。
  std::size_t clip_cells_last_step_ = 0;
  std::size_t clip_cells_total_ = 0;
  std::size_t clip_steps_ = 0;
};

}  // namespace rans
