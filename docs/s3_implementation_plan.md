# S3 実装計画 — Euler 方程式の基本検証（Rusanov/Roe の併実装・選択可能化・比較）

Status: S3 の**計画のみ**（2026-11-10 の人間指示により作成）。実装、コード変更、tests/承認済み criteria/roadmap の変更は行っていない。S2 の正式な数値 acceptance は **pending** であり、本書は S2 を PASS と扱わない。S3 実装の開始には、別途 S2 の formal acceptance と人間の実装承認が必要である。本書の criteria は `docs/s3_criteria_proposal.md` に提案として分離し、承認済み閾値ではない。

## 1. 目的・権限・前提

- 権限: `/work/TASK.md` の 2026-11-10 human request。S3 の**計画**のみを許可し、実装・コード編集・承認済み criteria/roadmap の変更を許可しない。`/work` は read-only、成果物は `/drafts` のみ。
- 目的: S2 の保存量・EOS・残差会計の契約を継承し、S3 で **Rusanov（local Lax–Friedrichs）と Roe の両方**を実装し、実行時に選択可能にする。検証で両者を同一条件の下に比較し、証拠に基づいて S3 の主流束を選ぶ。中心流束は診断・baseline 用に残し、S2 が中心流束を使ったという理由だけで production default にしない。
- 前提: S1 は完了・read-only。S2 のコードは存在するが、S2 の数値 acceptance は未承認である。S3 実装は S2 の formal pass を前提とし、本計画はその停止条件を解除しない。
- 非目標: 本計画で数値 solver を実装しない。CFD を実行しない。測定値を捏造しない。承認を捏造しない。GPPS・外部 benchmark・雲・subagent・他 model を使用しない。

## 2. Roadmap と S2 plan の不一致の分析と解決

### 2.1 不一致の内容

- `docs/roadmap.md` §S3 ① は「S2 の保存量・EOS・0次精度流束を用い」、③.1 は「Euler 残差の評価経路を、S2 の流束と接続する」と読める。これは「S2 が実装した specific flux（中心流束）」を S3 でもそのまま使うように読める。
- 一方、`docs/s2_implementation_plan.md` §2.3 は中心流束を **S2 の baseline** として選び、Rusanov/Roe を「S3+ comparison candidates; adopting one is a scope and criteria change for S3」と明記している。`docs/s2_design.md` §5 も Rusanov/Roe を S3+ 候補とし、S2 は安定性・正値性・shock capturing を主張しない。`docs/s2_criteria_proposal.md` の non-goals も、安定性・正値性・entropy の criteria は「S3+ after a stabilised flux is selected」としている。
- したがって roadmap の「S2 の流束」は、少なくとも二つの意味に読める: (a) S2 の state/EOS/residual 会計の**契約**、(b) S2 が選んだ**中心流束そのもの**。roadmap は (b) を指定したように読めるが、S2 plan は (b) を S2 の暫定 baseline に過ぎないとしている。

### 2.2 解決（本計画の採用方針）

本計画は、人間の明示要求に従い、次のように解決する。

1. S3 は S2 の **state/EOS/residual 契約**を継承する。具体的には `s2::IdealGas`, `s2::Conservative`, `s2::Primitive`, `s2::FaceGeometry`, `s2::MeshView`, `s2::Flux`, `s2::Diagnostics`, `s2::add_face_residual`, `s2::physical_flux`, `s2::build_mesh_view` を再利用する。
2. S3 は S2 の **flux choice** を継承しない。`s2::central_flux` は S2 の契約として残すが、S3 の主流束にはしない。S3 は `s3::rusanov_flux` と `s3::roe_flux` を第一級で実装し、`s3::FluxScheme` で実行時に選択する。
3. 中心流束は `s3::FluxScheme::Central` として診断・baseline にのみ残す。中心流束は S3 の主流束候補ではなく、S3 の合格条件・選択規則の対象外である。
4. S3 の residual assembler は S2 の `assemble_residual` を直接置き換えず、S3 側の `s3::assemble_residual` を追加する。S2 の `assemble_residual` は中心流束を hardcode しているため、S3 の選択可能 residual には使わない。ただし、face ごとの owner/neighbour 会計は `s2::add_face_residual` を再利用し、S2 の契約を保つ。
5. S2 の source・tests・承認済み criteria・roadmap は変更しない。必要な変更は §13 に提案として列挙するだけにする。

### 2.3 S2 文書の「Rusanov 対称」という表現の訂正

S2 plan §2.3 は Rusanov を「zeroth-order and symmetric」と表現している。これは **L/R swap 対称** の意味では正しくない。Rusanov flux は

```text
F_Rusanov(U_L,U_R,n) = 1/2 (F_L + F_R) - 1/2 ŝ (U_R - U_L)
```

であり、`U_L` と `U_R` を入れ替えると散逸項の符号が反転する。したがって `F(U_L,U_R,n) ≠ F(U_R,U_L,n)` である。L/R swap で不変なのは中心平均 `1/2(F_L+F_R)` だけである。Roe も行列散逸 `|A|(U_R-U_L)` を持つため、L/R swap 対称ではない。

S3 で正しく使える対称性は、**法線反転と状態交換の同時操作**に対する反対称性である。

```text
F_s(U_L,U_R,n) = -F_s(U_R,U_L,-n)   （roundoff の範囲で）
```

中心流束はこの性質を満たすが、L/R swap 対称性を Rusanov/Roe に transfer してはならない。S3 の identity test はこの反転＋交換の形で書き、中心流束だけの L/R swap test を dissipative/upwind flux に流用しない。

### 2.4 S2 の位置づけ

- S2 は PASS ではない。S2 の criteria は `draft` / `pending_human_approval` で、`numerical_verification.toml` の S2 閾値は空のままである。
- S2 の中心流束は、S3 の比較における「散逸なしの diagnostic baseline」としてのみ使う。中心流束の数値結果を S3 の合否や主流束選択の根拠にしない。
- S3 実装の開始条件は、S2 の formal numerical acceptance が完了していること、または人間が明示的に S2 pending のまま S3 実装を許可することである。本計画のみが許可されている現在、実装を開始しない。

## 3. Scope と除外

### 3.1 In scope（S3 実装で行うこと）

1. `s3::FluxScheme` による **Rusanov / Roe / Central（diagnostic）** の実行時選択。
2. Rusanov flux、Roe flux、Roe の entropy fix、中心 flux の diagnostic wrapper。
3. S3 residual assembler。S2 の `physical_flux`、`add_face_residual`、state/EOS を再利用し、face ごとの選択と BC を扱う。
4. Cell volume の取得（S1 `analyze_geometry(..., per_cell=true)` の `GeometryOut::cells[].volume`、または synthetic Cartesian mesh の厳密体積）。
5. Explicit SSP-RK2（Heun）による最小の時間発展。`dU_i/dt = -R_i/V_i`。CFL、abort、no clipping。
6. Slip wall（adiabatic, mirror ghost）と translational periodic の最小 BC。S1 fixture の閉領域（wall）と Cartesian periodic patch を扱う。
7. 解析解・保存則・entropy・収束・コストの verification harness と、Rusanov/Roe の controlled comparison。
8. 主流束選択の証拠記録（将来の `docs/s3_flux_selection.md`）と、S3 criteria proposal の測定結果の記録。ただし criteria の承認は人間が行う。

### 3.2 Out of scope（S3 では行わない）

- MUSCL・勾配再構成・limiter（S4）。
- 粘性流束・熱伝導・isothermal wall（S5）。
- SA・乱流（S6）、静翼・周期の一般回転周期（S7）、回転源項（S8）、多領域（S9）、GPPS（S10）。
- 一般の inlet/outlet/far-field/characteristic BC、非整合 periodic、rotational periodic。
- Real gas、variable cp/cv、燃焼、二相、液体。
- Shock capturing、Sod の entropy 条件の PASS 判定。Sod は人間が entropy 条件を承認するまで diagnostic に限定する。
- 外部 benchmark 比較、実験比較、GPPS、並列化・GPU、implicit/steady 時間積分。
- 本計画でのコード実装・数値実行・criteria の承認・roadmap の変更。

## 4. EOS・単位・状態の契約（S2 から継承）

- Calorically perfect ideal gas、constant `gamma > 1`、`R > 0`。`p = rho R T`、`p = (gamma-1)(rho E - 0.5 rho |u|^2)`、`T = p/(rho R)`、`a = sqrt(gamma p / rho)`。
- 既定値 `gamma = 1.4`、`R = 287.05 J/(kg K)` は dry-air の例であり、普遍定数ではない。caller が明示的に与える。S3 は EOS を切り替えない。別 EOS は scope change である。
- 単位は SI: m, kg/m^3, m/s, Pa, J/m^3, m^2。area-scaled flux は kg/s, N, W。`rho E` は total energy per volume であり、internal energy ではない。S3 でも non-dimensionalisation を暗黙に行わない。検証ケースの値は SI で書く。
- State validation: finite、`rho > 0`、`p > 0`、`T > 0`、`a > 0`、`rho E` finite。非正値・非有限は `s2::S2Error` で拒否し、`s2::Diagnostics` に記録する。clipping/floor/repair をしない。失敗時は substitute state を返さない。
- S3 の Roe 平均で `a~^2 = (gamma-1)(H~ - 0.5|u~|^2)` が非正・非有限なら、その face/cell を located error として abort する。`a~` を勝手に floor しない。
- S3 の volume は S1 の `GeometryOut::cells[].volume` を flat cell index 順に使う。`geom.cells.size() == view.n_cells` を検証し、`positive_volume` と有限性を要求する。負・零・非有限体積は reject する。synthetic Cartesian mesh では解析的な箱体積を使い、S1 に依存しない。

## 5. 流束選択 interface と S2 接続

### 5.1 提案 API（実装時に確定するが、S2 の既存名を再定義しない）

```cpp
namespace s3 {

enum class FluxScheme { Rusanov, Roe, Central };

struct RoeParams {
  double entropy_fix_coeff = 0.1;  // delta = coeff * a_tilde
  bool fix_acoustic_only = true;   // lambda_1, lambda_5 only
};

struct RusanovParams {
  double speed_safety = 1.0;       // optional over-estimation factor sigma
};

struct FluxParams {
  RoeParams roe;
  RusanovParams rusanov;
};

struct CellGeometry {
  std::vector<double> volume;      // per flat cell
  std::vector<double> inv_volume;
  double min_volume = 0.0;
};

enum class BcKind { SlipWall, Periodic };

struct PeriodicExchange {
  long long face_a = -1;  // boundary face of cell_a
  long long face_b = -1;  // boundary face of cell_b
  long long cell_a = -1;
  long long cell_b = -1;
};

struct BcPlan {
  // boundary_kind has length view.boundary_faces; entry j is the j-th
  // boundary face in MeshView.faces order (interior faces skipped).
  std::vector<BcKind> boundary_kind;
  std::vector<PeriodicExchange> periodic;
};

struct StepControl {
  double cfl = 0.5;
  double t_final = 0.0;
  long long max_steps = 10000000;
};

struct StepReport {
  long long steps = 0;
  double dt_min = 0.0, dt_max = 0.0;
  bool aborted = false;
  long long abort_step = -1;
  long long abort_cell = -1;
  std::string abort_detail;
};

s2::Flux rusanov_flux(const s2::Conservative& L, const s2::Conservative& R,
                      const s2::FaceGeometry& face, const s2::IdealGas& gas,
                      const RusanovParams& params, s2::Diagnostics& diag);

s2::Flux roe_flux(const s2::Conservative& L, const s2::Conservative& R,
                  const s2::FaceGeometry& face, const s2::IdealGas& gas,
                  const RoeParams& params, s2::Diagnostics& diag);

s2::Flux numerical_flux(FluxScheme scheme,
                        const s2::Conservative& L, const s2::Conservative& R,
                        const s2::FaceGeometry& face, const s2::IdealGas& gas,
                        const FluxParams& params, s2::Diagnostics& diag);

std::vector<s2::Flux> assemble_residual(
    const s2::MeshView& view, const std::vector<s2::Conservative>& states,
    const s2::IdealGas& gas, FluxScheme scheme, const FluxParams& params,
    const BcPlan& bc, s2::Diagnostics& diag);

CellGeometry build_cell_geometry(const s1::MeshModel& mesh,
                                 const s2::MeshView& view,
                                 s2::Diagnostics& diag);

double stable_dt(const s2::MeshView& view,
                 const std::vector<s2::Conservative>& states,
                 const s2::IdealGas& gas, const CellGeometry& geom,
                 const BcPlan& bc, FluxScheme scheme, double cfl,
                 s2::Diagnostics& diag);

StepReport advance_ssprk2(std::vector<s2::Conservative>& states,
                          const s2::MeshView& view, const s2::IdealGas& gas,
                          const CellGeometry& geom, const BcPlan& bc,
                          FluxScheme scheme, const FluxParams& params,
                          const StepControl& control, s2::Diagnostics& diag);
}
```

`FluxScheme::Central` は `0.5(physical_flux(L,s)+physical_flux(R,s))` を S3 側で計算する diagnostic wrapper とし、S3 の主流束候補・選択規則の対象外とする。interior face では `s2::central_flux` と一致することを test する。wall/periodic では neighbour index や owner<neighbour の制約があるため `s2::central_flux` を直接呼ばず、同じ平均式を S3 側で使う。`numerical_flux` の既定値は設けない。呼び出し側が常に scheme を明示する。これにより「S2 が中心流束だったから」という暗黙の default を防ぐ。

### 5.2 S2 との接続点

- 状態・EOS・validation は `s2_state.hpp/.cpp` をそのまま使う。
- 物理流束は `s2::physical_flux(U, s, gas, diag)` をそのまま使う。S3 は area-scaled のまま扱い、flux 内で volume 除算をしない。
- face 会計は `s2::add_face_residual(face, flux, residual)` を再利用する。owner `+F`、neighbour `-F`。
- `s2::assemble_residual` は中心流束 hardcode のため使わない。S3 の `assemble_residual` が scheme を選ぶ。
- `s2::build_mesh_view` と `s1::analyze_geometry` を使い、face/cell 数と体積の整合を検証する。
- S2 の source・public API・tests は変更しない。S3 は additive library `s3_euler`（仮称）として `s2_flux` に link する。

### 5.3 失敗時の扱い

- invalid gas/state/geometry、volume mismatch、unsupported BC、periodic pair mismatch、Roe の非正 `a~^2` は located `s2::S2Error`（S3 固有 code を追加する場合は `S3Error`）で abort する。
- residual や時間発展の途中で `rho <= 0` または `p <= 0` を検出したら、その step/stage/cell を記録して停止する。clipping、floor、前 state への無言の置換をしない。
- 数値検証では abort を「そのケースの失敗」として記録する。abort を PASS に読み替えない。

## 6. Source-backed flux 定義と数学的性質

### 6.1 Rusanov（local Lax–Friedrichs）

Face の owner-outward area vector を `s`、`area = ||s||`、unit normal を `n = s/area`、normal velocity を `u_n = u·n` とする。area-scaled flux は

```text
F_R = 1/2 (F_L + F_R) - 1/2 * area * ŝ * (U_R - U_L)
ŝ = σ * max( |u_n,L| + a_L, |u_n,R| + a_R )
F_L = physical_flux(U_L, s), F_R = physical_flux(U_R, s)
```

`σ = speed_safety >= 1`。既定は `σ = 1.0`。

である。`ŝ` は m/s、`U` は per volume、`area * ŝ * U` は flux の次元になる。`s` は両 state に同じ owner-outward vector を使う。

根拠:
- Rusanov flux の HLL からの導出と式は Toro & Tokareva, arXiv:2412.03522 (2024), Eqs. (25)–(27)。Eq. (25) は `ŝ = max(|S_L|,|S_R|)`、Eq. (26) は `S_R = ŝ, S_L = -ŝ`、Eq. (27) は上記の Rusanov flux である。
- Rusanov 1961 の書誌は同論文の reference [31]（J. Comput. Math. Phys. USSR 1:267–279, 1961）として確認した。原論文の式・ページは直接参照していないので、式番号を Rusanov 1961 に帰属しない。
- `ŝ` の選び方: `S_L = min(u_n,L - a_L, u_n,R - a_R)`、`S_R = max(u_n,L + a_L, u_n,R + a_R)` と置くと、Eq. (25) の `max(|S_L|,|S_R|)` は `max(|u_n,L|+a_L, |u_n,R|+a_R)` に一致する。これは Davis 型の spectral radius estimate として使う。Toro & Tokareva は、多くの波速 estimate が真の波速を過小評価し、過小評価は monotonicity の損失・安定限界の低下・安定性の損失を起こし得るとし、過大評価の方が安全側であると結論している。したがって `speed_safety >= 1` を明示的に記録し、既定は `1.0` とする。per-case tuning はしない。
- Rusanov は one-wave model であり、接触波（中間波）の分解能を犠牲にする（Toro & Tokareva の導入部）。Euler に対する正値性・entropy 安定性・大域的安定性を無条件に主張しない。線形スカラー方程式での monotonicity/stability の議論を Euler 系にそのまま transfer しない。

### 6.2 Roe

Roe flux は Lee (008) の Eq. (9.129) の形で書く。

```text
F_Roe = 1/2 (F_L + F_R) - 1/2 * area * Σ_k α_k φ(λ_k) r_k
```

ここで `α_k = l_k·(U_R - U_L)`、`r_k` は Roe-averaged state の右固有ベクトル、`λ_k` は Roe-averaged 固有値、`φ` は entropy fix 後の絶対値である。Lee は Eq. (9.95)–(9.102) で Roe の条件（hyperbolicity、`A~(U,U)=A(U)`、`F(U_R)-F(U_L)=A~(U_R-U_L)`）を示し（PDF p.155）、Eq. (9.129) で上記の flux を与えている（PDF p.158）。

3D の Roe 平均:

```text
ρ~ = sqrt(ρ_L ρ_R)
u~ = (sqrt(ρ_L) u_L + sqrt(ρ_R) u_R) / (sqrt(ρ_L)+sqrt(ρ_R))
v~, w~ も同様
H~ = (sqrt(ρ_L) H_L + sqrt(ρ_R) H_R) / (sqrt(ρ_L)+sqrt(ρ_R))
H = (ρE + p)/ρ
a~^2 = (γ-1)(H~ - 0.5(u~^2+v~^2+w~^2))
```

波速:

```text
λ1 = u~_n - a~,  λ2 = λ3 = λ4 = u~_n,  λ5 = u~_n + a~
```

波の強さ（3D、`Δ(·) = (·)_R - (·)_L`）:

```text
α1 = (Δp - ρ~ a~ Δu_n) / (2 a~^2)
α2 = Δρ - Δp / a~^2
α3 = ρ~ Δu_t1
α4 = ρ~ Δu_t2
α5 = (Δp + ρ~ a~ Δu_n) / (2 a~^2)
```

右固有ベクトル（`n` は face unit normal、`t1,t2` は `n` に直交する決定的な orthonormal tangent）:

```text
r1 = [1, u~ - a~ n_x, v~ - a~ n_y, w~ - a~ n_z, H~ - u~_n a~]
r2 = [1, u~, v~, w~, 0.5(u~^2+v~^2+w~^2)]
r3 = [0, t1_x, t1_y, t1_z, u~_t1]
r4 = [0, t2_x, t2_y, t2_z, u~_t2]
r5 = [1, u~ + a~ n_x, v~ + a~ n_y, w~ + a~ n_z, H~ + u~_n a~]
```

`t1,t2` は `n` から決定的に作る（例えば `|n_z| < 0.9` なら `t1 = normalize(cross(n,e_z))`、そうでなければ `cross(n,e_x)`）。face ごとに一貫していれば flux の値は tangents の回転に依存しない。

Entropy fix（Harten の correction、Blazek 026 §4.3.3 Eq. (4.92), printed pp.106–108）:

```text
φ(λ) = (λ^2 + δ^2) / (2δ)   if |λ| < δ
φ(λ) = |λ|                  otherwise
δ = ε * a~,  ε = 0.1（比較前に固定）
```

S3 の既定は acoustic waves `λ1, λ5` のみに適用する（`fix_acoustic_only=true`）。接触波・shear 波の `λ=0` を diffusive にしないためである。Blazek は linear waves が stagnation point や grid-aligned flow で消えるのを防ぐため `|λ2..4|` にも適用し得ると述べているが、S3 の主比較では acoustic-only を固定し、代替を選ぶ場合は全ケースを再実行して記録する。Entropy fix は expansion shock のリスクを減らすが、Roe の正値性・entropy inequality・大域安定性を保証しない。Blazek は Roe が stationary expansion で unphysical expansion shock を生じ得ること、carbuncle が起こり得ることを述べている（printed pp.107–108）。

### 6.3 中心流束（diagnostic only）

```text
F_Central = 1/2 (F_L + F_R)
```

S2 の `s2::central_flux` と同じ平均式。wall/periodic では S3 側で `0.5(physical_flux(L,s)+physical_flux(R,s))` を直接計算する。parameter-free、L/R swap 対称、pairwise cancellation 厳密。散逸なしのため odd–even decoupling を抑制できず、stability/positivity/shock-capturing を主張しない（Blazek 026 §4.3.1, printed p.95: central scheme は odd-even decoupling と shock の overshoot を許し、stability のために artificial dissipation が必要）。S3 では比較の diagnostic baseline にのみ使い、主流束の候補・合格条件・選択規則の対象外とする。

### 6.4 保証される性質と測定される性質の区別

| 性質 | 中心 | Rusanov | Roe | 扱い |
|---|---|---|---|---|
| 2-point consistency `F(U,U,s)=F(U,s)` | yes | yes | yes | 厳密 identity として test |
| pairwise conservation（owner/neighbour） | yes | yes | yes | 厳密 identity |
| L/R swap symmetry `F(U_L,U_R)=F(U_R,U_L)` | yes | **no** | **no** | 中心だけの性質。他に transfer しない |
| orientation reversal + state swap `F(U_L,U_R,n)=-F(U_R,U_L,-n)` | yes | yes（roundoff） | yes（roundoff） | S3 の共通 test |
| 接触波の保存 | 1D stationary は代数保存、moving/一般流は odd-even | 中間波を拡散 | stationary は厳密、moving は u の絶対値の数値拡散 | 測定で確認。無条件 claim にしない |
| positivity | no guarantee | no unconditional Euler guarantee | no guarantee | 測定・abort で確認 |
| entropy inequality | no claim | 線形スカラーでは条件付き monotone | entropy fix は expansion shock 対策、inequality 保証なし | 滑らかなケースで測定。shock は承認待ち |
| 大域安定性 | no claim | no Euler proof | no proof | CFL は engineering。test で確認 |
| cost | 最低 | 中 | 最高（eigen-decomposition） | 同一条件で測定 |

Rusanov の線形スカラー monotonicity は Toro & Tokareva の解析の範囲であり、Euler 系の非線形多次元での正値性・安定性の証明ではない。Roe の entropy fix は「無条件に正値」でも「大域安定」でもない。S3 の plan は、これらの性質を **測定量** と **保証量** に分けて criteria に書く。

## 7. Entropy treatment と inadmissible state

### 7.1 定義

- Ideal gas の等 entropy 不変量として `s = p / rho^gamma` を使う（厳密な比 entropy は `cv ln(p/rho^gamma) + const`; S3 は単調な proxy として drift を測る）。S3 の isentropic smooth case では `s` の初期値からの drift を測る。
- Shock の entropy production は S3 の PASS 条件にしない。roadmap §S3 ⑤ の通り、衝撃波を含むケースは entropy 条件の扱いを人間が承認してから追加する。Sod は diagnostic に限定し、PASS/FAIL に使わない。
- Entropy の評価は、滑らかな isentropic case（vortex, acoustic）と、接触波（非 isentropic）を分ける。接触波に `s` 一定を要求しない。

### 7.2 Roe entropy fix

- `δ = 0.1 a~` を比較前に固定する。`a~` は Roe-averaged sound speed。`ε` を case ごとに変えない。
- acoustic eigenvalues のみに適用する。接触波を diffusive にしないため。代替（all eigenvalues）を試す場合は、全比較を再実行し、選択記録に明記する。
- entropy fix は expansion shock のリスクを減らすためのものであり、Roe の正値性・entropy inequality・stability の証明ではない。`a~^2 <= 0` や非有限は abort する。

### 7.3 Rusanov の波速

- `ŝ` は `max(|u_n,L|+a_L, |u_n,R|+a_R)`。Davis 型 estimate。
- Toro & Tokareva の警告に従い、過小評価のリスクを記録する。`speed_safety = 1.0` を既定とし、stress test で過小評価が疑われる場合のみ `>1` を試す。その場合は全比較を再実行し、parameter を記録する。
- Rusanov に entropy fix は適用しない。

### 7.4 Inadmissible state

- 初期状態で `rho <= 0`、`p <= 0`、非有限は reject。time loop 中も各 RK stage の全 cell を validate する。
- 非許容状態を検出したら、step/stage/cell を記録して abort する。density/pressure の floor、clipping、negative の abs、前 state への置換をしない。
- `rho` は小さい正値を許容する。machine-epsilon floor を設けない。
- abort は verification の failure として扱い、PASS に読み替えない。stress test の abort は robustness の測定結果として記録する。

## 8. 時間発展・残差・境界条件

### 8.1 残差と時間発展

- `R_i` は area-scaled flux residual（mass kg/s, momentum N, energy W）。`dU_i/dt = -R_i / V_i`。`V_i` は cell volume m^3。
- SSP-RK2（Heun、Gottlieb & Shu 1998, Math. Comp. 67(221):73–85, DOI 10.1090/S0025-5718-98-00913-2）:

```text
U1 = U^n + dt * L(U^n)
U^{n+1} = 0.5 U^n + 0.5 (U1 + dt * L(U1))
L(U) = -R(U)/V
```

- `dt` は次で決める。

```text
dt_i = CFL * V_i / Σ_{f in faces(i)} ( max(|u_n,f,L|+a_L, |u_n,f,R|+a_R) * A_f )
dt = min_i dt_i
```

Rusanov/Roe で同じ physical spectral radius を使うため、比較時は共通の `dt` を使える。厳密には両 scheme の CFL 余裕を別途測る。`CFL = 0.5` を提案する。これは安定性の証明ではなく engineering margin である。`dt <= 0`、非有限、`max_steps` 超過は abort する。
- 最終 step は `t + dt > t_final` なら `dt = t_final - t` に調整する。`dt > 0` を要求する。conservation は最終 step の可変 dt でも成り立つ。
- 各 stage で全 cell を validate し、非許容なら abort。時間積分の途中で clipping しない。
- 時間次数の検証は、flux とは独立なスカラー線形 ODE `dU/dt = λU` で行う。解析解 `exp(λt)` と比較し、observed order を測る。Euler の大域安定性の証明には使わない。

### 8.2 Boundary conditions

S3 の BC は次の二つに限定する。

1. **Slip wall（adiabatic）**: boundary face の owner state `U_i` から mirror ghost を作る。
   ```text
   rho_g = rho_i, p_g = p_i
   u_g,t1 = u_i,t1, u_g,t2 = u_i,t2
   u_g,n = -u_i,n
   rhoE_g = p_g/((gamma-1)) + 0.5 rho_g |u_g|^2
   ```
   face flux は `F(U_i, U_g, s)` を owner のみに `+F` で加える。wall は mass/energy flux を持たない（mirror state で厳密に zero）。quiescent では運動量 flux が厳密に `p s`。一般の cell-centered `u_n,i != 0` では mirror ghost の離散化により O(Δx) の運動量補正（`rho a u_n,i` など）が加わるため、wall force の厳密 test は quiescent に限定する。adiabatic であり、熱流束なし。isothermal wall は S5。
2. **Translational periodic**: 境界 face の pair を作る。両 face は同じ area、反対向きの法線、対応する cell を持つ。pair ごとに **一度だけ** flux を計算し、`+F` を cell_a、`-F` を cell_b に加える。
   ```text
   F = numerical_flux(scheme, U_a, U_b, face_a, ...)
   residual[cell_a] += F
   residual[cell_b] -= F
   ```
   これにより pair の conservation は厳密（浮動加算の順序を除く）。individual boundary face を二重に flux しない。rotational periodic、非整合 area、非対応 face は reject する。

- 一般の inlet/outlet/far-field/characteristic BC は S3 の範囲外。未対応 boundary face は abort する。
- S1 fixture `unit_cube` の wall 分類は、境界 face の全 vertex が six box planes のいずれかに一致することを要求する。部分的な wall 分類や未分類 face は reject する。S1 の CGNS BC tag を一般に parse する adapter は S3 では作らない（S1 `map_bc` は per-face physical mapping を公開していないため）。一般 BC tag は S5/S7 以降の scope とする。
- 閉領域の global residual は、interior pair と periodic pair の cancellation、wall の mass/energy zero により、mass/energy では boundary flux の和が厳密に zero になる。運動量は wall の圧力力の和を含むため、global momentum balance は wall flux を分離して評価する。quiescent uniform box では wall momentum flux の和が `p Σ s` となり、幾何 closure の roundoff だけが残る。

### 8.3 Conservation の会計

- Interior face: owner `+F`, neighbour `-F`。`s2::add_face_residual` で厳密 pair cancellation。
- Periodic pair: 上記の一度だけの flux で厳密 pair cancellation。
- Wall: owner のみ `+F`。mass/energy flux は mirror state で厳密 zero。運動量は wall force。
- Global mass/energy: `Σ_i V_i dU_i/dt = -Σ_i R_i`。interior/periodic の cancellation と wall の zero により、閉領域で `Σ R_mass = Σ R_energy = 0`（浮動加算の順序を除く）。したがって total mass/energy は time integration の roundoff のみで保存される。
- Global momentum: wall force があるため一般には保存しない。quiescent uniform の場合だけ wall force の和が幾何 closure の範囲で zero になる。保存則 diagnostics はこの区別を明示する。
- Central flux の結果は diagnostic baseline として同じ norms で記録するが、S3 の合否・主流束選択には使わない。

## 9. 検証ケース

すべてのケースで SI の値を使い、`gamma=1.4`、`R=287.05`、caller-supplied gas を明示する。初期値は cell average（2-point Gauss per dimension、2D は 2x2）で設定する。断続面は cell face に整列させ、初期値の projection error を分離する。最終時間 `T` は全ケースで事前に固定し、case ごとに変えない。

| ID | ケース | 初期条件・厳密解 | 出典・根拠 | 目的 | BC・格子 |
|---|---|---|---|---|---|
| V1 | Uniform flow | `rho=1.225`, `u=(30,0,0)`, `p=101325`、定数。厳密解は同じ定数 | 自明な Euler の定数解 | consistency、residual zero、state 不変 | periodic 2D Cartesian `[0,1]^2 m`、N=32/64、T=0.01 s |
| V2 | Stationary contact | `u=0`, `p=101325`, `rho_L=1.225`, `rho_R=0.153125`、`x0=0.5`、界面は cell face。厳密解は時間不変 | Euler の接触波（`u,p` 一様、密度 jump） | p/u の非振動、密度 bounds、contact drift | periodic 1D `[0,1] m`、N=64/128/256、T=0.005 s |
| V3 | Moving contact | 同上で `u=30`。厳密解は `rho(x,t)=rho0(x-ut)`、`u,p` 一定 | Euler の接触波の Galilean shift | 接触波の輸送、p/u 一定、center drift | periodic 1D `[0,1] m`、N=64/128/256、T=0.005 s |
| V4 | Smooth density pulse | `rho=1.225(1+0.2 sin(2πx/L))`, `u=30`, `p=101325`、`L=1 m`。厳密解は `rho0(x-ut)`、`u,p` 一定 | Euler の接触波（平滑な density pulse） | 空間収束、periodic BC、p/u drift | periodic 1D `[0,1] m`、N=32/64/128、T=0.01 s |
| V5 | Linearized acoustic | base `rho0=1.225`, `u0=0`, `p0=101325`、`p'=ε p0 cos(kx-ct)`, `u'=(ε p0/(rho0 c)) cos(kx-ct)`, `rho'=ε p0/c^2 cos(kx-ct)`、`c=sqrt(γp0/rho0)`、`ε=1e-4`、`k=2π/L`、`L=1 m`。線形化 Euler の厳密解 | 線形化 Euler の acoustic mode。非線形誤差は `O(ε^2)` | 音波の位相・振幅、収束、ε scaling | periodic 1D `[0,1] m`、N=64/128/256、T=1 period |
| V6 | Isentropic vortex | `rho0=1.225`, `p0=101325`, `u0=30`, `v0=0`, `β=5`, `L0=1 m`、center `(5,5) m`、domain `[0,10]^2 m`。`r^2=((x-xc)^2+(y-yc)^2)/L0^2`、`θ=1-((γ-1)β^2/(8γπ^2))exp(1-r^2)`、`rho=rho0 θ^(1/(γ-1))`、`p=p0 θ^(γ/(γ-1))`、`u=u0-β a0/(2π√γ) exp(0.5(1-r^2))(y-yc)/L0`、`v=v0+β a0/(2π√γ) exp(0.5(1-r^2))(x-xc)/L0`、`a0=sqrt(γp0/rho0)`。厳密解は同じ vortex の periodic translation | Shu, ICASE Report 97-65 (1997) の isentropic vortex。式は HyPar の case 記述（https://hypar.github.io/a00160.html）で再確認 | 2D smooth accuracy、entropy drift、periodic BC | periodic 2D、N=32/64/128、T=0.1 s |
| V7 | Wall-bounded quiescent box | `rho=1.225`, `u=0`, `p=101325`、S1 `unit_cube`。厳密解は定数 | 自明な定数解＋slip wall | BC plumbing、wall mass/energy zero、global momentum closure | slip wall 6 面、S1 unit_cube、T=0.001 s |
| V8 | Shock/Sod（gated） | 1D Sod の標準初期値（`pL/pR`, `rhoL/rhoR` は実装時に一次資料で再確認）。entropy 条件承認前は diagnostic only | Godunov/Sod の古典的 test。原典・式番号は実装時に確認 | 将来の entropy/shock 診断。S3 PASS には使わない | 承認後に追加。N と T は承認時に固定 |

注:
- V6 の式は HyPar の case 記述を再確認したが、HyPar の page 内で freestream 値の記述に揺れがある（`u∞=0.1` の記述と code 内 `u_inf=0.5`）。S3 は上記の値を **S3 の固定パラメータ** として明示し、HyPar の数値をそのまま「原典の測定値」と主張しない。出典は Shu の ICASE Report であり、式の再確認に HyPar を使った、と記録する。
- V5 の式は線形化 Euler から直接導く。非線形項 `O(ε^2)` を含むため、厳密解ではなく線形化の参照解である。ε を `1e-4` と `1e-5` で変え、誤差が ε に比例することを確認する。
- V8 は entropy 条件が未承認なので、S3 の criteria には PASS/FAIL を置かない。diagnostic の数値と entropy production を記録するだけにする。

## 10. Controlled comparison の条件

Rusanov と Roe の比較は、次の条件を固定して行う。中心流束は同じ条件で diagnostic baseline として記録する。

1. **同じ格子・初期値・最終時間**: 同一 mesh family、同一 N、同一 cell-average 初期値、同一 `T`。初期値の Gauss quadrature と interface alignment を両 scheme で同じにする。
2. **同じ BC**: periodic は同一 pair、wall は同一 face 分類。BC の差を scheme 差に混入させない。
3. **同じ時間積分**: SSP-RK2、同じ stage 数、同じ `CFL=0.5`、同じ `dt` 列。共通 `dt` は両 scheme の `stable_dt` の min を取る。片方だけ大きい `dt` を許す比較は accuracy 比較に使わない。最大安定 CFL は別の diagnostic として測る。
4. **同じ parameter**: Roe は `ε=0.1`、acoustic-only。Rusanov は `speed_safety=1.0`。比較前に固定し、case ごとに変えない。parameter を変えたら全ケースを再実行し、記録する。
5. **同じ norms・正規化**: 下記の L1/L2/L∞ と relative norm を両 scheme で同じ定義にする。
6. **同じ hardware・build**: 同一 compiler flags、single thread、同じ build type。wall-clock は 5 回の median、flux evaluation 数も記録する。
7. **同じ abort policy**: 非許容 state は abort。clipping しない。abort したケースは失敗として記録し、別 scheme の結果と混ぜない。
8. **同じ出力精度**: double、同じ桁の出力、同じ checkpoint 間隔。
9. **乱数なし**: deterministic。並列化なし。
10. **収束は 3 格子以上**: `N, 2N, 4N`（1D）または `N, 2N, 4N`（2D）。observed order を二つの pair で計算し、最小値を採用する。格子を fit して threshold を決めない。A-05 は coarse/fine の誤差比 `e_N/e_2N >= 1.05`、`e_2N/e_4N >= 1.05` を用い、誤差の単調減少と整合する。
11. **shock を含めない**: V8 は比較から除外。entropy 条件承認後に別 comparison とする。

Norms:

```text
e_L1(q)   = Σ_i V_i |q_i - q_exact,i| / Σ_i V_i
e_L2(q)   = sqrt( Σ_i V_i (q_i - q_exact,i)^2 / Σ_i V_i )
e_L∞(q)  = max_i |q_i - q_exact,i|
e_rel(q)  = e_L2(q) / max(1, max_i |q_exact,i|)
p_obs     = log(e_N / e_2N) / log(2)
```

`q_exact,i` は cell average（2-point Gauss、2D は 2x2）。`q` は density, pressure, momentum, total energy を個別に報告する。主比較は density と pressure の L2、接触波は density の L1、vortex は density/pressure の L2/L∞ とする。

Conservation:

```text
D_m   = |Σ_i V_i rho_i(t) - Σ_i V_i rho_i(0)| / max(1, Σ_i V_i rho_i(0))
D_E   = |Σ_i V_i (rhoE)_i(t) - Σ_i V_i (rhoE)_i(0)| / max(1, Σ_i V_i (rhoE)_i(0))
D_mom = |Σ_i V_i (rho u)_i(t) - Σ_i V_i (rho u)_i(0) - F_wall t| / max(1, Σ_i V_i |rho u|_i(0))
```

`F_wall` は wall の運動量 flux の和。wall がない periodic case では `F_wall=0`。wall がある quiescent case では `F_wall` を分離して評価する。

Entropy:

```text
s_i = p_i / rho_i^gamma
D_s = max_i |s_i(t) - s_i(0)| / s_ref,  s_ref = p0/rho0^gamma
```

V6/V5 では `s_i(0)` の projection deviation も別に報告し、`D_s` は初期値からの drift とする。V2/V3/V4 は接触波で非 isentropic のため、`D_s` を合否に使わない。

Cost:

- `t_step_median`（1 step あたりの wall-clock、5 回 median）
- `t_total`（T までの wall-clock）
- `n_flux_faces`（face flux 評価数）
- `n_rk_stages`（2）
- 最大安定 CFL の diagnostic（CFL 候補 `0.25, 0.5, 0.75, 1.0` を別 run。accuracy 比較とは分離）

## 11. 主流束の evidence-based selection rule

選定は **測定後の結果** に対して次の規則で行う。規則自体を提案として criteria に置き、人間が承認する。計画段階で主流束を決めない。

### 11.1 Eligibility（両方に必須）

Rusanov と Roe の両方が、次を満たさなければならない。

1. strict identities: consistency、orientation-reversal-with-swap、interior/periodic pair cancellation、wall mass/energy zero。
2. conservation/admissibility: 閉領域 mass/energy defect が基準内、非許容 state の abort がない（base cases）、clipping がない。
3. case acceptance: V1–V7 の各 case の受理条件。
4. accuracy gates: V4/V5/V6 の observed order が最低次数以上。
5. entropy gate: V6 の smooth isentropic drift が基準内。shock は gate にしない。
6. 数値出力が有限で、units/diagnostics が正しい。

いずれかが mandatory gate に失敗したら、その flux は **ineligible** とする。両方が ineligible なら S3 は pass せず、主流束を選ばない。片方だけ ineligible なら、残った eligible flux を唯一の候補とし、欠格の事実と制限を記録する。それでも人間の承認を要する。

### 11.2 Accuracy comparison

finest common grid で、主指標（V5 pressure/density L2、V6 density/pressure L2、V4 density L1）を比較する。各指標で `r_acc = e_other / e_best` を定義し、`r_acc >= 1.2` を **material difference**（best が 20% 以上低誤差）とみなす。すべての material 指標で同じ scheme が勝つ場合のみ accuracy winner を選ぶ。指標間で勝者が分かれる場合、material な差が一貫しない限り accuracy tie として robustness に進む。material でない指標は tie として扱う。誤差比は同じ格子・同じ norm・同じ `T` の paired comparison でのみ使う。

### 11.3 Robustness comparison

stress set（例: V6 の `β=6` の smooth vortex、低密度の smooth acoustic、CFL `0.9` の base cases）で abort の有無、`min rho/rho0`、`min p/p0`、最大安定 CFL を測る。両方が abort なしで `min rho/rho0 >= 0.05`、`min p/p0 >= 0.05` なら robustness tie。片方だけが stress を満たす場合、robust flux が accuracy tie（`r_acc < 1.2`）なら robust flux を選ぶ。robust flux が accuracy で 1.2 以上劣る場合は、accuracy と robustness の tradeoff を人間へ escalation する（自動で安全側に倒さない）。stress の abort は base cases の eligibility とは別に記録する。

### 11.4 Cost comparison

`t_step_median` または `t_total` の比 `r_cost = t_other / t_cheaper` を測る。`r_cost >= 1.3` を material とし、accuracy tie・robustness tie の場合に cheaper を選ぶ。accuracy または robustness が material に劣る場合は cost を理由に選ばない。cost は同じ hardware・same dt・same stage 数・single thread の median で比較する。最大安定 CFL が違う場合、その差は別の cost 指標として記録し、accuracy 比較の `dt` を揃えた結果と混同しない。

### 11.5 最終選択と承認

- 上記の結果を `docs/s3_flux_selection.md`（将来の証拠文書）に、全 case の metrics、parameter、hardware、build、abort、失敗、n_flux_faces、CFL margin とともに記録する。
- 選択された flux を S3 の **main flux candidate** とし、S4 以降の production default にするかは人間が承認する。承認までは code の既定値を設けず、呼び出し側が常に scheme を明示する。`Central` は diagnostic 専用で default にしない。
- すべての tie（accuracy/robustness/cost が基準内）では、parameter が少なく実装が単純な Rusanov を tie-break 候補として提案する。ただしこれは測定結果ではなく parsimony の判断であり、人間の承認を要する。Roe を選ぶ場合は accuracy または contact resolution の measured advantage を記録する。
- 選定後に parameter を変えたら、全 comparison を再実行し、selection record を更新する。case ごとに scheme を切り替えない。S3 の main flux は一つとする。

### 11.6 失敗・tradeoff の分岐

| 状況 | 扱い |
|---|---|
| 両方 mandatory pass、accuracy 差が material | accuracy winner |
| accuracy tie、robustness 差が material | robust winner（accuracy が 1.2 以内の場合） |
| robust winner が accuracy で 1.2 以上劣る | 人間へ escalation。自動選択しない |
| accuracy/robustness tie、cost 差が material | cheaper |
| すべて tie | Rusanov を parsimony 候補として提案（承認必要） |
| 片方 mandatory fail | その flux を ineligible。残りが eligible なら唯一候補、承認必要 |
| 両方 mandatory fail | S3 は pass しない。主流束なし。停止して人間へ |
| shock diagnostic のみ fail | S3 の eligibility に影響しない。制限として記録。entropy 条件は未承認 |

## 12. 依存順の実装・test plan

各 step は前 step の test が通ってから進む。S2/S1 の source は変更しない。CMake は additive に `s3_euler`（仮称）を追加し、`s2_flux` に link する。

1. **S3 types/diagnostics**: `FluxScheme`, `RoeParams`, `RusanovParams`, `FluxParams`, `CellGeometry`, `BcKind`, `BcPlan`, `PeriodicExchange`, `StepControl`, `StepReport`。scheme の既定値なし。invalid parameter の reject。test: enum dispatch、parameter validation、no implicit default。
2. **Cell geometry adapter**: S1 `analyze_geometry(mesh, geom, strict=true, per_cell=true)` から `GeometryOut.cells[].volume` を flat cell 順に取得。`geom.cells.size() == view.n_cells`、`positive_volume`、finite を検証。synthetic Cartesian mesh の厳密体積と比較。test: unit_cube、interior pair hex/tet、synthetic 2D box の体積・face 数・owner/neighbour。
3. **Rusanov kernel**: §6.1。test: uniform consistency、orientation reversal + state swap、quiescent mass/energy zero、momentum `p s`、area scaling、invalid geometry/state、`ŝ` の対称性（state swap + normal reversal）、有限性。
4. **Roe kernel**: §6.2。test: uniform consistency、orientation reversal + state swap、quiescent limit、1D contact preservation（`u=0,p` 一様で flux が central と同じになること）、entropy fix の分岐（`|λ|<δ` と `|λ|>=δ`）、`a~^2<=0` の abort、tangent の決定性、Lee Eq. (9.129) との式レベルの照合（可能な範囲で手計算 state）。
5. **Residual assembler**: interior + periodic + slip wall。`s2::add_face_residual` を再利用。test: interior pair exact cancellation、periodic pair exact cancellation、wall mass/energy exact zero、global mass/energy defect、unsupported BC の abort、volume mismatch の abort。
6. **SSP-RK2 time integrator**: `dU=-R/V`、CFL `dt`、stage validation、abort、last-step adjustment。test: scalar linear ODE の次数 2、uniform flow の state 不変、abort の step/cell 記録、no clipping。
7. **BC adapters**: synthetic Cartesian periodic pair、box slip wall、S1 unit_cube の plane classifier。test: pair area/法線の整合、非整合 pair の reject、未分類 face の reject、wall の zero mass/energy。
8. **Analytic verification harness**: V1–V7 の初期値・厳密解・norms・conservation・entropy・convergence・cost。cell average の Gauss quadrature、interface alignment、ε scaling、periodic translation。test: 各 case が実行でき、metrics を JSON/CSV に出す。閾値は criteria proposal から読み、未承認なら **provisional** と表示する。
9. **Comparison driver**: scheme loop（Rusanov/Roe/Central diagnostic）、same dt、same BC、same parameter、same grid series。output: comparison table、abort、cost、CFL margin。test: deterministic 再実行、same dt の確認、Central が selection 対象外であること。
10. **CTest/CMake**: `s3_*` unit tests と verification tests を additive に登録。structural tests は hard fail、provisional threshold tests は `provisional` label とし、criteria 承認まで gate にしない。skip は pass にしない。
11. **Documentation**: `docs/s3_design.md`、`docs/s3_criteria_proposal.md` の更新提案、OpenSpec change、roadmap edit proposal。実装時の evidence は `docs/s3_flux_selection.md`。S2/S1 docs は変更しない。
12. **Self-review**: 各 stage で、S2 PASS を主張していないこと、Central が default/selection 対象でないこと、Rusanov/Roe の L/R symmetry を誤用していないこと、threshold が measured/approved と表示されていないこと、shock entropy が gate でないことを確認する。

## 13. 必要な roadmap/spec/doc 編集（提案のみ、適用しない）

### 13.1 `docs/roadmap.md` §S3

提案する置換・追加:

- ① の「S2 の保存量・EOS・0次精度流束を用い」を「S2 の保存量・EOS・残差会計の契約を継承し、S3 で Rusanov と Roe を実装・実行時選択する。中心流束は診断用に限定する」に変更。
- ③.1 を「Euler 残差の評価経路を、S2 の state/EOS/face 会計に接続する。S3 の flux は Rusanov/Roe を選択可能にし、中心流束は diagnostic とする」に変更。
- ③ に追加:
  - Rusanov（local Lax–Friedrichs）と Roe の両方を実装する。
  - 同一条件の controlled comparison を行い、証拠に基づいて主流束を選ぶ。
  - Roe の entropy fix、non-positive state の abort、no clipping を明記する。
- ④ の「文献 ID 未確認」を更新: Roe 016、Blazek 026、Lee 008、Rusanov 1961（Toro & Tokareva 2024 経由）、Gottlieb & Shu 1998、Shu ICASE 97-65。式番号・ページは verified のものだけ書く。
- ⑤ に comparison conditions（同一格子・初期値・T・BC・dt・parameter・norms）と selection rule を追加。
- ⑥ に「両 flux の mandatory checks と selection record」を追加。criteria 承認前に PASS にしない。
- ⑧ の未確定を更新: 時間積分は SSP-RK2 提案、BC は slip wall + translational periodic、entropy は smooth isentropic のみ、shock は承認待ち。
- 依存の記述は「S2 の formal numerical acceptance が S3 実装の前提。S2 が pending のままなら実装しない。ただし計画は別途許可される」と明記する。

### 13.2 `docs/s2_design.md` / `docs/s2_implementation_plan.md`

- `s2_implementation_plan.md` §2.3 の「zeroth-order and symmetric」という表現を「Rusanov/Roe は L/R swap 対称ではない。中心平均だけが L/R swap 対称。S3 は orientation reversal + state swap で test する」に訂正する提案。`s2_design.md` §5 の Rusanov/Roe の位置づけ自体は維持する。
- 「Rusanov/Roe は S3+ 候補」という記述は維持し、S3 が両方を実装することを追記する。
- S2 の承認済み criteria は変更しない。S2 criteria proposal の non-goals は維持する。

### 13.3 OpenSpec

新 change `s3-euler-verification`（仮称）を提案する。Requirement 案:

- R-S3-1: S2 state/EOS/residual 契約を継承し、S3 の flux を実行時選択する。
- R-S3-2: Rusanov flux を定義し、`ŝ` の estimate と parameter を記録する。
- R-S3-3: Roe flux と entropy fix を定義し、non-positive `a~^2` を reject する。
- R-S3-4: residual assembler は interior/periodic/slip wall を扱い、boundary の mass/energy flux を zero にする。
- R-S3-5: SSP-RK2、CFL、abort、no clipping。
- R-S3-6: analytic cases、conservation、entropy（smooth only）、convergence、cost の verification。
- R-S3-7: 両 flux の mandatory checks と evidence-based selection。Central は diagnostic only。
- R-S3-8: criteria は draft/pending、shock entropy は承認待ち。

### 13.4 `programs/tests/criteria/numerical_verification.toml`

- S3 の section を追加する提案。ただし現在の file は draft・空 thresholds であり、**編集しない**。提案 key は criteria proposal に列挙する。値は人間の承認後に設定する。

## 14. Risks・limitations

1. **Rusanov の波速過小評価**: Toro & Tokareva は多くの estimate が真の波速を過小評価し、monotonicity/安定性を損ない得るとする。`ŝ` が shock speed を過小評価する可能性があり、Euler の正値性・安定性を保証しない。`speed_safety` を明示し、stress test で確認する。
2. **Roe の正値性・entropy**: Roe は positivity-preserving ではない。entropy fix は expansion shock のリスクを減らすが、entropy inequality や大域安定性の証明ではない。carbuncle・expansion shock のリスクは Blazek が述べている。`a~^2<=0` や非許容 state は abort する。
3. **接触波の分解能**: Rusanov は one-wave model で接触波を拡散する。Roe は stationary contact を厳密に保存し得るが、moving contact は u の絶対値の数値拡散で smeared し、多次元・entropy fix・grid の影響も測定が必要。接触波の criteria は定性・bounds 中心にし、accuracy の主指標にしない。
4. **一次精度 spatial + RK2**: 期待次数は 1 次。収束次数が 1D の S3-A-01/02 で 0.7、2D の S3-A-03 で 0.6 を下回る場合、初期値 projection、BC、最終 step、norm の定義を切り分ける。閾値を測定結果に合わせて緩めない。必要なら人間へ相談する。
5. **Entropy fix parameter の感度**: `ε=0.1` は比較前に固定するが、Roe の結果は `ε` に依存し得る。`ε` を変えたら全 case を再実行する。acoustic-only と all-eigenvalues の選択も記録する。
6. **BC の限定**: S3 は slip wall と translational periodic のみ。一般の inlet/outlet/far-field、非整合 periodic、CGNS BC tag の一般 mapping は扱わない。S1 `unit_cube` の wall 分類は box plane に限定する。一般 BC は S5/S7 以降。
7. **体積 mapping**: S1 `GeometryOut.cells` の flat cell 順と `s2::MeshView` の cell 順の一致を仮定する。`geom.cells.size()==view.n_cells` と volume positivity を検証する。不一致・負体積は abort する。
8. **Global momentum**: wall がある閉領域では運動量は保存しない。wall force を分離せずに「保存則 fail」と判定しない。quiescent uniform のみ wall force の和が幾何 closure で zero になる。
9. **Cost の不確かさ**: wall-clock は hardware・compiler・cache の影響を受ける。single thread、median、same dt、same stage 数で測る。最大安定 CFL の差は別指標とし、accuracy 比較と混同しない。
10. **S2 pending**: S2 の formal acceptance が未完了。S2 の criteria が変われば S3 の前提も変わる。S3 実装開始前に S2 pass を確認する。本計画は S2 を PASS と主張しない。
11. **Shock entropy**: Sod は entropy 条件承認まで diagnostic only。shock の PASS/FAIL を S3 criteria に置かない。entropy production の定義・符号・離散不等式は未承認である。
12. **Non-dimensionalisation**: S3 の検証は SI の値で書くが、vortex の `β`・`L0` などの選択は S3 の固定 parameter である。原典の nondimensional 値をそのまま「測定値」と主張しない。すべての parameter を selection record に書く。
13. **Central diagnostic の誤用**: 中心流束は odd-even decoupling を許し、stability/positivity を主張しない。S3 の eligibility/selection に対象外とする。S2 が central を使ったことを default の理由にしない。

## 15. 実装前に必要な人間の承認

1. 本 S3 計画と `docs/s3_criteria_proposal.md` の proposal を承認する（criteria は `pending_human_approval` のまま）。
2. S2 の formal numerical acceptance を確認する、または S2 pending のまま S3 実装を明示的に許可する（現状は計画のみ許可）。
3. S3 の flux scope（Rusanov + Roe + Central diagnostic）と、Central を production default にしないことを承認する。
4. Roe の entropy fix（`ε=0.1`、acoustic-only）と Rusanov の `speed_safety=1.0` を承認する。比較前固定・per-case tuning なしを確認する。
5. SSP-RK2、`CFL=0.5`、last-step adjustment、abort/no-clipping policy を承認する。
6. BC scope（slip wall + translational periodic、一般 BC なし）を承認する。
7. Entropy scope（smooth isentropic のみ、shock は承認待ち、Sod は diagnostic）を承認する。
8. criteria proposal の thresholds を、測定前の提案として承認する。測定後に人間が再承認する。閾値を solver 出力に fit しない。
9. 主流束 selection record と、S4 以降の production default を承認する。承認までは scheme を明示する。
10. §13 の roadmap/OpenSpec/doc 編集を承認する。本計画では適用しない。
11. 追加ケース（shock、inlet/outlet、非整合 periodic、stress parameter 変更）を追加する場合は、scope/criteria の変更として別途承認する。

## 16. References（verified の範囲）

- Roe, P. L. (1981). Approximate Riemann solvers, parameter vectors, and difference schemes. *Journal of Computational Physics*, 43, 357–372. DOI: 10.1016/0021-9991(81)90128-5. `/reference/literature` item 016.
- Blazek, J. (2001). *Computational Fluid Dynamics: Principles and Applications*. `/reference/literature` item 026.
  - §2.4.1, Eq. (2.26)–(2.29), PDF p.41: perfect-gas EOS。
  - §4.3.1, printed p.95: central scheme の odd–even decoupling と artificial dissipation の必要性。
  - §4.3.3, Eq. (4.84)–(4.92), printed pp.106–108: Roe flux、Roe averages、Harten entropy correction、expansion shock/carbuncle の注意。
  - §5.3.2: unstructured grid の upwind/Roe の位置づけ（ページ番号は主張しない）。
- Lee, D. (2017). *Lecture Notes on Computational Fluid Dynamics (AMS 260)*. `/reference/literature` item 008. Eq. (9.95)–(9.102) は PDF p.155、Eq. (9.129) は PDF p.158: Roe の条件と flux の平均形。
- Rusanov, V. V. (1961). Calculation of interaction of non-steady shock waves with obstacles. *J. Comput. Math. Phys. USSR*, 1, 267–279. 書誌は Toro & Tokareva (2024) の reference [31] として確認。原論文の式・ページは直接未確認。
- Toro, E. F., & Tokareva, S. A. (2024). Rusanov-type schemes for hyperbolic equations: Wave-speed estimates, monotonicity and stability. arXiv:2412.03522. Eqs. (25)–(27): Rusanov/LLF flux と `ŝ`。過小評価のリスクと過大評価の選好。
- Gottlieb, S., & Shu, C.-W. (1998). Total variation diminishing Runge–Kutta schemes. *Mathematics of Computation*, 67(221), 73–85. DOI: 10.1090/S0025-5718-98-00913-2. SSP-RK2 の根拠。
- Shu, C.-W. (1997). *Essentially Non-oscillatory and Weighted Essentially Non-oscillatory Schemes for Hyperbolic Conservation Laws*. ICASE Report 97-65. Isentropic vortex の出典。式の再確認は HyPar case 記述（https://hypar.github.io/a00160.html）による。HyPar page 内の freestream 値の記述揺れに注意。

## 17. 完了条件（計画として）

- 本 plan と criteria proposal が `/drafts` に存在し、S2 を PASS と主張せず、Rusanov/Roe の両方を必須・選択可能とし、Central を diagnostic only とし、shock entropy を承認待ちとし、roadmap/OpenSpec 編集を提案のみとしている。
- 実装・コード・tests・承認済み criteria・roadmap を変更していない。
- 次の実装段階は、人間の承認と S2 の formal acceptance の後に、§12 の順で進める。
