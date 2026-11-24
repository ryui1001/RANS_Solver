# S6 5 章: SA 輸送の 2 次化と乱流 MMS 実装計画

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** SA スカラー輸送の対流を 2 次（κ-MUSCL + 制限関数・deferred correction）へ引き上げ、速度場固定の MMS で ν̂ 場の空間次数が 2 次であることを実測し、層流極限と ZPG 平板の壁則適合を記録する。

**Architecture:** 新規の `ScalarReconstructor` がスカラー LS 勾配とスカラー制限関数から面値 φ_L/φ_R を作り、対流流束を 2 次面値で評価した補正項 `ΔF = F2 − F1` を時間進行の右辺と残差の両方に載せる。LU-SGS の陰行列は 1 次上流の線形化のまま据え置く（案 A: deferred correction）。収束解は 2 次離散の解になり、安定性は実績のある 1 次陰行列で確保する。

**Tech Stack:** C++20、CMake、CTest（Gate 主体の統合テスト）、Python 3 + pytest（後処理・criteria lint）、clang-tidy。

**Spec:** `docs/superpowers/specs/2026-11-24-s6-ch5-mms-second-order-design.md`（実装・レビューは設計書と本計画を併せて読む）

## Global Constraints

- 平均流 5×5 離散・`ViscousTerm` の数式・`EquationSystem`・`ResidualWorkspace` は変更しない
- **層流既定出力はビット一致**（`flat_plate_main` の `--turb sa` なし実行の stdout が変更前と完全一致）
- 負値対策はクリップ形 1 種類のみ（D4）。追加のリミッタ・負許容形・実行時切替を作らない。制限関数は対流の面値に対する部品であり、負値対策ではない
- SA 定数・源項契約は temp1.tex と 4 章確定形のまま（`s_out = P + (c_b1/κ²)f_t2·q + (c_b2/σ)|∇ν̂|²`、`Λ = c_w1 f_w ν̂_old/d²`。破壊項は陰項 `−Λ·ν̂_new` が全権表現）
- 部品選択（仮想呼び出し）はループ外 1 回。面・セルループ内に `if` 分岐を置かない（`std::min`/`std::max` は可）
- `include/rans/<module>/<name>.hpp` と `src/<module>/<name>.cpp` は 1対1 対応、冒頭に ①役割 ②主な公開 API・数式 ③対応する設計書セクション
- criteria ファイル `programs/tests/criteria/turbulence_2d.toml` は変更しない。`mms.tol_p` は Task 9 で承認依頼を出すまで判定 skip
- `datasets/`・`results/`・原本 PDF・`.superpowers/` を Git に登録しない。`git add -f` 禁止。force push 禁止
- コミットメッセージ・コードコメントは自然な日本語（日本語混入走査 `check_jp3.py` で 0 件）
- 検査は毎回: `bash programs/tools/scripts/build.sh` → `uvx --from cmake ctest --test-dir build --output-on-failure` → `bash programs/tools/scripts/test_python.sh -q`（既知 3 件＝`programs/tools/test_checksums_format.py` のみ fail 許容）→ 変更・新規 .cpp の clang-tidy 新規指摘 0 件（リポジトリ全体 baseline は基準にしない）
- 実行コストが読めない Task（6・8）は、先に 1 格子分の実測時間を測って規模を決める。1 実行 30 分を超える見込みなら着手前にコントローラーへ報告（DONE_WITH_CONCERNS で実測を記録）

## Review Focus

1. **制限関数が滑らかな場に張り付いて次数が 1 に落ちる** — 2 次を謳っても φ が常に 0.8 程度では収束解は 1 次。MMS の `p_obs` でしか見えない。Task 1 の滑らか場ケースと Task 6 の次数実測で受ける
2. **補正項 `ΔF` の符号を誤ると「収束するが 1 次解」になる** — 発散もエラーも出ず、MMS だけが失敗して原因が遠い。Task 3 の固定点ケースで符号を実測確定する
3. **境界面（BC 登録 / preserve）で補正が二重に入り保存則恒等式が壊れる** — Task 3 で補正込みの `residual_cells` と `net_boundary_flux_sum` の恒等式を機械精度で再検査する
4. **2 次化で ν̂ が壁近傍・衝撃で振れてクリップが連発する** — 値は有限なので Gate を通ってしまう。Task 5 でクリップ発動セル数を出力・記録し、0 でない場合は正直に書く
5. **クリップで不連続になった場で制限関数が NaN や 0 を返す** — Task 1 のゼロ勾配・符号反転ケースで受ける

---

### Task 1: スカラー制限関数（`ScalarSlopeLimiter`）

**Files:**
- Create: `programs/include/rans/turb/scalar_slope_limiter.hpp`、`programs/src/turb/scalar_slope_limiter.cpp`
- Create: `programs/tests/gates/s6_scalar_recon_gate.cpp`（Gate 骨格＋本 Task の 4 ケース）
- Modify: `programs/CMakeLists.txt`（lib に 1 行、gate foreach に `s6_scalar_recon_gate`）

**Interfaces:**
- Consumes: `rans::Mesh`、`rans::SolverError` / `rans::ErrCode::CountMismatch`
- Produces:

```cpp
// scalar_slope_limiter.hpp
class ScalarSlopeLimiter {
 public:
  virtual ~ScalarSlopeLimiter() = default;
  // grad3 は 3*n_cells（grad3[3c+k] = ∂q/∂x_k、LeastSquaresGradient::compute_scalar_gradients と同じ layout）。
  // phi_out は n_cells、各要素は [0,1]。
  virtual void compute_limiters(const Mesh& mesh, std::span<const double> q,
                                std::span<const double> grad3,
                                std::span<double> phi_out) const = 0;
};
class ScalarVenkatakrishnanLimiter final : public ScalarSlopeLimiter {
 public:
  explicit ScalarVenkatakrishnanLimiter(double k = 1.0);
};
```

`φ = 1` の無制限版は製品ヘッダに置かず、**Gate ファイル内の検証用部品**として定義する（設計書 6.2。製品側に選択の口を増やさない）。

式は既存 `src/recon/slope_limiter.cpp` の `VenkatakrishnanLimiter`（`φ = (r² + 2r + η²)/(r² + r + 2 + η²)`、`η² = (Kh)³/δ_f²`）をスカラー 1 成分へ写す。`δ_f`・`r` の定義と出典対応は既存実装のコメントを参照し、既存 5 成分版と同じ演算順を守る（並列化時のビット一致のため）。

Gate の様式は `s6_turb_transport_gate.cpp` と同一（`GATE_CHECK` / `report(name)` / `--json` / `ALL PASS` / exit 0、`SolverError` catch で exit 1）。

- [ ] **Step 1**: `s6_scalar_recon_gate.cpp` に 4 ケースを書く（RED）
  - `scalar_limiter_gate_no_limiter_is_one`: Gate 内定義の無制限部品（`φ = 1`）の φ が全セルで厳密 1.0
  - `scalar_limiter_venkatakrishnan_in_unit_interval`: 符号が入れ替わる合成場で全セル `0 <= φ <= 1` かつ有限
  - `scalar_limiter_venkatakrishnan_smooth_field_near_one`: 直交格子で `q = x² + y²` の滑らかな場（臨界点から十分離れた内部セルのみ）で `φ >= 1 − 1e-2`。**Review Focus 1 を受けるケース**
  - `scalar_limiter_venkatakrishnan_zero_gradient_guard`: `q` 定数（∇q=0）で φ が有限かつ NaN でない
- [ ] **Step 2**: ビルドして RED を確認（`scalar_slope_limiter.hpp` 未存在でビルド失敗）。出力を報告書へ保存
- [ ] **Step 3**: `.hpp` / `.cpp` を実装。CMake の lib と gate foreach に登録
- [ ] **Step 4**: `./build/s6_scalar_recon_gate` で 4/4 ALL PASS、`ctest` **14/14**
- [ ] **Step 5**: 混入走査・clang-tidy を通し、コミット: `feat(s6): スカラー専用の勾配制限関数を追加`

### Task 2: スカラー面値再構成（`ScalarReconstructor`）

**Files:**
- Create: `programs/include/rans/turb/scalar_reconstructor.hpp`、`programs/src/turb/scalar_reconstructor.cpp`
- Modify: `programs/tests/gates/s6_scalar_recon_gate.cpp`（ケース追加）

**Interfaces:**
- Consumes: `ScalarSlopeLimiter`（Task 1）、`rans::Mesh`（`cell_centroid` / `face_centroid` / `faces` / `patches`）
- Produces:

```cpp
// scalar_reconstructor.hpp
class ScalarReconstructor {
 public:
  virtual ~ScalarReconstructor() = default;
  // 面ごとの再構成値 phi_L（owner 側）/ phi_R（neighbour 側）を埋める。
  // external[fi] は境界面の外部値（内部面は未使用）、bc_flag[fi] は BC 登録面 = 1、preserve = 0。
  // 内部面: phi_L = q_o + φ_L[(1−κ)(∇q)_o·r_L + (κ/2)(q_n − q_o)]、phi_R は鏡像。
  // BC 境界面: phi_L は owner 側再構成、phi_R = external[fi]（既知値なので再構成誤差なし）。
  // preserve 境界面: phi_L = phi_R = q_o（1 次のまま・補正ゼロ）。
  virtual void reconstruct(const Mesh& mesh, std::span<const double> q,
                           std::span<const double> grad3, std::span<const double> external,
                           std::span<const double> bc_flag, std::span<double> phi_L,
                           std::span<double> phi_R) const = 0;
};
class FirstOrderScalarReconstructor final : public ScalarReconstructor;  // phi_L = phi_R = q_o
class MusclScalarReconstructor final : public ScalarReconstructor {
 public:
  explicit MusclScalarReconstructor(std::unique_ptr<ScalarSlopeLimiter> limiter,
                                    double kappa = 0.0);
};
```

- [ ] **Step 1**: Gate に 5 ケース追加（RED）
  - `scalar_recon_first_order_equals_cell_value`: 全面で `phi_L == phi_R == q[owner]`（厳密）
  - `scalar_recon_uniform_field_no_change`: 一様場で全面 `phi_L == phi_R == q`
  - `scalar_recon_linear_field_exact`: 無制限（Task 1 の Gate 内 `φ = 1` 部品）・κ=0・直交格子の線形場 `q = 2x − 3y + 1` で、内部面の `phi_L` が `q(x_face)` に 1e-12 以内（2 次スキームが線形場を壊さないこと）
  - `scalar_recon_boundary_inflow_uses_external`: 流入境界面で `phi_R == external`（厳密）
  - `scalar_recon_preserve_face_uses_owner_value`: 未登録 patch の面で `phi_L == phi_R == q[owner]`
- [ ] **Step 2**: RED 確認
- [ ] **Step 3**: 実装。`r_L = x_face − x_owner` は部品内でメッシュから計算する（`ScalarTransport` に持たせない）。ループ内に分岐を置かないため、preserve 判定は `bc_flag` と `active` を掛けた重みで吸収する
- [ ] **Step 4**: Gate 9/9 ALL PASS、`ctest` 14/14
- [ ] **Step 5**: 検査を通し、コミット: `feat(s6): スカラーの κ-MUSCL 面値再構成を追加`

### Task 3: `ScalarTransport` への注入と deferred correction

**Files:**
- Modify: `programs/include/rans/turb/scalar_transport.hpp`、`programs/src/turb/scalar_transport.cpp`
- Modify: `programs/tests/gates/s6_scalar_recon_gate.cpp`（ケース追加）

**Interfaces:**
- Consumes: `ScalarReconstructor`（Task 2）
- Produces:
  - `ScalarTransport(const Mesh& mesh, const IdealGas& gas, const WallDistanceField& dist, std::unique_ptr<ScalarReconstructor> recon = std::make_unique<MusclScalarReconstructor>(std::make_unique<ScalarVenkatakrishnanLimiter>(1.0)));`（既定が 2 次系）
  - 内部に `mutable std::vector<double> face_conv_corr_;`（面ごとの `ΔF`）と `std::vector<double> phi_L_, phi_R_;`

**補正の載せ方（設計書 6.3。符号は Gate で実測確定）:**
- `prepare()` の面ループ後（`face_mdot_` / `face_ext_` / `face_bc_` 確定後）に `recon_->reconstruct(...)` を呼び、`face_conv_corr_[fi] = (wpos·phi_L + wneg·phi_R) − face_flux_at_対流寄与(fi)` を計算する。拡散項は含めない
- `assemble_system()` の `rhs[c]` に、`bc_rhs_` と同じ符号経路で `ΔF` のセル集計を加える
- `face_flux_at()` は `ΔF` を含めた値を返す（`residual_cells` / `residual_l2` / `net_boundary_flux_sum` が補正込み＝2 次残差を読むようにする）
- 陰行列（`diag_spatial_` / `off_coef_` / `lam_*`）は変更しない

- [ ] **Step 1**: Gate に 4 ケース追加（RED）
  - `deferred_correction_zero_for_first_order_part`: `FirstOrderScalarReconstructor` を注入した `step()` の結果が、注入前の既存実装と同じリテラルに一致（機械精度）。**Review Focus 3 の一部**
  - `deferred_correction_fixed_point_is_second_order`: 1 次元相当の直交格子・一様速度で線形場を流す。2 次系は線形場を保つ（内部セルの更新後値が初期線形値に 1e-10 以内）、1 次系（`FirstOrderScalarReconstructor`）は減衰する。両者の差が 1e-6 以上あることを併せて検査。**Review Focus 2 を受けるケース**
  - `deferred_correction_conservation_identity`: 補正込みで `Σ_c residual_cells[c] == net_boundary_flux_sum + Σ_c V_c(Λ_c φ_c − s_c)` が機械精度（源項なし・SaModel ありの両方）
  - `deferred_correction_implicit_matrix_unchanged`: 2 次系と 1 次系で `diag_spatial_` / `off_coef_` 相当の陰係数が同一であること（対角・オフを公開しないため、`step()` 1 回の更新量が 1 次陰行列の予測範囲に収まることで間接検査する。検査方針に迷ったら実装前に質問すること）
- [ ] **Step 2**: RED 確認
- [ ] **Step 3**: 上記のとおり実装。`ΔF` の符号は Step 1 の固定点ケースが通る符号で確定し、導出をコメントに書く
- [ ] **Step 4**: Gate 13/13 ALL PASS、`ctest` 14/14
- [ ] **Step 5**: `./build/s6_turb_transport_gate` と `./build/s6_sa_gate` を実行し、**失敗したケース名を全件報告書に列挙**（この時点で失敗してよい。修正は Task 4）。製品コードはこの状態でコミット: `feat(s6): スカラー対流に deferred correction を導入`
- [ ] **Step 6**: `ScalarLineSgs::solve` の `sweeps>=2` が数学的に no-op（設計書 8 節）を決着させる。前進スイープが上位隣接の現行値を読む**真の Gauss-Seidel 形へ直す**か、`ScalarTransportSpec::line_sweeps` を削除して 1 sweep 固定と宣言するかのどちらかを選び、選んだ理由を `docs/s6_implementation.md` に書く。直した場合は `line_sgs_diag_dominant` など既存ケースの計数を再検証し、`sweeps>=2` で解が実際に変わることを示す新ケースを `s6_turb_transport_gate` に追加する。この Step は独立のコミット: `fix(s6): スカラー LU-SGS の sweeps を実挙動と一致させる`

### Task 4: 既存 Gate 36 ケースの対流依存リテラルのトリアージ

**Files:**
- Modify: `programs/tests/gates/s6_turb_transport_gate.cpp`、`programs/tests/gates/s6_sa_gate.cpp`
- Modify: `docs/s6_implementation.md`（トリアージ表）

**Interfaces:**
- Consumes: `FirstOrderScalarReconstructor`（Task 2）、既定 2 次の `ScalarTransport`（Task 3）

方針（設計書 7.4）: 従来リテラルを**書き換えて合格させない**。対流 1 次の挙動を検証しているケースは `FirstOrderScalarReconstructor` を注入して旧値をそのまま再現させ、2 次系の挙動を見るべきケースは新規ケースとして起こす。判断に迷うケースは「そのケースが主張している物理は何か」で決め、判断根拠を表に書く。

- [ ] **Step 1**: Task 3 で失敗したケースを全件列挙し、`従来値を維持（1 次注入）` / `2 次ケースとして新設` / `そもそも無関係（別の原因）` に分類した表を報告書へ書く
- [ ] **Step 2**: 分類に従って Gate を編集。1 次注入に切り替えるケースは `ScalarTransport` 構築時に `FirstOrderScalarReconstructor` を渡す
- [ ] **Step 3**: `./build/s6_turb_transport_gate` **20/20**、`./build/s6_sa_gate` **16/16**、`ctest` 14/14
- [ ] **Step 4**: トリアージ表を `docs/s6_implementation.md` の 5 章節へ追記（ケース名・旧判定・採った手・理由）
- [ ] **Step 5**: 検査を通し、コミット: `test(s6): 既存輸送 Gate を 1 次・2 次に振り分け直した`

### Task 5: `flat_plate_main --turb sa` を 2 次既定へ切り替え

**Files:**
- Modify: `programs/main/flat_plate_main.cpp`
- Modify: `docs/s6_implementation.md`（スモーク実測）

**Interfaces:**
- Consumes: 既定 2 次の `ScalarTransport`（Task 3）
- Produces: `--turb sa` の SA 対流が 2 次系。`--turb_recon {first,muscl2}` は**追加しない**（実行時切替を増やさない）

- [ ] **Step 1**: 変更前に基準 stdout を取得: `./build/flat_plate_main --nx 48 --ny 24 --steps 100 > /tmp/opencode/s6acq/fp_laminar_before_ch5.txt`
- [ ] **Step 2**: `--turb sa` 経路が既定の 2 次系になることを確認（`ScalarTransport` 構築が既定引数で通ることを読取確認。コード変更が不要なら「不要だった」と報告に書く）
- [ ] **Step 3**: 同一コマンドの laminar stdout が Step 1 と `diff` で完全一致することを確認
- [ ] **Step 4**: `./build/flat_plate_main --nx 48 --ny 24 --steps 100 --turb sa` を実行し、`results/S6/flat_plate_sa_smoke_ch5.log`（Git 登録外）へ保存。**クリップ発動セル数**（step ごとに `ν̂` が 0 へクリップされたセル数）を出力に加えて記録する。**Review Focus 4 を受ける**
- [ ] **Step 5**: 実測（外側反復数・最終残差・輸送残差・converged・クリップ発動数・μ_t 範囲）を `docs/s6_implementation.md` へ記録し、コミット: `feat(s6): 実機の SA 対流を 2 次系へ切り替えスモーク実測を記録`

### Task 6: MMS ハーネス（段階 1: 速度場固定の SA 輸送 MMS）

**Files:**
- Create: `programs/tests/verification/sa_mms_verification.cpp`
- Modify: `programs/CMakeLists.txt`（verification foreach と `--quick` の add_test）

**Interfaces:**
- Consumes: `BoxMeshGenerator`（直交構造格子）、`ScalarTransport`（既定 2 次）、`SaModel`、`TurbBcSet`（`TurbPreserveBc` を使わず全 patch を Dirichlet で囲う）
- Produces: `results/S6/mms_sa.json`（Git 登録外）に場別 `p_obs` と誤差表

設計（設計書 7.1 段階 1）:
- 壁なし Dirichlet 囲い。速度場・圧力場は既知の製造解に固定し、`ScalarTransport` に渡す `prim` は更新しない（平均流は解かない）
- 源項は本番 `SaModel` を使い、既知解を代入した残差の符号反転を製造源として足し込む源項部品を Gate 外（検証ファイル内）に置く
- 壁距離は既知の滑らかな正値場を `WallDistanceField` の公開メンバへ直接埋めて注入し、`check_all_defined()` と `check_finite_positive()` を通す
- 製造解は臨界点を持たない関数形（Venkatakrishnan が φ→1 になるため。設計書 6.2 の注意）
- 3 格子系列で `p_obs = ln(E(h1)/E(h2))/ln(h1/h2)` を ν̂ 場について算出。非線形収束は残差を初期値に対し 3 桁以上落としてから誤差評価。届かなければ skip＋理由

- [ ] **Step 1**: 最初に**最小格子 1 段階だけ**を 100 step で走らせ、実行時間を計測して報告書に書く。30 分を超える見込みならここで DONE_WITH_CONCERNS として停止し、格子サイズを相談
- [ ] **Step 2**: 検証ドライバを実装（`--quick` で小格子のみ、`--out <path>` で JSON 出力。既存 `navier_mms_verification.cpp` の引数・出力様式に揃える）
- [ ] **Step 3**: 3 格子系列を実行し、`results/S6/mms_sa.json` と診断プロット（`programs/tools/` の既存後処理に倣う）を生成
- [ ] **Step 4**: `p_obs` を報告。**2 に届かない場合は数値をいじらず、実測と疑わしい原因の切り分け経過を書く**
- [ ] **Step 5**: CMake 登録を確認（`ctest` **15/15**、`sa_mms_verification_quick` が verification ラベルで通る）、コミット: `feat(s6): 速度場固定の SA 輸送 MMS ハーネスを追加し空間次数を実測`

### Task 6b: `step()` の不動点が残差零と一致するようにする

Task 6 のレビューで、製品コード未改造のプローブにより確定した欠陥の対処（2026-11-24 追加）。

**Files:**
- Modify: `programs/src/turb/scalar_line_sgs.cpp`（必要に応じて `src/turb/scalar_transport.cpp` と `include/`）
- Modify: `programs/tests/gates/s6_turb_transport_gate.cpp`（新ケース）
- Modify: `docs/s6_implementation.md`

**Interfaces:**
- Consumes: `residual_cells()`（補正込み 2 次残差）、`assemble_system()` の `diag` / `lower` / `upper`
- Produces: `step()` の反復不動点が `residual_cells() = 0` と一致する SA 輸送。Task 8 の実機収束が其上に載る

欠陥の実測: 一様 `ν̂ ≡ 2`・一様速度・源なし・全 patch Dirichlet 2 で `residual_l2 = 0` なのに、1 回の `step()` で `ν̂` が 0.627922 〜 1.762398 へ動き、1001 回後も残差 L2 = 3.73e2 で 2 に戻らない。原因は `ScalarLineSgs::solve` が `x_star` を零初期化して前進 `(D−L)x* = rhs`・後退 `(D−U)x = D x*` を行うため不動点演算子が `(D−L)D⁻¹(D−U) = D−L−U + L D⁻¹ U` となり、不動点が `R₂ + ½Σλ_f(φ_o−φ_nb) + L D⁻¹ U φ = 0` を満たすこと。ラグ項も因子分解誤差も残差零と一致しない。Task 3 の「線形系の固定点で `F2 + 拡散 + 源項 = 0`」という主張（`scalar_transport.cpp:353-358` のコメント）とも矛盾する。

- [ ] **Step 1**: 欠陥を再現する Gate ケースを先に書く（`residual_cells() = 0` の場で `step()` が場を動かさないこと。一様場ケースと、非一様な既知解を Newton で用意して一致を見るケースの 2 本）。RED 出力を保存すること
- [ ] **Step 2**: 修正方針は実装者が選び、理由を docs に書く（候補: 増分量形式の LU-SGS（`R = 0` なら `Δφ = 0` が厳密に解になる形）/ 前進スイープの右辺にラグ項 `U φ^n` を載せる / 対称 Gauss-Seidel への変更）。**陰行列の定義（`diag` / `lower` / `upper` の意味）を変える場合は、Task 3 の「陰行列は 1 次上流のまま」の主張との整合を docs に書く**
- [ ] **Step 3**: 既存 Gate の期待値を書き換えて合格させない。リテラルが変わる場合は Task 4 と同じトリアージ（1 次明示注入で旧値を守る）をとり、表を docs へ追記する
- [ ] **Step 4**: `s6_scalar_recon_gate` / `s6_turb_transport_gate` / `s6_sa_gate` / `ctest` を全緑にする。実機スモーク（`--nx 48 --ny 24 --steps 100 --turb sa`）の輸送残差・converged・クリップ発動数を再実測し、**改善しなければその事実を記録**する（悪化させない）
- [ ] **Step 5**: コミット: `fix(s6): スカラー LU-SGS の不動点が残差零と一致するようにする`

### Task 6c: 境界拡散係数を 2 次化し MMS の空間次数を再測する

Task 6 の MMS が `p_obs` L2 0.9067 / L∞ 0.8979（クリップカウンタは全格子 0）を示した。レビューがコードと突き合わせて 1 次誤差の所在を特定したため、その対処を追加する（2026-11-24 追加）。

**Files:**
- Modify: `programs/src/turb/scalar_transport.cpp`（境界面の拡散係数評価）
- Modify: `programs/tests/gates/s6_scalar_recon_gate.cpp`（境界拡散流束の 2 次性を直接見るケース）
- Modify: `docs/s6_implementation.md`（MMS 再測表）

**Interfaces:**
- Consumes: Task 6 の MMS ハーネス（`sa_mms_verification.cpp`）と `residual_cells()`
- Produces: `results/S6/mms_sa.json` の更新（Git 登録外）と `p_obs` 再測値

特定した 1 次誤差: `scalar_transport.cpp:281-285` で境界面は `other_phi = face_ext`（面上の値）を取り `nu_hat_f = 0.5(φ_o + other_phi)` とするため、評価点が面から h/4 内側になり O(h) の境界流束誤差が生じる。内部面は `other_phi = φ_nb`（両者セル中心）で 2 次精度。MMS で境界 2 層を除外しても p≈0.79 で回復しないのは、楕円系の境界誤差が領域全体へ伝播することと整合する。

- [ ] **Step 1**: 境界面の拡散係数を面上で評価する形へ直す（候補: `ν̂_f` を面上値 `face_ext` で評価する / 2 次片側外挿で面値を作る）。**内部面の 2 点面差分と平均流 5×5 離散は変更しない**。クリップを増やさない
- [ ] **Step 2**: 境界拡散流束の 2 次性を直接見る Gate ケースを追加する（既知の線形場を Dirichlet で囲み、境界面を通る拡散流束が機械精度で一致すること）
- [ ] **Step 3**: MMS を 3 格子で再測し、`p_obs`（L2 / L∞）とクリップカウンタを報告する。**2 に届かなければ数値をいじらず、残る 1 次要因の切り分けを書く**
- [ ] **Step 4**: 既存 Gate と `ctest` を全緑にする。拡散依存のリテラルが変わる場合は Task 4 と同じトリアージで根拠を表に書く
- [ ] **Step 5**: コミット: `fix(s6): SA 輸送の境界拡散係数評価を 2 次化し MMS を再測`

### Task 6d: 境界対流の閉包を分離し、支配要因を直して MMS を再測する

Task 6c のレビューが分離実験（A〜F）を再実行し、対流をゼロにすると p=1.9917 へ回復する一方、既定では p≈0.90 に留まることを再現した。VK リミッタは主因でない（φ=1 固定で p=0.9433、既定との差 0.3% 以下）ことも実測済み。残る 1 次誤差は対流経由だが、境界対流のどの部品が支配的かは未分離のため、まず分離してから直す（2026-11-24 追加）。

**Files:**
- Modify: `programs/tests/verification/sa_mms_verification.cpp`（分離実験を再現可能にする。`--variant <name>` 等の追加）
- Modify: `programs/src/turb/scalar_transport.cpp`（支配要因の修正。内面 2 点差分と平均流離散は不変）
- Modify: `programs/tests/gates/s6_scalar_recon_gate.cpp`（修正部品の検査）
- Modify: `docs/s6_implementation.md`（分離表と MMS 再測表）

**Interfaces:**
- Consumes: Task 6/6c の MMS ハーネスと `residual_cells()`、`MusclScalarReconstructor`
- Produces: 再現可能な分離実験（リポジトリから実行できる形）と `p_obs` 再測値

- [ ] **Step 1**: 分離実験を**リポジトリから再現できる形**で実装する（`sa_mms_verification.cpp` に `--variant` を足すか、`programs/tools/` にプローブを置く。`/tmp` の一時ファイルだけで終わらせない）。最低限、次を 2 格子以上で測る:
  - 境界面の対流面値を解析値に差し替えた系（境界閉包が主因かの確定）
  - 境界セルの LS 勾配を解析勾配に差し替えた系（片側ステンシルの寄与）
  - 流入境界の `ext` を面上値のまま使う系／セル平均へ統一した系（BC シフト不整合の寄与）
  - 対流ゼロ（Task 6c で p=1.9917 と確認済みの基準）
- [ ] **Step 2**: 支配要因を製品コードで直す。**内面の 2 点面差分・平均流 5×5 離散・`ViscousTerm`・`EquationSystem` は変更しない**。クリップは増やさない。deferred correction の符号整合（owner `+ΔF` / neighbour `−a·ΔF`）と保存則を壊さない
- [ ] **Step 3**: 修正部品について、既知場での境界対流面値または流束が機械精度であることを見る Gate ケースを追加する（RED→GREEN の両実測）
- [ ] **Step 4**: MMS を 3 格子で再測し `p_obs`（L2 / L∞）とクリップカウンタを報告する。**2 に届かなければ数値をいじらず**、残る要因の切り分けと、これ以上の改善に必要な作業の見積もりを書く（コントローラーが人間へ基準変更を相談する判断材料にする）
- [ ] **Step 5**: 既存 Gate と `ctest` を全緑（リテラルが変わる場合は Task 4 と同じトリアージで根拠を表に書く）。コミット: `fix(s6): SA 輸送の境界対流閉包を分離し空間次数を再測`

### Task 7: Couette / Poiseuille の層流極限

**Files:**
- Create: `programs/tests/verification/sa_laminar_limit_verification.cpp`
- Modify: `programs/CMakeLists.txt`

**Interfaces:**
- Consumes: `BoxMeshGenerator`、`EquationSystem`／`Solver`（平均流）、`ScalarTransport`＋`SaModel`
- Produces: `results/S6/laminar_limit_sa.json`（Git 登録外）

- [ ] **Step 1**: 検証ケースを 2 つ定義する。Couette（上壁移動・下壁静止）と Poiseuille（圧力勾配駆動）で、ν̂ が解に寄与しない条件（入口 ν̂/ν を十分小、または壁で 0 に保たれる条件）を選ぶ。解析解は既知の速度分布
- [ ] **Step 2**: 速度分布の最大誤差と、SA を付けない層流実行との差を算出して JSON へ
- [ ] **Step 3**: criteria の収束条件（残差 3 桁低下＋直近 100 step の増減 < 1e-5）を満たした実行だけを採用し、満たさなければ skip＋理由
- [ ] **Step 4**: `ctest` **16/16**、コミット: `feat(s6): Couette/Poiseuille 層流極限の検証を追加`

### Task 8: ZPG 平板の壁則適合と連成収束

**Files:**
- Modify: `programs/main/flat_plate_main.cpp`（壁則プロット出力が必要なら。`--field-out` 書式は変更しない）
- Modify: `docs/s6_implementation.md`

**Interfaces:**
- Consumes: `flat_plate_main --turb sa`（Task 5）、`WallDistanceField`、`--field-out` の既存ダンプ

- [ ] **Step 1**: 壁第一点 `y+ ≤ 1` を満たす格子を 1 段階用意し、実行時間を測ってから系列サイズを決める（30 分超なら相談）
- [ ] **Step 2**: `--turb sa` で実行し、`u+ = u/u_τ`、`y+ = y u_τ/ν` の分布と ν̂ 分布を取得。`u_τ` の算出方法（壁面せん断応力から）をコードコメントと docs に書く
- [ ] **Step 3**: 対数則との比較プロットを `results/S6/` に生成し、**定性一致**までを判定する（数値閾値を勝手に設けない）
- [ ] **Step 4**: 連成が収束しない場合は、外側反復上限・CFL・収束判定など criteria に触れない範囲の調整を私の裁量で入れてよいが、**収束しなかった場合は直そうとせず実測を記録し skip を pass にしない**。調整を入れた場合は入れた理由と実測前後を docs に書く
- [ ] **Step 5**: 結果を `docs/s6_implementation.md` へ記録し、コミット: `feat(s6): ZPG 平板の壁則適合と連成収束の実測を記録`

### Task 9: 文書確定と `mms.tol_p` 承認依頼

**Files:**
- Modify: `docs/s6_implementation.md`（5 章を確定）
- Modify: `STATUS.md`（100〜150 行を維持、他 Stage 不変）
- Modify: `openspec/changes/s6-turbulence-2d/tasks.md`（5.1〜5.4 のチェックと完了記録）
- Modify: `openspec/changes/s6-turbulence-2d/design.md`（Open Questions の解消を反映）

- [ ] **Step 1**: `docs/s6_implementation.md` の 5 章に、次数実測表・MMS 段階 1 の実測・段階 2 の到達状況・Couette/Poiseuille・平板壁則・クリップ発動実測・不成立だった手法を記録
- [ ] **Step 2**: `mms.tol_p` の承認依頼案を Task 6 の実測から導き、`STATUS.md` とコミットメッセージに「未承認（承認待ち）」と明記して提示する。**criteria ファイルへは書き込まない**
- [ ] **Step 3**: `openspec/.../design.md` の Open Questions から「乱流 MMS の空間次数目標」を解消済みとして更新（決定事項は本文の D 節へ追記）
- [ ] **Step 4**: `tasks.md` の 5.1〜5.4 にチェックと完了記録。到達していない項目（段階 2 など）はチェックせず理由を書く。criteria 判定は書き換えない
- [ ] **Step 5**: 混入走査 0 件を確認し、コミット: `docs(s6): 5 章の検証結果を確定し mms.tol_p の承認依頼を記録`

### Task 10（条件付き）: MMS 段階 2 — NS+SA 連成

**発動条件**: Task 8 で連成が収束条件（残差 3 桁低下＋直近 100 step の増減 < 1e-5）を満たした実行に到達していること。到達していなければ**このタスクは実行せず**、`docs/s6_implementation.md` に「段階 2 は連成収束未確立のため次ラウンドへ」と記録する（未到達を pass にしない）。

**Files:**
- Modify: `programs/tests/verification/sa_mms_verification.cpp`
- Modify: `docs/s6_implementation.md`

**Interfaces:**
- Consumes: Task 6 のハーネス（同じ製造解・同じ格子系列）

- [ ] **Step 1**: 平均流も解く形へ拡張する。平均流の製造源に、製造された ν̂ から `SaModel::compute_eddy_viscosity` で得た `μ_t` を反映させた項を含める
- [ ] **Step 2**: 3 格子系列を実行し、ν̂ 場と平均流場それぞれの `p_obs` を `results/S6/mms_sa_coupled.json`（Git 登録外）へ
- [ ] **Step 3**: 段階 1 の `p_obs` との差を報告。連成で次数が落ちる場合は原因の切り分け（収束不足か離散か）を実測で書く
- [ ] **Step 4**: コミット: `feat(s6): NS+SA 連成の MMS を追測`

---

## 完了条件

- `ctest` **16/16**、`s6_scalar_recon_gate` 13/13、`s6_turb_transport_gate` 20/20（＋sweeps 新ケース）、`s6_sa_gate` 16/16
- 層流既定 stdout が変更前と完全一致
- ν̂ 場の `p_obs` が実測で報告されている（2 に届かなかった場合はその事実と切り分け経過）
- `ScalarLineSgs::solve` の `sweeps` no-op が解消されているか、API から削除されているか（Task 3 Step 6）
- MMS 段階 2 は発動条件を満たした場合のみ実行し、未実行ならその理由が記録されている
- `mms.tol_p` は未承認のまま（承認依頼が提出済み）
- skip を pass にしていない
