# S3 criteria proposal — DRAFT, PENDING HUMAN APPROVAL

Status: `draft`, `criteria_status = pending_human_approval`, `toml_edited = false`, `s2_status = approved (2026-11-11)`, `s3_status = not_started`。本書は実装者が書いた**提案**であり、S3 を承認しない。`programs/tests/criteria/numerical_verification.toml` を編集しない。S2 の formal numerical acceptance は human instruction により **approved (2026-11-11)** となった。すべての閾値は測定前の提案であり、測定値・承認値ではない。

## 0. 適用範囲と読み方

- 対象: S3 の Rusanov（local Lax–Friedrichs）と Roe。中心流束は S3 の mainstream 候補ではなく、比較の diagnostic baseline にのみ使う。中心流束は本 criteria の eligibility/selection の対象外である。
- 対象ケース: V1 uniform flow、V2 stationary contact、V3 moving contact、V4 smooth density pulse、V5 linearized acoustic、V6 isentropic vortex、V7 wall-bounded quiescent box。V8 Sod は entropy 条件承認前は diagnostic only で、PASS/FAIL を持たない。
- Tier:
  - Tier 0: process/structural（実行・build・criteria status）。
  - Tier 1: strict identities（algebraic/bitwise。roundoff を許さないものと、明示した roundoff のみ許すものを分ける）。
  - Tier 2: roundoff/truncation（浮動桁・時間積分・幾何 closure）。
  - Tier 3: case-specific acceptance（各ケースの定性・bounds・不変量）。
  - Tier 4: refinement/accuracy（格子・時間次数、ε scaling）。
  - Tier 5: entropy（smooth isentropic のみ。shock は gate にしない）。
  - Tier 6: flux-selection tradeoff（accuracy/robustness/cost の選択規則）。
- 用語:
  - 「厳密」は、IEEE-754 の同一演算・同一順序で bitwise に一致することを要求する。ただし `-0.0` と `+0.0` は数値比較で等しいとして扱い、bit pattern の一致を要求しない。
  - 「roundoff」は、代数的に zero だが浮動加算順序で残る差を、明示した相対 norm で許す。
  - 「提案」は測定前の engineering value。測定後に人間が承認または改訂する。solver 出力に合わせて閾値を fit しない。

## 1. 共通定義

### 1.1 記号

```text
N: grid resolution（1D は cell 数、2D は一方向 cell 数）
V_i: cell volume
U_i: cell-average conservative state
q_i: density, pressure, momentum, total energy のいずれか
q_exact,i: 解析解の cell average（2-point Gauss、2D は 2x2）
R_i: area-scaled residual
s_i = p_i / rho_i^gamma
contact center: max_i |rho_{i+1}-rho_i| の face 位置、または密度 50% crossing の位置（cell 単位）
vortex center: density 最小の cell center（β>0 の isentropic vortex）
```

`s_i` は厳密な比 entropy ではなく、等 entropy 不変量 `p/rho^gamma` の単調 proxy である。S3 はこの proxy の初期値からの drift を entropy 判定に使う。

### 1.2 Norms・正規化

```text
e_L1(q)  = Σ_i V_i |q_i - q_exact,i| / Σ_i V_i
e_L2(q)  = sqrt( Σ_i V_i (q_i - q_exact,i)^2 / Σ_i V_i )
e_L∞(q)  = max_i |q_i - q_exact,i|
e_rel(q) = e_L2(q) / max(1, max_i |q_exact,i|)
p_obs    = log(e_N / e_2N) / log(2)
```

- 主比較は density と pressure の L2。接触波は density の L1。V6 は density/pressure の L2 と L∞。
- `q_exact,i` は cell average を使う。pointwise 値との混同を避ける。
- `e_rel` の分母は exact の最大値または 1。zero でないことを保証する。

### 1.3 Conservation

```text
D_m   = |Σ_i V_i rho_i(t) - Σ_i V_i rho_i(0)| / max(1, Σ_i V_i rho_i(0))
D_E   = |Σ_i V_i (rhoE)_i(t) - Σ_i V_i (rhoE)_i(0)| / max(1, Σ_i V_i (rhoE)_i(0))
D_mom = |Σ_i V_i (rho u)_i(t) - Σ_i V_i (rho u)_i(0) - F_wall t| / max(1, Σ_i V_i |rho u|_i(0))
```

`F_wall` は slip wall の運動量 flux の和。wall がない periodic case は `F_wall = 0`。wall がある quiescent case は `F_wall` を分離し、`D_mom` を「wall force を含めた balance」として評価する。wall force を無視して運動量保存 fail と判定しない。

### 1.4 Entropy

```text
D_s = max_i |s_i(t) - s_i(0)| / s_ref,   s_ref = p0 / rho0^gamma
```

V6/V5 の `s_i(0)` は cell-average projection のため exact constant からずれる。したがって `D_s` は初期値からの drift とし、初期 projection deviation を別に報告する。V2/V3/V4 は接触波で非 isentropic のため、`D_s` を合否に使わない。

### 1.5 Fixed parameters（比較前に固定）

- `gamma = 1.4`, `R = 287.05 J/(kg K)`（caller-supplied）。
- `CFL = 0.5`、SSP-RK2、共通 `dt`（両 scheme の `stable_dt` の min）。
- Roe: `entropy_fix_coeff = 0.1`, acoustic-only。Rusanov: `speed_safety = 1.0`。
- `T`, `N`, `β`, `ε`, domain は plan §9 の固定値。case ごとに変えない。
- parameter を変えたら全ケースを再実行し、selection record を更新する。case ごとの tuning をしない。

## 2. Tier 0 — Process/structural

| ID | ケース/入力 | 期待/参照（provenance） | 測定/norm | 提案する閾値・規則 | 理由 | 失敗の意味 |
|---|---|---|---|---|---|---|
| S3-P-01 | S3 build と CTest | S3 の全 unit/verification test が登録され、skip なしで実行される。参照は CMake/CTest の登録 | 実行数、skip 数、build log | `ctest -L s3` が全 test を実行し、skip 0。欠落 test は fail | skip を pass にしない | test 登録・build の欠落。S3 を評価できない |
| S3-P-02 | S1/S2 source との差分 | S3 は additive で、S1/S2 の source・公開 API・test を変更しない。参照は git diff | `git diff --stat`、build dependency | S1/S2 の tracked source に変更 0。CMake は `s3_euler` を追加するだけ | S2 契約を保ち、S3 の変更範囲を分離する | S2/S1 の回帰リスク。S3 の結果が S2 契約と混ざる |
| S3-P-03 | criteria/toml の状態 | `numerical_verification.toml` は draft・空 thresholds のまま。S3 proposal は `pending_human_approval` | file hash、status field | TOML を編集しない。test 出力に `provisional` を明示 | 提案と承認を混同しない | 未承認 criteria を PASS と表示する。監査不能 |
| S3-P-04 | scheme dispatch | 呼び出し側が常に scheme を明示する。暗黙の default がない。Central は diagnostic only | API test、grep、runtime log | default scheme なし。Central を S3 の eligibility/selection に使わない | S2 が central だったことを default の理由にしない | S2 の flux choice が暗黙に継承される。選択の証拠が崩れる |

## 3. Tier 1 — Strict identities

これらは Rusanov/Roe の両方に必須。Central は S3-I-08 の diagnostic のみ。

| ID | ケース/入力 | 期待/参照（provenance） | 測定/norm | 提案する閾値・規則 | 理由 | 失敗の意味 |
|---|---|---|---|---|---|---|
| S3-I-01 | 同一 state `U`、同一 face `s`、Rusanov/Roe | `F_s(U,U,s) = physical_flux(U,s)` が componentwise 厳密。Rusanov は `ΔU=0`、Roe は `ΔU=0` で散逸項 0。参照は代数 | componentwise exact equality（bitwise、`±0` は同一視） | 5 component すべて exact。非有限は fail | 2-point consistency は flux の基本性質 | flux の定義・state 変換・face vector の符号の誤り |
| S3-I-02 | `U_L != U_R`、face `s`、Rusanov/Roe | `F_s(U_L,U_R,s) = -F_s(U_R,U_L,-s)`。参照は plan §6 の式と Toro & Tokareva Eq. (27)、Lee Eq. (9.129) | componentwise relative difference `\|a+b\| / max(1,\|a\|,\|b\|)` | `<= 1e-14`（提案）。exact ではない。Roe の sqrt/sum 順序で数 ulp を許す | 中心だけの L/R swap 対称を dissipative flux に transfer しない。正しい反転＋交換の test | flux の法線・状態順序・Roe 固有ベクトルの符号の誤り |
| S3-I-03 | 1 interior face、owner/neighbour residual | owner `+F`、neighbour `-F` の和が componentwise 厳密 zero。参照は `s2::add_face_residual` の会計 | componentwise exact、bitwise | 5 component すべて exact | pairwise conservation の最小単位 | face 会計の符号・index の誤り |
| S3-I-04 | 1 periodic pair、`face_a`/`face_b` | pair ごとに一度だけ flux を計算し、`+F`/`-F` を対応 cell に加える。和は exact zero。参照は plan §8.2 | componentwise exact、bitwise | 5 component すべて exact | periodic の二重 flux や片側適用を防ぐ | periodic BC の conservation 破れ・二重計上 |
| S3-I-05 | slip wall、quiescent mirror state（`u_n=0`） | mass flux = `+0.0`、energy flux = `+0.0`、momentum flux = `p s`。参照は mirror ghost の代数 | componentwise exact | mass/energy は exact zero、momentum は exact `p s_i` | adiabatic slip wall の基本性質 | wall BC の符号・ghost の誤り、mass/energy leak |
| S3-I-06 | invalid gas/state/geometry、非有限 volume、unsupported BC | located `S2Error`/`S3Error`。clipping/floor/repair なし。参照は S2 diagnostics 契約 | error code、context、state の非変更 | 例外または abort。出力 state を substitute しない。診断に cell/face/stage を記録 | no silent repair を保証する | invalid state を黙って修正する。数値結果の信頼性喪失 |
| S3-I-07 | 任意の valid face flux | 5 component が finite。mass は kg/s、momentum は N、energy は W。flux 内で volume 除算をしない | `isfinite`、次元の手計算、API review | すべて finite。volume 除算は integrator のみ | 次元・units の誤りを早期に検出 | 非有限・次元不整合。physical flux の誤り |
| S3-I-08 | Central diagnostic | Central は L/R swap 対称。Rusanov/Roe にはこの test を適用しない。参照は plan §2.3 の訂正 | test design review、Central の swap equality | Central の L/R swap は exact。Rusanov/Roe は S3-I-02 のみ | S2 文書の「Rusanov symmetric」を再導入しない | 誤った対称性 test が dissipative flux を不当に pass/fail する |

## 4. Tier 2 — Roundoff/truncation

| ID | ケース/入力 | 期待/参照（provenance） | 測定/norm | 提案する閾値・規則 | 理由 | 失敗の意味 |
|---|---|---|---|---|---|---|
| S3-R-01 | V1 periodic Cartesian、V7 S1 unit_cube、N=32/64 | 各 cell の residual は 0（Cartesian の face vector が exact に cancel）。S1 box は closure roundoff。参照は定数解 | `max_i \|R_i\| / Σ_f \|F_f\|`（cell ごと）、componentwise | Cartesian periodic は exact 0。S1 unit_cube は `<= 1e-12`（提案） | 一様流の residual は代数 0。S1 幾何は closure roundoff を含む | flux の一様流 consistency・face vector・residual 会計の誤り |
| S3-R-02 | V1–V7、閉領域（periodic または wall）、T まで | total mass/energy は保存。参照は §8.3 の会計 | `D_m`, `D_E`（§1.3） | `<= 1e-12`（提案、未測定）。step 数と最終 step を記録 | interior/periodic の exact cancellation と wall の zero flux から、roundoff のみが残る | 保存則の破れ。BC の leak、periodic の二重計上、会計の誤り |
| S3-R-03 | V7 wall quiescent box、S1 unit_cube | global momentum の residual は `p Σ s`。参照は定数解＋slip wall | `\|Σ_i R_mom,i\| / (p0 Σ_f A_f)` | `<= 1e-12`（提案、未測定） | 幾何 closure の roundoff のみ。wall force を分離して評価 | wall の運動量会計・体積/face の誤り |
| S3-R-04 | scalar linear ODE `dU/dt=λU`、SSP-RK2 | 解析解 `exp(λt)`。参照は Gottlieb & Shu 1998 | `p_obs`（dt を 2 倍/半分）、2 格子以上 | `1.8 <= p_obs <= 2.2`（提案） | SSP-RK2 は 2 次。Euler の安定性証明ではない | 時間積分の次数・stage 係数の誤り |
| S3-R-05 | 最終 step で `dt` を `T-t` に調整するケース | mass/energy defect が R-02 と同じ桁。参照は §8.1 | `D_m`, `D_E` | R-02 と同じ `1e-12`（提案） | last-step adjustment が保存会計を壊さない | 最終 step の実装誤り・時間外挿 |

## 5. Tier 3 — Case-specific acceptance

以下は Rusanov/Roe の両方に必須。閾値は定性・bounds の提案であり、accuracy の主判定は Tier 4 で行う。

### S3-C-01 V1 uniform flow

- ケース/入力: V1、periodic 2D Cartesian、N=32/64、T=0.01 s。
- 期待/参照: 定数解。厳密解は初期値と同じ。provenance は Euler の自明な定数解。
- 測定/norm: `max_i |U_i(T)-U_i(0)| / max(1,|U_i(0)|)`、componentwise。
- 提案: Cartesian periodic では bitwise unchanged（exact）。
- 理由: 一様流では residual が exact 0。SSP-RK2 は `U+dt*0` で不変。
- 失敗の意味: flux/BC/residual の一様流誤差。保存則以前の基本 bug。

### S3-C-02 V2 stationary contact

- ケース/入力: V2、periodic 1D、N=64/128/256、T=0.005 s、界面は cell face。
- 期待/参照: `u=0`、`p=p0` 一定、密度 jump は時間不変。provenance は Euler の接触波（`u,p` 一様）。
- 測定/norm: `max|u|/a0`、`max|p-p0|/p0`、`min rho/min(rho_L,rho_R)`、`max rho/max(rho_L,rho_R)`、contact center の drift（cell 単位）、新 extremum の有無。
- 提案: `max|u|/a0 <= 1e-12`、`max|p-p0|/p0 <= 1e-2`、density は片側 bounds（`min rho/min(rho_L,rho_R) >= 1 - 1e-12`、`max rho/max(rho_L,rho_R) <= 1 + 1e-12`）を満たし、新 extremum なし。cell ごとの密度不変は要求しない（Rusanov の拡散で min/max が内側へ動くことを許す）。center drift `<= 1 cell`。
- 理由: 接触波は `u,p` を保つ。Rusanov は中間波を拡散し得るため、密度の拡散は許すが、pressure/velocity の大きな振動は許さない。1% は定性 acceptance の提案。
- 失敗の意味: 接触波で pressure/velocity の spurious oscillation、density の bounds 破れ、contact の非物理的移動。

### S3-C-03 V3 moving contact

- ケース/入力: V3、periodic 1D、N=64/128/256、T=0.005 s、`u=30 m/s`。
- 期待/参照: `rho(x,t)=rho0(x-ut)`、`u,p` 一定。provenance は接触波の Galilean shift。
- 測定/norm: S3-C-02 と同じ。center の予測位置 `x0+uT` からの drift（cell 単位）。
- 提案: `max|u-u0|/a0 <= 1e-12`、`max|p-p0|/p0 <= 1e-2`、density は片側 bounds（`min rho/min(rho_L,rho_R) >= 1 - 1e-12`、`max rho/max(rho_L,rho_R) <= 1 + 1e-12`）を満たし、新 extremum なし。cell ごとの密度不変は要求しない（moving contact は u の絶対値の数値拡散で smeared する）。center drift `<= 1 cell`。
- 理由: 移動接触波も `u,p` 一定。輸送速度の誤りを検出する。
- 失敗の意味: contact の輸送速度・pressure/velocity の振動・bounds 破れ。

### S3-C-04 V4 smooth density pulse（acceptance part）

- ケース/入力: V4、periodic 1D、N=32/64/128、T=0.01 s、`rho=1.225(1+0.2 sin(2πx/L))`、`u=30`、`p=101325`。
- 期待/参照: `rho0(x-ut)`、`u,p` 一定。provenance は平滑な接触波。
- 測定/norm: `max|p-p0|/p0`、`max|u-u0|/a0`、density の min/max、新 extremum。
- 提案: `max|p-p0|/p0 <= 1e-2`、`max|u-u0|/a0 <= 1e-2`、density は片側 bounds（`min rho/min(rho0) >= 1 - 1e-2`、`max rho/max(rho0) <= 1 + 1e-2`、`min(rho0)`/`max(rho0)` は初期場の min/max）を満たし、新 extremum なし。per-cell の密度不変は要求しない。
- 理由: 平滑な density pulse は pressure/velocity を変えない。1% は定性 acceptance。accuracy は S3-A-01。
- 失敗の意味: density 輸送が pressure/velocity を spurious に励起する。periodic BC の誤り。

### S3-C-05 V5 linearized acoustic（acceptance part）

- ケース/入力: V5、periodic 1D、N=64/128/256、T=1 period、`ε=1e-4`。
- 期待/参照: 線形化 Euler の acoustic mode。非線形誤差 `O(ε^2)`。provenance は線形化 Euler の導出。
- 測定/norm: `max|p'|/(ε p0)`、`max|u'|/(ε p0/(rho0 c))`、density の min/max、波形の new extremum。
- 提案: amplitude が初期の `1.01` 倍を超えない。`max|p'| <= 1.01 ε p0`、`max|u'| <= 1.01 ε p0/(rho0 c)`、new extremum なし。位相・accuracy は S3-A-02。
- 理由: 線形音波は非成長。1% の amplitude margin は数値散逸・位相誤差の定性 bound。
- 失敗の意味: 音波の非物理的増幅、nonlinear shock の生成、BC の反射。

### S3-C-06 V6 isentropic vortex（acceptance part）

- ケース/入力: V6、periodic 2D、N=32/64/128、T=0.1 s、`β=5`、center `(5,5)`。
- 期待/参照: 同じ vortex の periodic translation。provenance は Shu ICASE 97-65、式は HyPar case 記述で再確認。
- 測定/norm: density/pressure の `min/max`、初期 bounds からの相対超過、vortex center の drift（cell 単位）、new extremum、`D_s`（S3-E-01）。
- 提案: density/pressure が片側 bounds（`min q/min(q0) >= 1 - 1e-2`、`max q/max(q0) <= 1 + 1e-2`、`q` は density と pressure）を満たし、center drift `<= 1 cell`、new extremum なし。per-cell の不変は要求しない。
- 理由: smooth isentropic vortex は bounded。1% は qualitative bound。accuracy は S3-A-03。
- 失敗の意味: vortex の非物理的 overshoot、center の誤移動、periodic BC の leak。

### S3-C-07 V7 wall-bounded quiescent box

- ケース/入力: V7、S1 `unit_cube`、slip wall 6 面、`u=0`、`p=101325`、T=0.001 s。
- 期待/参照: 定数解＋slip wall。provenance は自明な定数解。
- 測定/norm: `max|u|/a0`、`max|rho-rho0|/rho0`、`max|p-p0|/p0`、S3-R-03 の momentum closure。
- 提案: `max|u|/a0 <= 1e-12`、density/pressure は `<= 1e-12` 相対、S3-R-03 `<= 1e-12`（提案）。
- 理由: wall mass/energy flux は exact zero。残るのは幾何 closure の roundoff。
- 失敗の意味: wall BC の符号・ghost・face 分類・体積の誤り。

### S3-C-08 Inadmissible state の abort/no-clipping

- ケース/入力: 人為的に `rho<=0` または `p<=0` になる stage state を注入、または強い stress で発生させる。
- 期待/参照: abort。clipping/floor/repair なし。provenance は §7.4。
- 測定/norm: abort の有無、step/stage/cell、出力 state の非変更、clipping の有無。
- 提案: abort し、`StepReport.aborted=true`、step/cell を記録。clipping 0。出力を PASS にしない。
- 理由: 非許容状態を黙って修正しない。robustness の測定を正直にする。
- 失敗の意味: no-clipping 契約の破れ。数値結果の信頼性喪失。

## 6. Tier 4 — Refinement/accuracy

| ID | ケース/入力 | 期待/参照（provenance） | 測定/norm | 提案する閾値・規則 | 理由 | 失敗の意味 |
|---|---|---|---|---|---|---|
| S3-A-01 | V4、N=32/64/128、共通 dt | 平滑な density pulse の 1 次空間収束。参照は接触波の厳密解 | density の `e_L1`、`p_obs`（2 pair の最小） | `p_obs >= 0.7`（提案）。誤差は N とともに単調減少 | 1 次精度の期待値 1.0 に 30% margin。BC/projection/RK2 の影響を許す | 空間精度・periodic BC・初期値 projection の bug、過大散逸 |
| S3-A-02 | V5、N=64/128/256、共通 dt | 線形音波の 1 次空間収束。参照は線形化 Euler の厳密解 | pressure/density の `e_L2`、`p_obs`（2 pair の最小） | `p_obs >= 0.7`（提案）。誤差は単調減少 | 1 次精度の期待値 1.0 に 30% margin。線形化誤差 `O(ε^2)` を分離 | 音波の位相・振幅・BC の bug、過大散逸 |
| S3-A-03 | V6、N=32/64/128、共通 dt | smooth vortex の 1 次空間収束。参照は Shu/HyPar の vortex | density/pressure の `e_L2`、`p_obs`（2 pair の最小） | `p_obs >= 0.6`（提案）。誤差は単調減少 | 2D smooth だが一次精度・periodic・projection の影響が大きい。0.6 は最低限 | 2D 空間精度・BC・vortex 初期値の bug、過大散逸 |
| S3-A-04 | V5、`ε=1e-4` と `1e-5`、同じ N/T | 線形領域では誤差が ε に比例。非線形誤差 `O(ε^2)`。参照は線形化 Euler | `e(ε=1e-4)/e(ε=1e-5)` | `9.5 <= ratio <= 10.5`（提案、5% margin） | ε 比例は線形化の自己整合性。非線形/ bug の分離 | 非線形誤差が支配的、または実装 bug |
| S3-A-05 | V4/V5/V6 の 3 格子 | 誤差が格子細分化で単調減少。参照は各厳密解 | `e_N > e_2N > e_4N`、比 | 各段で `e_N/e_2N >= 1.05`、`e_2N/e_4N >= 1.05`（提案） | 収束の単調性を確認。order の偶然を減らす | 非収束・BC 反射・projection の不整合 |

時間次数は S3-R-04 で扱う。Euler の accuracy と混同しない。

## 7. Tier 5 — Entropy（smooth only）

### S3-E-01 V6 isentropic vortex の entropy drift

- ケース/入力: V6、N=32/64/128、T=0.1 s、`β=5`。
- 期待/参照: `s=p/rho^gamma` は初期に定数（cell-average projection により微小偏差）。厳密解は isentropic。provenance は ideal gas の等 entropy 関係と Shu/HyPar の vortex。
- 測定/norm: `D_s = max_i |s_i(t)-s_i(0)|/s_ref`（§1.4）。初期 projection deviation も別に報告。
- 提案: `D_s <= 5e-2`（5%）at finest grid。drift が格子細分化で増加しないこと。
- 理由: smooth isentropic vortex は entropy を保存する。5% は一次精度の qualitative bound。shock entropy の主張ではない。
- 失敗の意味: smooth isentropic case で entropy error が過大。Roe entropy fix/entropy flux の bug、または過大散逸。shock の entropy inequality の PASS ではない。

### S3-E-02 V5 acoustic の entropy drift（record only）

- ケース/入力: V5、`ε=1e-4`/`1e-5`。
- 期待/参照: 線形音波は nearly isentropic。
- 測定/norm: `D_s` と ε scaling。
- 提案: **gate にしない**。記録のみ。ε scaling が S3-A-04 と整合するかを報告する。
- 理由: 音波の entropy drift は数値散逸と projection に敏感で、S3 の主 entropy gate には V6 の方が適切。
- 失敗の意味: 記録の異常。必要なら追加調査。S3 の PASS/FAIL には使わない。

### S3-E-03 Shock entropy（gated, no PASS/FAIL）

- ケース/入力: V8 Sod、entropy 条件承認後のみ。
- 期待/参照: 未定義。離散 entropy inequality・entropy production の符号・基準は人間の承認事項。
- 測定/norm: 未定義。entropy production の候補量を記録するだけ。
- 提案: S3 の criteria に PASS/FAIL を置かない。承認まで diagnostic only。
- 理由: roadmap §S3 ⑤ の通り、衝撃波の entropy 条件は承認前に PASS 判定へ使わない。
- 失敗の意味: 適用不能（未承認）。S3 の eligibility に影響しない。

### S3-E-04 安定性・正値性の主張制限

- ケース/入力: すべての entropy/accuracy test。
- 期待/参照: 少数の test から大域安定性・無条件正値性を主張しない。provenance は plan §6.4、§14。
- 測定/norm: test coverage と claim review。
- 提案: 「Roe は無条件に positivity-preserving」「Rusanov は Euler で unconditionally stable」と書かない。代数的保証は 2-point consistency と pairwise conservation（owner/neighbour の face 会計）のみ。大域保存は roundoff の範囲の測定結果であり、安定性・正値性の証明ではない。他は測定した範囲の observation。
- 理由: 数学的保証と測定結果を混同しない。
- 失敗の意味: claim が過大。criteria の信頼性喪失。

## 8. Tier 6 — Flux selection/tradeoff

### S3-S-01 Eligibility（両方に必須）

- ケース/入力: Rusanov/Roe の全 mandatory tests。
- 期待/参照: S3-P-01..04、S3-I-01..08、S3-R-01..05、S3-C-01..08、S3-A-01..05、S3-E-01、S3-E-04。
- 測定/norm: pass/fail の表、失敗 ID。
- 提案: すべて pass の flux のみ eligible。mandatory fail が 1 つでもあれば ineligible。両方 ineligible なら S3 は pass せず、main flux なし。
- 理由: 選択の前に、両 flux が最低限の整合性・保存性・受理条件を満たす必要がある。
- 失敗の意味: その flux を main にできない。片方だけなら唯一候補、両方なら S3 blocked。

### S3-S-02 Accuracy comparison

- ケース/入力: V4 density L1、V5 pressure/density L2、V6 density/pressure L2、finest common grid。
- 期待/参照: paired comparison。同じ N/T/BC/dt/norm。
- 測定/norm: `r_acc = e_other / e_best`。
- 提案: 各指標で `r_acc >= 1.2` を material difference。すべての material 指標で同じ scheme が勝つ場合のみ accuracy winner。指標間で勝者が分かれる場合は、material な差が一貫しない限り tie として次段へ。material でない指標は tie。`<1.2` は tie。
- 理由: 20% は実務的に意味のある差。測定値を fit しない。
- 失敗の意味: accuracy の差が判定に足る。または tie で次段へ。

### S3-S-03 Robustness comparison

- ケース/入力: stress set（V6 `β=6`、CFL `0.9` の base cases、低密度 smooth acoustic）。
- 期待/参照: abort の有無、`min rho/rho0`、`min p/p0`、最大安定 CFL。
- 測定/norm: abort 数、最小値、CFL margin。
- 提案: robust の条件は abort なし、`min rho/rho0 >= 0.05`、`min p/p0 >= 0.05`。片方だけ robust の場合、accuracy tie（`r_acc<1.2`）なら robust を選ぶ。robust が accuracy で `>=1.2` 劣るなら人間へ escalation。
- 理由: 正値性 margin は安全側の qualitative bound。accuracy との tradeoff を自動で安全側に倒さない。
- 失敗の意味: その flux は stress で非許容。main にするには制限・parameter 変更・承認が必要。

### S3-S-04 Cost comparison

- ケース/入力: 同一 hardware、same dt、same stage、single thread、5 回 median。
- 期待/参照: `t_step_median`、`t_total`、`n_flux_faces`。
- 測定/norm: `r_cost = t_other / t_cheaper`。
- 提案: `r_cost >= 1.3` を material。accuracy tie・robustness tie の場合に cheaper を選ぶ。accuracy/robustness が material に劣る場合は cost を理由に選ばない。
- 理由: 30% は実務的に意味のある差。hardware 依存を median で抑える。
- 失敗の意味: cost が選択の tie-break に足る、または tie で parsimony へ。

### S3-S-05 Tie-break（parsimony）

- ケース/入力: accuracy/robustness/cost すべて tie。
- 期待/参照: parameter が少なく実装が単純な Rusanov を候補にする。ただし測定結果ではない。
- 測定/norm: parameter 数、実装複雑度、review。
- 提案: Rusanov を parsimony 候補として提案し、人間の承認を要する。Roe を選ぶ場合は measured advantage を記録する。
- 理由: 全 tie のときの決定的な規則が必要。S2 が central だったことは理由にしない。
- 失敗の意味: 選択が未決。人間へ escalation。

### S3-S-06 Selection record と承認

- ケース/入力: 全 comparison の結果。
- 期待/参照: `docs/s3_flux_selection.md`（将来）に metrics、parameter、hardware、build、abort、失敗、CFL margin を記録。
- 測定/norm: record の完全性、再実行可能性。
- 提案: main flux candidate を記録し、production default は人間が承認する。承認までは scheme を明示し、default を設けない。selection record なしに main flux を選ばない。
- 理由: 証拠と承認を分離する。S4 への default を独断で決めない。
- 失敗の意味: 選択の監査不能。S3 を pass にしない。

### S3-S-07 失敗・tradeoff の分岐

| 状況 | 扱い |
|---|---|
| 両方 mandatory pass、accuracy material | accuracy winner |
| accuracy tie、robustness material | robust winner（accuracy が 1.2 以内） |
| robust winner が accuracy で 1.2 以上劣る | 人間へ escalation。自動選択しない |
| accuracy/robustness tie、cost material | cheaper |
| すべて tie | Rusanov を parsimony 候補（承認必要） |
| 片方 mandatory fail | その flux を ineligible。残りが eligible なら唯一候補、承認必要 |
| 両方 mandatory fail | S3 は pass せず、main flux なし。停止して人間へ |
| shock diagnostic のみ fail | S3 の eligibility に影響しない。制限として記録。entropy 条件は未承認 |

## 9. 両 flux が満たすべき条件（まとめ）

Rusanov と Roe の両方が、S3 の main flux 候補になる前に、次を満たす。

1. **整合性**: S3-I-01（uniform state で physical flux と厳密一致）。
2. **反転＋交換**: S3-I-02（`1e-14` の roundoff 内）。L/R swap 対称は要求しない。
3. **保存会計**: S3-I-03/04/05、S3-R-01/02/03。interior/periodic の厳密 cancellation、wall の mass/energy zero、閉領域の mass/energy defect。
4. **非許容状態**: S3-I-06、S3-C-08。abort・no-clipping。
5. **units/finite**: S3-I-07。
6. **ケース受理**: S3-C-01..07。V1–V7 の bounds・不変量。
7. **精度**: S3-A-01..05。V4/V5/V6 の最低次数、ε scaling、単調収束。
8. **entropy**: S3-E-01。V6 の smooth isentropic drift。S3-E-02 は record only、S3-E-03 は gate 外。
9. **主張制限**: S3-E-04。少数の test から大域安定性・無条件正値性を主張しない。
10. **Central の除外**: S3-P-04、S3-I-08。Central は diagnostic only で eligibility/selection の対象外。

## 10. 片方が失敗した場合・tradeoff の扱い

- **片方だけ mandatory fail**: その flux を ineligible とする。残った flux がすべての mandatory + accuracy gate を満たすなら唯一候補とし、失敗した flux の欠格理由・制限・再現条件を selection record に書く。唯一候補でも人間の承認を要する。残った flux も accuracy/entropy gate に失敗するなら S3 は pass しない。
- **両方 mandatory fail**: S3 は pass しない。main flux を選ばない。実装 bug か criteria の不備を切り分け、人間へ escalation する。criteria を勝手に緩めない。
- **accuracy と robustness が tradeoff**: robust flux が accuracy tie（`r_acc<1.2`）なら robust を選ぶ。robust flux が accuracy で `>=1.2` 劣るなら自動選択せず、人間へ escalation する。accuracy winner を選ぶ場合は robustness の制限（CFL、entropy fix、stress の abort）を明記する。
- **accuracy と cost が tradeoff**: accuracy が material（`>=1.2`）なら accuracy winner。cost は accuracy/robustness tie のときだけ tie-break に使う。
- **robustness と cost が tradeoff**: robustness が material なら robust winner。cost は両方 robust のときだけ使う。
- **すべて tie**: Rusanov を parsimony 候補として提案する。これは測定結果ではなく、parameter の少なさ・実装の単純さによる。人間の承認を要する。S2 が central だったことを理由にしない。
- **shock diagnostic のみ fail**: S3 の eligibility に影響しない。shock は entropy 条件承認前の diagnostic であり、PASS/FAIL に使わない。
- **parameter 変更後の再選択**: 全 comparison を再実行し、selection record を更新する。case ごとの scheme 切り替えをしない。S3 の main flux は一つとする。

## 11. Threshold の設定根拠（測定前）

| 閾値 | 根拠 | 状態 |
|---|---|---|
| exact identities | 代数・IEEE-754・同一演算順序 | 提案（exact は測定性質ではない） |
| `1e-14`（反転＋交換） | sqrt/sum 順序で数 ulp。double の roundoff | 提案、未測定 |
| `1e-12`（保存・幾何 closure） | S1 の closure が `1e-12` を使用。double の roundoff と長い和 | 提案、未測定。測定後に人間が確認 |
| `1e-12`（S1 box の state 不変） | 幾何 closure の roundoff。Cartesian は exact | 提案、未測定 |
| `1e-2`（接触波の p/u） | 接触波の定性 acceptance。1% は spurious oscillation の実務 bound | 提案、未測定。測定後に人間が確認 |
| `1e-12`（接触波の density bounds） | bounds は数値拡散で破れやすいが、負値・大きな overshoot は許さない | 提案、未測定 |
| `1 cell`（contact/vortex center drift） | 一次精度の輸送誤差の qualitative bound | 提案、未測定 |
| `0.7` / `0.6`（observed order） | 期待 1 次に 30%/40% margin。BC/projection/RK2 の影響 | 提案、未測定 |
| `9.5–10.5`（ε scaling） | 線形領域で誤差 ∝ ε。5% margin | 提案、未測定 |
| `5e-2`（vortex entropy drift） | smooth isentropic の一次精度 qualitative bound（5%） | 提案、未測定 |
| `5%`（stress の min rho/p margin） | 正値性の安全 margin。無条件証明ではない | 提案、未測定 |
| `1.2`（accuracy material） | 20% は実務的に意味のある差 | 提案、未測定 |
| `1.3`（cost material） | 30% は実務的に意味のある差 | 提案、未測定 |
| `1.8–2.2`（time order） | SSP-RK2 の 2 次に 10% margin | 提案、未測定 |

これらは prospective solver output に合わせて調整しない。測定後に、物理・数値の妥当性を人間が確認して承認または改訂する。`closed_residual` などの S2 提案値も、S2 の承認状況を勝手に PASS にしない。

## 12. 未解決・人間の承認が必要な項目

1. S3 criteria の thresholds（本 proposal）の承認。特に `1e-12`、`1e-2`、`0.7/0.6`、`5e-2`、stress `5%`、`1.2/1.3`。
2. S2 の formal numerical acceptance。S2 が pending のまま S3 実装を許可するか。
3. Roe entropy fix の `ε=0.1`、acoustic-only の選択。all-eigenvalues を試すか。
4. Rusanov の `speed_safety=1.0`。stress で過小評価が疑われる場合の再実行条件。
5. `CFL=0.5`、SSP-RK2、last-step adjustment。Euler の安定性証明ではないことの確認。
6. BC scope（slip wall + translational periodic、一般 BC なし）。
7. V6 の `β=5`、`L0=1 m`、`u0=30 m/s` などの固定 parameter。原典の nondimensional case との対応。
8. V5 の線形化 acoustic の式・`ε`・final time。非線形誤差 `O(ε^2)` の扱い。
9. Shock entropy の定義・離散不等式・符号・基準。承認まで V8 は diagnostic only。
10. Main flux selection record と production default の承認。S4 以降への引き継ぎ。
11. Stress case（V6 `β=6`、CFL `0.9`）の採否。強すぎる場合の代替。
12. `docs/roadmap.md` / OpenSpec / S2 doc の編集提案の承認。本 proposal では適用しない。

## 13. 提案する `numerical_verification.toml` の S3 key（編集しない）

既存 schema に合わせて実装時に追加する提案。ここでは file を編集しない。値は人間の承認後に設定する。

```text
S3.status = "draft"
S3.criteria_status = "pending_human_approval"
S3.strict_identities = ["S3-I-01", ..., "S3-I-08"]
S3.roundoff = ["S3-R-01", ..., "S3-R-05"]
S3.case_acceptance = ["S3-C-01", ..., "S3-C-08"]
S3.accuracy = ["S3-A-01", ..., "S3-A-05"]
S3.entropy = ["S3-E-01", "S3-E-04"]
S3.selection = ["S3-S-01", ..., "S3-S-07"]
S3.shock = "diagnostic_only_pending_human_approval"
S3.central_flux = "diagnostic_only"
S3.main_flux = "TBD_after_comparison_and_human_approval"
```

## 14. Non-goals（本 proposal が提案しないもの）

- Central flux の stability/positivity/entropy/shock criterion。Central は diagnostic only。
- Shock の entropy inequality の PASS/FAIL。承認まで diagnostic only。
- Roe の無条件 positivity-preserving の主張。
- Rusanov の Euler 大域安定性の証明。
- 外部 benchmark・実験比較・GPPS。
- MUSCL/limiter、粘性、乱流、回転、多領域。
- S2 の PASS 判定・S2 criteria の変更。
- 測定値を装った threshold、承認を装った status。
