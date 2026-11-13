# S5 criteria proposal — DRAFT Revision 2, PENDING HUMAN APPROVAL

Status: `draft`, `criteria_status = pending_human_approval`, `toml_edited = false`,
`s4_status = closed_acceptance_blocked (2026-11-13)`, `s5_status = criteria_draft_only`,
`implementation_authorized = false`, `production_default = pending_human_decision`。

本書は実装者が書いた **criteria の提案** であり、S5 の実装・PASS を承認しない。
`programs/tests/criteria/numerical_verification.toml` を編集しない。
GPPS/S10 は参照しない。S6 以降（SA・MRF・多領域）を一切許可しない。
すべての数値閾値は**測定前の提案**であり、測定値・承認値ではない。
S1–S4 の既存 criteria・結果・acceptance 状態を書き換えない。

> **Revision 2 (2026-11-13, draft):** 人間の方針を受けて初期 draft（commit `74957cb`）を
> 次の 4 点で改訂した。旧文面は Git 履歴に残し、本 Revision 2 が今後の提案本文である。
>
> 1. MMS（`S5-A-01` 粘性、`S5-A-02` 熱伝導）は **観測次数 1.8 以上を必須**、
>    **1.9 以上を extra criteria（記録、1.9 未達だけでは S5 を不合格にしない）**とする。
>    格子細分化ごとの誤差減少は必須のまま維持する。次数を正しく測る条件（製造解と源項の整合、
>    時間誤差、格子系列、ノルム）を §6.1 に明記する。
> 2. Blasius 平板流れを **record only から必須 gate へ変更**する。NASA GRC の
>    `datasets/benchmarks/nasa_grc_laminar_flat_plate/` を参照候補とし、速度分布と壁面摩擦を比較する。
>    非圧縮 Blasius と圧縮性 NS の差、データの有限精度、補間、境界条件、領域、格子、反復収束を
>    分離して判定する方法を §5.7 に定義する。温度・壁面熱流束の参照には使わない。
> 3. 壁面熱流束の **格子細分化に対する精度検証を必須 gate** に追加する。直交平板上の
>    2 次精度を目指す候補手法、セル平均の扱い、壁面 MMS、非直交格子の将来範囲を §5.1/§6.5 に示す。
>    壁熱流束次数への 1.8/1.9 の適用は未決定であり、自動適用しない。
> 4. Poiseuille は **参考記録のまま**とし、圧縮性ソルバーと参照解の条件差を記録する。

> **Authorization note:** 人間は S5 criteria の決定・作成のみを許可した。S5 実装の開始許可ではない。
> S4 は acceptance **BLOCKED** のまま人間が close しており、S4→S5 依存の扱いと S5 実装開始可否は
> §12 の人間判断事項である。

## 0. 適用範囲と読み方

- 対象: 圧縮性 Navier–Stokes の粘性流束、熱伝導、壁面境界（adiabatic / isothermal）、
  no-slip / no-penetration、亜音速流入・流出・遠方境界、層流検証。
- 対象ケース:
  - Couette（移動壁、片面 adiabatic・片面 isothermal、その切替）。
  - 静止流体の熱伝導（両側 isothermal、no-slip）と非線形温度の壁面 MMS。
  - 静止 no-slip 壁を持つ quiescent box（全 adiabatic）。
  - 周期 MMS: 1D shear（粘性応力・粘性仕事）と 2D 熱伝導（Fourier law）。
  - Blasius 平板流れ（NASA GRC 参照、**必須 gate**）。
  - Poiseuille は **record only**。
- 非直交格子の壁面熱流束補正は、S5 では **将来範囲（record/future）** とし、
  検証なしに 2 次精度を主張しない。直交平板格子のみを S5 の必須範囲とする。
- Tier:
  - Tier 0: process/structural（build・CTest・criteria status・dispatch・参照データ・回帰）。
  - Tier 1: strict identities（粘性応力・熱流束・壁面速度・壁面熱条件・境界区分の代数的性質）。
  - Tier 2: roundoff/conservation（粘性仕事・壁面熱流束・流入/流出を含む保存会計）。
  - Tier 3: case acceptance（Couette・熱伝導・壁面 BC・Blasius・no-clipping）。
  - Tier 4: refinement/accuracy（MMS の観測空間次数、壁熱流束次数、単調収束）。
  - Tier 5: entropy/heat（記録のみ。離散 entropy 安定性の主張はしない）。
  - Tier 6: comparison（粘性モデル・勾配・壁面条件・参照モデル差の記録のみ）。
- 用語:
  - 「厳密」は IEEE-754 の同一演算・同一順序で bitwise 一致。`-0.0` と `+0.0` は数値比較で等しい。
  - 「roundoff」は代数的に zero だが浮動加算順序で残る差を、明示した相対 norm で許す。
  - 「提案」は測定前の engineering value。測定後に人間が承認または改訂する。solver 出力に合わせて fit しない。
  - 「必須 gate」は S5 の PASS に必要。「extra criteria」は記録し、未達だけでは S5 を不合格にしない。
  - 「record only」は JSON に記録するが PASS/FAIL に使わない。
  - 「参照差」は solver と外部参照の差であり、数値誤差と同義ではない。§1.6 で分解する。

## 1. 共通定義

### 1.1 気体・物性（提案。人間の承認を要する）

- 理想気体・calorically perfect を前提とする。S5 共通のテスト固定値（提案）:
  - `gamma = 1.4`
  - `R = 287.05 J/(kg K)`
  - `cp = gamma R/(gamma - 1) = 1004.675 J/(kg K)`
  - `Pr = 0.72`
  - `mu = 1.8e-5 Pa s`（一定値。Blasius ケースは §1.4 の専用値を使う）
  - `kappa = mu cp / Pr = 0.025117 W/(m K)`（熱伝導率。波数 `k` と混同しない）
  - Stokes hypothesis: `lambda = -2/3 mu`
- 物性は caller-supplied とし、S5 が暗黙に空気物性を仮定しない。上記はテストの固定値であり、
  実装 default にしない。production default は `pending_human_decision` のまま。
- 温度依存物性（Sutherland）、real gas、variable `cp`、放射、多成分は S5 の gate 対象外。
  Sutherland は record only（§8 K-01）。
- `mu <= 0`, `kappa <= 0`, `Pr <= 0`, `T <= 0`, 非有限は abort。clipping/floor/repair をしない。

### 1.2 粘性応力・熱流束・符号規約

```text
tau_ij = mu (d_j u_i + d_i u_j - (2/3) delta_ij d_k u_k)   // Stokes hypothesis
q_i    = -kappa d_i T                                       // Fourier law
Phi    = tau_ij d_j u_i
n      : outward unit normal from the fluid into the wall
momentum flux out of fluid through a boundary: p n - tau·n
energy flux out of fluid through a boundary: (rho E + p) u·n - (tau·u)·n + q·n
wall heat flux Q_w = q·n       (positive = heat leaves the fluid into the wall)
wall work     W_w = -(tau·u)·n  (positive = work done by the fluid on the wall)
```

- 静止壁では `u = 0` なので、energy flux は `q·n`、momentum flux は `p n - tau·n` に退化する。
- 断熱壁は構築時に `Q_w = +0.0` を保証する。温度 ghost で「ゼロに近い」値を計算して PASS にしない。
- isothermal 壁は face 温度を `T_w` に指定し、`q·n` を Fourier law から計算する。
  壁面で `T` を clip / floor しない。
- 移動壁では `W_w` を分離して記録する。`Q_w` と `W_w` の符号は上記規約に固定する。
- 壁面熱流束の離散評価は §5.1 の候補手法のいずれかを明示し、ケース JSON に記録する。

### 1.3 Norms・保存会計

S3 §1 の `e_L1`, `e_L2`, `e_L∞`, `e_rel`, `p_obs` を継承する。追加:

```text
D_m    = |sum_i V_i rho_i(t) - sum_i V_i rho_i(0)| / max(1, sum_i V_i rho_i(0))
D_mom  = |sum_i V_i (rho u)_i(t) - sum_i V_i (rho u)_i(0) + sum_faces ∫ F_wall dt|
         / max(1, sum_i V_i |rho u|_i(0))
D_E    = |sum_i V_i (rho E)_i(t) - sum_i V_i (rho E)_i(0)
         + sum_faces ∫ (Q_wall + W_wall) dt| / max(1, sum_i V_i |rho E|_i(0))
D_heat = |sum_faces ∫ Q_wall dt
         + (sum_i V_i (rho E)_i(t) - sum_i V_i (rho E)_i(0)
            + sum_faces ∫ W_wall dt)| / max(1, |sum_faces ∫ Q_wall dt|)
```

- `F_wall`, `Q_wall`, `W_wall` はすべて**流体から外へ出る**向きの境界 flux である。
  保存は `ΔP + ∫F_wall dt = 0`、`ΔE + ∫(Q_wall+W_wall) dt = 0` で会計する。
- `F_wall` は pressure + viscous の momentum flux の総和であり、wall force を無視して保存 fail と判定しない。
- 断熱・静止壁では `Q_wall = W_wall = 0`。isothermal・静止壁では `W_wall = 0`、`Q_wall != 0`。
- 移動壁では `W_wall` を分離して記録する。`D_E` の分子は必ず境界 flux と同じ離散量から再計算する。
- 流入/流出/遠方境界を含むケースでは、境界 flux の総和（質量・運動量・エネルギー）を同じ規約で記録する。

### 1.4 ケース固定値（提案。人間の承認を要する）

| ケース | 形状 | 固定値（提案） | 格子（提案） |
|---|---|---|---|
| C-01 Couette | `0 <= y <= H`、x/z 周期 | `H=0.01 m`, `U=10 m/s`, `p0=101325 Pa`, `T0=T_w=300 K`, `mu=1.8e-5`, `Pr=0.72`, CFL=0.4 | `N_y=32/64/128` |
| C-02 熱伝導 | `0 <= x <= L`、y/z 周期 | `L=0.01 m`, `T_L=300 K`, `T_R=320 K`, `p0=101325 Pa`, 同じ物性 | `N_x=32/64/128` |
| C-03 quiescent box | 3D box、全壁 no-slip adiabatic | `p0=101325 Pa`, `T0=300 K`, 同じ物性 | `N=32/64` |
| A-01 shear MMS | y 周期、x/z 周期 | `L=0.01 m`, `A=1 m/s`, `rho0=p0/(R T0)`, `T0=300 K` | `N_y=32/64/128` |
| A-02 熱伝導 MMS | 2D 周期 `[0,L]^2` | `L=0.01 m`, `T0=300 K`, `dT=10 K`, 同じ物性 | `N=32/64/128` |
| C-06 Blasius | 2D 平板、z 周期 | §5.7 の NASA 条件（`M=0.1`, `p=41368.54 Pa`, `T=388.889 K`, `L=0.3048 m`, `Re_L=199398.34`） | `64x48 / 128x64 / 256x96` |

- `gamma`, `R`, `mu`, `Pr`, `kappa`, `T_wall`, `U_wall`, `H`, `L`, `p0`, `T0`, `N`, `CFL`, `T_final`
  はケースごとに測定前に固定し、JSON と criteria record に記録する。parameter 変更後は全ケースを再実行する。
  case ごとの tuning をしない。
- 粘性・熱拡散の安定限界を `stable_dt` に含める（`dt <= CFL * h^2/(2 nu)`、
  `dt <= CFL * h^2/(2 alpha)`、`nu=mu/rho`、`alpha=kappa/(rho cp)`）。acoustic 限界だけを使わない。
- Blasius ケースの `mu` は NASA の `nu` と `rho` から導く専用値（§5.7）であり、S5 共通の
  `mu=1.8e-5` と混同しない。全ケースで同じ `mu` を強制しない。

### 1.5 NASA GRC laminar flat plate 参照データ（確認済み）

参照ディレクトリ: `datasets/benchmarks/nasa_grc_laminar_flat_plate/`。
出典: `https://www.grc.nasa.gov/www/wind/valid/fplam/fplam.html`。
取得: 2026-11-13T06:04:02Z。`CHECKSUMS.sha256` は 7/7 OK（2026-11-13 に `sha256sum -c` で確認）。
配布元の公開チェックサムは未照合。datasets は Git 非登録、read-only。

| ファイル | 内容 | 点数/形式 |
|---|---|---|
| `fplam.blasius` | `eta, f(eta), f'(eta)` | 41 点、5 桁 |
| `u.blasius` | `u/U_inf = f'(eta)`, `eta` | 41 点、5 桁 |
| `v.blasius` | `eta f' - f`, `eta` | 41 点、5 桁 |
| `cf.blasius` | `x [ft]`, `cf` | 29 点、5 桁 |
| `blasius.f` / `fpgrid.f` | 参照生成・格子生成コード | Fortran |
| `fplam.html` | ケース説明の取得スナップショット | HTML |

- NASA 条件: `M=0.1`, `p=6.0 psia`, `T=700 R`, 迎角・横滑り角 0、平板長 `1 ft`、
  `Re_L ≈ 200000`。NASA は流れをほぼ非圧縮として扱う。
- **η の定義（重要）**: NASA の η は `eta_NASA = y sqrt(U_inf/(2 nu x))` である。
  この変数の Blasius 方程式は `f''' + f f'' = 0`（`f''(0)=0.4696`、`f'(∞)=1`）である。
  標準 Blasius の `eta_std = y sqrt(U_inf/(nu x))` とは `eta_std = sqrt(2) eta_NASA` の関係にあり、
  `u/U_inf = f'(eta_NASA)`、`v/U_inf = (eta_NASA f' - f)/sqrt(2 Re_x)`。
  検算（2026-11-13 に数値確認）: `eta=2.0` で表は `f=0.88680`, `f'=0.81669`、
  `eta=3.0` で `f=1.79557`, `f'=0.96905`。`f'` 列は上記方程式の解と `<=5e-6` で一致する。
  `v.blasius` の第 1 列は `eta f' - f` であり、`v/U_inf` そのものではない。
  この換算を誤ると u/v 比較が最大約 40% ずれるため、比較実装で明示する。
- **cf の定義**: `cf = 0.664/sqrt(Re_x)`、`Re_x = U_inf x/nu`。`blasius.f` は
  `U_inf=129.6974 ft/s`、`nu=6.5044372e-4 ft^2/s`、`x` は ft。`Re_L=199398.34`。
  `fpgrid.f` は `nu=6.4849819e-4 ft^2/s` を使い `Re_L=199996.55` であり、
  `blasius.f` と 0.3% 異なる。参照値は `blasius.f` の組を主とし、`fpgrid.f` の差を記録する。
- **有限精度**: 表は 5 桁丸め。丸め誤差は最大 `5e-6`。線形補間誤差は η 間隔と曲率から
  最大 `~6e-4`（u。`(1/8)|f''| h^2`、`|f''|<=0.47`、h=0.1）。補間方法と誤差評価を比較 JSON に記録する。
- **参照の限界**: 非圧縮 Blasius 境界層近似解であり、圧縮性 Navier–Stokes の厳密解ではない。
  NASA データに**温度分布・壁面熱流束は含まれない**。これらを S5 の温度・熱流束参照に使わない。
  TMR の flat plate は乱流であり、S5 の参照に使わない。
- 参照を gate に使うときは、出典・SHA・条件・換算・補間・近似差を JSON に記録し、
  測定値に合わせて参照を加工しない。

### 1.6 参照差の分解（Blasius 用）

Blasius gate の差を「数値誤差」と混同しないため、次に分解して記録する。

```text
D_total = D_ref_model + D_data + D_interp + D_domain_bc + D_discretization + D_iter
```

- `D_ref_model`: 非圧縮 Blasius と圧縮性 NS のモデル差。`O(M^2)` を仮定し、`M=0.05/0.1` の
  Mach 感度で大きさを推定する（record）。
- `D_data`: 参照表の 5 桁丸め（`<= 5e-6`）。
- `D_interp`: 参照・solver の補間誤差。補間方法と次数を記録する。
- `D_domain_bc`: 流入/流出/遠方/壁区分・領域長さ・上流位置の影響。境界感度テストで記録する。
- `D_discretization`: 格子細分化で減る成分。solver の self-convergence から推定する。
- `D_iter`: 定常反復の未収束成分。残差と収束履歴から推定する。

判定は、まず `D_discretization` が格子細分化で減ることを確認し、次に
`D_total - D_discretization` を非数値誤差の予算として扱う。予算を超える参照差を
「数値誤差」と断定せず、境界条件・領域・圧縮性・補間の原因を切り分ける。
参照差が許容を超えた場合も、測定値に合わせて閾値を緩めない。

## 2. Tier 0 — Process/structural

| ID | ケース/入力 | 期待/参照（provenance） | 測定/norm | 提案する閾値・規則 | 理由 | 失敗の意味 |
|---|---|---|---|---|---|---|
| S5-P-01 | S5 build と CTest | S5 の unit/identity/laminar/MMS/Blasius test が登録され、skip なしで実行される。参照は CMake/CTest 登録 | 実行数、skip 数、build log | `ctest -L s5` が全 test を実行し、skip 0。欠落 test は fail | skip を pass にしない | test 登録・build の欠落。S5 を評価できない |
| S5-P-02 | S1–S4 との差分 | S5 は additive。S1–S4 の tracked source・公開 API・test を変更しない。参照は git diff | `git diff --stat`、build dependency | S1–S4 の tracked source に変更 0。CMake は `s5` target を追加するだけ。共有 harness 変更が必要なら人間の裁定を要する | S4 までの契約を保ち、S5 の変更範囲を分離する | 回帰リスク。S5 の結果が S4 契約と混ざる |
| S5-P-03 | criteria/toml の状態 | `numerical_verification.toml` は draft・空 thresholds のまま。S5 proposal は `pending_human_approval` | file hash、status field | TOML を編集しない。test 出力に `provisional` を明示。承認後に criteria 本文 SHA-256 を凍結する | 提案と承認を混同しない | 未承認 criteria を PASS と表示する。監査不能 |
| S5-P-04 | 物性・壁面条件の dispatch | 呼び出し側が `mu` モデル、`kappa`/`Pr`、壁面熱条件、壁面勾配法を明示する。暗黙 default なし | API test、grep、runtime log、JSON metadata | default 物性なし。adiabatic/isothermal、壁勾配法、流入/流出条件を明示。`production_default = pending_human_decision` を維持 | 空気物性・壁条件・境界の暗黙継承を防ぐ | 未承認 default が S5 に混入する。再現性喪失 |
| S5-P-05 | S1–S4 回帰 | S5 は S1–S3 の gate 結果と S4 の CTest/記録済み acceptance 状態を変えない。S4 は BLOCKED のまま | `ctest -L s1`〜`s4`、S3 acceptance、S4 acceptance record | S1–S3 は従来通り。S4 は test pass・acceptance status 不変。S5 の都合で S4 閾値・状態を書き換えない | S4 close を S5 の pass と誤認しない | 回帰・状態改変。S5 の証拠が汚染される |
| S5-P-06 | ケース metadata | gas、`mu`、`kappa`、`Pr`、壁温、格子、dt、solver version、criteria hash、壁勾配法、参照 SHA を JSON に記録 | schema completeness | 全 field 必須。欠落・非有限は fail。値の正しさは別 gate | 再現・監査の最小要件 | 条件不明の測定を PASS にできない |
| S5-P-07 | 参照データの完全性 | NASA 参照の SHA、条件、換算、補間、有限精度、近似差を記録する。参照を read-only で扱う | `sha256sum -c`、metadata、comparison JSON | 7/7 OK を再確認。参照を改変しない。条件・換算を JSON に固定 | 参照差と数値誤差を分離する | 参照の取り違え・改変。比較の信頼性喪失 |

- Gate driver（将来 `programs/tests/s5/acceptance.py`）は保存 JSON から norm・保存会計・観測次数・
  Blasius 参照差を **再計算**し、JSON 内の `pass` field を信用しない。欠落 field、非有限値、
  run 数不足、重複 grid は fail。skip / pending / 未実行は pass にしない。
  承認済み criteria の SHA-256 を引用し、閾値を測定後に変更しない。

## 3. Tier 1 — Strict identities

| ID | ケース/入力 | 期待/参照（provenance） | 測定/norm | 提案する閾値・規則 | 理由 | 失敗の意味 |
|---|---|---|---|---|---|---|
| S5-I-01 | 一様静止場 `u=0`, `T=T0`, `p=p0`、任意格子 | `tau=0`, `q=0`, `Phi=0`、粘性 residual は 0。参照は勾配 zero の代数 | componentwise、bitwise | 全 component exact zero（`±0` 同一視） | 勾配 zero なら粘性 flux は zero | 一様流で粘性 flux が残る。微分・符号・単位の誤り |
| S5-I-02 | 線形速度場 `u_i = a_i + b_ij x_j`、uniform Cartesian | `tau_ij` は解析的な定数テンソルと一致。参照は Newtonian 則 | componentwise relative、`max|tau-tau_exact|/max(1,|tau_exact|)` | `<= 1e-14`（提案、未測定） | 線形場は離散勾配で厳密に再現できる。除算順序で数 ulp を許す | 勾配・粘性係数・deviatoric 項の誤り |
| S5-I-03 | 線形温度場 `T = T0 + a_i x_i`、uniform Cartesian | `q_i = -kappa a_i`。参照は Fourier law | componentwise relative | `<= 1e-14`（提案、未測定）。uniform T は exact zero | 線形場の熱流束は定数 | Fourier law・符号・`kappa` の誤り |
| S5-I-04 | 任意の有効な粘性応力テンソル | `tau_ij = tau_ji`、`tau_ii = 0`（Stokes）。参照は定義式 | symmetry は bitwise、trace は相対 | symmetry exact。trace `<= 1e-14`（提案、未測定） | 応力の対称性・deviatoric 性の最小単位 | 非対称応力・第二粘性の誤用 |
| S5-I-05 | no-slip / no-penetration 壁、静止壁・移動壁 | face 速度は壁速度と一致。mass flux は exact zero。参照は壁条件 | face velocity relative、mass flux bitwise | velocity `<= 1e-14`（提案）。mass flux exact `+0.0` | 壁を透過しない。no-slip の代数的性質 | ghost の誤り・wall mass leak |
| S5-I-06 | adiabatic / isothermal 壁 | adiabatic: `Q_w = +0.0` exact。isothermal: `T_face = T_w`、`Q_w` は Fourier law | bitwise / relative | adiabatic exact zero。isothermal `T_face` `<= 1e-14`、`Q_w` は I-03 と同じ | 壁熱条件の最小単位 | 熱流束の符号・温度 ghost・clipping の誤り |
| S5-I-07 | `mu<0`, `kappa<0`, `Pr<=0`, `T<=0`, 非有限 | located `S5Error`。clipping/floor/repair なし。参照は S3-I-06 | error code、context、state 非変更 | 例外または abort。substitute state を返さない | no silent repair | 物性・温度を黙って修正する |
| S5-I-08 | `mu=kappa=0`、S3 と同ケース | viscous residual は S3 Euler residual と bitwise 一致。参照は additive 契約 | componentwise bitwise | 全 component exact。S3 residual を変更しない | 粘性項の追加が Euler 経路を変えない | S5 が S3 を回帰させる。additive 契約の破れ |
| S5-I-09 | 1 interior face、viscous flux | owner `+F`、neighbour `-F` の和が momentum/energy/viscous work で exact zero。参照は face 会計 | componentwise bitwise | 全 component exact zero | pairwise conservation の最小単位 | 面会計の符号・index の誤り |
| S5-I-10 | 任意の有効な粘性 flux | 5 component が finite。mass は kg/s、momentum は N、energy は W。flux 内で volume 除算をしない | `isfinite`、次元 review | すべて finite。volume 除算は integrator のみ | 次元・units の誤りを早期検出 | 非有限・次元不整合 |
| S5-I-11 | 一様 freestream、亜音速流入/流出/遠方境界 | 一様状態が境界で保持され、spurious gradient/reflection を作らない。参照はフリースリーム不変 | `max|q-q0|/q0`、mass/momentum flux | `<= 1e-10`（提案、未測定）。residual は境界で増加しない | 流入/流出/遠方 BC の最小単位 | 境界反射・spurious boundary layer・mass leak |
| S5-I-12 | 壁区分け（平板/上流対称/流入/流出/遠方） | plate のみ no-slip adiabatic。上流底面は symmetry/slip。流入/流出/遠方は壁として扱わない。参照は case topology | tag 検査、face velocity/heat flux | 誤 tag 0。plate 外で `Q_w` を計算しない | 壁条件の取り違えを防ぐ | 上流/遠方の誤った no-slip、壁熱流束の誤計上 |

- S5-I-11/I-12 は Blasius gate（§5.7）を成立させる境界の最小単位である。
  非一様 freestream や境界層の検証は C-06 で行う。

## 4. Tier 2 — Roundoff/conservation

| ID | ケース/入力 | 期待/参照（provenance） | 測定/norm | 提案する閾値・規則 | 理由 | 失敗の意味 |
|---|---|---|---|---|---|---|
| S5-R-01 | V1 相当の uniform periodic Cartesian、N=32/64 | 各 cell の粘性 residual は 0。Cartesian の face vector は exact に cancel | `max_i |R_i|`、componentwise | Cartesian periodic は exact 0。S1 unit_cube は `<= 1e-12`（提案、未測定） | 一様流の residual は代数 0 | flux/BC/幾何の一様流誤差 |
| S5-R-02 | 閉領域・全 adiabatic 静止壁、quiescent | `D_m`, `D_E` は保存。`Q_wall=W_wall=0` | `D_m`, `D_E` | `<= 1e-12`（提案、未測定）。step 数と最終 step を記録 | wall mass/energy flux が exact zero。残るのは roundoff | 保存則の破れ。wall leak・会計の誤り |
| S5-R-03 | Couette、片面 adiabatic・片面 isothermal、移動壁 | global momentum は pressure + viscous wall force と balance。energy は `Q_wall + W_wall` と balance | `D_mom`, `D_E`, `D_heat` | `<= 1e-12`（提案、未測定） | 境界 flux と同じ離散量で会計すれば roundoff のみ | 壁力・粘性仕事・熱流束の会計誤り |
| S5-R-04 | 静止流体の熱伝導、両側 isothermal、`u=0` | `D_m=0`、`D_E` は壁熱流束と balance。`T` は線形 | `D_m`, `D_E`, `D_heat` | `<= 1e-12`（提案、未測定） | 定常・no-flow・Fourier の厳密会計 | 熱流束の符号・面積・体積の誤り |
| S5-R-05 | 最終 step で `dt = T-t` に調整するケース | `D_m`, `D_E` が R-02/R-03 と同じ桁 | `D_m`, `D_E` | R-02/R-03 と同じ `1e-12`（提案、未測定） | last-step adjustment が保存会計を壊さない | 最終 step の実装誤り |
| S5-R-06 | periodic、滑らかな divergence-free 速度、粘性加熱あり | global momentum/energy は保存。viscous face flux は pair で cancel | `D_mom`, `D_E` | `<= 1e-12`（提案、未測定） | 周期性の pair 会計と内部粘性仕事の保存 | periodic の二重計上・粘性仕事の漏れ |
| S5-R-07 | Blasius 定常流（S5-C-06） | 流入/流出/遠方/壁を含む mass/momentum/energy の総会計が一致 | `D_m`, `D_mom`, `D_E`、境界 flux | `<= 1e-10`（提案、未測定）。定常残差と同時に記録 | 境界条件と壁力を含む保存の最小単位 | 流入/流出/壁の leak・二重計上 |

- 時間積分の次数は S3/S4 の SSP-RK2 検証を再利用し、S5 では gate にしない。
  粘性項の時間積分は explicit SSP-RK2 とし、`dt` は §1.4 の拡散限界を含める。
  implicit 化は S5 の範囲外。時間次数が必要なら record only とし、別 criteria 改訂を要する。

## 5. Tier 3 — Case acceptance

### 5.1 壁面境界と壁面熱流束の評価方法

#### 5.1.1 壁面境界の分類

- S5 の壁面は **no-slip + no-penetration** を前提とする。S3 の slip wall は S3 の契約として残し、
  S5 が S3 の壁条件を暗黙に置換しない。移動壁は Couette のために必要であり、採否は §12 の人間承認事項。
- adiabatic 壁: `Q_w = +0.0` を構築時に保証する。温度 ghost で「ゼロに近い」値を計算して PASS にしない。
- isothermal 壁: face 温度を `T_w` に指定する。`T_w <= 0` や非有限は abort。壁温の指定方法（ghost / Dirichlet / one-sided）は
  **TBD**。実装方法を変えたら全ケースを再実行する。
- Blasius 平板の壁は **adiabatic no-slip** とする（参照が温度・熱流束を持たないため）。
  isothermal 平板は S5 の Blasius gate に使わない。
- 壁の区分け（plate / 上流対称 / 流入 / 流出 / 遠方）を case topology として明示し、
  plate 以外で壁熱流束を計算しない（§3 I-12）。

#### 5.1.2 直交壁面熱流束の候補手法（未決定）

壁面熱流束 `Q_w = q·n = -kappa dT/dn` を、壁温 `T_w` と壁近傍セル平均から評価する候補:

| 手法 | 内容 | 適用格子 | 期待次数 | 利点 | 検証・注意 |
|---|---|---|---|---|---|
| G1: 2 次片側差分 | 壁温 `T_w` と 2 つのセル平均 `T_1,T_2` から `dT/dn` を 2 次片側差分化 | 直交・等間隔/非等間隔 | 2 次（滑らか） | 実装が小さく、ghost/Dirichlet と整合 | セル平均と点値の区別、非等間隔の係数、壁温 Dirichlet の厳密適用 |
| G2: 2 次/3 次セル平均再構成 | 壁温と 2–3 セル平均を通る多項式をセル平均保存で再構成し、壁で微分 | 直交・非等間隔 | 2–3 次 | 非等間隔に強い。セル平均を保存 | 再構成のモーメント、壁温制約、振動防止 |
| G3: LS 面法線勾配 + Dirichlet 制約 | 壁近傍の least-squares 勾配を壁法線へ射影し、壁温制約を課す | 直交、将来は非直交 | 2 次（補正あり） | S4 の least-squares を再利用 | 壁法線射影、非直交補正、境界 stencil の検証 |
| G4: 近壁セル積分会計 | 近壁セルの energy 収支から `Q_w` を逆算 | 直交/非直交 | 実装依存 | 保存と整合。G1–G3 の cross-check | 時間項・源項・壁仕事の分離。単独の次数保証なし |

- どの手法を S5 の主手法にするかは **未決定**。測定前に 1 つを選び、JSON に記録する。
  手法を変えたら全ケースを再実行する。G4 は主手法の cross-check として使える。
- 壁熱流束の評価量は、壁ごとの `Q_w`、面積平均、`e_Q = |Q_w-Q_exact|/max(1,|Q_exact|)`、
  および壁に沿う L2/∞ norm とする。
- セル平均の扱い: 保存量から求めた primitive のセル平均 `T` を使い、点値と混同しない。
  非等間隔格子では cell volume/face area と再構成係数を記録する。壁温は Dirichlet の face 値として固定する。

#### 5.1.3 非直交格子（S5 では将来範囲）

- 非直交壁面では、面法線方向の温度勾配を面法線へ射影する補正が必要になる。候補:
  - 面法線への over-relaxed / least-squares 補正（Blazek 026 §4.4 の face-gradient の考え方）。
  - 壁近傍の 2 次再構成を局所座標（法線・接線）で行い、非直交成分を補正する。
  - 近壁セル積分会計（G4）で法線熱流束を検証する。
- S5 の**必須 gate は直交平板格子のみ**とする。非直交格子の 2 次精度は、専用の壁面 MMS で
  検証するまで主張しない。将来範囲（S5 後の追加、または別 criteria）として record/future に置く。
- 非直交の検証条件（将来）: 既知の温度場を持つskewed/curved wall MMS、格子細分化、
  `Q_w` の L2 誤差と観測次数、境界条件・面積・法線の独立確認。S5 では実施しない。

#### 5.1.4 壁面熱流束の検証ケース（必須）

- **A-04a Couette の壁熱流束**: §5.2 C-01/C-04 の厳密解 `Q_w` を使う。
  isothermal 壁の `Q_w` は解析値、adiabatic 壁は exact zero。`N=32/64/128/256` で
  `Q_w` 誤差の L2/∞ と観測次数を測る。温度は 2 次、壁勾配は G1/G2/G3 のいずれかで評価する。
- **A-04b 1D 非線形熱伝導 MMS**: 直交 1D、`0<=x<=L`、`u=0`、両側 isothermal。
  `L=0.01 m`, `T_L=300 K`, `T_R=320 K`, `A=5 K`、
  `T(x)=T_L+(T_R-T_L)x/L + A sin(pi x/L)`、`rho=p0/(R T)`、`kappa` 一定。
  源項 `S_E = kappa A (pi/L)^2 sin(pi x/L)`（energy の RHS、符号は §1.2 の規約）。
  `N=32/64/128/256`。外向き法線 `n` は `x=0` で `-x`、`x=L` で `+x`。壁熱流束の解析値:
  `Q_w(0) = +kappa[(T_R-T_L)/L + A pi/L]`、
  `Q_w(L) = -kappa[(T_R-T_L)/L - A pi/L] = kappa[A pi/L - (T_R-T_L)/L]`
  （`T_R>T_L` では `Q_w(L)<0`、すなわち壁から流体へ熱が入る。符号規約に注意）。
- 源項の検算: `div q = -kappa T'' = +kappa A (pi/L)^2 sin(pi x/L)` が上記 `S_E` と一致し、
  定常の energy 残差が丸め以下になることを実装前に確認する。
- 評価量: 壁ごとの `Q_w`、`e_Q` の L2/∞、`p_obs`（2 pair の最小）。
- 必須: `e_Q` が格子細分化で単調減少すること。次数の必須閾値は §6.5 の提案値とし、
  **1.8/1.9 を自動適用しない**。1.8/1.9 の適用可否は人間が決める。
- adiabatic 壁は `Q_w=+0.0` を境界条件として扱い、非ゼロ熱流束の次数検証と混同しない。

### 5.2 S5-C-01 Couette（下壁 adiabatic・上壁 isothermal、移動壁）

- ケース/入力: 平行平板間 `0 <= y <= H`。下壁 `y=0` は静止 no-slip・adiabatic、上壁 `y=H` は
  no-slip・isothermal `T=T_w`、速度 `U_wall=U`。`p=p0` 一様、`mu`, `kappa` 一定、calorically perfect。
  `H=0.01 m`, `U=10 m/s`, `p0=101325 Pa`, `T_w=300 K`, `N_y=32/64/128`（提案）。
  初期場は解析解の**保存量の cell-average 投影**とし、`T_final=1e-2 s` または
  `L2 residual < 1e-12` まで進める（どちらか早い方。最大 step を記録）。
- 解析参照（提案。条件は §12 で承認を要する）:
  `u(y)=U y/H`, `v=w=0`, `p=p0`,
  `T(y)=T_w + (mu U^2)/(2 kappa) (1-(y/H)^2)`,
  `rho(y)=p0/(R T(y))`。
  壁剪断 `tau_w=mu U/H`。上壁 `Q_w=mu U^2/H`（fluid→wall）、下壁 `Q_w=0`。
  `W_w` は上壁で `-mu U^2/H`（wall→fluid）、下壁で 0。
  この解は一定物性・Stokes の定常 compressible NS の厳密解である。
- 測定/norm:
  - C-01a: `max_y |u-u_exact|/U`、`max_y |v|/U`、`max_y |w|/U`。
  - C-01b: `max_y |T-T_exact|/max(T_exact)`、`max_y |rho-rho_exact|/max(rho_exact)`。
  - C-01c: `|tau_w-tau_exact|/tau_exact`、`|Q_w-Q_exact|/Q_exact`（上壁）。
  - C-01d: 下壁 `Q_w` が exact `+0.0`、上壁 `T_face` が `T_w`。
- 提案: C-01a `<= 1e-4`。C-01b `<= 1e-2`。C-01c 剪断 `<= 1e-4`、熱流束 `<= 1e-2`。
  C-01d adiabatic exact zero、isothermal `T_face` `<= 1e-14`。
  判定は finest grid（N=128）で行い、全 N の値と単調性は記録する。全 sub-criterion が pass したときのみ
  C-01 を pass とする。（すべて提案、未測定。S4-A-02 の前例があるため、測定前に閾値を fit しない。）
- 理由: `u` は線形、`T` は 2 次で、保存量の cell-average 投影に対する定常離散解のずれを
  `1e-4`（速度・剪断）と `1e-2`（温度・密度・熱流束）で定性確認する。厳密解を初期場に使い、
  定常 residual を測る。
- 失敗の意味: 粘性仕事・熱伝導・壁熱流束・no-slip の符号/実装誤り。移動壁の仕事会計の誤り。

### 5.3 S5-C-02 静止流体の熱伝導（両側 isothermal、no-slip）

- ケース/入力: 1D box `0 <= x <= L`、`u=0`、両壁 no-slip・isothermal `T(0)=T_L`, `T(L)=T_R`、
  `p=p0` 一様、`mu`, `kappa` 一定。`L=0.01 m`, `T_L=300 K`, `T_R=320 K`, `N_x=32/64/128`（提案）。
  初期場は解析解の保存量 cell-average 投影。`T_final=1e-3 s` または `L2 residual < 1e-12`。
- 期待/参照: 定常 compressible NS の厳密解。no-flow、Fourier law、`Q_w` は両壁で定数。
  `T(x)=T_L+(T_R-T_L)x/L`、`rho=p0/(R T(x))`、`q_x=-kappa (T_R-T_L)/L`。
- 測定/norm: `max_x |T-T_exact|/max(T_exact)`、`max_x |u|/(a0)`、`D_heat`、両壁の `Q_w`。
- 提案: 温度 `<= 1e-6`、速度 exact zero、`D_heat <= 1e-12`、`Q_w` は解析値の `<= 1e-6`
  （すべて提案、未測定）。
- 理由: 線形温度・no-flow は離散 Laplacian で厳密。isothermal Dirichlet と熱流束会計の最小ケース。
  壁熱流束の**次数**は A-04b の非線形 MMS で測る。
- 失敗の意味: 熱伝導・壁温・密度の EOS 整合・熱流束符号の誤り。

### 5.4 S5-C-03 静止 no-slip 壁を持つ quiescent box（全 adiabatic）

- ケース/入力: S1 `unit_cube` 相当、全壁 no-slip・adiabatic、`u=0`, `p=p0`, `T=T0`、
  `T_final=1e-3 s` または `L2 residual < 1e-12`。
- 期待/参照: 定数解。mass/energy flux は壁で exact zero。
- 測定/norm: `max|u|/a0`、`max|rho-rho0|/rho0`、`max|p-p0|/p0`、`max|T-T0|/T0`、`D_m`, `D_E`。
- 提案: すべて `<= 1e-12`（提案、未測定）。`Q_w=+0.0` exact。
- 理由: no-slip ghost が spurious flow を作らないことの最小ケース。S3-C-07 の slip 版と分離する。
- 失敗の意味: no-slip ghost・壁分類・体積の誤り。adiabatic 壁の熱 leak。

### 5.5 S5-C-04 壁面熱条件の切替（下壁 isothermal・上壁 adiabatic）

- ケース/入力: C-01 と同じ `H`, `U`, `p0`, `T_w`, `mu`, `kappa`、格子、移動上壁。下壁 `y=0` を
  isothermal `T_w`、上壁 `y=H` を adiabatic にする。C-01 と条件だけを入れ替える。
- 解析参照: `u(y)=U y/H`, `T(y)=T_w + (mu U^2)/(2 kappa) (2(y/H)-(y/H)^2)`、
  `rho=p0/(R T(y))`。下壁 `Q_w=mu U^2/H`、上壁 `Q_w=0`。
- 測定/norm: `Q_w` の符号・大きさ、`T_face`、`max|u|/U`、`D_E`、`D_heat`。
- 提案: adiabatic 上壁 `Q_w=+0.0` exact。isothermal 下壁 `T_face=T_w` `<= 1e-14`、
  `Q_w` は解析値の `<= 1e-2`。速度 `<= 1e-4`、`D_E <= 1e-12`（すべて提案、未測定）。
  スプリアス流れなし。
- 理由: 壁熱条件の切替が物理的に一貫していることを確認する。C-01 と合わせて
  adiabatic/isothermal の両方の壁配置を検証する。
- 失敗の意味: 壁熱条件の取り違え・符号の誤り・熱流束の過大/過小。

### 5.6 S5-C-05 Poiseuille（低 Mach 極限）— record only

- ケース/入力: 平行平板間、両壁 no-slip・isothermal、一定 body force または周期圧力勾配、
  `Ma <= 0.01`、`Br` 小、`mu`, `kappa` 一定。解析参照は非圧縮 Poiseuille
  `u(y)=G/(2 mu)(H^2/4-y^2)`。
- 期待/参照: 非圧縮極限。compressible 補正は `O(Ma^2, Br)`。
- 測定/norm: 中心線速度、プロファイル形状、`max|u-u_exact|/u_max`、流量、圧力勾配、
  密度変化、`Br`、`Ma`。
- 提案: **gate にしない**。record only。圧縮性ソルバーと非圧縮参照の条件差
  （`Ma`, `Br`, 密度変化、body force の実装、周期圧力勾配）を JSON に記録する。
  条件が承認された場合のみ追加 gate を検討する。承認されなければ C-05 を gate から外す。
- 失敗の意味: 記録の異常。必要なら追加調査。S5 の PASS/FAIL に使わない。

### 5.7 S5-C-06 Blasius 平板流れ（NASA GRC 参照、必須 gate）

#### 5.7.1 参照と条件

- 参照: §1.5 の NASA GRC データ。`u/U_inf` と `cf` を比較する。温度・熱流束は参照に使わない。
- 条件（提案。人間の承認を要する）:
  - `M_inf = 0.1`
  - `p_inf = 6.0 psia = 41368.54 Pa`
  - `T_inf = 700 R = 388.889 K`
  - `U_inf = 39.5326 m/s`（`M a_inf`、`a_inf=395.326 m/s`）
  - `rho_inf = p/(R T) = 0.370584 kg/m^3`
  - `nu_inf = 6.5044372e-4 ft^2/s = 6.042817e-5 m^2/s`
  - `mu_inf = rho nu = 2.23937e-5 Pa s`（Blasius 専用の一定値）
  - `L = 1 ft = 0.3048 m`
  - `Re_L = U_inf L/nu = 199398.34`
  - `gamma=1.4`, `R=287.05`, `Pr=0.72`, `kappa=mu cp/Pr`
- 参照の換算（§1.5）: `eta_NASA = y sqrt(U_inf/(2 nu x))`、`u/U_inf = f'(eta_NASA)`、
  `v/U_inf = (eta_NASA f' - f)/sqrt(2 Re_x)`、`cf = 0.664/sqrt(Re_x)`。
  `cf` の `Re_x` は `U_inf x/nu`。参照表の x は ft、solver は SI に換算する。
- 参照差の予算（§1.6）: 非圧縮 Blasius と圧縮性 NS のモデル差 `O(M^2)`、データ丸め `<=5e-6`、
  補間 `<=6e-4`（u、線形補間）、領域/BC、離散化、反復。これらを分離して記録する。

#### 5.7.2 計算領域・境界条件・壁区分け

- 2D 平板、z 方向は 1 cell で periodic（または 2D モード）。座標:
  - 平板前縁 `x=0`、後縁 `x=L`、平板は `y=0`。
  - 流入 `x=-0.25L=-0.0762 m`、流出 `x=L`、遠方 `y=H_far`。
  - `H_far` は `eta_NASA≈50` を満たす高さ。`x=L` で `y=50 sqrt(2 nu L/U)≈0.0483 m`。
    提案 `H_far=0.05 m`（一定高さ）。領域上流の取り方と遠方の感度は記録する。
- 壁区分け（提案。人間の承認を要する）:
  - `plate_wall`: `y=0`, `0<=x<=L`: no-slip、adiabatic。
  - `upstream_axis`: `y=0`, `-0.25L<=x<0`: symmetry/slip（no-slip にしない）。
  - `inflow`: `x=-0.25L`, `0<=y<=H_far`: 亜音速流入。
  - `outflow`: `x=L`, `0<=y<=H_far`: 亜音速流出。
  - `farfield`: `y=H_far`: freestream。
  - 前縁・後縁の角は重複適用しない。wall tag の優先順位を明示する。
- 流入/流出/遠方は現行 S3/S4 に無い。S5 で追加する（§15.2）。
  - 亜音速流入: freestream の total pressure/temperature と flow angle（0）を課す。
  - 亜音速流出: back pressure を課し、他の量は zero-gradient/characteristic。
  - 遠方: freestream の characteristic 条件。反射を許さない。
  - 具体式・実装は未決定。実装後に S5-I-11 と C-06a で検証する。
- Blasius 参照は**非圧縮・adiabatic**の境界層解である。solver の壁は adiabatic no-slip とし、
  isothermal 壁や熱流束比較をこの gate に混ぜない。

#### 5.7.3 格子（提案）

- 格子系列: `N_x x N_y = 64x48, 128x64, 256x96`（提案）。x は領域全体（上流含む）で一様。
- 前縁 `x=0` が格子線になるようにする。y は NASA の η 分布に似せ、
  `eta<=4` は等間隔、`eta>4` は等比級数（比 r は各 N_y で `eta_max=50` となるよう決める）で
  `eta=50` まで伸ばす。
  - `N_y=48`: 32 セルを `eta=0..4`（間隔 0.125）、16 セルを `4..50`（r≈1.36）。
  - `N_y=64`: 40 セルを `0..4`（間隔 0.1）、24 セルを `4..50`（r≈1.21）。
  - `N_y=96`: 64 セルを `0..4`（間隔 0.0625）、32 セルを `4..50`（r≈1.16）。
- 最初の壁面セル中心の `eta` は ~0.03–0.06（N_y=96 で 0.031、N_y=48 で 0.0625）。
  壁面第 1 セル界面の `eta` を JSON に記録し、`y+` は記録する。壁面解像度が不足する場合は
  criteria を緩めず、格子案を人間が改訂する。
- 格子生成は既存 mesh_io の Cartesian/structured 経路を再利用する案と、S5 専用の
  mapped grid を使う案を比較する。S1–S4 の mesh_io を変更しない。

#### 5.7.4 比較位置・比較量・ノルム（提案）

- 速度分布: `x/L = 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9`。
  `eta_NASA = 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0`。
  solver の `u/U_inf` を同じ `eta_NASA` に補間し、参照表と比較する。
  前縁特異点と流出境界を避ける。`x/L<0.1` と `>0.9` は record only。
- 壁面摩擦: `x/L = 0.1..0.9`（0.1 刻み）。solver の
  `cf = tau_w/(0.5 rho_inf U_inf^2)` を参照 `cf.blasius` と比較する。
  `tau_w` は壁面の粘性剪断。壁温・密度の局所性は参照の正規化（freestream）に合わせる。
- ノルム: 各量の `e_max`、`e_L2`、平均、相対誤差。速度は `max|u-u_ref|/U_inf`、
  `sqrt(mean((u-u_ref)^2))/U_inf`。cf は `max|cf-cf_ref|/cf_ref`、L2 相対。
- 提案する許容（**未測定・人間承認前**）:
  - 速度 `e_max <= 2%`、`e_L2 <= 1%`。
  - cf `e_max <= 3%`、`e_L2 <= 2%`。
  - 根拠: `D_ref_model ~ O(M^2) ~ 1%`、データ/補間 `<=0.1%`、領域/BC ~0.5%、
    離散化 ~1% を RSS で足すと ~1.5%。速度 `2%`、剪断感度を考慮した cf `3%` を置く案。
    実測前に確定しない。
- 参照差が許容を超えた場合、`D_ref_model/D_domain_bc/D_discretization` を分離し、
  原因を記録する。測定値に合わせて許容を緩めない。参照差を数値誤差と混同しない。

#### 5.7.5 収束・格子収束・判定（必須）

- 定常収束: 正規化 L2 residual が初期値の `1e-8` 倍以下（`||R(t)||/||R(0)|| <= 1e-8`）、
  または事前に固定した最大 step で plateau（plateau の範囲と最終 residual を記録）。
  mass/momentum/energy の境界会計 `<=1e-10`（提案）。未収束は fail。
- 格子収束: 3 格子で `u/U_inf` と cf の self-difference を測り、細分化で減少することを必須とする。
  観測次数 `p_obs >= 1.5`（提案）を記録する。2 次設計なら 1.8–2.0 を期待するが、
  Blasius 参照差と混同しない。`p_obs` は solver の self-convergence から計算する。
- 参照比較は finest grid（256x96）で行う。格子収束前に参照比較を PASS にしない。
- 判定手順:
  1. I-11/I-12/C-06a の境界・壁区分け pass。
  2. C-06b の定常収束 pass。
  3. C-06c の格子収束 pass。
  4. C-06d/e の参照比較を、予算を含む許容で判定。
  5. C-06f の分解記録。参照差が許容を超えたら fail、原因を記録。
- 失敗の意味: 境界条件・領域・格子・収束・参照換算・圧縮性モデル差のいずれか。
  自動で閾値を緩めず、原因を切り分ける。

#### 5.7.6 必須 sub-criteria

- `S5-C-06a`: 境界・壁区分け・一様 freestream（I-11/I-12）pass。
- `S5-C-06b`: 定常収束（residual/保存会計）pass。
- `S5-C-06c`: 格子収束（u/cf の self-difference 減少、`p_obs>=1.5` 提案）pass。
- `S5-C-06d`: 速度分布の参照比較（`e_max<=2%`, `e_L2<=1%` 提案）pass。
- `S5-C-06e`: 壁面摩擦の参照比較（`e_max<=3%`, `e_L2<=2%` 提案）pass。
- `S5-C-06f`: 参照差の分解・Mach 感度（`M=0.05/0.1`）・補間・データ丸めを記録する（record）。
- `S5-C-06` は C-06a..e がすべて pass したときのみ pass。C-06f は記録し、
  未実施/欠落は fail（記録義務）。許容値・格子・比較位置は §12 の人間承認前は確定でない。

### 5.8 S5-C-07 Inadmissible state の abort / no-clipping

- ケース/入力: `T<=0` の壁/内部 state、`mu<0`, `kappa<0`, `Pr<=0`、非有限の粘性 flux を注入、
  または強い勾配で発生させる。
- 期待/参照: abort。clipping/floor/repair なし。参照は S3-I-06 / S4-C-04。
- 測定/norm: abort の有無、step/stage/cell、出力 state の非変更、clipping の有無。
- 提案: abort し、`StepReport.aborted=true`、step/cell を記録。clipping 0。PASS にしない。
- 理由: 非許容状態を黙って修正しない。robustness の測定を正直にする。
- 失敗の意味: no-clipping 契約の破れ。数値結果の信頼性喪失。

## 6. Tier 4 — Refinement/accuracy

### 6.1 MMS の次数を正しく測る条件（共通）

- 製造解は滑らかで、周期境界のみを使う。壁面 BC・流入/流出は A-01/A-02 に混ぜない。
- 源項は支配方程式へ製造解を代入して**独立に解析生成**し、測定前に固定する。
  離散ソルバーと同じ離散化で作った源項を verification に使わない。SymPy/高精度で検算し、
  サンプル点で PDE 残差が丸め以下であることを記録する。
- 空間次数の主測定は **residual-based** とする。厳密解の cell-average を初期化し、
  離散 residual `R_h = A_h(q_exact) - S_h` の L2 norm `E(h)` を 3 格子で測り、
  `p_obs = ln(E(h1)/E(h2))/ln(h1/h2)` を 2 pair で計算する。最小 pair を gate に使う。
  時間積分誤差を含めない。時間積分を使う場合は、定常 residual へ収束させ、
  dt を半分にした時間誤差を空間誤差の 1/4 以下にし、その比を記録する。
- 初期場は厳密解の**保存量 cell-average** とし、点値投影を使う場合は投影誤差を別に記録する。
- 格子系列は A-01 `N_y=32/64/128`、A-02 `N=32/64/128`。3 格子以上。
  誤差は volume-weighted L2 を主、L∞/L1 を記録する。
- recon は `Upwind4` を明示し、S4 limiter の次数低下と分離する。粘性 flux の次数を測るため、
  convective flux の次数で mask しない。recon・flux・勾配法を JSON に記録する。
- 単調収束は必須: `E(32) > E(64) > E(128)`、各段 `E(N)/E(2N) >= 1.05`（提案）。
  減少しない場合は次数を主張せず fail。
- 次数の必須閾値は 1.8、extra は 1.9。1.8 未満は fail、1.8–1.9 は S5 pass だが extra 未達として記録。
  1.9 未達だけを理由に S5 を不合格にしない。1.8/1.9 は未測定の基準案である。

### 6.2 S5-A-01 周期 1D shear MMS（粘性応力・粘性仕事）— 必須

- ケース/入力: y 周期 `[0,L]`、x/z 周期。`u(y)=A sin(k y)`、`v=w=0`、`rho=rho0`、`T=T0`、`p=p0`、
  `k=2*pi/L`、`A=1 m/s`、`L=0.01 m`、`rho0=p0/(R T0)`、`mu` 一定。
  `N_y=32/64/128`（提案）。recon は `Upwind4` を明示。
- 製造源項（解析。符号は `R = dq/dt + div F - S` の規約）:
  - mass: `S_rho = 0`
  - x-momentum: `S_u = mu A k^2 sin(k y)`
  - y-momentum: `S_v = 0`
  - energy: `S_E = -mu A^2 k^2 cos(2 k y)`
  - `q=0`、`p` 一定、`v=w=0`。
- 期待/参照: 粘性項が 2 次なら `u` の `p_obs = 2.0`。energy は record only。
- 測定/norm: `u` の residual L2、`p_obs`（2 pair の最小）。energy の residual L2 は記録。
- **必須**: `p_obs >= 1.8`（人間方針。未測定の基準案）。誤差は N とともに単調減少（§6.1）。
- **extra**: `S5-A-01x` として `p_obs >= 1.9` を記録する。未達でも S5 は不合格にしない。
- 理由: 1D shear は移流項が消え、粘性応力と粘性仕事だけを分離できる。源項が単純で、
  離散ソルバーと独立に生成できる。`Upwind4` で limiter の次数低下を避ける。
- 失敗の意味: 粘性流束・勾配・源項・energy 粘性仕事の次数または符号の誤り。

### 6.3 S5-A-02 2D 周期熱伝導 MMS（Fourier law）— 必須

- ケース/入力: 2D 周期 `[0,L]^2`、`u=0`、`p=p0`、`T=T0 + dT sin(k x) sin(k y)`、
  `rho=p0/(R T)`、`k=2*pi/L`、`dT=10 K`、`L=0.01 m`、`kappa` 一定。
  `N=32/64/128`（提案）。recon は `Upwind4` を明示（移流は zero）。
- 製造源項: `S_E = 2 kappa dT k^2 sin(k x) sin(k y)`、mass/momentum source は 0。
- 期待/参照: 熱伝導項が 2 次なら `T` の `p_obs = 2.0`。密度は EOS から定まり、momentum は exact。
- 測定/norm: `T` の residual L2、`p_obs`（2 pair の最小）。`u` の最大値は記録。
- **必須**: `p_obs >= 1.8`（人間方針。未測定の基準案）。誤差は N とともに単調減少（§6.1）。
- **extra**: `S5-A-02x` として `p_obs >= 1.9` を記録する。未達でも S5 は不合格にしない。
- 理由: no-flow の熱伝導 MMS は momentum/energy の結合を避け、Fourier law と EOS を分離できる。
- 失敗の意味: 熱伝導項・温度勾配・源項・EOS の誤り。

### 6.4 S5-A-03 単調収束 — 必須

- ケース/入力: S5-A-01/A-02 の 3 格子。
- 期待/参照: 誤差が細分化で単調減少。
- 測定/norm: `E_N/E_2N`, `E_2N/E_4N`。
- 提案: 各段 `>= 1.05`（提案、未測定）。厳密な減少を必須とする。
- 理由: 収束の単調性。order の偶然を減らす。
- 失敗の意味: 非収束・BC 反射・源項の不整合。次数 1.8 を主張できない。

### 6.5 S5-A-04 壁面熱流束の格子細分化精度 — 必須

- ケース/入力: §5.1.4 の A-04a（Couette の厳密 `Q_w`）と A-04b（1D 非線形熱伝導 MMS）。
  `N=32/64/128/256`（提案）。直交平板/1D 格子。壁勾配法は G1/G2/G3 のいずれかを
  測定前に固定し、JSON に記録する。
- 評価量: 壁ごとの `Q_w`、`e_Q = |Q_w-Q_exact|/max(1,|Q_exact|)` の L2/∞、
  `p_obs`（2 pair の最小）。adiabatic 壁は `Q_w=0` の exact を別に確認する。
- 必須: `e_Q` が格子細分化で単調減少すること（A-04a/A-04b の各壁）。
- 次数の必須閾値（**提案。人間承認前は確定でない**）:
  - 必須 `p_obs >= 1.5`（1 次と 2 次の間の保守的案）。
  - extra `S5-A-04x`: `p_obs >= 1.8` を記録。1.9 は適用しない。
  - **1.8/1.9 を自動適用しない**。人間が 1.8/1.9 を必須に格上げするか、
    壁勾配法・格子を変えるかを判断する。
- 理由: 壁面勾配の実装次数は ghost/one-sided で 1 次に落ち得る。1.5 は 1 次を確実に排除し、
  2 次目標への到達を記録するための保守的案。1.8 を必須にすると S4-A-02 と同じ
  到達不能リスクがあるため、自動適用しない。
- 失敗の意味: 壁熱流束の符号・勾配再構成・セル平均・壁温制約・面積/体積の誤り。
  1.5 未満なら fail。1.5–1.8 は S5 pass だが extra 未達として記録する。

### 6.6 S5-A-05 Poiseuille の次数 — record only

- ケース/入力: C-05 が承認された場合のみ。
- 提案: **gate にしない**。record only。圧縮性ソルバーと非圧縮参照の条件差
  （`Ma`, `Br`, 密度変化、body force、周期圧力勾配）を記録する。
- 失敗の意味: 適用不能（未承認）。

### 6.7 S5-A-06 Blasius の格子収束・モデル差 — C-06 の補助記録

- ケース/入力: C-06 の 3 格子、`M=0.05/0.1` の Mach 感度。
- 測定/norm: `u/U_inf` と cf の self-difference、`p_obs`、参照差の分解（§1.6）。
- 提案: C-06c/f の必須記録に含める。独立した gate は作らない。
  参照モデル差の大きさを記録し、数値誤差と混同しない。
- 失敗の意味: 記録の異常。原因を追加調査する。

## 7. Tier 5 — Entropy / heat（record only）

### S5-E-01 Couette の entropy production（record only）

- ケース/入力: S5-C-01 と同じ。`s = p/rho^gamma`、粘性散逸 `Phi`、温度 `T`。
- 期待/参照: 定常 Couette では粘性仕事が熱として壁から出る。局所 entropy production の候補は `mu Phi/T`。
- 測定/norm: `D_s = max_i |s_i(t)-s_i(0)|/s_ref`、`∫ mu Phi/T dV`、壁熱流束との比。
- 提案: **gate にしない**。記録のみ。離散 entropy inequality・非負性の証明ではない。
- 理由: S5 は entropy 安定性を主張しない。熱・エネルギー会計は Tier 2/3 で gate する。
- 失敗の意味: 記録の異常。必要なら追加調査。S5 の PASS/FAIL に使わない。

### S5-E-02 壁熱流束と entropy の符号（record only）

- ケース/入力: S5-C-01/C-02/C-04。`Q_w` の符号、`T_face`、`D_s`。
- 期待/参照: 第二法則の定性。isothermal 壁では流体→壁の熱流束を正とする。
- 測定/norm: `Q_w` の符号、`D_s`、`∫ mu Phi/T dV`。
- 提案: **gate にしない**。記録のみ。負の entropy production が観測された場合は anomaly として記録し、
  自動で PASS/FAIL にしない。
- 理由: 離散 entropy の非負性は S5 の証明対象ではない。境界熱流束の符号は C-01/C-04 で定性確認する。
- 失敗の意味: 記録の異常。必要なら人間へ escalation。

## 8. Tier 6 — Comparison（record only）

### S5-K-01 一定 `mu` vs Sutherland（実装された場合）

- ケース/入力: Couette または熱伝導、同じ格子・`T_w`・`U`・`p0`。`mu` モデルだけを変える。
- 測定/norm: `u`, `T`, `Q_w`, `tau_w`、wall time。
- 提案: **gate にしない**。記録のみ。Sutherland を実装しない場合、この comparison は N/A と記録する。
- 失敗の意味: 記録の異常。S5 の PASS/FAIL に使わない。

### S5-K-02 1 次 vs 2 次粘性勾配（実装された場合）

- ケース/入力: S5-A-01/A-02 の MMS、同じ格子。face gradient の次数だけを変える。
- 測定/norm: `e_L2`, `p_obs`, wall time。
- 提案: **gate にしない**。記録のみ。壁熱流束の次数低下を分離して報告する。
- 失敗の意味: 記録の異常。必要なら追加調査。

### S5-K-03 adiabatic vs isothermal 壁（同じケース）

- ケース/入力: S5-C-01/C-04 と同じ。壁熱条件だけを変える。
- 測定/norm: `u`, `T`, `Q_w`, `D_E`, wall time。
- 提案: **gate にしない**。記録のみ。C-01/C-04 の定性 gate と混同しない。
- 失敗の意味: 記録の異常。必要なら追加調査。

### S5-K-04 壁勾配法の比較（G1/G2/G3、record only）

- ケース/入力: A-04a/A-04b、同じ格子。壁勾配法だけを変える。
- 測定/norm: `Q_w` 誤差、`p_obs`、wall time、安定性。
- 提案: **gate にしない**。記録のみ。主手法の選択と将来の非直交補正の判断材料にする。
- 失敗の意味: 記録の異常。必要なら追加調査。

### S5-K-05 Blasius 参照モデル差（record only）

- ケース/入力: C-06 の `M=0.05/0.1`、同じ格子・領域。
- 測定/norm: `u/U_inf`, cf の参照差、`D_ref_model` の推定。
- 提案: **gate にしない**。記録のみ。C-06f の分解に使う。
- 失敗の意味: 記録の異常。必要なら追加調査。

## 9. 必須 gate / extra criteria / record only の一覧

### 9.1 必須 gate（S5 PASS に必要）

- Process: `S5-P-01..P-07`
- Identities: `S5-I-01..I-12`
- Conservation: `S5-R-01..R-07`
- Cases: `S5-C-01..C-04`, `S5-C-06`（Blasius）, `S5-C-07`
- Accuracy: `S5-A-01`（MMS 粘性、`p_obs>=1.8`）, `S5-A-02`（MMS 熱伝導、`p_obs>=1.8`）,
  `S5-A-03`（単調収束）, `S5-A-04`（壁熱流束次数、提案 `p_obs>=1.5`）
- `S5-A-01/A-02` の 1.8 は人間方針。1.8 未満は fail。
- `S5-A-04` の 1.5 は提案。1.8/1.9 の適用は人間判断待ち。

### 9.2 extra criteria（記録。未達だけでは不合格にしない）

- `S5-A-01x`: `p_obs >= 1.9`（粘性 MMS）
- `S5-A-02x`: `p_obs >= 1.9`（熱伝導 MMS）
- `S5-A-04x`: `p_obs >= 1.8`（壁熱流束。提案。1.9 は適用しない）
- これらは JSON に `extra_achieved` を記録する。未達は S5 の fail にしない。

### 9.3 record only

- `S5-C-05` Poiseuille（圧縮性/参照条件差を記録）
- `S5-A-05` Poiseuille 次数
- `S5-A-06` Blasius のモデル差・Mach 感度の補助記録
- `S5-E-01/E-02` entropy/heat
- `S5-K-01..K-05` comparison
- Sutherland、非直交格子の壁熱流束補正（S5 では実施しない）

### 9.4 まとめ条件

1. **整合性**: I-01（一様静止場 zero）、I-02/03（線形場の応力・熱流束）。
2. **応力の代数**: I-04（対称性・deviatoric）。
3. **壁面条件**: I-05（no-slip/no-penetration）、I-06（adiabatic/isothermal）、I-12（壁区分け）。
4. **境界**: I-11（流入/流出/遠方の一様 freestream）。
5. **additive 契約**: I-08（`mu=kappa=0` で S3 Euler residual bitwise）、P-02/P-05。
6. **非許容状態**: I-07、C-07。abort・no-clipping。
7. **保存会計**: I-09、R-01..R-07。粘性仕事・壁熱流束・移動壁仕事・流入/流出を含む。
8. **ケース受理**: C-01（Couette）、C-02（熱伝導）、C-03（quiescent no-slip box）、
   C-04（壁条件切替）、C-06（Blasius）。C-05 は record only。
9. **精度**: A-01/A-02（必須 1.8、extra 1.9）、A-03（単調収束）、A-04（壁熱流束次数）。
   A-05/A-06 は record only。
10. **entropy/comparison**: E/K は record only。S5 は entropy 安定性・非負性を主張しない。
11. **production default**: P-04。`pending_human_decision` のまま。S5 が default を選ばない。
12. **ゲートの読み**: JSON の `pass` field を信用せず再計算する。skip/pending/欠落/非有限は fail。
13. **S4 依存**: S4 acceptance は BLOCKED のまま。S4 close を S5 の pass と読まない。
    S5 実装開始の可否は §12 の人間判断を要する。

## 10. 失敗した場合・tradeoff の扱い

- **Couette が fail**: 符号・ghost・物性・移動壁仕事・EOS の切り分けを行う。閾値を緩めない。S5 は pass しない。
- **熱伝導ケースが fail**: Fourier law・isothermal Dirichlet・面積/体積・密度の EOS 整合を調べる。
  no-flow を保てないなら abort 契約も確認する。
- **保存会計が fail**: 壁 flux の leak・二重計上・移動壁仕事・流入/流出の符号を調べる。
  `1e-12`/`1e-10` を測定値に合わせて緩めない。
- **MMS が 1.8 未満**: 源項・時間誤差・BC・初期投影・recon を切り分ける。1.8 未満は fail。
  1.8–1.9 は pass だが extra 未達として記録する。測定後に 1.8 を緩めない。
- **壁熱流束が 1.5 未満**: 壁勾配法・セル平均・壁温制約・面積/体積を調べる。fail。
  1.5–1.8 は pass だが extra 未達。1.8/1.9 を自動適用しない。人間が criteria を改訂するまで
  測定値に合わせた threshold の再設定をしない。
- **Blasius の境界・収束が fail**: 流入/流出/遠方の反射、上流位置、壁区分け、格子解像度、
  最大 step を切り分ける。参照比較へ進まない。fail。
- **Blasius の参照差が許容超え**: `D_ref_model/D_domain_bc/D_discretization` を分離する。
  非圧縮 Blasius と圧縮性 NS のモデル差を数値誤差と混同しない。原因を記録し、fail とする。
  測定値に合わせて許容を緩めない。
- **Blasius の格子収束が不足**: 格子案を人間が改訂する。criteria を緩めない。
- **Poiseuille の条件差**: record only。条件を勝手に緩めない。
- **entropy が負**: anomaly として記録する。S5 の PASS/FAIL に使わず、必要なら人間へ escalation する。
- **粘性項の explicit dt が厳しい**: コストを記録する。implicit 化は S5 の範囲外であり、
  人間の承認なしに導入しない。
- **共有 harness の変更が必要**: S5-P-02 の literal な「S1–S4 変更 0」と衝突する場合、
  S4-P-02 と同様に人間の裁定を求める。勝手に読み替えない。
- **S4 が BLOCKED のまま**: S5 は PASS を主張できない。criteria proposal の改訂だけを続け、
  S4 の状態や閾値を書き換えない。

## 11. Threshold の設定根拠（すべて測定前）

| 閾値 | 根拠 | 状態 |
|---|---|---|
| exact zero（一様場・adiabatic 壁・no-penetration） | 代数・IEEE-754・同一演算順序 | 提案（exact は測定性質ではない） |
| `1e-14`（線形場・壁面補間） | 除算・乗算順序で数 ulp。double の roundoff | 提案、未測定 |
| `1e-12`（保存・closure・厳密定常解） | S3/S4 が `1e-12` を使用。長い和の roundoff | 提案、未測定 |
| `1e-10`（流入/流出/Blasius 保存） | 境界 flux を含む長い和。S3 の `1e-12` より緩い | 提案、未測定 |
| `1e-4`（Couette 速度・剪断） | 保存量投影と離散勾配のずれ。O(h²) の定性 bound | 提案、未測定 |
| `1e-2`（Couette 温度・密度・熱流束） | 壁面勾配の離散次数が未固定。定性 acceptance | 提案、未測定 |
| `1e-6`（熱伝導の温度・熱流束） | 線形温度・no-flow は離散微分で厳密。roundoff のみ | 提案、未測定 |
| `1.8`（MMS 次数の必須） | 人間方針。2 次設計に 10% margin。未測定の基準案 | 必須、未測定 |
| `1.9`（MMS 次数の extra） | 人間方針。2 次設計に 5% margin。未達は不合格にしない | extra、未測定 |
| `1.05`（単調収束） | 収束の単調性。order の偶然を減らす | 提案、未測定 |
| `1.5`（壁熱流束次数の必須） | 1 次排除・2 次目標への保守案。1.8/1.9 は未決定 | 提案、未測定 |
| `1.8`（壁熱流束次数の extra） | 2 次目標。1.9 は適用しない。人間判断待ち | extra、未測定 |
| Blasius 速度 `2%/1%`（max/L2） | `O(M^2)` モデル差 ~1%、データ/補間 <0.1%、領域/BC ~0.5%、離散化 ~1% の RSS 合成案（~1.5%） | 提案、未測定 |
| Blasius cf `3%/2%`（max/L2） | 壁面剪断の感度とモデル差を含む保守案 | 提案、未測定 |
| Blasius 格子次数 `1.5` | self-convergence の最低限。2 次設計は 1.8–2.0 を期待 | 提案、未測定 |
| Blasius residual `1e-8` | 定常収束の提案。参照差の `D_iter` を小さくする | 提案、未測定 |
| Poiseuille / Sutherland / 非直交 | record only。gate にせず閾値を置かない | record only、未測定 |

これらは prospective solver output に合わせて調整しない。測定後に、物理・数値の妥当性を人間が確認して
承認または改訂する。`numerical_verification.toml` の既存 S2–S4 値も、S5 の都合で変更しない。
S4-A-02 の 1.9 が到達不能だった前例があるため、S5 でも測定前の次数閾値は設計主張に対する gate であり、
測定後に緩めない。MMS の 1.8/1.9 は人間方針、壁熱流束の 1.8/1.9 は未決定である。

## 12. 未解決・人間の承認が必要な項目

1. **S4→S5 依存の扱い**: S4 は acceptance BLOCKED のまま close された。S5 実装を開始してよいか、
   S5 の PASS を S4 の pass なしで定義してよいか。本書は criteria の提案のみで、実装を許可しない。
2. 気体・物性の固定値（`gamma`, `R`, `cp`, `Pr`, `mu`, `kappa`, Stokes hypothesis）の承認。
3. Couette の移動壁・片面 adiabatic/片面 isothermal の採否と、`H`, `U`, `p0`, `T_w`, 格子, `T_final` の承認。
4. no-slip 壁の実装（ghost / Dirichlet / one-sided）と、壁熱流束の主手法（G1/G2/G3/G4）の選択。
5. 壁熱流束次数の必須閾値（提案 `1.5`）と、`1.8/1.9` を必須/extra のどちらに格上げするか。
   1.8/1.9 の自動適用はしない。
6. Blasius の条件（`M=0.1`, `p`, `T`, `Re_L`, `mu`）、領域（`H_far`, 上流位置）、
   壁区分け（上流底面 symmetry/slip）、流入/流出/遠方 BC の式の承認。
7. Blasius の比較位置（`x/L`, `eta_NASA`）、速度/cf の許容（提案 `2%/1%`, `3%/2%`）、
   格子系列（`64x48/128x64/256x96`）、収束条件（`1e-8`, `1e-10`）、格子次数 `1.5` の承認。
8. Blasius 参照の換算（`eta_NASA = y sqrt(U/(2 nu x))`、標準 η との `sqrt(2)` 関係、
   `v/U_inf = (eta f'-f)/sqrt(2 Re_x)`、cf の `Re_x = U x/nu`）と、`blasius.f`/`fpgrid.f` の
   `nu` 差（0.3%）の扱いの承認。
9. 壁面熱流束の非直交補正を S5 で future/record とし、直交のみ必須にすることの承認。
10. MMS の製造解・源項・格子・ノルム・最終時刻・recon（`Upwind4`）の測定前固定と承認。
11. Poiseuille / Sutherland を record only とし、外部データを Poiseuille の gate にしないことの承認。
12. S5 の test 配置・CLI 名・共有 harness 変更の裁定。S4-P-02 と同様の literal 衝突の扱い。
13. S1–S4 回帰 guard の対象 path と、S4 BLOCKED 状態をどう記録するか。
14. `production_default = pending_human_decision` の維持。S5 が default を選ばないことの確認。
15. 粘性項の時間積分（explicit SSP-RK2、拡散限界つき `dt`）と implicit 化を S5 の範囲外とすることの確認。
16. TOML の扱い（draft のまま文書ハッシュ承認を踏襲するか、S5 用に approved 化するか）。

## 13. 提案する `numerical_verification.toml` の S5 key（編集しない）

既存 schema に合わせて実装時に追加する提案。ここでは file を編集しない。値は人間の承認後に設定する。

```text
S5.status = "draft"
S5.criteria_status = "pending_human_approval"
S5.gas = "calorically perfect ideal gas; gamma/R/cp fixed by caller (proposal)"
S5.viscosity_model = "constant mu (proposal); Blasius case uses NASA-derived mu; Sutherland record only"
S5.thermal_conductivity = "kappa = mu cp / Pr; Pr fixed by caller (proposal)"
S5.stokes_hypothesis = "lambda = -2/3 mu (proposal)"
S5.wall_bc = ["adiabatic_no_slip", "isothermal_no_slip", "moving_isothermal_no_slip"]
S5.wall_heat_flux_method = "TBD (G1/G2/G3/G4; selected before measurement)"
S5.inflow_outflow = "subsonic characteristic BC TBD; required for Blasius"
S5.strict_identities = ["S5-I-01", ..., "S5-I-12"]
S5.roundoff = ["S5-R-01", ..., "S5-R-07"]
S5.case_acceptance = ["S5-C-01", ..., "S5-C-07"]
S5.accuracy = ["S5-A-01", ..., "S5-A-06"]
S5.mms_required = {"S5-A-01": 1.8, "S5-A-02": 1.8}
S5.mms_extra = {"S5-A-01x": 1.9, "S5-A-02x": 1.9}
S5.wall_heat_flux_required_order = "TBD (proposal 1.5; human decision)"
S5.wall_heat_flux_extra_order = "TBD (proposal 1.8; 1.9 not applied)"
S5.blasius = "required gate; NASA GRC; tolerances TBD approval"
S5.poiseuille = "record_only_optional_low_mach"
S5.production_default = "pending_human_decision"
```

## 14. Non-goals（本 proposal が提案しないもの）

- SA 乱流モデル・壁距離・TMR bump3d（S6）。
- MRF・回転座標・遠心/コリオリ源項（S8）。
- 静翼・周期境界・mixing-plane・多領域（S7/S9）。
- GPPS / S10（不可視。参照しない）。
- 乱流・遷移・wall function・compressibility correction・粗面・抽気・冷却。
- real gas・variable cp・放射・多成分。body force は Poiseuille record の駆動に限る。
- 衝撃波・entropy stability・無条件正値性の主張。S5-E は record only。
- Blasius の温度・壁面熱流束比較（NASA データに無い）。
- 非直交格子の壁面熱流束 2 次精度の主張（S5 では future/record）。
- Poiseuille / Sutherland の PASS/FAIL gate。
- implicit 化・大規模並列・性能最適化。
- S1–S4 の criteria・閾値・ケース・acceptance 状態の変更。
- production default の選択。`pending_human_decision` を維持する。
- S5 実装の開始許可。§12 の人間判断まで implementation_authorized=false。
- 測定値を装った threshold、承認を装った status。

## 15. 実現可能性メモ（率直な未確認事項）

### 15.1 現状との差分

- `programs/src/` は `s1_mesh`, `s2_flux`, `s3_euler`（MUSCL2/limiter 含む）と空の `rans/` のみ。
  粘性 flux・熱伝導・no-slip/isothermal 壁・`mu`/`kappa`/`Pr` モデル・壁熱流束診断・
  亜音速流入/流出/遠方 BC・境界層格子・定常収束判定は未実装。
  `BcKind` は `SlipWall`, `Periodic` のみ。`s3_reconstruct.hpp` の least-squares 勾配は
  速度・温度勾配に再利用できるが、T 勾配・壁法線射影・壁温制約の追加が必要。
- 必要な追加:
  - 物性モデル（`mu`, `kappa`, `Pr`）と `mu=kappa=0` の additive 経路。
  - 粘性応力・熱流束 kernel、viscous residual assembly、energy flux の粘性仕事。
  - no-slip / moving wall / adiabatic / isothermal の壁 BC と wall flux 会計。
  - 壁面熱流束の主手法（G1/G2/G3/G4 のいずれか）と cross-check。
  - 亜音速流入・流出・遠方 BC、壁区分け、境界層格子、定常収束判定。
  - MMS source、Poiseuille 用 body force（record only）。
  - 拡散限界を含む `stable_dt`、壁熱流束・壁力・cf の JSON 出力。
  - Blasius 参照 reader・η 換算・補間・比較 JSON。
  - `s5_navier` CLI、S5 unit/identity/laminar/MMS/Blasius tests、CMake `s5` label、`results/S5`。
- test harness: S3/S4 の JSON 出力と acceptance.py の再計算方式を踏襲する。
  `programs/tests/s5/acceptance.py` は norm・会計・order・参照差を JSON から再計算し、
  `pass` field を信用しない。skip/pending/欠落は fail。

### 15.2 Blasius 検証に必要な新機能・実装範囲・コスト・リスク

- 新機能:
  - 亜音速流入（total pressure/temperature, flow angle）と亜音速流出（back pressure）の
    characteristic BC。現行 S3/S4 には無い。
  - 遠方 freestream BC、上流底面 symmetry/slip、平板 no-slip adiabatic の壁区分け。
  - 境界層格子（η 分布、前縁 x=0 の格子線、上流を含む x 一様格子）。
  - 定常収束判定と残差履歴、最大 step、保存会計。
  - 壁面剪断 `tau_w` と `cf` の出力、参照 reader・η 換算・補間・比較 JSON。
  - 2D/3D の平板モード（z 1 cell periodic）。S1–S4 の source は変更しない。
- 実装範囲: S5 の新モジュール/CLI/テストに限定し、S1–S4 は additive。共有 harness の変更が必要なら
  §12.12 の人間裁定。Blasius は S5 の必須 gate なので、実装しない限り S5 は pass できない。
- コスト: 2D `256x96 ≈ 25k` cells、explicit SSP-RK2、粘性 `dt ∝ h²`。定常まで数万–数十万 step の
  可能性。S3 の ctest 全体（数百秒）より大きいが、外部データ取得は不要（NASA ファイルは既存）。
  低 Mach の圧縮性収束、流入/流出の反射、格子生成、参照差の分解に時間がかかる。
- リスク:
  - 流入/流出/遠方 BC の実装と反射。C-06a/I-11 で検出。
  - Blasius 参照の η 換算・`vnon`・cf の `Re_x` の取り違え。§1.5 で固定。
  - 非圧縮参照と圧縮性 NS のモデル差 `O(M²)` を数値誤差と混同。§1.6 で分離。
  - 格子解像度・上流位置・遠方高さの感度。格子/領域案を人間が承認。
  - 低 Mach の収束遅延・最大 step。未収束は fail。
  - 共有 harness の変更が S5-P-02 と衝突。人間裁定。

### 15.3 壁面勾配の候補手法・適用格子・精度検証

- 直交平板/1D 格子では G1（2 次片側差分）または G2（セル平均再構成）を主候補とする。
  G3（LS 面法線 + Dirichlet）は S4 の再利用候補。G4（積分会計）は cross-check。
- 適用格子: 直交・等間隔/非等間隔。非直交は S5 では future/record。
- 精度検証: A-04a（Couette 厳密 `Q_w`）と A-04b（1D 非線形熱伝導 MMS）で、
  `N=32/64/128/256`、`Q_w` の L2/∞、`p_obs`、単調減少を測る。
  必須は提案 `p_obs>=1.5`、extra は `p_obs>=1.8`（記録）。1.8/1.9 の必須化は人間判断。
- セル平均・壁温 Dirichlet・非等間隔係数・面積/体積を JSON に記録する。
  壁温を clip/floor しない。adiabatic 壁は `Q_w=0` を BC として別に確認する。

### 15.4 MMS の次数測定の実現性

- A-01/A-02 は residual-based で時間誤差を排除する。源項は解析生成し、測定前に固定する。
- 3 格子 32/64/128、`Upwind4`、volume-weighted L2。1.8 必須、1.9 extra。
- リスク: 源項の離散化・初期投影・境界（周期）・粘性 flux の次数。1.8 未満なら fail。
  1.8–1.9 は pass だが extra 未達を記録する。1.9 を必須にしない。
- 時間積分を使う場合の dt 半減テストは record とし、空間次数の gate と混同しない。

### 15.5 参照データの限界・未確定条件

- NASA データは非圧縮 Blasius の相似解・経験 cf であり、圧縮性 NS の厳密解ではない。
- 温度・壁面熱流束の参照は無い。Blasius の壁は adiabatic とし、熱流束検証は A-04 で別に行う。
- 表は 5 桁丸め。補間・換算・有限精度を比較 JSON に記録する。
- `blasius.f` と `fpgrid.f` の `nu` は 0.3% 異なる。主参照は `blasius.f` とし、差を記録する。
- 条件・許容・格子・領域・比較位置は §12 の人間承認前は確定でない。
- TMR の flat plate は乱流であり、S5 の参照に使わない。GPPS/S10 は参照しない。

### 15.6 コスト・リスクの総括

- **低リスク**: S5-I（代数）、S5-C-02（熱伝導）、S5-C-03（quiescent box）、
  S5-A-01/A-02（MMS）。すべて解析自己生成で、外部データ不要。
- **中リスク**: S5-C-01/C-04（移動壁・可変密度・壁熱流束・初期投影）、S5-R-03/R-07、
  S5-A-04（壁熱流束次数）。
- **高リスク / 新規実装**: S5-C-06 Blasius（流入/流出/遠方 BC、境界層格子、定常収束、
  参照換算・モデル差）。S5 の必須 gate なので、実装コストと時間が最大の項目。
- **record/future**: Poiseuille、Sutherland、非直交壁熱流束、entropy/comparison。
- **正直な結論**: 本 proposal は実装前の prospective criteria であり、S5 の実装可能性・次数・
  閾値は未確認である。Blasius gate は S5 のスコープを大きく広げる。S4 が BLOCKED の間、
  S5 は実装も PASS もしない。

## 16. 承認手順（Phase A はここで停止）

1. 本 proposal の SHA-256 を計算し、報告する。
2. 人間が §12 の判断事項（特に S4 依存、Blasius 条件/許容、壁熱流束の次数閾値、壁勾配法、
   流入/流出 BC、非直交の範囲）を承認または改訂する。
3. 承認メッセージが本 proposal の SHA-256 を引用したら、`STATUS.md` と
   `results/S5/criteria_hashes.json` に承認日・hash・承認メッセージを記録する。
4. **承認済み文書のバイトは変更しない**（hash を保つ）。`numerical_verification.toml` は編集しない。
5. 実装開始は §12.1 の人間判断後の別指示による。本 proposal は S5 実装を許可しない。
