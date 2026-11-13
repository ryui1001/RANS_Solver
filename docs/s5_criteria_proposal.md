# S5 criteria proposal — DRAFT, PENDING HUMAN APPROVAL

Status: `draft`, `criteria_status = pending_human_approval`, `toml_edited = false`,
`s4_status = closed_acceptance_blocked (2026-11-13)`, `s5_status = criteria_draft_only`,
`implementation_authorized = false`, `production_default = pending_human_decision`。

本書は実装者が書いた **criteria の提案** であり、S5 の実装・PASS を承認しない。
`programs/tests/criteria/numerical_verification.toml` を編集しない。
GPPS/S10 は参照しない。S6 以降（SA・MRF・多領域）を一切許可しない。
すべての数値閾値は**測定前の提案**であり、測定値・承認値ではない。

> **Authorization note (2026-11-13):** 人間は S5 criteria の決定・作成のみを許可した。
> これは S5 実装の開始許可ではない。S4 は acceptance **BLOCKED** のまま人間が close
> しており、S4→S5 依存の扱いと実装開始可否は §12 の人間判断事項である。

## 0. 適用範囲と読み方

- 対象: 圧縮性 Navier–Stokes の粘性流束、熱伝導、壁面境界（adiabatic / isothermal）、
  no-slip / no-penetration、層流検証。層流のみを対象とする。
- 対象ケース:
  - Couette（移動壁、片面 adiabatic・片面 isothermal、その切替）。
  - 静止流体の熱伝導（両側 isothermal、no-slip）。
  - 静止 no-slip 壁を持つ quiescent box（全 adiabatic）。
  - 周期 MMS: 1D shear（粘性応力・粘性仕事）と 2D 熱伝導（Fourier law）。
  - Poiseuille / Blasius は **record only**。参照データ・条件が承認されるまで gate にしない。
- Tier:
  - Tier 0: process/structural（build・CTest・criteria status・dispatch・回帰）。
  - Tier 1: strict identities（粘性応力・熱流束・壁面速度・壁面熱条件の代数的性質）。
  - Tier 2: roundoff/conservation（粘性仕事・壁面熱流束を含む保存会計）。
  - Tier 3: case acceptance（Couette・熱伝導・壁面 BC・no-clipping）。
  - Tier 4: refinement/accuracy（MMS の観測空間次数、単調収束）。
  - Tier 5: entropy/heat（記録のみ。離散 entropy 安定性の主張はしない）。
  - Tier 6: comparison（粘性モデル・勾配・壁面条件の記録のみ）。
- 用語:
  - 「厳密」は IEEE-754 の同一演算・同一順序で bitwise 一致。`-0.0` と `+0.0` は数値比較で等しい。
  - 「roundoff」は代数的に zero だが浮動加算順序で残る差を、明示した相対 norm で許す。
  - 「提案」は測定前の engineering value。測定後に人間が承認または改訂する。solver 出力に合わせて fit しない。
  - 「record only」は JSON に記録するが PASS/FAIL に使わない。

## 1. 共通定義

### 1.1 気体・物性（提案。人間の承認を要する）

- 理想気体・calorically perfect を前提とする。テスト用の固定値（提案）:
  - `gamma = 1.4`
  - `R = 287.05 J/(kg K)`
  - `cp = gamma R/(gamma - 1) = 1004.675 J/(kg K)`
  - `Pr = 0.72`
  - `mu = 1.8e-5 Pa s`（一定値。Sutherland は record only、gate にしない）
  - `kappa = mu cp / Pr = 0.025117 W/(m K)`（熱伝導率。`k` と混同しない）
  - Stokes hypothesis: `lambda = -2/3 mu`
- 物性は caller-supplied とし、S5 が暗黙に空気物性を仮定しない。上記はテストの固定値であり、
  実装 default にしない。production default は `pending_human_decision` のまま。
- 温度依存物性（Sutherland）、real gas、variable `cp`、放射、多成分は S5 の gate 対象外。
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

### 1.4 ケース固定値（提案。人間の承認を要する）

| ケース | 形状 | 固定値（提案） | 格子（提案） |
|---|---|---|---|
| C-01 Couette | `0 <= y <= H`、x/z 周期 | `H=0.01 m`, `U=10 m/s`, `p0=101325 Pa`, `T0=T_w=300 K`, `mu=1.8e-5`, `Pr=0.72`, CFL=0.4 | `N_y=32/64/128` |
| C-02 熱伝導 | `0 <= x <= L`、y/z 周期 | `L=0.01 m`, `T_L=300 K`, `T_R=320 K`, `p0=101325 Pa`, 同じ物性 | `N_x=32/64/128` |
| C-03 quiescent box | 3D box、全壁 no-slip adiabatic | `p0=101325 Pa`, `T0=300 K`, 同じ物性 | `N=32/64` |
| A-01 shear MMS | y 周期、x/z 周期 | `L=0.01 m`, `A=1 m/s`, `rho0=p0/(R T0)`, `T0=300 K` | `N_y=32/64/128` |
| A-02 熱伝導 MMS | 2D 周期 `[0,L]^2` | `L=0.01 m`, `T0=300 K`, `dT=10 K`, 同じ物性 | `N=32/64/128` |

- `gamma`, `R`, `mu`, `Pr`, `kappa`, `T_wall`, `U_wall`, `H`, `L`, `p0`, `T0`, `N`, `CFL`, `T_final`
  はケースごとに測定前に固定し、JSON と criteria record に記録する。parameter 変更後は全ケースを再実行する。
  case ごとの tuning をしない。
- 粘性・熱拡散の安定限界を `stable_dt` に含める（`dt <= CFL * h^2/(2 nu)`、
  `dt <= CFL * h^2/(2 alpha)`、`nu=mu/rho`、`alpha=kappa/(rho cp)`）。acoustic 限界だけを使わない。

## 2. Tier 0 — Process/structural

| ID | ケース/入力 | 期待/参照（provenance） | 測定/norm | 提案する閾値・規則 | 理由 | 失敗の意味 |
|---|---|---|---|---|---|---|
| S5-P-01 | S5 build と CTest | S5 の unit/identity/laminar/MMS test が登録され、skip なしで実行される。参照は CMake/CTest 登録 | 実行数、skip 数、build log | `ctest -L s5` が全 test を実行し、skip 0。欠落 test は fail | skip を pass にしない | test 登録・build の欠落。S5 を評価できない |
| S5-P-02 | S1–S4 との差分 | S5 は additive。S1–S4 の tracked source・公開 API・test を変更しない。参照は git diff | `git diff --stat`、build dependency | S1–S4 の tracked source に変更 0。CMake は `s5` target を追加するだけ。共有 harness 変更が必要なら人間の裁定を要する | S4 までの契約を保ち、S5 の変更範囲を分離する | 回帰リスク。S5 の結果が S4 契約と混ざる |
| S5-P-03 | criteria/toml の状態 | `numerical_verification.toml` は draft・空 thresholds のまま。S5 proposal は `pending_human_approval` | file hash、status field | TOML を編集しない。test 出力に `provisional` を明示。承認後に criteria 本文 SHA-256 を凍結する | 提案と承認を混同しない | 未承認 criteria を PASS と表示する。監査不能 |
| S5-P-04 | 物性・壁面条件の dispatch | 呼び出し側が `mu` モデル、`kappa`/`Pr`、壁面熱条件を明示する。暗黙 default なし | API test、grep、runtime log、JSON metadata | default 物性なし。adiabatic/isothermal を明示。`production_default = pending_human_decision` を維持 | 空気物性・壁条件の暗黙継承を防ぐ | 未承認 default が S5 に混入する。再現性喪失 |
| S5-P-05 | S1–S4 回帰 | S5 は S1–S3 の gate 結果と S4 の CTest/記録済み acceptance 状態を変えない。S4 は BLOCKED のまま | `ctest -L s1`〜`s4`、S3 acceptance、S4 acceptance record | S1–S3 は従来通り。S4 は test pass・acceptance status 不変。S5 の都合で S4 閾値・状態を書き換えない | S4 close を S5 の pass と誤認しない | 回帰・状態改変。S5 の証拠が汚染される |
| S5-P-06 | ケース metadata | gas、`mu`、`kappa`、`Pr`、壁温、格子、dt、solver version、criteria hash を JSON に記録 | schema completeness | 全 field 必須。欠落・非有限は fail。値の正しさは別 gate | 再現・監査の最小要件 | 条件不明の測定を PASS にできない |

- Gate driver（将来 `programs/tests/s5/acceptance.py`）は保存 JSON から norm・保存会計・観測次数を
  **再計算**し、JSON 内の `pass` field を信用しない。欠落 field、非有限値、run 数不足、重複 grid は fail。
  skip / pending / 未実行は pass にしない。承認済み criteria の SHA-256 を引用し、閾値を測定後に変更しない。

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

## 4. Tier 2 — Roundoff/conservation

| ID | ケース/入力 | 期待/参照（provenance） | 測定/norm | 提案する閾値・規則 | 理由 | 失敗の意味 |
|---|---|---|---|---|---|---|
| S5-R-01 | V1 相当の uniform periodic Cartesian、N=32/64 | 各 cell の粘性 residual は 0。Cartesian の face vector は exact に cancel | `max_i |R_i|`、componentwise | Cartesian periodic は exact 0。S1 unit_cube は `<= 1e-12`（提案、未測定） | 一様流の residual は代数 0 | flux/BC/幾何の一様流誤差 |
| S5-R-02 | 閉領域・全 adiabatic 静止壁、quiescent | `D_m`, `D_E` は保存。`Q_wall=W_wall=0` | `D_m`, `D_E` | `<= 1e-12`（提案、未測定）。step 数と最終 step を記録 | wall mass/energy flux が exact zero。残るのは roundoff | 保存則の破れ。wall leak・会計の誤り |
| S5-R-03 | Couette、片面 adiabatic・片面 isothermal、移動壁 | global momentum は pressure + viscous wall force と balance。energy は `Q_wall + W_wall` と balance | `D_mom`, `D_E`, `D_heat` | `<= 1e-12`（提案、未測定） | 境界 flux と同じ離散量で会計すれば roundoff のみ | 壁力・粘性仕事・熱流束の会計誤り |
| S5-R-04 | 静止流体の熱伝導、両側 isothermal、`u=0` | `D_m=0`、`D_E` は壁熱流束と balance。`T` は線形 | `D_m`, `D_E`, `D_heat` | `<= 1e-12`（提案、未測定） | 定常・no-flow・Fourier の厳密会計 | 熱流束の符号・面積・体積の誤り |
| S5-R-05 | 最終 step で `dt = T-t` に調整するケース | `D_m`, `D_E` が R-02/R-03 と同じ桁 | `D_m`, `D_E` | R-02/R-03 と同じ `1e-12`（提案、未測定） | last-step adjustment が保存会計を壊さない | 最終 step の実装誤り |
| S5-R-06 | periodic、滑らかな divergence-free 速度、粘性加熱あり | global momentum/energy は保存。viscous face flux は pair で cancel | `D_mom`, `D_E` | `<= 1e-12`（提案、未測定） | 周期性の pair 会計と内部粘性仕事の保存 | periodic の二重計上・粘性仕事の漏れ |

- 時間積分の次数は S3/S4 の SSP-RK2 検証を再利用し、S5 では gate にしない。
  粘性項の時間積分は explicit SSP-RK2 とし、`dt` は §1.4 の拡散限界を含める。
  implicit 化は S5 の範囲外。時間次数が必要なら record only とし、別 criteria 改訂を要する。

## 5. Tier 3 — Case acceptance

### 5.1 壁面境界（no-slip / adiabatic / isothermal）

- S5 の壁面は **no-slip + no-penetration** を前提とする。S3 の slip wall は S3 の契約として残し、
  S5 が S3 の壁条件を暗黙に置換しない。移動壁は Couette のために必要であり、採否は §12 の人間承認事項。
- adiabatic 壁: `Q_w = +0.0` を構築時に保証する。温度 ghost で「ゼロに近い」値を計算して PASS にしない。
- isothermal 壁: face 温度を `T_w` に指定する。`T_w <= 0` や非有限は abort。壁温の指定方法（ghost / Dirichlet / one-sided）は
  **TBD**。実装方法を変えたら全ケースを再実行する。
- 壁熱流束は face の温度勾配から計算し、壁の momentum flux は pressure + viscous を含める。
  壁面で `T` を clip / floor しない。

### S5-C-01 Couette（下壁 adiabatic・上壁 isothermal、移動壁）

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

### S5-C-02 静止流体の熱伝導（両側 isothermal、no-slip）

- ケース/入力: 1D box `0 <= x <= L`、`u=0`、両壁 no-slip・isothermal `T(0)=T_L`, `T(L)=T_R`、
  `p=p0` 一様、`mu`, `kappa` 一定。`L=0.01 m`, `T_L=300 K`, `T_R=320 K`, `N_x=32/64/128`（提案）。
  初期場は解析解の保存量 cell-average 投影。`T_final=1e-3 s` または `L2 residual < 1e-12`。
- 期待/参照: 定常 compressible NS の厳密解。no-flow、Fourier law、`Q_w` は両壁で定数。
  `T(x)=T_L+(T_R-T_L)x/L`、`rho=p0/(R T(x))`、`q_x=-kappa (T_R-T_L)/L`。
- 測定/norm: `max_x |T-T_exact|/max(T_exact)`、`max_x |u|/(a0)`、`D_heat`、両壁の `Q_w`。
- 提案: 温度 `<= 1e-6`、速度 exact zero、`D_heat <= 1e-12`、`Q_w` は解析値の `<= 1e-6`
  （すべて提案、未測定）。
- 理由: 線形温度・no-flow は離散 Laplacian で厳密。isothermal Dirichlet と熱流束会計の最小ケース。
- 失敗の意味: 熱伝導・壁温・密度の EOS 整合・熱流束符号の誤り。

### S5-C-03 静止 no-slip 壁を持つ quiescent box（全 adiabatic）

- ケース/入力: S1 `unit_cube` 相当、全壁 no-slip・adiabatic、`u=0`, `p=p0`, `T=T0`、
  `T_final=1e-3 s` または `L2 residual < 1e-12`。
- 期待/参照: 定数解。mass/energy flux は壁で exact zero。
- 測定/norm: `max|u|/a0`、`max|rho-rho0|/rho0`、`max|p-p0|/p0`、`max|T-T0|/T0`、`D_m`, `D_E`。
- 提案: すべて `<= 1e-12`（提案、未測定）。`Q_w=+0.0` exact。
- 理由: no-slip ghost が spurious flow を作らないことの最小ケース。S3-C-07 の slip 版と分離する。
- 失敗の意味: no-slip ghost・壁分類・体積の誤り。adiabatic 壁の熱 leak。

### S5-C-04 壁面熱条件の切替（下壁 isothermal・上壁 adiabatic）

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

### S5-C-05 Poiseuille（低 Mach 極限）— record only

- ケース/入力: 平行平板間、両壁 no-slip・isothermal、一定 body force または周期圧力勾配、
  `Ma <= 0.01`、`Br` 小、`mu`, `kappa` 一定。解析参照は非圧縮 Poiseuille
  `u(y)=G/(2 mu)(H^2/4-y^2)`。
- 期待/参照: 非圧縮極限。compressible 補正は `O(Ma^2, Br)`。
- 測定/norm: 中心線速度、プロファイル形状、`max|u-u_exact|/u_max`。
- 提案: **gate にしない**。record only。条件（`Ma`, `Br`, 駆動方法）が承認された場合のみ
  追加 gate を検討する。承認されなければ C-05 を gate から外す。
- 失敗の意味: 記録の異常。必要なら追加調査。S5 の PASS/FAIL に使わない。

### S5-C-06 Blasius / NASA TMR flat plate — record only / no local data

- ケース/入力: 平板境界層。Blasius 相似解または NASA GRC の laminar flat plate 参照。
  Mach、Re、`T_w`、`Pr`、wall thermal condition、格子、参照の補間方法は **TBD**。
- 期待/参照: 参照データ・相似解が人間に承認された場合のみ使用可能。**本コピーに層流参照データは無い**。
  TMR の flat plate は乱流であり、S5 の参照に使わない。
- 測定/norm: 速度/温度プロファイル、壁剪断、熱流束、観測次数（参照が十分細かい場合）。
- 提案: **gate にしない**。参照・条件・不確かさ・補間が承認されるまで record only。
  default の verification は MMS（S5-A-01/A-02）。
- 失敗の意味: 適用不能（未承認）。S5 の PASS/FAIL に使わない。

### S5-C-07 Inadmissible state の abort / no-clipping

- ケース/入力: `T<=0` の壁/内部 state、`mu<0`, `kappa<0`, `Pr<=0`、非有限の粘性 flux を注入、
  または強い勾配で発生させる。
- 期待/参照: abort。clipping/floor/repair なし。参照は S3-I-06 / S4-C-04。
- 測定/norm: abort の有無、step/stage/cell、出力 state の非変更、clipping の有無。
- 提案: abort し、`StepReport.aborted=true`、step/cell を記録。clipping 0。PASS にしない。
- 理由: 非許容状態を黙って修正しない。robustness の測定を正直にする。
- 失敗の意味: no-clipping 契約の破れ。数値結果の信頼性喪失。

## 6. Tier 4 — Refinement/accuracy

### S5-A-01 周期 1D shear MMS（粘性応力・粘性仕事）

- ケース/入力: y 周期 `[0,L]`、x/z 周期。`u(y)=A sin(k y)`、`v=w=0`、`rho=rho0`、`T=T0`、`p=p0`、
  `k=2*pi/L`、`A=1 m/s`、`L=0.01 m`、`rho0=p0/(R T0)`、`mu` 一定。
  `N_y=32/64/128`（提案）。recon は `Upwind4` を明示（S4 limiter の次数低下と分離する）。
- 製造源項（解析。符号は `R = dq/dt + div F - S` の規約）:
  - mass: `S_rho = 0`
  - x-momentum: `S_u = mu A k^2 sin(k y)`
  - y-momentum: `S_v = 0`
  - energy: `S_E = -mu A^2 k^2 cos(2 k y)`
  - `q=0`、`p` 一定、`v=w=0`。
- 期待/参照: 粘性項が 2 次なら `u` の `p_obs = 2.0`。energy は record only。
- 測定/norm: `u` の `e_L2`、`p_obs`（2 pair の最小）。energy の `e_L2` は記録。
- 提案: `p_obs >= 1.9`（提案、未測定）。誤差は N とともに単調減少。energy は gate にしない。
- 理由: 1D shear は移流項が消え、粘性応力と粘性仕事だけを分離できる。源項が単純で、
  離散ソルバーと独立に生成できる。`Upwind4` で limiter の次数低下を避ける。
- 失敗の意味: 粘性流束・勾配・源項・energy 粘性仕事の次数または符号の誤り。

### S5-A-02 2D 周期熱伝導 MMS（Fourier law）

- ケース/入力: 2D 周期 `[0,L]^2`、`u=0`、`p=p0`、`T=T0 + dT sin(k x) sin(k y)`、
  `rho=p0/(R T)`、`k=2*pi/L`、`dT=10 K`、`L=0.01 m`、`kappa` 一定。
  `N=32/64/128`（提案）。recon は `Upwind4` を明示（移流は zero）。
- 製造源項: `S_E = 2 kappa dT k^2 sin(k x) sin(k y)`、mass/momentum source は 0。
- 期待/参照: 熱伝導項が 2 次なら `T` の `p_obs = 2.0`。密度は EOS から定まり、momentum は exact。
- 測定/norm: `T` の `e_L2`、`p_obs`（2 pair の最小）。`u` の最大値は記録。
- 提案: `p_obs >= 1.9`（提案、未測定）。誤差は N とともに単調減少。
- 理由: no-flow の熱伝導 MMS は momentum/energy の結合を避け、Fourier law と EOS を分離できる。
- 失敗の意味: 熱伝導項・温度勾配・源項・EOS の誤り。

### S5-A-03 単調収束

- ケース/入力: S5-A-01/A-02 の 3 格子。
- 期待/参照: 誤差が細分化で単調減少。
- 測定/norm: `e_N/e_2N`, `e_2N/e_4N`。
- 提案: 各段 `>= 1.05`（提案、未測定）。
- 理由: 収束の単調性。order の偶然を減らす。
- 失敗の意味: 非収束・BC 反射・源項の不整合。

### S5-A-04 壁熱流束の次数 — record only

- ケース/入力: S5-C-01/C-02/C-04 の壁熱流束。必要なら壁面 MMS を追加する。
- 期待/参照: 壁面勾配の離散次数。実装が 1 次なら 1.0、2 次なら 2.0。
- 測定/norm: `Q_w` の `e_L2`、`p_obs`。
- 提案: **gate にしない**。record only。Couette/熱伝導の値 gate（C-01c/C-02）で
  finest grid の定性精度を確認し、次数は初測後に人間が gate 化を判断する。
- 理由: ghost / one-sided の壁面勾配は 1 次に落ち得る。次数を測定前に 1.5/1.9 で固定すると
  S4-A-02 と同じ到達不能リスクがある。実装次数を見てから criteria を改訂する。
- 失敗の意味: 記録の異常。必要なら追加調査。S5 の PASS/FAIL に使わない。

### S5-A-05 Poiseuille / Blasius の次数 — record only

- ケース/入力: C-05/C-06 が承認された場合のみ。
- 提案: **gate にしない**。record only。参照・条件・補間が未確認。
- 失敗の意味: 適用不能（未承認）。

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

## 9. 満たすべき条件（まとめ）

S5 が pass する前に、次を満たす。

1. **整合性**: S5-I-01（一様静止場で exact zero）、S5-I-02/03（線形場の粘性応力・熱流束）。
2. **応力の代数**: S5-I-04（対称性・deviatoric）。
3. **壁面条件**: S5-I-05（no-slip/no-penetration）、S5-I-06（adiabatic/isothermal）。
4. **additive 契約**: S5-I-08（`mu=kappa=0` で S3 Euler residual bitwise）、S5-P-02/P-05。
5. **非許容状態**: S5-I-07、S5-C-07。abort・no-clipping。
6. **保存会計**: S5-I-09、S5-R-01..R-06。粘性仕事・壁熱流束・移動壁仕事を含む。
7. **ケース受理**: S5-C-01（Couette）、C-02（熱伝導）、C-03（quiescent no-slip box）、
   C-04（壁条件切替）。C-05/C-06 は record only。
8. **精度**: S5-A-01（shear MMS）、S5-A-02（熱伝導 MMS）、S5-A-03（単調収束）。
   A-04/A-05 は record only。
9. **entropy**: S5-E-01/E-02 は record only。S5 は entropy 安定性・非負性を主張しない。
10. **comparison**: S5-K-01..K-03 は record only。gate にしない。
11. **production default**: S5-P-04。`pending_human_decision` のまま。S5 が default を選ばない。
12. **ゲートの読み**: JSON の `pass` field を信用せず再計算する。skip/pending/欠落/非有限は fail。
13. **S4 依存**: S4 acceptance は BLOCKED のまま。S4 close を S5 の pass と読まない。
    S5 実装開始の可否は §12 の人間判断を要する。

## 10. 失敗した場合・tradeoff の扱い

- **Couette が fail**: 符号・ghost・物性・移動壁仕事・EOS の切り分けを行う。閾値を緩めない。S5 は pass しない。
- **熱伝導ケースが fail**: Fourier law・isothermal Dirichlet・面積/体積・密度の EOS 整合を調べる。
  no-flow を保てないなら abort 契約も確認する。
- **保存会計が fail**: 壁 flux の leak・二重計上・移動壁仕事の符号を調べる。`1e-12` を測定値に合わせて緩めない。
- **MMS の次数が 1.9 未満**: 源項・時間誤差・BC・初期投影を切り分ける。粘性 flux が 1 次なら fail とし、
  自動で criteria を緩和しない。人間が criteria を改訂するまで fail。
- **壁熱流束の次数が低い**: record only の A-04 で報告し、人間が gate 化を判断する。
  測定値に合わせた threshold の再設定をしない。
- **Blasius / NASA TMR の参照が無い**: MMS を default の verification とし、Blasius は record only のまま。
  参照値を推測で作らない。外部データを gate の前提にしない。
- **Poiseuille の compressibility 誤差**: record only。条件を勝手に緩めない。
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
| `1e-4`（Couette 速度・剪断） | 保存量投影と離散勾配のずれ。O(h²) の定性 bound | 提案、未測定 |
| `1e-2`（Couette 温度・密度・熱流束） | 壁面勾配の離散次数が未固定。定性 acceptance | 提案、未測定 |
| `1e-6`（熱伝導の温度・熱流束） | 線形温度・no-flow は離散微分で厳密。roundoff のみ | 提案、未測定 |
| `1.9`（MMS order） | 2 次設計に 5% margin。Upwind4 で limiter 低下を分離 | 提案、未測定 |
| `1.05`（単調収束） | 収束の単調性。order の偶然を減らす | 提案、未測定 |
| 壁熱流束 order | record only。gate にせず閾値を置かない | record only、未測定 |
| Poiseuille / Blasius | record only。gate にせず閾値を置かない | record only、未測定 |
| entropy | 定性記録のみ。gate にせず閾値を置かない | record only、未測定 |

これらは prospective solver output に合わせて調整しない。測定後に、物理・数値の妥当性を人間が確認して
承認または改訂する。`numerical_verification.toml` の既存 S2–S4 値も、S5 の都合で変更しない。
S4-A-02 の 1.9 が到達不能だった前例があるため、S5 でも測定前の 1.9 は「viscous flux が 2 次である」
という設計主張に対する gate であり、測定後に緩めない。

## 12. 未解決・人間の承認が必要な項目

1. **S4→S5 依存の扱い**: S4 は BLOCKED のまま close された。S5 実装を開始してよいか、
   S5 の PASS を S4 の pass なしで定義してよいか。本書は criteria の提案のみで、実装を許可しない。
2. 気体・物性の固定値（`gamma`, `R`, `cp`, `Pr`, `mu`, `kappa`, Stokes hypothesis）の承認。
3. Couette の移動壁・片面 adiabatic/片面 isothermal の採否と、`H`, `U`, `p0`, `T_w`, 格子, `T_final` の承認。
4. no-slip 壁の実装（ghost / Dirichlet / one-sided）と、壁熱流束の離散次数。A-04 を record only とすることの承認。
5. MMS の製造解・源項・格子・ノルム・`T_final`・recon（`Upwind4`）の測定前固定と承認。
6. Poiseuille / Blasius を record only とし、外部データを gate の前提にしないことの承認。
7. Sutherland を record only とし、一定 `mu` を gate の主対象にすることの承認。
8. S5 の test 配置・CLI 名・共有 harness 変更の裁定。S4-P-02 と同様の literal 衝突の扱い。
9. S1–S4 回帰 guard の対象 path と、S4 BLOCKED 状態をどう記録するか。
10. `production_default = pending_human_decision` の維持。S5 が default を選ばないことの確認。
11. 粘性項の時間積分（explicit SSP-RK2、拡散限界つき `dt`）と implicit 化を S5 の範囲外とすることの確認。
12. TOML の扱い（draft のまま文書ハッシュ承認を踏襲するか、S5 用に approved 化するか）。

## 13. 提案する `numerical_verification.toml` の S5 key（編集しない）

既存 schema に合わせて実装時に追加する提案。ここでは file を編集しない。値は人間の承認後に設定する。

```text
S5.status = "draft"
S5.criteria_status = "pending_human_approval"
S5.gas = "calorically perfect ideal gas; gamma/R/cp fixed by caller (proposal)"
S5.viscosity_model = "constant mu (proposal); Sutherland record only"
S5.thermal_conductivity = "kappa = mu cp / Pr; Pr fixed by caller (proposal)"
S5.stokes_hypothesis = "lambda = -2/3 mu (proposal)"
S5.wall_bc = ["adiabatic_no_slip", "isothermal_no_slip", "moving_isothermal_no_slip"]
S5.strict_identities = ["S5-I-01", ..., "S5-I-10"]
S5.roundoff = ["S5-R-01", ..., "S5-R-06"]
S5.case_acceptance = ["S5-C-01", ..., "S5-C-07"]
S5.accuracy = ["S5-A-01", ..., "S5-A-05"]
S5.entropy = ["S5-E-01", "S5-E-02"]
S5.comparison = ["S5-K-01", ..., "S5-K-03"]
S5.mms = "shear_1d + heat_conduction_2d; frozen before measurement"
S5.blasius = "record_only_no_gate_until_reference_approved"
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
- 外部ベンチマーク（Blasius / NASA TMR）の PASS/FAIL。参照承認まで record only。
- implicit 化・大規模並列・性能最適化。
- S1–S4 の criteria・閾値・ケース・acceptance 状態の変更。
- production default の選択。`pending_human_decision` を維持する。
- S5 実装の開始許可。§12 の人間判断まで implementation_authorized=false。
- 測定値を装った threshold、承認を装った status。

## 15. 実現可能性メモ（率直な未確認事項）

### 15.1 現状との差分

- `programs/src/` は `s1_mesh`, `s2_flux`, `s3_euler`（MUSCL2/limiter 含む）と空の `rans/` のみ。
  粘性 flux・熱伝導・no-slip/isothermal 壁・`mu`/`kappa`/`Pr` モデル・壁熱流束診断は未実装。
  `BcKind` は `SlipWall`, `Periodic` のみ。`s3_reconstruct.hpp` の least-squares 勾配は
  速度・温度勾配に再利用できるが、T 勾配の追加が必要。
- 必要な追加:
  - 物性モデル（`mu`, `kappa`, `Pr`）と `mu=kappa=0` の additive 経路。
  - 粘性応力・熱流束 kernel、viscous residual assembly、energy flux の粘性仕事。
  - no-slip / moving wall / adiabatic / isothermal の壁 BC と wall flux 会計。
  - MMS source、Poiseuille 用 body force（record only）。
  - 拡散限界を含む `stable_dt`、壁熱流束・壁力の JSON 出力。
  - `s5_navier` CLI、S5 unit/identity/laminar/MMS tests、CMake `s5` label、`results/S5`。
- test harness: S3/S4 の JSON 出力と acceptance.py の再計算方式を踏襲する。
  `programs/tests/s5/acceptance.py` は norm・会計・order を JSON から再計算し、`pass` field を信用しない。
  skip/pending/欠落は fail。

### 15.2 コスト・リスク

- **低リスク**: S5-I（代数）、S5-C-02（熱伝導）、S5-C-03（quiescent box）、S5-A-01/A-02（MMS）。
  すべて解析自己生成で、外部データ不要。Couette も解析解を持つ。
- **中リスク**: S5-C-01/C-04（移動壁・可変密度・壁熱流束・初期投影）、S5-R-03（wall work 会計）。
- **高リスク / gate にしない**: Blasius / NASA TMR（ローカルに層流参照が無い、TMR は乱流のみ）、
  Poiseuille（圧縮性補正）、壁熱流束の次数（A-04 record only）、Sutherland（record only）。
- **実装難所**:
  - 粘性 flux の符号（momentum は `-tau·n`、energy は `-(tau·u)·n + q·n`）と wall work の符号。
  - no-slip ghost の重複適用・face の二重計上・壁分類。
  - 圧縮性 Couette の `rho(y)=p0/(R T(y))` と EOS の整合、初期投影と壁 BC の不整合。
  - 壁面熱流束の離散次数（ghost/one-sided 1 次）と A-04 の record only。
  - 粘性項の explicit SSP-RK2 安定性（`dt ∝ h^2`）と MMS の時間誤差分離。
  - 非 Cartesian 面勾配・S1 `unit_cube` の closure。
  - S5 追加が S4 共有 harness に触れる場合の P-02 裁定。
- **コスト見積り**: 実装は S4 より大きい（新物理・新 BC・新会計）。ただし検証ケースは
  1D/2D の小格子で、外部データ取得・大規模格子は不要。Couette/熱伝導/MMS は数秒〜数分の
  オーダーで、S3/S4 の ctest 全体（数百秒）を大きく超えない見込み。Blasius を gate にすると
  流入/流出/遠方 BC・定常収束・外部参照が必要になり、コストとリスクが跳ね上がるため gate にしない。
- **正直な結論**: 本 proposal は実装前の prospective criteria であり、S5 の実装可能性・次数・閾値は
  未確認である。Couette と熱伝導は厳密解を持ち低コストだが、移動壁・壁熱流束・MMS 源項・
  S4 依存の裁定が必要である。S4 が BLOCKED の間、S5 は実装も PASS もしない。

## 16. 承認手順（Phase A はここで停止）

1. 本 proposal の SHA-256 を計算し、報告する。
2. 人間が §12 の判断事項（特に S4 依存、物性、壁 BC、Couette 条件、MMS 固定、record only の範囲）を
   承認または改訂する。
3. 承認メッセージが本 proposal の SHA-256 を引用したら、`STATUS.md` と
   `results/S5/criteria_hashes.json` に承認日・hash・承認メッセージを記録する。
4. **承認済み文書のバイトは変更しない**（hash を保つ）。`numerical_verification.toml` は編集しない。
5. 実装開始は §12.1 の人間判断後の別指示による。本 proposal は S5 実装を許可しない。
