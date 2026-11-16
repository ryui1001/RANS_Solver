# S4 criteria proposal — DRAFT, PENDING HUMAN APPROVAL

Status: `draft`, `criteria_status = pending_human_approval`, `toml_edited = false`, `s3_status = approved (2026-11-11, c20759f)`, `s4_status = not_started`. 本書は実装者が書いた**提案**であり、S4 を承認しない。`programs/tests/criteria/numerical_verification.toml` を編集しない。S3 の PASS は Roe + Upwind4 再構築に対するものであり、本 proposal はそれを壊さない。すべての閾値は測定前の提案であり、測定値・承認値ではない。

> **Revision 2 (2026-11-12, draft):** §15 で S4-C-01 を厳密解の O(h²)
> 打ち切り・細分化減衰による判定（C-01a/C-01b）へ改訂し、S4-I-05 に
> 精度保持 VK-ε の性質を追加する。§1–§14 の原記述は監査用に削除せず残す。
> 文書 status は `draft / pending_human_approval` のまま。人間が §15 の
> SHA-256 を引用して承認するまで Phase B（実装）へ進まない。

## 0. 適用範囲と読み方

- 対象: S4 の least-squares gradient、MUSCL 2 次再構成（`MUSCL2`）、Venkatakrishnan limiter（face normal 成分のみ）。Upwind4（S3）は比較・高次 path として残す。
- flux は S3 で選定済みの Roe を使う。S4 は flux selection を再評価しない。
- 対象ケース: S3 の V1（uniform）、V4（smooth density pulse）、V5（linearized acoustic）、V6（isentropic vortex）を MMS/accuracy 用に流用。加えて S4-L-01（scalar advection の limiter 有界性）を新規に定義する。
- Tier:
  - Tier 0: process/structural（実行・build・criteria status・recon dispatch）。
  - Tier 1: strict identities（再構成・勾配・limiter の代数的性質）。
  - Tier 2: roundoff/truncation（保存会計・幾何 closure）。
  - Tier 3: case-specific acceptance（limiter 有界性・接触・vortex の bounds）。
  - Tier 4: refinement/accuracy（MMS の観測次数）。
  - Tier 5: entropy（smooth のみ、record）。
  - Tier 6: reconstruction comparison（Upwind4 vs MUSCL2 の記録）。
- 用語:
  - 「厳密」は IEEE-754 の同一演算・同一順序で bitwise に一致すること。`-0.0` と `+0.0` は数値比較で等しい。
  - 「提案」は測定前の engineering value。測定後に人間が承認または改訂する。solver 出力に合わせて閾値を fit しない。

## 1. 共通定義

S3 §1 の定義（norms・conservation・entropy・fixed parameters）を継承する。追加定義:

```text
recon: FluxParams::recon ∈ {Upwind4 (S3), MUSCL2 (S4)}
grad(q)_i: least-squares gradient of q in cell i
q_L, q_R: reconstructed left/right states at a face
limiter(φ): Venkatakrishnan limiter applied to the face-normal component
             of the reconstructed gradient. Full-vector limiting is out of scope.
```

- least-squares gradient は cell-average 値から最小二乗で求める（030）。Green-Gauss は S4 では使わない。
- Venkatakrishnan limiter は smooth で hard clamp をしない（027）。face normal 成分のみに適用する（030）。
- MUSCL2 は 2 次精度を目標とする。Upwind4 は S3 の 4 次 path として残す。

## 2. Tier 0 — Process/structural

| ID | ケース/入力 | 期待/参照（provenance） | 測定/norm | 提案する閾値・規則 | 理由 | 失敗の意味 |
|---|---|---|---|---|---|---|
| S4-P-01 | S4 build と CTest | S4 の unit/verification test が登録され、skip なしで実行される。参照は CMake/CTest の登録 | 実行数、skip 数、build log | `ctest -L s4` が全 test を実行し、skip 0。欠落 test は fail | skip を pass にしない | test 登録・build の欠落。S4 を評価できない |
| S4-P-02 | S1/S2/S3 source との差分 | S4 は additive。S1/S2/S3 の source・公開 API・test を変更しない。参照は git diff | `git diff --stat`、build dependency | S1/S2/S3 の tracked source に変更 0。CMake は `s4` を追加するだけ | S3 契約を保ち、S4 の変更範囲を分離する | S3 の回帰リスク。S4 の結果が S3 契約と混ざる |
| S4-P-03 | criteria/toml の状態 | `numerical_verification.toml` は draft・空 thresholds のまま。S4 proposal は `pending_human_approval` | file hash、status field | TOML を編集しない。test 出力に `provisional` を明示 | 提案と承認を混同しない | 未承認 criteria を PASS と表示する。監査不能 |
| S4-P-04 | recon dispatch | 呼び出し側が常に `recon` を明示する。暗黙の default なし。`MUSCL2` を eligibility に使う | API test、grep、runtime log | default recon なし。`MUSCL2` の eligibility を `Upwind4` と分離して記録 | S3 の recon 選択を暗黙に継承しない | S3 の default が S4 に混入する。選択の証拠が崩れる |

## 3. Tier 1 — Strict identities

これらは `MUSCL2` に必須。`Upwind4`（S3）は S3-I の対象。

| ID | ケース/入力 | 期待/参照（provenance） | 測定/norm | 提案する閾値・規則 | 理由 | 失敗の意味 |
|---|---|---|---|---|---|---|
| S4-I-01 | 一様場 `U_i = U0`、任意格子 | 再構成した面値は `U0` と bitwise 一致。参照は MUSCL の cell-average 保存性（van Leer 017） | componentwise exact、bitwise | 5 component すべて exact（`±0` 同一視） | 再構成は cell average を保存する。一様場で差が出ない | gradient/limiter/recon の一様流 inconsistency |
| S4-I-02 | 線形場 `q(x)=a x + b`、least squares gradient | gradient は `a` と bitwise 一致、再構成面値は exact。参照は least squares の線形再現性（030） | gradient の componentwise exact、face value の exact | すべて exact | least squares は線形場を厳密に再現する | gradient の計算・重み・stencil の誤り |
| S4-I-03 | 任意の valid cell state、recon `MUSCL2` | 再構成した面値が finite。mass/pressure/density が正。参照は §7.4 の no-clipping 契約 | `isfinite`、positivity | すべて finite かつ `rho>0, p>0`。clipping/floor なし | 正値性は limiter と EOS に委ねる。暗黙の floor をしない | 非有限・負値の黙った修正。数値結果の信頼性喪失 |
| S4-I-04 | invalid state/geometry、非有限 volume | located `S3Error`/`S4Error`。clipping/floor/repair なし。参照は S3-I-06 | error code、context、state の非変更 | 例外または abort。出力 state を substitute しない | no silent repair を保証する | invalid state を黙って修正する |
| S4-I-05 | face normal 成分の limiter | Venkatakrishnan limiter は `[0, ∞)` に bounded。negative input で 0 を返す。参照は 027 | 値域 test、unit test | `0 <= limiter(φ) < ∞`、φ<0 で 0 | limiter の有界性の最小単位 | limiter の符号・値域の誤り |

## 4. Tier 2 — Roundoff/truncation

| ID | ケース/入力 | 期待/参照（provenance） | 測定/norm | 提案する閾値・規則 | 理由 | 失敗の意味 |
|---|---|---|---|---|---|---|
| S4-R-01 | V1 periodic Cartesian、`MUSCL2`、N=32/64 | 各 cell の residual は 0（Cartesian の face vector が exact に cancel）。参照は定数解 | `max_i \|R_i\|`、componentwise | Cartesian periodic は exact 0 | 一様流の residual は代数 0 | flux/recon の一様流 consistency の誤り |
| S4-R-02 | V1–V6、閉領域、T まで、`MUSCL2` | total mass/energy は保存。参照は §8.3 の会計 | `D_m`, `D_E`（S3 §1.3） | `<= 1e-12`（提案、未測定） | 再構成は cell average を保存する。interior/periodic の exact cancellation から roundoff のみが残る | 保存則の破れ。recon/BC の leak、periodic の二重計上 |
| S4-R-03 | V7 wall quiescent box、`MUSCL2` | global momentum の residual は `p Σ s`。参照は定数解＋slip wall | `\|Σ_i R_mom,i\| / (p0 Σ_f A_f)` | `<= 1e-12`（提案、未測定） | 幾何 closure の roundoff のみ | wall の運動量会計・体積/face の誤り |
| S4-R-04 | scalar linear ODE、SSP-RK2 | 解析解 `exp(λt)`。参照は Gottlieb & Shu 1998 | `p_obs`（dt を 2 倍/半分） | `1.8 <= p_obs <= 2.2`（提案） | SSP-RK2 は 2 次 | 時間積分の次数・stage 係数の誤り |

## 5. Tier 3 — Case-specific acceptance

### S4-C-01 L1 scalar advection — limiter 有界性（新規）

- ケース/入力: 1D periodic、smooth な bump 初期条件、`MUSCL2` + Venkatakrishnan limiter、N=64/128、T=1 period。
- 期待/参照: limiter が新極値を作らない（scalar max principle）。provenance は 027 §2.3、028。
- 測定/norm: `min q / min(q0)`、`max q / max(q0)`、新 extremum の有無。
- 提案: `min q / min(q0) >= 1 - 1e-12`、`max q / max(q0) <= 1 + 1e-12`、新 extremum なし。
- 理由: limiter の有界性の定性 bound。hard clamp なしで有界性を確認する。
- 失敗の意味: limiter が overshoot/undershoot を許す。Venkatakrishnan limiter の実装誤り、または face normal 適用の誤り。

### S4-C-02 V2/V3 stationary/moving contact（limiter あり）

- ケース/入力: S3-C-02/C-03 と同じ、`recon=MUSCL2`。
- 期待/参照: S3-C-02/C-03 と同じ bounds（`max|u|/a0 <= 1e-12`、`max|p-p0|/p0 <= 1e-2`、density 片側 bounds、新 extremum なし、center drift `<= 1 cell`）。
- 提案: S3-C-02/C-03 と同じ。
- 理由: MUSCL2 + limiter でも接触波の bounds を維持する。limiter が接触を過度に拡散しないことを確認。
- 失敗の意味: limiter が接触波を非物理的に拡散・振動させる。

### S4-C-03 V6 isentropic vortex（limiter あり）

- ケース/入力: S3-C-06 と同じ、`recon=MUSCL2`。
- 期待/参照: density/pressure の片側 bounds（`1 ± 1e-2`）、center drift `<= 1 cell`、新 extremum なし。
- 提案: S3-C-06 と同じ。
- 理由: smooth isentropic vortex で limiter が bounds を維持する。
- 失敗の意味: limiter が vortex を非物理的に変形・拡散する。

### S4-C-04 Inadmissible state の abort/no-clipping

- ケース/入力: S3-C-08 と同じ。
- 期待/参照: abort、clipping 0。
- 提案: S3-C-08 と同じ。
- 理由: S4 でも no-clipping 契約を維持する。
- 失敗の意味: no-clipping 契約の破れ。

## 6. Tier 4 — Refinement/accuracy

| ID | ケース/入力 | 期待/参照（provenance） | 測定/norm | 提案する閾値・規則 | 理由 | 失敗の意味 |
|---|---|---|---|---|---|---|
| S4-A-01 | V4、`recon=MUSCL2`、N=32/64/128、共通 dt | 平滑な density pulse の 2 次空間収束。参照は接触波の厳密解 | density の `e_L1`、`p_obs`（2 pair の最小） | `p_obs >= 1.9`（提案）。誤差は N とともに単調減少 | MUSCL2 は 2 次精度を目標。1.9 は 5% margin | 空間精度・periodic BC・初期値 projection の bug、過大散逸、limiter による次数低下 |
| S4-A-02 | V5、`recon=MUSCL2`、N=64/128/256、共通 dt | 線形音波の 2 次空間収束。参照は線形化 Euler の厳密解 | pressure/density の `e_L2`、`p_obs`（2 pair の最小） | `p_obs >= 1.9`（提案）。誤差は単調減少 | 2 次精度の期待値 2.0 に 5% margin | 音波の位相・振幅・BC の bug、過大散逸 |
| S4-A-03 | V6、`recon=MUSCL2`、N=32/64/128、共通 dt | smooth vortex の 2 次空間収束。参照は Shu/HyPar の vortex | density/pressure の `e_L2`、`p_obs`（2 pair の最小） | `p_obs >= 1.8`（提案）。誤差は単調減少 | 2D smooth だが 2 次精度・periodic・projection の影響が大きい。1.8 は最低限 | 2D 空間精度・BC・vortex 初期値の bug、過大散逸、limiter による次数低下 |
| S4-A-04 | V4/V5/V6 の 3 格子、`recon=MUSCL2` | 誤差が格子細分化で単調減少。参照は各厳密解 | `e_N > e_2N > e_4N`、比 | 各段で `e_N/e_2N >= 1.05`、`e_2N/e_4N >= 1.05`（提案） | 収束の単調性を確認。order の偶然を減らす | 非収束・BC 反射・projection の不整合 |
| S4-A-05 | V5、`ε=1e-4` と `1e-5`、同じ N/T、`recon=MUSCL2` | 線形領域では誤差が ε に比例。非線形誤差 `O(ε^2)`。参照は線形化 Euler | `e(ε=1e-4)/e(ε=1e-5)` | `9.5 <= ratio <= 10.5`（提案、5% margin） | ε 比例は線形化の自己整合性。S3-A-04 との比較可能性を維持 | 非線形誤差が支配的、または実装 bug |

時間次数は S4-R-04 で扱う。Euler の accuracy と混同しない。

## 7. Tier 5 — Entropy（smooth only）

### S4-E-01 V6 isentropic vortex の entropy drift（`MUSCL2`）

- ケース/入力: V6、N=32/64/128、T=0.1 s、`β=5`、`recon=MUSCL2`。
- 期待/参照: `s=p/rho^gamma` は初期に定数（cell-average projection により微小偏差）。厳密解は isentropic。
- 測定/norm: `D_s = max_i |s_i(t)-s_i(0)|/s_ref`（S3 §1.4）。
- 提案: `D_s <= 5e-2`（5%）at finest grid。drift が格子細分化で増加しないこと。
- 理由: smooth isentropic vortex は entropy を保存する。5% は一次精度の qualitative bound。MUSCL2 では S3 より低くなることを期待するが、閾値は S3 と同じに置く（測定後に人間が確認）。
- 失敗の意味: smooth isentropic case で entropy error が過大。limiter/entropy flux の bug、または過大散逸。

### S4-E-02 V5 acoustic の entropy drift（record only）

- ケース/入力: V5、`ε=1e-4`/`1e-5`、`recon=MUSCL2`。
- 提案: **gate にしない**。記録のみ。ε scaling が S4-A-05 と整合するかを報告する。

## 8. Tier 6 — Reconstruction comparison（record only）

S4 は flux selection を再評価しないが、Upwind4（S3）と MUSCL2（S4）の再構成差を記録する。

### S4-K-01 Upwind4 vs MUSCL2 on smooth flow

- ケース/入力: V4 または V6、同じ N/T/BC/dt、`recon=Upwind4` と `recon=MUSCL2` の両方。
- 測定/norm: density/pressure の `e_L2`、`p_obs`、wall time。
- 提案: **gate にしない**。記録のみ。Upwind4 が MUSCL2 より精度が高い（4 次 vs 2 次）ことを確認し、MUSCL2 が 2 次を達成していることを分離して報告する。
- 理由: 2 次 limiter の検証と 4 次 path の比較を混同しない。
- 失敗の意味: 記録の異常。必要なら追加調査。

## 9. 両 recon が満たすべき条件（まとめ）

`MUSCL2` が S4 の main reconstruction candidate になる前に、次を満たす。

1. **整合性**: S4-I-01（一様場で exact）。
2. **線形再現性**: S4-I-02（least squares gradient が線形場を厳密再現）。
3. **保存会計**: S4-I-03、S4-R-01/02/03。interior/periodic の厳密 cancellation、wall の mass/energy zero。
4. **非許容状態**: S4-I-04、S4-C-04。abort・no-clipping。
5. **有界性**: S4-I-05、S4-C-01。limiter の値域と scalar max principle。
6. **ケース受理**: S4-C-01..04。bounds・不変量。
7. **精度**: S4-A-01..05。V4/V5/V6 の 2 次次数、ε scaling、単調収束。
8. **entropy**: S4-E-01。V6 の smooth isentropic drift。
9. **主張制限**: S3-E-04 を継承。少数の test から大域安定性・無条件正値性を主張しない。

## 10. 片方が失敗した場合・tradeoff の扱い

- **MUSCL2 が mandatory fail**: MUSCL2 を ineligible とする。Upwind4（S3）が残る唯一候補。失敗理由・制限・再現条件を selection record に書く。唯一候補でも人間の承認を要する。Upwind4 も fail するなら S4 は pass しない。
- **accuracy と robustness が tradeoff**: MUSCL2 が 2 次を達成しない場合、limiter が次数を落としている可能性がある。自動で緩和せず、人間へ escalation する。Venkatakrishnan limiter は smooth で hard clamp をしないが、MMS の極値付近で 1 次に落ちうる。
- **Upwind4 との比較**: Upwind4 が MUSCL2 より精度が高い（4 次 vs 2 次）ことは期待される。これを S4 の fail としない（S4-K-01 は record only）。
- **parameter 変更後の再選択**: 全 comparison を再実行し、selection record を更新する。case ごとの recon 切り替えをしない。

## 11. Threshold の設定根拠（測定前）

| 閾値 | 根拠 | 状態 |
|---|---|---|
| exact identities | 代数・IEEE-754・同一演算順序 | 提案（exact は測定性質ではない） |
| `1e-12`（保存・幾何 closure） | S3 の closure が `1e-12` を使用。double の roundoff と長い和 | 提案、未測定 |
| `1 cell`（contact/vortex center drift） | 一次/二次精度の輸送誤差の qualitative bound | 提案、未測定 |
| `1e-2`（接触波の p/u） | 接触波の定性 acceptance。1% は spurious oscillation の実務 bound | 提案、未測定 |
| `1.9` / `1.8`（observed order） | 期待 2 次に 5%/10% margin。BC/projection/RK2 の影響 | 提案、未測定 |
| `9.5–10.5`（ε scaling） | 線形領域で誤差 ∝ ε。5% margin（S3-A-04 と同じ） | 提案、未測定 |
| `5e-2`（vortex entropy drift） | smooth isentropic の qualitative bound（5%） | 提案、未測定 |
| `1.05`（単調収束） | 収束の単調性を確認。order の偶然を減らす | 提案、未測定 |

これらは prospective solver output に合わせて調整しない。測定後に、物理・数値の妥当性を人間が確認して承認または改訂する。

## 12. 未解決・人間の承認が必要な項目

1. S4 criteria の thresholds（本 proposal）の承認。特に `1.9`/`1.8`、`5e-2`、`1e-2`、`1e-12`、`1.05`。
2. least-squares gradient の stencil 範囲（全 cell vs near-boundary で different stencil）。
3. Venkatakrishnan limiter のパラメータ（smoothness parameter `K` 等）。
4. MUSCL2 の slope limiter と S3 の 4 次 path の共存方針（`FluxParams::recon` への追加）。
5. V6 の `β=5`、`L0=1 m`、`u0=30 m/s` などの固定 parameter（S3 と同じ）。
6. V5 の線形化 acoustic の式・`ε`・final time（S3 と同じ）。
7. limiter が 2 次を達成しない場合の扱い（fail vs 記録）の最終確認。
8. Main recon selection record と production default の承認。S5 以降への引き継ぎ。
9. `docs/roadmap.md` / OpenSpec / S3 doc の編集提案の承認。本 proposal では適用しない。

## 13. 提案する `numerical_verification.toml` の S4 key（編集しない）

既存 schema に合わせて実装時に追加する提案。ここでは file を編集しない。値は人間の承認後に設定する。

```text
S4.status = "draft"
S4.criteria_status = "pending_human_approval"
S4.recon = "MUSCL2 (least-squares gradient + Venkatakrishnan limiter, face-normal only)"
S4.strict_identities = ["S4-I-01", ..., "S4-I-05"]
S4.roundoff = ["S4-R-01", ..., "S4-R-04"]
S4.case_acceptance = ["S4-C-01", ..., "S4-C-04"]
S4.accuracy = ["S4-A-01", ..., "S4-A-05"]
S4.entropy = ["S4-E-01", "S4-E-02"]
S4.reconstruction_comparison = ["S4-K-01"]
S4.shock = "diagnostic_only_pending_human_approval"
S4.main_recon = "TBD_after_comparison_and_human_approval"
```

## 14. Non-goals（本 proposal が提案しないもの）

- Central flux の stability/positivity/entropy/shock criterion。Central は diagnostic only。
- Shock の entropy inequality の PASS/FAIL。承認まで diagnostic only。
- Roe の無条件 positivity-preserving の主張。
- Rusanov の Euler 大域安定性の証明。
- 外部 benchmark・実験比較・GPPS。
- 粘性、乱流、回転、多領域（S5 以降）。
- S3 の PASS 判定・S3 criteria の変更。
- Upwind4 の 4 次精度の再検証（S3 で完了）。
- 測定値を装った threshold、承認を装った status。

## 15. Revision 2（2026-11-12, draft / pending_human_approval）— 精度保持 VK-ε と S4-C-01 の再定義

> この節は §1–§14 を削除・置換せず、S4-C-01 と S4-I-05 の改訂だけを追加する。
> 改訂理由: commit `ac9ef24` の S4 実装（strict Venkatakrishnan, ε=0）は
> S4-A-02 / S4-A-03 に fail した。原因は滑らかな極値で `r <= 0` となり勾配が
> 0 になって 1 次精度に落ちること。旧 S4-C-01 は厳密解 extremum ではなく
> O(h²) 低い初期 cell-average extremum を参照していたため、精度を回復する
> limiter を不当に排除していた。本改訂は閾値・ケース・格子・norm の緩和ではなく、
> limiter の理論的性質に基づく判定への置き換えである。文書 status は
> `draft / pending_human_approval` のまま。人間が本節を含む文書の SHA-256 を
> 引用して承認するまで Phase B（実装）へ進まない。

### 15.1 S4-C-01 の改訂（C-01a / C-01b）

`S4-C-01` は required ID のまま残す。**C-01a と C-01b の両方が pass したときのみ**
`S4-C-01` を pass とする。片方でも fail なら `S4-C-01` は fail。skip / pending /
未実行 / JSON field 欠落は pass として扱わない。

共通定義:

- 1D periodic scalar advection、speed 1、CFL=0.4、SSP-RK2、T=1 period。
- 再構成は `MUSCL2` と limiter を明示指定する（暗黙 default を使わない）。
- `q_max`, `q_min` は**厳密解**の大域 max/min。`h = 1/N`。
- `ov(N) = max(0, max_i q_i(T) - q_max, q_min - min_i q_i(T))`。
- `C_obs(N) = ov(N) / (h² Q)`。`Q` は case ごとに定義する。
- 判定は cell average の max/min で行う（face 値ではない）。
- 判定側は保存された JSON のセル平均値から `ov` / `C_obs` を**再計算**する。
  JSON の `pass` field を信用しない。欠落・非有限値・run 数不足は fail。

**S4-C-01a: smooth bump（精度保持の有界性）**

- 初期条件: `q0(x) = 0.5 + 0.5 exp(-((x-0.5)/0.12)²)`（現行と同一）。
- 格子: N = 64, 128, 256（64/128 は現行を維持し、256 を追加）。
- 参照: `q(x,t) = q0(x-t)`、`q_max = 1`、`q_min = q0(0)`、
  `Q = M2 = max_x |q0''(x)|`。`M2` は初期条件の解析式を 1e6 点で評価し、
  測定前に JSON へ記録する（測定値への fit ではない事前定数）。
- gate:
  1. 各 N で `C_obs(N) <= 1.0`（`C_h2 = 1.0` を測定前に固定）。
  2. N=64→128 と 128→256 の各段で `ov(2N) <= 0.75 * ov(N) + 1e-14`。
- record only: 旧 `min_ratio` / `max_ratio`（初期 cell-average extremum との比）。

理由: VK-ε は滑らかな極値で `ε ≳ |Δ_-|` のとき limiter を実質的に切る。その
face 値は unlimited 2 次再構成であり、厳密解 extremum からの偏差は再構成の
O(h²) 打ち切りで抑えられる。初期 cell-average max は厳密解 max より O(h²) 低い
（例: N=64 で 0.997885、N=128 で 0.999470）ため、これを参照にすると
「limiter が厳密解を超えた」ことを意味しない。条件 2 は h に依存しない固定許容を
排除するための減衰条件であり、O(h) 以上で減る欠陥だけを許す。

**S4-C-01b: square wave（不連続での有界性）**

- 初期条件: `q0(x) = 1` for `0.25 < x < 0.75`、それ以外 0（jump は格子面に一致）。
- 格子: N = 64, 128、T=1 period。
- 参照: `q_max = 1`、`q_min = 0`。不連続には曲率スケールがないため `Q = 1/h`
  （最小スケールを格子とする）。
- gate:
  1. 各 N で `C_obs(N) <= 1.0`。
  2. N=64→128 で `ov(2N) <= 0.75 * ov(N) + 1e-14`。
- record: `TV0`、`TV1 = Σ|q_{i+1}-q_i|`、旧 `min_ratio` / `max_ratio`。

理由: 不連続では `Δ_- = O(1)`、`η² = (Kh)³/Δ_-² = O(h³)` であり、VK-ε は
strict VK に近づく。`φ_ε(0) = η²/(2+η²) = O(h³)` の漏れにより max principle の
破れは O(h²) 残る。これは limiter の設計上の限界であり、O(1) の振動や固定許容
ではないことを max/min と細分化減衰で確認する。

**失敗の意味（改訂後）**: limiter が厳密解 bounds を O(h²) 打ち切り以上に超える、
または overshoot が細分化で減らない。実装誤り、または `K` / `h` の定義誤り。

### 15.2 S4-I-05 の追加（VK-ε の代数的性質）

既存の `venkatakrishnan_limiter(r)` の性質（`φ(2)=1`、`r<=0 → 0`、`0<=φ<∞`）は
**変更しない**。以下を追加する。

定義:

```text
Δ_- = (g·n) d          // unlimited face increment (signed)
Δ_+ = q_n - q_c
r   = Δ_+ / Δ_-
η²  = ε² / Δ_-²
ε²  = (K h)³
φ_ε = (r² + 2r + η²) / (r² + r + 2 + η²)
```

- `K = 1.0` を測定前に固定する（Michalak & Ollivier-Gooch 2009, Eq. (6) の
  accuracy-preserving 設定）。測定後に K を変えない。
- `h` は cell の特性長。3D では `h_i = V_i^(1/3)`、1D テストでは `h = dx`。
  `Δ_-` の距離 `d` を `h` に流用しない。metadata に `"limiter_h": "V^(1/3)"` を記録する。
- `denom == 0.0` は `q_c` を bitwise 返す（一様場・線形ゼロの恒等性）。
- `r <= 0` でも式を評価する（現行の即 0 をやめる）。ただし `η² == 0` のときは
  既存 strict と同じく `r <= 0 → 0`。
- 結果を `[0, 1]` に clamp する。
- `eta2 = +inf` は 1.0。`r = +inf` は 1.0。`denom²` の underflow で
  `η² = inf` になっても 1.0 に落ちるようにする。
- `r` または `η²` が NaN の場合は
  `S3Error(S3ErrCode::InvalidParameter, "non-finite limiter ratio", "reconstruct")`
  を投げる（silent repair しない）。

`venkatakrishnan_limiter_eps(r, eta2)` の性質:

- 有限な `r`、`eta2 >= 0` に対し `0 <= φ <= 1`。
- `eta2 = 0` かつ `r <= 0` は 0。
- `φ(2, eta2) = 1`（bitwise）。
- `r > 0, eta2 = 0` で `φ_0(r)`。
- `eta2 → ∞` で 1。
- `r < 0, eta2 > 0` は式を評価して `[0,1]` に clamp。

### 15.3 変更しない criteria

A-01, A-02, A-03, A-04, A-05, C-02, C-03, C-04, E-01, E-02, I-01〜I-04,
R-01〜R-04, K-01, P-01〜P-04 は変更しない。S3 の criteria も変更しない。
特に **S4-A-02 の閾値 1.9、S4-A-03 の閾値 1.8、およびそのケース・格子・norm は
不変**である。

### 15.4 承認手順（Phase A はここで停止）

1. 改訂後の `docs/s4_criteria_proposal.md` の SHA-256 を計算し、報告する。
2. `docs/s4_implementation.md` に「attempt 2 の criteria 改訂案」と hash を記録する。
3. 文書 status は `draft / pending_human_approval` のままにする。
4. 人間の承認メッセージ（本 hash を引用したもの）を受けたら、`STATUS.md` と
   `results/S4/criteria_hashes.json` に承認日・hash・承認メッセージを記録する。
   **承認済み文書のバイトは変更しない**（hash を保つ）。

## 16. Revision 3（2026-11-16, human_approved）— S4-A-02 非線形単純波参照と `upwind_bound = OFF`

> 人間承認（2026-11-16 チャット）に基づき、以下の 2 点を改訂する。
> 閾値（`S4-A-02 >= 1.9`、`S4-A-03 >= 1.8` 等）、格子（`N=64/128/256`）、
> 摂動振幅（`ε=1e-4`）、norm、最終時刻、`K=1.0` は一切変更しない。

### 16.1 S4-A-02 の参照解改訂（非線形等エントロピー単純波）

- 理由: 非線形 Euler ソルバに対し線形化 Euler の厳密解を参照に用いると、
  $O(\varepsilon^2)$ のモデル差が床となり、`N=256` で空間 2 次精度を正しく測定できない。
- 改訂: `S4-A-02` は、S3 と分離された非線形等エントロピー単純波ケース
  （`V5_nonlinear`: $\varepsilon = 10^{-4}$、Riemann 不変量 $J_- = u - 2c/(\gamma-1) = -2c_0/(\gamma-1)$、
  特性曲線 $x_0 + (u_0(x_0) + c(x_0, 0)) t - x = 0$ の厳密解）を参照解とする。
- 評価対象: `convergence.V5_nonlinear`（density $e_{L2}$）と
  `convergence.V5_nonlinear_pressure`（pressure $e_{L2}$）の Roe スキーム系列。
  閾値 `p_obs_min >= 1.9` および単調減少は不変。
- `S4-A-05`（$\varepsilon$ スケーリング）および S3 の `V5` は、引き続き線形化参照のまま維持する。

### 16.2 `upwind_bound = OFF` 既定化と `S4-P-03`

- `upwind_bound` は §15 の改訂前 C-01（厳密な最大値原理）のために導入されたが、
  滑らかな極値で 1 次精度化する副作用により A-03 / A-05 / E-01 / C-03 を阻害していた。
  改訂後 C-01a/b・C-02 は OFF でも全て通過するため、`upwind_bound = OFF` を S4 既定とし、
  `S4-P-03` は `scalar` および `verify` の `upwind_bound == False` を検証する。
