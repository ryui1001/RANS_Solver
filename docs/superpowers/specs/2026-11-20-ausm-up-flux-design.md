# AusmFlux 実体化（AUSM⁺ᵘᵖ）設計

- 日付: 2026-11-20。会話承認済み（合格ライン含む）。段階基準の新設ではなく、L2Roe・VanAlbadaLimiter 追加と同じ部品位（Gate 合格 + 参考計測 + docs 記録）で進める。
- 実装計画: `docs/superpowers/plans/2026-11-20-ausm-up-flux.md`

## 意図

`InviscidFlux` の将来拡張枠として宣言済みだった `AusmFlux`（構築時は未実装例外）を、
低マッハ整合を設計に持つ実戦投入可能な数値流束部品として実体化し、Roe 系統（Roe / L2Roe /
Rusanov / Central）とは別の選択肢を部品棚に載せる。

## 目標

- 新規統合 Gate 合格（`s2_s3_euler_gate` へ AUSM ケース追加、下記）。
- 全コード経路で Batch-Loop polymorphism 維持（面ループ内仮想呼び出し・分岐ゼロ）。
- `flat_plate_main` / `perf_bench` / `blasius_verification` のファクトリに `--flux ausm` を配線。
- Blasius 本番条件での比較数値（`d1_cf` 等と ms/step）を**参考値**として JSON 出力・docs 記録。

## 非目標

- S5 受入基準（d1_cf ≥ 1.5 等）との同水準合否 — 参考報告のみで合否にしない。本番既定の変更は
  数値を見てから人間が判断するまで温存。
- 素の AUSM+、FDSM 分岐、SLAU/SHUS 系の実体化。

## 合格 Gate（`programs/tests/gates/s2_s3_euler_gate.cpp` 拡張。新規ゲートファイルは作らない）

1. 一様状態 → 数値流束が機械精度ゼロ（質量流束 0、圧力項のみ物理流束と一致）
2. 静止場の定義特性（2026-11-20 訂正・人間承認。旧案「静止接触 v=0・p_L≠p_R で質量流束≈0」は
   AUSM⁺ᵘᵖ の圧力-速度連成項 Mp = −2Kp·max(1−σM̄²,0)Δp/(f_a(ρ_L+ρ_R)C²) が v=0・Δp≠0 で
   意図的に非ゼロ（FEST-3D ausmUP.f90・SU2 ausm_slau.cpp の 2 実装で確認）。素の AUSM+ の性質）:
   (2a) 完全静止一様（v=0・Δp=0）→ 質量流束が厳密 0.0、運動量流束 = p·area（M̄=0 でも f_a 下限で除算安全）
   (2b) 一様速度平衡（v≠0 亜音速・Δp=0）→ 質量流束 == ρ·v_n·area（相対 1e-13。連成項が静まり、
        対流が数値減散なしで正確に通る = AUSM⁺ᵘᵖ の低マッハ整合の本来の売り）
   (2c) 静止接触（v=0・p_L≠p_R）→ 面圧 p̄=(p_L+p_R)/2 の連続と、質量流束が Liou 2006 の連成閉形式
        と 1e-12 で一致（符号: 高圧→低圧へ）、反転入力と逆符号同値（1e-13）
3. 逆対称性 `F(qL, qR, n) = −F(qR, qL, −n)`（既存 §1 の流束一覧に追加）
4. 自由流厳密保存（`||R||∞ == 0.0`、周期 box。非周期 box は壁面の鏡像ゴースト状態で
     Δv_n≠0 となり `||R||∞ == 0` が構造的に不可能（Roe でも成立しない）ため基準対象外。
     実 Gate は周期 box の周期ペア経路で実施済み）
5. Sod 型 Riemann の 10-step 進行で全保存量保存率 1e-13（既存 §4 と同一ハーネス）
6. 滑らか M=0.1 波で空間 2 次精度 `p_obs ≥ 1.9`（既存 §4 と同一ハーネス）
7. 低マッハ健全性: M=1e-3 の滑らか音波で非中止・`‖p−p∞‖∞ ≤ 2×初期振幅`（擬似音響噪声の発散なし）
8. 超音速極限: `M̄ > 1` で質量流束の圧力速度連成項が厳密ゼロ（AUSM+ 極限一致）
9. 負密度・負圧入力 → `SolverError(NonPositiveState)`（既存流束と同じ契約）
10. 接触線解像度（Sod の接触厚さ、Roe 相当以下かを目視）— **参考出力のみ・合否なし**

## 実装の決め打ち（AI 裁量として明示）

- Liou (2006) "A sequel to AUSM, Part II: AUSM+-up for all speeds", JCP 214:137–170。
  実装定数: `Kp = 1/4`, `Ku = 3/4`, `sigma = 1`, `M_coaf`（M̄ 下限、既定 1e-2、コンストラクタ注入可）。
  式は公開実装 FEST-3D `ausmUP.f90`（Liou 2006 準拠と明記）と突合済み。M̄ は Liou 2006 に従い
  **全速度**の rms を使う（FEST 実装の法線成分版ではない）。
- クラスは `inviscid_flux.hpp` 内スタブのまま実体化せず、`ausm_flux.hpp` / `ausm_flux.cpp` の
  1対1ペアへ分離（ファイル予算遵守。`ShusFlux` は枠のまま据え置き）。
- `compute_faces` は `roe_flux.cpp` と同一の 2-pass 並列形状（内面 `parallel_for` + 周期ペア +
  `accumulate_interior_to_cells`、例外は `exception_ptr` 退避）。
- スペクトル半径は `face_convective_spec_rad(wL, wR, n, area)` をそのまま使う（PTC/LUSGS 対角の
  契約を Roe 系統と共有）。
- 数値 PASS 優先方針（2026-11-19）のまま。丸め経路が Roe と異なることは要求にしない。

## やらない判断の理由

- HLLC: 低マッハ修正を載せると結局 AUSM⁺ᵘᵖ と同じ戦場に来るため見送り。
- ShusFlux 実体化: S7 の衝撃波捕捉で必要になったときに回す。
