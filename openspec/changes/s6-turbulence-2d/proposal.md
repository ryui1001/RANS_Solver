# Proposal

## Why

S6 以降は乱流モデルを外せないが、現状の disk 上データでは 2D 乱流の実測ベンチマークが 1 件も無い(`datasets/benchmarks/` は層流平板・TMR bump3d・LS89・SPLEEN・Aachen・GPPS のみ)。このまま 3D の TMR bump3d へ直行すると、**乱流モデル実装の誤り**と、3D 化に伴う**前処理・格子・境界の実装誤り**が同じ 1 本の計算結果に混ざり、切り分けができなくなる。

そこで第一段の目標を **2D で 1 方程式モデル(SA)と 2 方程式モデル(k-ω SST)を両方完成させ、両者の交差検証までを合格条件にする**ことへ置き、実測比較(3D TMR)は別段へ切り出す。実測データが無い 2D 段でも、MMS・層流極限・壁則適合・モデル間突合せという独立した検証が成立するため、3D 段に入る前に実装の正しさだけを確定できる。

## What Changes

- 壁距離の供給部品を追加し、**定義は 1 種類に固定**して全乱流モデルへ供給する
- 乱流モデル部品を「**閉包 map**(μ_t, κ_t を与える)」と「**輸送系**(n 本の輸送方程式)」へ分離する。現状の部品は閉包のみを持っており、輸送方程式の置き場が存在しない
- Spalart–Allmaras(1 方程式)を追加する: 生成・破壊項の陰処理、負 $\tilde\nu$ 対策(1 種類のみ)、壁・入口・遠方の境界
- Menter k-ω SST(2 方程式)を追加する: 交差拡散項、F1/F2 ブレンディング、低 Re 修正、$\omega$ の壁境界
- 平均流(5 方程式)と乱流輸送系を**分離解で連成**する外側ループを追加する。**平均流側の 5×5 ブロック構造は変更しない**(BREAKING な外部仕様変更は無い)
- 検証を追加する: NS+SA および NS+k+ω 連成の MMS 設計次数、層流極限(Couette/Poiseuille)、壁則適合、**SA ⇔ SST の交差検証**
- **criteria を分割する**: 新規 `programs/tests/criteria/turbulence_2d.toml`(draft 起案 → 人間承認)を 2D 段の判定とし、既存 `nasa_tmr_bump3d.toml` は 3D 段の判定へ移す
- `docs/roadmap.md` の S6 記述を分割後の定義(S6 = 2D 乱流閉包 / 別段 = TMR bump3d 3D)へ更新する

**対象外**(別 change としてトラッキング):

- 3D 対応の陰前処理と 3D 高速化(Line-SGS の無言フォールバック禁止を含む) — `s6b-3d-preconditioning` 側で扱う
- TMR bump3d との数値比較
- 回転座標(S8)、静翼・周期境界(S7)、mixing-plane(S9)、GPPS(S10)

## Capabilities

### New Capabilities

- `turbulence-closure`: 乱流閉包と輸送方程式、壁距離の供給、乱流境界条件、および 2D における実装正しさと検証合格条件を定める

### Modified Capabilities

なし。既存の `validation-harness` と `criteria-protection` の要求事項は変更しない。変更するのは criteria ファイルの追加(1 件)とその適用範囲の割り当てのみである。
