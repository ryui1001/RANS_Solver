---
name: cfd-sa-turbulence
description: SA(Spalart-Allmaras)乱流モデルの実装・調整・デバッグの手順。渦粘性輸送方程式、壁境界、低 Re 修正、負の渦粘性対策、conformability 検証に関わる作業で使う。乱流関連の数値発散や想定外の渦粘性分布が出たときもこれを読む。
metadata:
  author: RANS_Solver project
---

# SA 乱流モデル実装

## 実装対応(数式は docs/specs/turbulence/sa.md + 文献 ID)
- 基礎式・係数は Spalart & Allmaras 1994(datasets/knowledge/ 001)に忠実に。
  改変を入れる場合は改変箇所だけ明示し、根拠文献を添える
- 低 Re 壁近傍は Rumsey et al. 2008(datasets/knowledge/ 002)の整理に従う:
  壁距離 d の評価方法(最小距離か最表面重心距離か)を先に決める
- 離散: 対流項は上流系、破壊項(destuction)は陰処理推奨(剛性対策)。
  源項の線形化ヤコビian を持たない場合、CFL を落としてでも発散を防ぐ
- 負の \tildeν 対策: 負許容形(001 の派生)かクリップ形を仕様で選択し、
  実装は選択された 1 種類だけ持つ。**両方置いて切り替えない**

## 検証(この順で)
1. ゼロ方程式極限: 分子粘性のみで Poiseuille/Couette が laminar 解に一致
2. 平板翼型 zero-pressure-gradient: 壁則 u+=f(y+) と \tildeν 分布が
   001 の図と定性一致(定量は後で基準化)
3. 後向き段差 or TMR bump 剥離: 再付着点の格子依存を確認
   (cfd-grid-convergence スキル)
4. conformability 検査: 均一流に乱流源項が入らないこと(機械精度)

## 既知の落とし穴
- 壁距離の再計算タイミング(毎反復 vs 初回)で \tildeν 壁値がずれる
- 回転源項(コリオリ)を入れると \tildeν 方程式にも移行項が出る
  (Spalart 1996 系、Bardina)。入れるなら OpenSpec で別タスクに
- 渦粘性比 \tildeν/ν > 3e4 が出たら解ではなく数値の異常
