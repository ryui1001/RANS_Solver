---
name: cfd-turbomachinery
description: 多段ターボ機械計算(回転座標 MRF・mixing-plane 連成・性能整理)の実装と検証手順。ROTATING_FRAME 源項、遠心/コリオリ項、段間インターフェース、流量・圧力比・効率の性能係数に関わる作業で使う。
metadata:
  author: RANS_Solver project
---

# 多段ターボ機械(回転系・mixing-plane)

## 単位と定義を最初に固定(docs/specs/turbomachinery.md に記録)
- 回転速度 Ω [rad/s]、参考半径 r_ref、ブレード速度 U = Ω r
- 性能係数: 全圧比 π_t、全圧効率 η_t、流量関数。仕事は rothalpy または
  Euler 仕事 (r V_θ) の段差から — **どの基準か必ず仕様へ書く**
- 照合例: SU2 Aachen cfg の ROTATING_FRAME = -366.52 rad/s、
  MACH_MOTION 0.35(datasets/benchmarks/su2_aachen/ 参照。実数値のソース)

## 回転座標の実装
1. 相対速度 w = u - Ω×r で通量を書く(絶対速度版から変換ミスを防ぐ)
2. 源項は遠心項 -Ω×(Ω×r) とコリオリ -2Ω×w を**同じ离散で**持つ
   (一方だけ高精度だと静止系極限で不整合が出る)
3. 静止系極限テスト: Ω=0 で絶対座標ソルバーと機械精度一致
4. ロータ直打テスト: 剛体回転の気柱(解析解 p ~ r²)で源項バランス確認

## mixing-plane 連成
- 保存量は周方向平均した状態ベクトルではなく**質量加重の平均量**
  (静圧の単純平均は圧力加重に注意: subsonic/supersonic で式が違う)
- 段間での半径方向再投影は内挿次数を仕様化。保存誤差テスト
  (cfd-boundary-conditions スキルの最小テスト 5)を毎回通す
- 周方向非対称(ノズル+回転子)は物理的に非定常。mixing-plane 定常で
  何を捨てているかを検証結果の注記に書く(GPPS D-Turbine 対応時必須)

## デバッグ順
1. 1 段ロータのみ + 壁なし: rothalpy が流線上保存されているか
2. 段間面の質量流量が両側で一致するか(符号規約含む)
3. 性能係数が実験の誤差バーに入るか(datasets/benchmarks/*/README.md §9)
