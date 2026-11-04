---
name: cfd-grid-convergence
description: ベンチマーク比較向けの格子収束研究(Richardson 外挿・GCI)の手順。実験データと比較する検証を実行する前、または解が格子に依存しているか疑わしいときに使う。MMS とは目的が違うことに注意(こちらは対象流の解自体の収束を見る)。
metadata:
  author: RANS_Solver project
---

# 格子収束研究(ベンチマーク向け)

## 手順

1. 同一メッシュ系列(各方向ほぼ均一に refine したもの)を 3 段階以上用意。
   y+ が乱流モデルの有効範囲を出ないことを各段階で確認する
   (SA low-Re なら y+ ≈ 1、datasets/knowledge/ 001・002 参照)。
2. 比較量を 2 種類決める: 積分力(抗力・推力・効率)と分布量( Cp など)。
   分布量は同一測線へ再サンプリングしてから比較する。
3. Richardson: `f_h = f_exact + C h^p`。既知 p(空間次数)で外挿、または
   3 格子で p を推定。収束比が 0.5 超(発散側)なら **refine 方向が
   逆または解に数値不安定性** → ループ停止・人間報告。
4. GCI_fine を計算し、**実験との差が GCI より大きい場合のみ**
   「モデル/実装の差」と主張できる。逆に GCI 内なら格子で説明つく。
5. 結果は `results/validation/<run_id>/` に grid_study.csv(列:
   level, h, f_fine, f, log)として保存。外挿値と GCI はテストで再計算し、
   手計算した数値をコミットしない。

## 注意
- 境界層内 refine と翼周り refine を混ぜない(異方収束は p を壊す)
- 渦粘性比 1〜3 の領域が残る場合、RANS 定常解自体が格子依存が強い。
  収束したふりをしない
- ベンチマーク毎の手順は datasets/benchmarks/<id>/README.md §8 を正とする
