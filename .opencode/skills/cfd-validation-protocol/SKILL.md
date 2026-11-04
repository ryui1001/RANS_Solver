---
name: cfd-validation-protocol
description: ベンチマーク 1 本を検証合格まで走らせる手順(メッシュ取得→計算→比較→基準記録→コミット記録)。検証を「実行した」ことと「合格した」ことを区別し、skip を pass と報告しないための手続き。
metadata:
  author: RANS_Solver project
---

# 検証プロトコル(ベンチマーク 1 本の完走)

## 順番(飛ばさない)
1. **台帳確認**: `datasets/benchmarks/<id>/README.md` の不変事実(出典・内容)を読み、
   mesh/reference の現在の取得状況を **STATUS.md** で確認。PENDING なら、ここで
   検証は始められない(STATUS のまま)。「検証済み」と勝手に書かない
2. **前処理**: 生データは改変しない(AGENTS.md)。変換は
   `programs/tools/processing/` のスクリプトで生データ→内部形式を毎回再生成できる形に
3. **計算実行**: sol 結果は `results/`(git 除外)。実行コマンド・メッシュ・
   自由流条件・反復数・残差履歴 CSV を results/ にそろうように出す
4. **比較**: `programs/tests/verification/test_<dataset>_*.py` を追加。閾値は
   `programs/tests/criteria/<dataset>.toml` から読む(**テストに直書き禁止**)。
   criteria が draft なら check は skip になり、**pass と報告しない**
5. **基準の確定**: draft→approved の変更は人間承認。手順は
   `programs/tests/criteria/README.md`。開発コミットと分離する
6. **記録**: 実施・検証コマンドと結果・次点をコミットメッセージ本文に記録し
   (devlog は廃止済み)、STATUS.md の該当行を更新する

## 比較の型(datasets/benchmarks/*/README.md §8 に応じて)
- 分布量(Cp, Mach, y+): 同一測線へ再サンプリング → 平均絶対誤差と
  最大誤差の両方。可視化図は results/ に PNG で出す(コミットしない)
- 積分値(抗力、圧力比、効率): 単一値 + 実験不確かさ + 格子感度(GCI)を並べる
- 周方向平均面(ターボ機械): mixing-plane 断面の r 分布で比較。
  位相ロックの実験データと定常計算を混ぜない

## 合格の言い方(報告文の規範)
- 可: 「nasa_tmr bump3d design Mach 対称面 Cp: 平均絶対誤差 0.012、
  criteria nasa_tmr_bump3d v1(approved 2026-XX)閾値 0.02 内」
- 不可: 「TMR で good agreement」「メッシュがなくてスキップしたが問題なし」
