---
name: cfd-mms-verification
description:  manufactured solution(MMS)検証の起こし方。ソルバーの数値離散(空間精度・時間進行・源項)が理論通りか検証・デバッグするときに使う。新規の離散化を実装した直後、収束次数が設計値に届かないときにも適用。
metadata:
  author: RANS_Solver project
---

# MMS(Manufactured Solution)検証

## 目的
既知の連続解 u(x,y,z) を設計し、それを厳密解にする源項 S を解析的に
加えてソルバーに解かせ、誤差ノルム E(h) から収束次数 p を実測する。
**実装した離散の次数主張は MMS 実測値でのみ許される**(AGENTS.md)。

## 手順

1. 解の設計: 三角関数の積など C^∞ 関数を使い、境界が非一様な値になる
   ように位相をずらす(対称性で誤差が化けないようにするため)。
   圧縮 Euler なら `(rho, u, v, w, p)` を独立に設計し EOS と整合させる。
2. 源項: 支配方程式に解を代入して `S = ∂u/∂t + ∇·F(u)` を解析計算。
   数式は `docs/specs/mms/<case>.md` に導出ごと残す。
3. 計算: 格子 3 段階以上 h, h/2, h/4 で定数 CFL・十分小さい dt で
   定常化まで進め、格子毎に `E = ||u_h − u_exact||_{L2}` を記録
   (時間離散の次数が空間より低いと見えないことに注意)。
4. 次数: `p = log2(E(h)/E(h/2))`。設計次数 −0.1 以内で pass。
   境界近傍は次数が落ちるため、内部領域限定と全体を分けて報告する。
5. 記録: `programs/tests/verification/test_mms_<case>.py` に実装し、閾値は
   `programs/tests/criteria/mms.toml`(次数下限のみ。実験誤差と違い導出可能なので
   根拠つきで最初から approved 可)。

## 落とし穴
- 源項符号のミスの検出: 1 グリッドで残差が 1e-13 まで落ちるか先に確認
- ゴーストセル境界の MMS 適用(線形外挿は 2 次で壊れる)に注意
- 乱流源項は MMS しない(剛性で支配される)。Euler/ laminar で実施

参照: datasets/knowledge/README.md 008(Roe 系スキーム)、Salari & Knapp「Overview of
MMS」(NTRS 20000089771・入手済みなら ID を追加)。
