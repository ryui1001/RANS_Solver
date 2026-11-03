# 文献ライブラリ索引

3D 圧縮性 RANS ソルバー開発に必要な文献と、各文書の「どこに何があるか」の索引。
PDF は `papers/` に保存（Git には登録しない — `.gitignore` 参照）。出典はすべて公式
（NASA NTRS / NASA TMBWG 公式リポジトリ / 主催者 ICCFD / 大学公式讲义）から取得し、
書誌情報は PDF 本文または NTRS レコードで実測確認したものだけを書いている。

凡例: [モジュール] は本プロジェクトの実装対象領域との対応。

---

## 数値格式・ソルバ总体

### 005 — FUN3D Manual: 14.3
- ファイル: `papers/005_FUN3D_manual_14.3.pdf`（NASA/TM–20260005202, 514p）
- 出典: https://ntrs.nasa.gov/api/citations/20260005202/downloads/NASATM20260005202.pdf
- 内容: NASA FUN3D 最新解説書。有限体積離散化、 Roe/upwind 系統、線形化隐含、
  乱流モデル実装（SA 含む）、境界条件、多段インタフェース。
- 索引（PDF ページ実測）:
  - Spalart-Allmaras 模型節: p.21 以降（模型一覧）／詳細は turbulence 章
  - 回転座標系: p.154 付近
- [モジュール] 对流項、隐含ソルバ、SA、境界条件、收敛加速

### 009 — CFL3D User's Manual (Version 5.0)
- ファイル: `papers/009_CFL3D_manual_v5.pdf`（NASA/TM-1998-208444, 371p）
- 出典: https://ntrs.nasa.gov/api/citations/19980218172/downloads/19980218172.pdf
- 内容: 圧縮性 NS 隐用ソルバの古典的完全実装解説。本プロジェクトの全機能
  （SA、回転座標、周期境界、特性境界、Blade surface BC）が 1 冊に対応している。
- 索引（実測）: 回転(rotation): p.4 以降に節あり／periodic: p.5 以降／
  characteristic BC: p.10 以降
- [モジュール] 全体アーキテクチャの手本。特に BL 壁則、周期、多段

### 008 — UCSC AMS260 CFD 讲义（Lee）
- ファイル: `papers/008_UCSC_CFD_lecture_notes_Lee.pdf`（UCSC 公式、2017）
- 出典: https://users.soe.ucsc.edu/~dongwook/ams260/（PDF 直链接）
- 内容: 圧縮性 NS の数値解法講義。Roe flux、MUSCL、limiter、隐含近傍、乱流モデル章あり
- [モジュール] 教育用リファレンス（実装式の早い確認）

### 006 — Turbulence Models and Their Application to Complex Flows (NASA guide, 2025, v4)
- ファイル: `papers/006_NASA_turbulence_guide_2025.pdf`（214p）
- 出典: https://www.nasa.gov/wp-content/uploads/2025/09/turbulence-guide-v4-01.pdf
- 内容: NASA の現行乱流モデル解説（TMBWG 準拠）。モデル別の実装方程式・
  推奨数値処理・回転/曲率への拡張
- 索引（実測）: rotation 関連 p.2 以降のモデル記述中に出現
- [モジュール] SA 実装の権威的現行仕様、QCR/回転補正

## SA 乱流モデル

### 001 — Spalart & Allmaras (1994) 原著
- ファイル: `papers/001_SpalartAllmaras1994_one_equation_model.pdf`
  （Recherche Aéros patiale 1/94 版、TMBWG 公式ホストのスキャン版。テキスト層なし）
- 出典: https://tmbwg.github.io/turbmodels/Papers/RechAerosp_1994_SpalartAllmaras.pdf
- 内容: モデル方程式・生産項・破壊項・壁境界条件（ν̃=0）・混合長定義の原著
- [モジュール] src/turbulence（実装時の一次資料。スキャンのため式は目視確認）

### 007 — Spalart et al. (ICCFD-7, 2012) "Modifications and Ideas for the Spalart-Allmaras Model"
- ファイル: `papers/007_SpalartEtAl_ICCFD7-1902_SA_modifications.pdf`（ICCFD7-1902, 12p）
- 出典: https://www.iccfd.org/iccfd7/assets/pdf/papers/ICCFD7-1902_paper.pdf
- 内容: 負 ν̃ 対策（fj2 项）、低 Re 挙動、trip/NT（not-tripped）項の系譜
- 索引（実測）: negative 関連 p.1 から
- [モジュール] src/turbulence（負値対策は必読）

### 002 — Rumsey et al. (AIAA-2008-4403) "Turbulence Model Behavior in Low Reynolds Number Regions"
- ファイル: `papers/002_RumseyEtAl2008_SA_lowRe_behavior.pdf`
- 出典: https://tmbwg.github.io/turbmodels/Papers/aiaa2008-4403lowRe.pdf（TMR 公式ホスト）
- 内容: 翼近傍の低 Re 領域での SA の挙動と是正（ laminar region での振る舞い ）
- [モジュール] src/turbulence、src/bc（壁近傍の数値対策）

## 検証プロトコル・検証例

### 010 — Rumsey, Rogers & Hitzel, TM-110446 (1997) "Turbulence Modeling Validation, Testing, and Development"
- 出典: https://ntrs.nasa.gov/api/citations/19970017828/downloads/19970017828.pdf
- 索引（実測）: bump 検証例 p.7 以降
- [モジュール] validation/ プロトコルの雛形

### 011 — TMR Uncertainty Summary (2018)
- 出典: https://tmbwg.github.io/turbmodels/Papers/uncertainty_summary.pdf
- 内容: TMR が検証データに付ける不確かさ評価の要約 — 検証許容差設定の根拠
- [モジュール] validation/criteria（数値許容差の正当化資料）

### 013 — OVERFLOW TMR Verification (NAS-2014-03)
- 出典: https://tmbwg.github.io/turbmodels/Papers/NAS_Technical_Report_NAS-2014-03.pdf
- [モジュール] 別ソルバの SA 検証結果の比較例

### 014 — NASA RCA Standard Test Cases（分離流・推進系）
- 出典: https://tmbwg.github.io/turbmodels/Papers/StandardTestCasesFinal6.pdf
- [モジュール] ベンチマーク选择の公式リスト

## 多段ターボ機械・境界条件

### 012 — Bakhle et al., TM-1998-206613 / AIAA-98-0968 "Calculation of Multistage Turbomachinery Using Steady Characteristic Boundary Conditions"
- 出典: https://ntrs.nasa.gov/api/citations/19980017287/downloads/19980017287.pdf
- 内容: mixing plane（mixed-out 平均）と定常特性境界による段間インタフェース。
- 索引（実測）: mixed-out p.4 以降
- [モジュール] src/multistage の設計比較の一次資料

### 015 — TMR Sutherland 粘度注記（スキャン 1p）
- 出典: https://tmbwg.github.io/turbmodels/Papers/sutherland_notes_cfl3d_fun3d.pdf
- [モジュール] src/thermo（Sutherland 粘度定数の CFL3D/FUN3D 実装値）

---

##未取得（人間収集待ち・公式入手経路なし）

| 文献 | 理由 |
|---|---|
| Roe (1981) JCP 34 | 雑誌有料。特徴分解の定義は 005/008 に転記あり |
| van Leer MUSCL (1979) / Venkataneswaran limiter 系 (AIAA-93-0858) | AIAA 有料 |
| Poinsot & Lele (1992) JCP 101 非反射境界 | 雑誌有料。代替: 009/012 の特性境界節 |
| Menter (1992/1994) k-ω | 不要（SA 採用済み）だが将来拡張時 |
| 非構造メッシュ FVM（Blazek 書籍） | 書籍有償 |
| Dambach et al. (2000) 3D bump 実験 | 上記。データ取得とセットで人間依頼 |

備考: TMR の 3D bump-in-channel 検証データ（数値解・メッシュ）は
`datasets/benchmarks/nasa_tmr/` で取得済み。上記有料文献の実装上の要点は
FUN3D/CFL3D マニュアルと NASA ガイドでほぼ代替できる。
