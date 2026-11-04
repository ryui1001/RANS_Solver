# 文献ライブラリ索引

3D 圧縮性 RANS ソルバー開発に必要な文献と、各文書の「どこに何があるか」の索引。
PDF は `papers/` に保存（Git には登録しない — `.gitignore` 参照）。出典は公式
（NASA NTRS / NASA TMBWG 公式リポジトリ / 主催者 ICCFD / 大学公式讲义）または
人間の機関購読（Elsevier/AIAA/ASME。016 以降）から取得し、書誌情報は PDF 本文または
NTRS・Crossref レコードで実測確認したものだけを書いている（PII 由来と明記した DOI あり）。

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

### 016 — Roe (1981) 特徴分解流束の原著
- ファイル: `papers/016_Roe1981_approximate_riemann_solver.pdf`
- 出典: doi:10.1016/0021-9991(81)90128-5（*J. Comput. Phys.* 43, 357–372）
  ※索引旧記述の「JCP 34」は誤り。43 が正しい（Crossref・PDF 本文で確認）
- 内容: Approximate Riemann solver（Roe 流束）・特徴分解・entropy fix
- [モジュール] src/numerics（対流項の数値流束）

### 017 — van Leer (1979) MUSCL 原著
- ファイル: `papers/017_vanLeer1979_MUSCL_second_order_sequel.pdf`
- 出典: doi:10.1016/0021-9991(79)90145-1（*J. Comput. Phys.* 32, 101–136）
  「Towards the ultimate conservative difference scheme. V. A second-order sequel
  to Godunov's method」
- 内容: MUSCL（線形 reconstruction + monotonicity limiter）。時間スプリッティング
- [モジュール] src/numerics（2 次精度再開本・limiter）

### 018 — Tamamidis (1995) 非構造三角格子アップウィン FVM
- ファイル: `papers/018_Tamamidis1995_upwind_triangular_fvm.pdf`
- 出典: doi:10.1016/0045-7825(94)00751-8（*Comput. Methods Appl. Mech. Engrg.*
  124(1-2), 15–31, 1995-06。Crossref 実測）
- 内容: 三角格子有限体積で Roe 系統アップウィンド流束を組む古典（Barth 89-0366 等を参照）
- [モジュール] src/numerics（非構造メッシュ FVM）

### 019 — Poinsot & Lele (1992) 圧縮性境界条件
- ファイル: `papers/019_PoinsotLele1992_boundary_conditions_compressible_DNS.pdf`
- 出典: *J. Comput. Phys.* 101, 104–129 (1992)。doi:10.1016/0021-9991(92)90046-2
  （ファイル名の PII 0021999192900462 から導出）
- 内容: 特性インピーダンスに基づく非反射・定常特性境界の定式化
- [モジュール] src/bc（入口・出口の非反射境界）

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

### 020 — Baldwin & Barth (1990) 一方程式モデル（SA の比較対象）
- ファイル: `papers/020_BaldwinBarth1990_one_equation_TM102847.pdf`
  （NASA TM-102847。NTRS accession 19910000939）
- 内容: Baldwin-Barth 一方程式渦粘性モデル。SA とは別の系統の一方程式モデル
  （wall function 型）。代替モデル実装時の一次資料
- [モジュール] src/turbulence（SA 以外の選択肢・比較）

### 021 — Menter (1994) k-ω / SST 原著
- ファイル: `papers/021_Menter1994_two_equation_eddy_viscosity.pdf`
- 出典: *AIAA Journal* 32(8)。doi:10.2514/3.12149（PDF 本文に実測表記あり）
- 内容: 2 方程式渦粘性モデル（k-ω 組合せ・blend function）。将来の SST 拡張用
- [モジュール] src/turbulence（SA 採用済み。拡張時のみ）

## 検証プロトコル・検証例

### 010 — Rumsey, Rogers & Hitzel, TM-110446 (1997) "Turbulence Modeling Validation, Testing, and Development"
- 出典: https://ntrs.nasa.gov/api/citations/19970017828/downloads/19970017828.pdf
- 索引（実測）: bump 検証例 p.7 以降
- [モジュール] validation/ プロトコルの雛形

### 011 — TMR Uncertainty Summary (2018)
- 出典: https://tmbwg.github.io/turbmodels/Papers/uncertainty_summary.pdf
- 内容: TMR が検証データに付ける不確かさ評価の要約 — 検証許容差設定の根拠
- [モジュール] tests/criteria（数値許容差の正当化資料）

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

### 022 — Behr, Kalfas & Abhari (2007) 1.5 段非被覆タービン実験（GPPS データの引用要件）
- ファイル: `papers/022_BehrKalfasAbhari2007_1p5_stage_unshrouded_turbine.pdf`
- 出典: doi:10.1115/1.2447707（*ASME J. Turbomachinery* 129(2)。PDF 本文に実測表記あり）
- 内容: ETH Zürich の高仕事量 1.5 段タービン。FRAP/FENT 非定常計測、
  翼先クリアランス漏れとロータ/ステータ干渉。GPPS データセット契約上の必須引用
- [モジュール] datasets/benchmarks/gpps_dturbine（受領済みデータの内容理解）

### 023 — Gallus, Zeschky & Hah (1994) Aachen 1.5 段タービン実験
- ファイル: `papers/023_GallusZeschkyHah1994_aachen_endwall_unsteady.pdf`
  （ASME 1994 International Gas Turbine Congress 94-GT-143 スキャン）
- 内容: サブソン軸流タービン段の二次流・損失・スパン方向混合の実験+数値。
  SU2 Aachen ケースの実験原典。雑誌版は *J. Turbomachinery* 117(4) (1995)
  doi:10.1115/1.2836568 — **su2_aachen 台帳が Kacker & Okapen としていた DOI は
  実はこの論文のもの**（2026-11-04 実測で判明。台帳側も修正済み）
- [モジュール] datasets/benchmarks/su2_aachen

## 予測不確かさ（参照データ処理の補助文献）

### 024 — Zhang & Garcia-Munoz (2009) 予測不確かさ推定手法の比較
- ファイル: `papers/024_ZhangGarciaMunoz2009_prediction_uncertainty.pdf`
- 出典: *Chemometrics and Intelligent Laboratory Systems* 97 (2009) 152–158（本文表紙実測）
- 内容: 校正・予測モデルの不確かさ推定手法の比較（PLS 文脈）。
  実験参照値の誤差バー・再構成統計の扱いの参考
- [モジュール] tests/criteria（許容差・不確かさ表現の考え方）

---

##未取得（人間収集待ち・公式入手経路なし）

| 文献 | 理由 |
|---|---|
| Venkataneswaran limiter 系（AIAA-93-0858。書誌要確認） | AIAA 有料。MUSCL 本体は 017 として入手済み |
| Eckold, AGARD-AR-288（LS89 台帳の引用要件） | NTIS/DTIC 注文が必要（人間） |
| Blazek 書籍（非構造 FVM） | 書籍有償 |
| TMR 3D bump 実験の実体 | 「Dambach et al. (2000)」は誤りで、実体は NTRS 20240001012
  「Turbulence Model Validation ... Three-Dimensional Tapered Bump: Part I」（無料公開）。
  未取得のまま人間判断待ち（AI による自動取得は保留中） |

備考: TMR の 3D bump-in-channel 検証データ（数値解・メッシュ）は
`datasets/benchmarks/nasa_tmr/` で取得済み。数値側の一次資料（FUN3D/CFL3D マニュアル・
NASA ガイド）は 005/009/006 にある。
