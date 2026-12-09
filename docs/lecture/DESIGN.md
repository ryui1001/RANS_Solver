# RANS_Solver 技術資料 設計方針書 (`DESIGN.md`)

> 旧草稿（v1 デモ版）は `docs/lecture_v1_archive/` に退避済み。本書は `solver-doc.sty`（LuaLaTeX）を用いた作り直し版（v2）の設計方針・章立て・図版計画を定める。

## 1. テンプレート・執筆規約
- `AI_WRITING_GUIDE.md` および `solver-doc.sty` を厳守する。
- **エンジン**: LuaLaTeX（`\documentclass[a4paper,10pt]{ltjsreport}` + `\usepackage{solver-doc}`）。プリアンブルに独自の色・枠定義は追加しない。
- **専用環境**: `governing` / `model` / `assumption` / `derivation` / `remark` / `implnote` / `codeblock` を用途どおり使い分ける。
- **数式規約**: 独立した複数式は `gather`、式変形は `align`、単一行は `equation` を使い、`solver-doc.sty` 定義マクロ（`\pdv`, `\vect`, `\tens`, `\avg`, `\favre`, `\fluc`, `\ffluc`, `\divop`, `\gradop`, `\lapop`）を徹底する。
- **コード掲載方針**: `codeblock` には高速化ボイラープレート（並列化・例外退避・スクラッチ再利用等）を除いた**本質が追いやすい整理版 C++ コード（10〜20 行程度）**を載せ、本番コードでの最適化やファイルパスは `implnote` に明記する。

## 2. 想定読者と教育的設計
- **想定読者**: 数値流体力学（CFD）を授業で一通り学んだ学部4年生。式自体は見たことがあるが、立式の背景・行間・構造／非構造格子への離散化・線形ソルバーと実装の繋がりを丁寧に解説する。
- **2段階展開**: 空間離散化や線形ソルバーは、まず 1 次元の素朴な例で直感を掴み、その後に 2D/3D 非構造格子へ拡張する構成をとる。
- **失敗例・つまずきポイントの明示**: 単純平均のチェッカーボード振動、SA 破壊項の陰化と二重計上回避、高アスペクト比格子での LU-SGS 頭打ちなど、実開発の知見を `remark` / `implnote` で共有する。
- **巻頭記号一覧＋各章対応表**: 記号（Nomenclature）と `programs/` のファイル・クラス対応表を配置する。

## 3. 参考文献方針（フラット引用原則）
- 特定単一文献（立石博論）を正典とする扱いを完全に排除する。
- 各手法・定式化ごとに対応する原典論文・標準教科書を並列・対等に引用し、`governing` / `model` の右上バッジと巻末 `reference.bib` を 1 対 1 で揃える。

## 4. 対象範囲と章立て（S1〜S6）
- 巻頭: 記号一覧（Nomenclature）
- 第1章: はじめに——圧縮性 RANS ソルバーの全体像と 1 ステップの流れ
- 第2章: 支配方程式——圧縮性 Navier–Stokes 方程式から RANS 方程式へ
- 第3章: 乱流モデル——SA モデルと $k$-$\omega$ SST モデル（S6 範囲）
- 第4章: 空間離散化——構造・非構造格子での有限体積法、数値流束、MUSCL 法（実装解説込み）
- 第5章: 時間積分と線形ソルバー——陰解法、Newton–Krylov、Line-SGS 前処理（実装解説込み）
- 第6章: 検証とベンチマーク——MMS によるコード検証と NASA TMR 乱流検証

## 5. 図版計画（`solver-doc.sty` 配色統一）
- 配色は `DocInk` (`#1A1D21`), `DocSlate` (`#4A5568`), `DocMuted` (`#718096`), `DocNavy` (`#1E3A5F`) を基調とし、強調点のみ落ち着いた深紅 (`#9B2C2C`)・ティール (`#2C7A7B`) に限定する。
- **TikZ（`figures/tikz_*.tex`）**: 10 点（全体パイプライン、検査体積、壁距離幾何、構造 vs 非構造データ構造、WLSQ ステンシル、1D Riemann 波構造、非直交面勾配補正、高アスペクト比 CFL、LU-SGS vs Line-SGS、Newton–Krylov + 弱連成フロー）
- **Python / matplotlib（`figures/fig_*.py` → `.pdf`）**: 7 点（Reynolds/Favre 分解、乱流境界層 $u^+$–$y^+$、SA/SST 関数挙動、MUSCL と制限関数比較、SLAU マッハ関数・低マッハ散逸、LU-SGS vs NK+Line-SGS 収束比較、Blasius・S6 連成 MMS 格子収束プロット）
