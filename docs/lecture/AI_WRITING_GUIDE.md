# AI執筆ガイド（解析ソルバー技術資料テンプレート用）

AIにこのテンプレート（`solver-doc.sty`）で技術資料・理論メモを書いてもらう際は、以下のルールを前提としてプロンプトに渡してください。

---

## 1. 基本ルール
- **エンジン**: LuaLaTeX（`\documentclass[a4paper,10pt]{ltjsreport}` + `\usepackage{solver-doc}`）
- **プリアンブルは変更しない**: デザイン・余白・ヘッダー・色定義はすべて `solver-doc.sty` に集約済み。本文 `.tex` 側に独自の色や枠デザインを書き足さないこと。
- **文体・トーン**: 数学書（定理・命題・証明調）ではなく、実務的な**工学・数値解析の技術書**として自然で明快に記述すること（句読点は「、」「。」）。
- **数式環境の使い分け**:
  - 1行の式: `equation`（番号なしは `equation*`）
  - **独立した複数の式を並べるとき**（例: 連続の式と運動量式、VOF式とCSF式）: 各行が綺麗に中央揃えになる **`gather`**（番号なしは `gather*`）を使うこと。`align` で無理に `=` 揃えしないこと。
  - **1つの式の変形・展開**（`=` を縦に揃えたいとき）: **`align`**（導出途中など番号不要なら `align*`）を使うこと。
  - 重要な式には `\label{eq:...}` を付けて `\eqref{...}` で参照すること。

## 2. 専用環境の使い分け
| 環境名 | 表示ラベル | 用途 | 書き方例 |
|---|---|---|---|
| `governing` | 支配方程式 | 支配方程式・保存則 | `\begin{governing}[非圧縮性RANS方程式][Pope (2000), Ch. 4] ... \end{governing}` |
| `model` | モデル式 | 乱流モデル・構成則などのモデル式 | `\begin{model}[$k$--$\omega$ SST 渦粘性][Menter (1994), Eq. (14)] ... \end{model}` |
| `assumption` | 前提・仮定 | 仮定・適用条件 | `\begin{assumption}[定物性・非圧縮性] ... \end{assumption}` |
| `derivation` | 導出 | 論文の行間を埋める途中計算・式展開 | `\begin{derivation}[対流項の展開] ... \end{derivation}` |
| `remark` | 補足・注意 | 物理的解釈・注意点 | `\begin{remark}[Bradshaw の仮定との関係] ... \end{remark}` |
| `implnote` | 実装メモ | 数値実装メモ（離散化・クリップ・安定化・ソース対応） | `\begin{implnote}[下限クリップ][src/sst.cpp] ... \end{implnote}` |
| `codeblock` | コード枠 | C++/Python/Julia等の実装例・擬似コード | `\begin{codeblock}[language=C++]{タイトル} ... \end{codeblock}` |

## 3. 共通数式マクロ
- 偏微分: `\pdv{u}{t}`, 2階偏微分: `\ppdv{u}{x}`
- 常微分: `\dv{y}{x}`, 物質微分: `\Ddv{\vect{u}}{t}`
- ベクトル・テンソル: `\vect{u}`, `\tens{\tau}`
- 平均・変動: `\avg{u}` (Reynolds平均), `\favre{u}` (Favre平均), `\fluc{u}` ($u'$), `\ffluc{u}` ($u''$)
- 微分演算子: `\divop`, `\gradop`, `\lapop`
