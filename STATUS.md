# STATUS — 状態台帳(単一の情報源)

更新: 2026-11-04。このファイルにだけ「今どうなっているか」を書く。
各台帳(`datasets/**/README.md`)・skills・docs は不変の事実と手順だけを載せ、
状態(受領/未読/PENDING/承認済)を書かない。経過記録は残さない(コミットログが履歴)。

## 1. ベンチマークの状態

| データセット | mesh | 参照解 | 備考 |
|---|---|---|---|
| nasa_tmr(bump3d) | 座標は未取得(nmf マップ/メタのみ) | 取得済み(公式 CFD 参照解 8 zip + 収束履歴) | 座標入手は archive.org / NASA 著者ページなど人手巡回が現実的 |
| ls89 | 取得済み(Plot3D 1 passage) | 実験 Cp のみ取得(公式 CFD 参照解は存在しない) | — |
| spleen_c1 | なし(CAD のみ・生成パイプライン検証用) | 実測取得済み(zip 未展開) | — |
| su2_aachen | coarse メッシュ所在不明(公式配布消滅) | 未実施(SU2 golden run が一次基準) | cfg 4 点は取得・検証済み |
| gpps_dturbine | 受領済み(CAD 同梱)・**未読** | 受領済み・**未読** | 開封・解析・CHECKSUMS 登録は人間の明示指示まで禁止 |

## 2. 文献の状態

- 所蔵: knowledge 001〜024(`datasets/knowledge/papers/`。索引は README)
- 未入手(人間判断待ち):
  | 文献 | 理由 |
  |---|---|
  | Venkataneswaran limiter 系(AIAA-93-0858。書誌要確認) | AIAA 有料。MUSCL 本体は 017 で代替可 |
  | Eckold, AGARD-AR-288(LS89 台帳の引用要件) | NTIS/DTIC 注文が必要(人間) |
  | Blazek 書籍(非構造 FVM) | 書籍有償 |
  | tapered bump 実験レポート NTRS 20240001012(無料公開) | AI による文献取得は人間が保留中 |

## 3. 検証合格基準(criteria)

- `programs/tests/criteria/ls89.toml` / `nasa_tmr_bump3d.toml`: **status=draft**・閾値空。
  パイプラインでは常に skip(pass と報告しない)
- 承認手順(knowledge 011 等の不確かさ根拠で閾値導出 → 人間が `[approval]` 記入)は
  `programs/tests/criteria/README.md`。**基準の緩和・確定は人間承認必須**

## 4. 人間待ち案件

| 案件 | 現状 |
|---|---|
| GPPS データの読解開始 | 指示待ち(読解まで AI は開封・パーサ作成禁止) |
| criteria の閾値導出と承認 | 未着手(上記 §3) |
| Aachen coarse mesh / TMR 座標の代替入手 | 人間判断(SU2 フォーラム依頼・archive.org 等) |
| 残る文献 4 件の入手可否 | 人間判断。AI 自身による文献ダウンロードは保留中 |
| ralph-tui(認定制ループ)の有効化 | `ralph-tui run` は未実行。有効化は人間の明示指示が必要 |
| git push / リモート作成 | 全コミットはローカル main のみ。公開は人間判断待ち |
| Strata(http://127.0.0.1:8080)運用 | 再起動・多重起動禁止。GPU(~45GB×2)競合時の判断は人間 |

## 5. 観測事実・裁定記録

- Strata は現在 qwen3.8-flash-next-q4 を返す(Phase 1 記録の q8 と不一致。観測事実として継続)
- GPPS/ETH の実データと全論文 PDF は Git 追跡絶対不可(人間指示 2026-11-04)。
  契約書 PDF は不使用のため disk+Git 先頭から削除(履歴内のコピーは残す。履歴書換えはしない)
- Git 追跡は programs/・AGENTS.md・.opencode/・openspec/・ルートの README/.gitignore のみ。
  datasets/ docs/ results/ はフォルダごと Git 除外
