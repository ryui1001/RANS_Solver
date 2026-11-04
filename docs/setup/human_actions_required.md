# 人間アクション一覧 (human_actions_required)

更新: 2026-11-02。自律作業で進められず、人間の判断・権限・契約が必要な
項目のみ。**この中の項目をエージェントが代行してはいけないもの**を
「禁止理由」に明記する。

| # | 項目 | 依頼内容 | 禁止理由 | 状態 |
|---|---|---|---|---|
| H1 | GPPS D-Turbine データ | https://gpps.global/data-sets/ から D-Turbine データセット利用申請。ETH Zurich のデータ利用同意書(取得済み PDF を `datasets/benchmarks/gpps_dturbine/` に保管)への署名・送付が必須 | 契約・署名行為。データ受け取りも個人アカウント経由 | PENDING(準備文書は完了) |
| H2 | ペイウォール文献 6 件 | 大学図書館/学会アクセスで入手:Roe (1981) JCP 34 / van Leer MUSCL (1979)・Venkateswaran limiter (AIAA-93-0858) / Poinsot & Lele (1992) JCP 101 / Menter k-ω(将来用・任意) / Blazek 非構造 FVM 書籍 / **Dambach et al. (2000) 3D bump 実験**(TMR 基準不確かさの導出に必須) | 有料アクセス権限 | PENDING(索引の「未取得」表に記載済) |
| H3 | SU2 Aachen メッシュ | 公式配布が全て死んでいる(appmedia-su2 S3 消失・Ruhr-Uni Netlab オフライン)。代替:(a) SU2 Forum への依頼、(b) `/tmp/opencode/su2turbo/turbo_compressors.pdf` に掲載の Google Drive メッシュリンクから DL(要人間アカウント)。cfg は取得済みで要求仕様(回転数・mixed-out BC 等)は明確 | 個人アカウント認証が必要 | PENDING |
| H4 | TMR bump3d グリッド座標 | 参照解 8 zip は取得済み。メッシュ(.nmf/座標)は TMBWG ミラーの raw パスが LFS スタブを返すため取得不可。元の `turbmodels.grc.nasa.gov` は DNS 消滅。代替:archive.org のサイトスナップショット、または NASA 著者ページ直接的検索 | 機械的に解決試行済み・残りは人手サイト巡回が現実的 | PENDING |
| H5 | 検証合格基準の承認 | `tests/criteria/*.toml` は `status="draft"`・閾値空。基準不確かさ(H2 の Dambach 等)を根拠に閾値を導出後、人間が承認して `approved` にする手順の遂行(手順は `tests/criteria/README.md`) | AGENTS.md:基準の緩和・確定は人間承認必須 | PENDING |
| H6 | 自律ループ開始許可 | `ralph-tui run` は一度も実行していない(準備・文書・mock 実演まで済)。**有効化するときは人間が明示的に指示すること**(AGENTS.md)。実行前に `--agent opencode` 指定の確認を | AGENTS.md の明示条項 | PENDING(意図的未実施) |
| H7 | git push / リモート作成 | 全コミットはローカル main のみ(HEAD: 後述)。リモート作成・公開は未実施 | AGENTS.md:公開は人間承認 | PENDING(意図的未実施) |
| H8 | Strata LLM の変更 | 現状 http://127.0.0.1:8080 起動中(GPU ~45GB×2 使用中)。ソルバー計算と LLM の GPU 競合が起きた場合の運用判断(優先順位・待機戦略)は人間側で決定を | 常駐サービスの停止・再起動は禁止事項 | 継続監視 |

## 補足:各項目の成果物が置かれる場所

- H1 → `datasets/benchmarks/gpps_dturbine/`(生データは git 除外・README 更新)
- H2 → `datasets/knowledge/papers/`(索引 `datasets/knowledge/README.md` の「未取得」表から移動)
- H3/H4 → `datasets/benchmarks/su2_aachen/`・`datasets/benchmarks/nasa_tmr/`(README §mesh 更新・CHECKSUMS 追加)
- H5 → `tests/criteria/`(承認記録を `[approval]` に記入、開発コミットと分離)
