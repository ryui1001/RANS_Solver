# tasks: autonomous-loop-core

実装は TDD(失敗するテスト→実装)。各チェックに検証コマンドと結果をコミット本文へ対応づける。
段階ゲートの実データ評価はソルバー実装後なので、ここでは機構と mock/実モデル試験まで。

## 1. 台帳・文書(Git 不入り部分)

- [x] docs/roadmap.md: S1〜S10 段階表(機能/文献ID/データ/テスト/比較量/合格条件/次条件/失敗方針)
- [x] docs/criteria_review.md: 一括レビュー表(項目・根拠導出・空の承認欄)
- [x] criteria draft 充実: nasa_tmr_bump3d(force_convergence 実測からの導出案)/ 新規
      spleen_c1・su2_aachen・gpps_dturbine・numerical_verification.toml / ls89 は blocked 理由更新
- [x] su2_aachen README: ゾーン実在マーカー実測と作業用設定方針(原典不変・不明点は不明と記録)
- [x] docs/autonomy_workflow.md 改訂(人間介入は例外時のみ。境界は維持)
- [x] STATUS.md 更新(§1 古い PENDING 解消・§3/§4 新状態)

## 2. loopctl 実装(TDD。programs/tools/autonomy/)

- [x] registry+state: stages.toml 読込み・state.json 原子更新・schema_version
- [x] execute: bwrap+rlimit+timeout+killpg(孫終了の実測。テスト値)
- [x] decision: 分類/連続失敗/同一シグネチャ/進展なし/上限。停止語彙
- [x] gate 統合(run_validation JSON overall)+criteria ゲート(draft→blocked)
- [x] sync: tasks.md ⇄ prd.json(ralph スキーマ。ゲート合格後のみチェック確定)
- [x] restore: reset --hard+tree hash+ゲート再実行一致(一時リポジトリ実測)
- [x] 中断再開・重複実行防止・awaiting_human 解除手順
- [x] 実行ログ results/loop/<UTC>/ と summary.md

## 3. シナリオ試験(ユーザー要求 §7 に対応)

- [x] 正常完了→次タスク / 意図的テスト失敗で段階移行しない(以上は状態機械 mock 試験)
- [x] 原因調査→修正→再検証の模擬(FAIL→修正コミット→PASS の往復)
- [x] 未承認基準・データ不足で対象タスクブロック
- [x] 連続失敗/進展なし/時間超過停止
- [x] 中断・再開で重複実行なし
- [x] 禁止領域書き込み拒否(bwrap 実測。criteria RO・リポジトリ外)
- [x] 子プロセス終了(孫まで。bwrap 無し+setsid の残留限界も実測)
- [x] Git 復旧後 内容とテスト結果一致
- [x] 実モデル試験(opencode run 単発、Strata 既存利用)を**別枠記録**で実施・証拠保存
      (results/loop_model_test/20261105T113907Z/)

## 4. 試験→本番の橋渡し

- [x] stages.toml の settings は試験値。本番候補(格子/ソルバー依存)は空+tbd 明記
- [x] ライブラリの最終状態をフルパイプラインで確認(run_validation pass_with_skips 確認)
- [x] 最終報告(基盤/模擬ループ/ralph 未確認点/第一段階の資料/例外時の呼び出し範囲)

## 5. 開始前レビュー指摘の修正(ユーザー指摘 4 点+権限分離)

- [x] 依存段階の実行拒否: 依存が 1 つでも未 pass なら run 拒否(試行カウントも増えない)
- [x] 開始許可と人間判断解除の保護: allow_real_run + start_granted の二重ゲート。
      secret は人間鍵ファイル(リポジトリ外)+環境変数経由。平文鍵を state/ログに残さない
- [x] S1 固有条件: criteria/mesh_io.toml(閾値なし・厳密条件 P1〜P5)を S1 が参照
- [x] 実装を含む復旧点: ゲート合格コミットは git add -A(実装込み)。verified_diff 記録。
      restore 後 byte 一致を実測。dirty ツリーでは実行自体を拒否
- [x] worker/制御・検証の権限分離: worker は bwrap 強制(use_bwrap 廃止)。ゲートは
      ホスト実行。bwrap 内の opencode 動作に必要な RW ディレクトリを worker_rw_dirs に列挙(実測)
- [x] 回帰テスト追加(各修正に対応する試験)+全試験 green+クリーンコミット状態で再検証

## 6. レビュー指摘 3 点の追加修正(2026-11-06)

- [x] 1. 開始許可チェックの迂回防止: コマンド名判定を廃止し、本番実行入口(run)自体を
      allow_real_run+start_granted の許可ゲート化(名称非依存)。run(本番)/mock(試験)を
      明確に分離し、mock は mock_only=true のレジストリでのみ動作=本番の回避経路にしない。
      record/summary に mode を記録(試験実測)
- [x] 2. 人間鍵の隔離: 鍵ファイルの親ディレクトリを沙箱内 tmpfs マスク(中身が見えない)。
      worker の環境変数は WORKER_ENV_KEYS 許可リストのみ(RANS_HUMAN_KEY を継承しない)。
      ダミー鍵で読取り拒否・変数不在を実測。秘密値は表示・ログ保存しない
- [x] 3. worker の書換え防止: RW は settings.worker_rw_dirs 列挙先のみ。信頼テスト・
      ハーネスの既存ファイルは個別 RO ピン(マウント点で unlink も不可)。criteria は
      ディレクトリごと RO 上書き。新規テスト作成は可能。制御(gate.sh/stages.toml/
      state.json)は RW 列挙外=読取専用であることを試験実測
- [x] 用語統一(「目录」→「ディレクトリ」)と docs/autonomy_workflow.md・openspec 成果物更新
- [x] 回帰試験全面刷新(57 passed)+クリーン tip でフルパイプライン再検証(dirty=false 証拠)
