# Ralph導入の現状（2026-11-07）

構成・試験・未完了事項の正本は隣接環境の `../local_llm/rans_autonomy/RALPH_SETUP.md`。
Ralph 0.12.0は既存導入を再利用。模擬3並列・マージ、実Qwenの隔離内C++20スモークを確認済み。
指定freeモデルIDは確認できたが空設定の疎通は双方HTTP429。実モデル3並列とは区別する。
モデル振分け・自動直列化・数値ゲート・段階完了フックの本番配線は未完了。
ソルバー実装やS1本番運転は開始していない。旧loopctl・人間鍵は復活させない。

段階完了時の自動pushは人間承認済み。S1/S2等ごとに、検証→resultsバックアップ→
STATUS/docsを含むコミット→push→次段階。raw datasets/resultsはGitへ入れない。
途中コミットはローカルのみ。今回GitHub pushは行っていない。
`stage_finish.py`は段階passとcommit一致・cleanを確認し、バックアップ成功後に非force pushする。
一時ローカルbare remoteで試験済み。本番Ralphへの接続は後続作業。

## 最新の運用指定

当面はRalph＋既存Qwenのみで直列1 worker。無料モデル関連の統合は後回し。
無料2モデルは無効化して保存し、利用回復後も自動で並列運転へ戻さない。
