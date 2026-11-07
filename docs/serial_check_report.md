# 直列接続確認 — PASS（2026-11-07）

実Ralph＋既存Strata/Qwenの直列経路で、生成→独立検証→バックアップ→push→次タスクを確認した。
対象は使い捨てのC++20プログラムと架空の2段階。S1メッシュ実装・数値合格とは区別する。

| 試験 | 結果 |
|---|---|
| 実Qwenで2つの模擬段階を直列実行 | PASS。両方の独立コンパイル・実行検証、バックアップ、pushが成功 |
| 実使用モデル | 2 workerとも専用DBでStrata/Qwenのみ。クラウド呼出しなし |
| バックアップ成功後だけpush | PASS。ローカルbare remoteの受信hookがbackup receiptとcommit一致を照合 |
| 前段の転送成功後だけ次段階 | PASS。RalphのdependsOnにより、前段完了後だけ後段を起動 |
| 検証FAIL／PENDING | 両方で完了を拒否。pushなし、次段階なし |
| バックアップ失敗／push失敗 | 両方で完了を拒否。次段階なし |
| worker時間超過 | 停止し、次段階なし |
| 単体試験 | 13 passed。必要check不足・重複・失敗・pending、変更範囲外、結果パスのsymlink、S10を拒否 |

## 接続方法

Ralphがタスクの順序・依存を管理する。`ralph_local_worker.py` が実ツールをbwrap内で実行し、
worker終了後に別の隔離プロセスで信頼側の検証を実行する。
`serial_completion.py` は必要な全checkのpassを確認し、許可された変更だけをコミットして
`stage_finish.py` を呼ぶ。バックアップ・pushの両方が成功してからRalphへCOMPLETEを返す。
Ralphの終了コード0、モデルの完了宣言、PRDのpassesだけでは合格としない。
独自のタスクスケジューラ・人間鍵は追加していない。

制御用ディレクトリ、Git、STATUS、規則はworker内でRO。独立検証はモデルとは別の
clientディレクトリに証拠を書く。モデルが作ったsymlinkをホスト側の結果保存先として辿らない。

## 証拠

- 集約: `state/serial_workflow_readiness.json`
- 実Qwenの一巡: `state/ralph-local-smoke/workflow-_rgccgli-home/summary.json`
- 実Qwenの専用DB・実モデル監査: `state/ralph-local-clients/174397c02e8ec9d7/runs/`
- 失敗5条件: `state/serial_workflow_failure_checks.json`
- 最終版の模擬一巡: `state/ralph-local-smoke/workflow-awp304qi-home/summary.json`

再現コマンド:

```bash
python3 serial_workflow_check.py --case success --backend qwen
python3 serial_workflow_check.py --case gate_fail
python3 serial_workflow_check.py --case pending
python3 serial_workflow_check.py --case backup_fail
python3 serial_workflow_check.py --case push_fail
python3 serial_workflow_check.py --case timeout
python3 -m unittest -v test_serial_completion.SerialCompletionTests test_stage_finish.StageFinishTests test_ralph_compat.CompatibilityTests
```

## 適用範囲

直列の接続試験は完了。無料枠の回復・3モデル並列はS1直列着手の条件にしない。
S1開始時は、実際のタスク・承認済みmesh_io基準に対応した検証・必要入力を設定し、
同じ完了フックを適用する。ここで使ったsource_exact等のスモーク条件をS1の合格条件に流用しない。
現在のworker入口は環境試験用ディレクトリに限定したままで、`run.toml`もfalseを維持。
今回の指示は確認作業のため、S1実装の開始許可へ読み替えない。追加の手動鍵操作は不要。

原本datasets・GPPS・事故証拠へのアクセス、GitHubへのpush、Strataの再起動は行っていない。
