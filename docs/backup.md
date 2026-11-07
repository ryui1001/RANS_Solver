# バックアップ方針（2026-11-07）

人間指示: STATUS.mdとdocs/はGit追跡。datasets/とresults/は別のローカル保存先で履歴を残す。
保存先: `/home/inui/ドキュメント/RANS_Solver_Backup/`（所有者のみアクセス）。GitHubへのデータ送信はしない。

## 担当とタイミング

モデルworkerではなく、隔離の外側の `local_llm/rans_autonomy/backup.py` が担当する。

- datasets: 取得ファイルの検証・保存後、同期バックアップを呼ぶ。手動保存もuser serviceが15秒間隔で監視し、2回安定を確認後に反映する。
- 取得処理は `.part` 等へ書き込み、検証後に原本名へrenameする。安定確認だけではダウンロードの完全性は証明しない。
- results: S1/S2…の段階検証合格後に呼ぶ。worker・会話・Ralph個別セッションの終了ではバックアップしない。
- 段階の検証合格→バックアップ完了・照合→段階完了記録→次段階、の順とする。
- 失敗した同期処理の終了コードは非0。取得処理/段階制御はそれを無視して先へ進めない。

## 入口

```bash
# 公開/制限データをローカルへ保存した後、外側の取得処理から呼ぶ
programs/tools/scripts/data_backup.sh datasets
# S段階ごとの検証証拠JSON（stage=S1, status=pass）が揃った後、外側から呼ぶ
programs/tools/scripts/data_backup.sh stage-complete S1 --evidence results/S1/stage_verdict.json
```

`stage_verdict.json`は通常の環境テストではなく、その段階固有の承認基準に対する判定でなければならない。
バックアップスクリプトはstage名とpassを検査するが、科学的妥当性の独立判定器ではない。
段階合格を自己申告のダミーJSONで置き換えない。
Ralphの新しい段階管理はまだ整備前なので、段階完了フックへの接続はRalph整備時に行う。
Ralph/workerのログ等はその段階のresults配下へ保存してからこの入口を呼ぶ。

## 方式・復元

内容アドレス方式で重複を抑え、履歴manifestを保存。削除をバックアップ側へ伝播させない。
新規コピーはコピー後SHA-256を照合。変更のないファイルは既存保管物を再利用する。
保存中に原本が変わったら、完了記録を発行せず次の機会に再試行する。
保管物の自動削除・自動世代間引きはしない。

```bash
python3 ../local_llm/rans_autonomy/backup.py restore /home/inui/ドキュメント/RANS_Solver_Backup/datasets/latest.json /tmp/rans-restored
```

復元先は新規フォルダに限定し、全保管物のSHA-256を検査する。原本へ上書きしない。
過去版はdatasets/snapshots/内のJSONを指定する。
バックアップ先はworkerに共有しない。GPPSも外部送信しない。
同じPCの同じファイルシステム内なので、別ディスク障害対策の複製ではない。

user service: `rans-datasets-backup.service`。ユーザーサービスが稼働している間に監視する。
PC停止・ユーザーサービス停止中の変更は、再起動後の走査で反映する。
監視状況はバックアップ先watch_status.jsonに保存する。
Git追跡の追加だけではGitHubへpushされない。pushは今回実施しない。
