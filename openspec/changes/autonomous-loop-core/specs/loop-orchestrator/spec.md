# loop-orchestrator — spec delta

## ADDED Requirements

### Requirement: 段階・タスク・依存を機械状態として扱う
オーケストレーターは段階レジストリ(S1〜S10 と依存グラフ)と openspec tasks.md(正本)から
状態を作り、各タスクを pass / fail / skip(未実行=依存未達) / blocked(基準未承認・データ
不足) / awaiting_human(人間判断待ち) として区別して保存する。1 段階の不足は、非依存の
他段階を実行可能にする(不足を理由に独立段階を止めない)。

#### Scenario: 基準未承認の段階は blocked で他は進む
- WHEN S6 の criteria が draft のまま
- THEN S6 は blocked(reason=criteria 未承認)となり run は拒否されるが、依存しない S1 は選択・実行できる

### Requirement: 失敗検知と停止理由を区別する
連続失敗回数・同一失敗シグネチャの繰り返し・進展なし(メトリクス改善>eps なしの連続)・
タスク経過時間・全体反復/時間上限で停止し、停止理由を分類して保存する。上限値は設定可能
とし、試験値と本番候補を区別して記録する。「コミット数・変更ファイル数」だけを進展と
判定しない。

#### Scenario: 同一失敗の繰り返しで停止
- WHEN 同じシグネチャの失敗が max_attempts 回続く
- THEN ループは停止し stopped.reason=max_attempts(識別子つき)が残り、以後 run は拒否する

### Requirement: 停止と人間判断待ちの区別・自動再開禁止
停止時は 通常の完了 / 資源上限 / 失敗 / 人間判断待ち を区別して保存する。awaiting_human
からは人間が状態へ判断を記録するまで run/next を拒否する(勝手に再開しない)。

#### Scenario: awaiting_human から自動再開しない
- WHEN 停止理由が awaiting_human の状態で run を実行する
- THEN 実行されず、拒否理由がログに残る

### Requirement: 子プロセスを含めて停止する
タイムアウト時、worker プロセスグループ(孫を含む)を終端できることを実測で示す。
setsid で逃げた子を放置しない。試験は書き込み系の子プロセスを使わない。

#### Scenario: 孫プロセスまで終了する
- WHEN タイムアウトする worker が子・孫を残して起動されている
- THEN killpg 後に該当プロセスが存在せず、その確認ログが残る

### Requirement: 中断後の再開と重複実行防止
状態ファイルから再開でき、pass 済みタスクは再実行しない(実行コマンド・コミット sha で
検証可能にする)。状態スナップショットと実行ログを results/loop/ に保存する。

#### Scenario: pass 済みタスクは再実行しない
- WHEN 既に pass のタスクへ run を向ける
- THEN 拒否され、ログに拒否理由が残る

### Requirement: 最後の下調べで検証済み Git 状態へ復旧する
restore は last_verified_commit へ戻し、ツリー内容一致とゲート再実行結果の一致(保存済み
期待値と同一)を実測で確認する。一致しなければ fail として報告する。

#### Scenario: 破損コミットから復旧して一致する
- WHEN 一時リポジトリで失敗変更をコミット後に restore する
- THEN 内容ハッシュとテスト結果が復旧時点の記録と一致する

### Requirement: OpenSpec を正本として Ralph と同期する
tasks.md(正本)から ralph json tracker の prd.json を生成し、ralph 側の passes は候補状態
として扱う。チェック確定はゲート検証合格後だけに行う。実行コマンド・結果・判断根拠を
保存する。ralph 自体の run 実行は人間の開始許可まで行わない。

#### Scenario: ゲート不合格ならチェックを入れない
- WHEN worker が完了を報告してもゲート overall=fail
- THEN タスクは fail のままであり、チェックボックスは更新されない
