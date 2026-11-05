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
- WHEN 同じシグネチャの失敗が identical_sig_limit 回続く
- THEN ループは停止し stopped.reason=identical_failure が残り、以後 run は拒否する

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

### Requirement: worker と制御・検証側の権限を構造的に分離する(レビュー指摘)
worker コマンドは常に bwrap サンドボックスで実行され(root RO)、書き込みできるのは
設定 worker_rw_dirs に列挙したディレクトリだけである。信頼する検証テスト・ハーネスの
既存ファイルはファイル単位の RO ピン(マウント点なので削除・置換も不可)、criteria
(承認原本)はディレクトリごと RO 上書きで守る。新規テストの作成は許可するが、既存の
信頼検証を削除・置換して合否を壊せない。サンドボックスを無効化する設定項目を存在させ
ない。検証ゲートは信頼側のホストで実行する。隔離の実効性(pidns による孫の終端)と、
ホスト実行の限界(setsid 孫の残留)の双方を実測で示す。

#### Scenario: 無効化手段が存在しない
- WHEN サンドボックスを無効化する設定フラグをリポジトリ内で探す
- THEN そうしたフラグは存在しない — Settings に use_bwrap は無く、試験で hasattr 検証する

#### Scenario: 信頼テストの既存ファイルは削除も置換もできない
- WHEN worker が RW 領域内のピン留め済みテストファイルへ書き込み・rm を試みる
- THEN 両方失敗し、内容もファイル存在も変わらない(新規ファイルの作成は成功する)

### Requirement: 依存段階が未 pass の実行を拒否し、クリーン状態で保証する(レビュー指摘)
run は depends_on の段階が 1 つでも pass でなければ拒否する。加えて作業ツリーが
dirty(git status --porcelain 非空)なら実行を拒否する。ゲート合格コミットは
git add -A で実装変更を tasks.md のチェック反転と同一コミットにし、復旧点が実装を
必ず含むことを verified_diff / verified_tree で検証可能にする。

#### Scenario: 依存を飛ばして実行しない
- WHEN 依存(S1)が未 pass の S2 のタスクへ run を向ける
- THEN 拒否され、試行回数もカウントされない

#### Scenario: 復旧点は実装を含む
- WHEN worker が実装ファイルを変更してタスクが pass する
- THEN 復旧点コミットの verified_diff にそのファイルが現れ、restore 後 byte 一致で戻る

### Requirement: 本番実行入口を名称非依存で許可ゲート化し、模擬入口と分離する(レビュー指摘)
本番 worker の実行入口(`run`)は、allow_real_run=true かつ start_granted が立つまで、
**コマンド名・経路に関係なく**いかなるコマンドも起動しない(bash/env/絶対パス/ラッパー
経由も不可。コマンド名による判定は廃止する)。模擬試験入口(`mock`)は mock_only=true の
試験レジストリでのみ動き、本番レジストリ(mock_only=false)では mock も常に拒否する
=mock を本番許可の回避経路にしない。実行記録には mode(production/mock)を残す。

#### Scenario: 許可前はどんなコマンドも起動しない
- WHEN allow_real_run=false または start_granted=false の状態で run に bash/env/絶対パス/
  ralph-tui のいずれを渡しても
- THEN 拒否され、コマンドは実行されず試行回数もカウントされない

#### Scenario: 本番レジストリでは mock も拒否
- WHEN mock_only=false のレジストリで mock 入口を実行する
- THEN 拒否され、試験コマンドも起動しない

### Requirement: 人間鍵と秘密環境変数を worker から隔離する(レビュー指摘)
人間鍵ファイルの親ディレクトリは worker の沙箱内で tmpfs マスクされ、内容が見えない。
worker へ渡す環境変数は許可リスト(PATH/HOME/XDG_* 等)のみで、RANS_HUMAN_KEY 等の
秘密変数は存在しない状態で走る。ゲート(ホスト実行)は従来の環境を維持する。平文 secret は
状態・ログに残さず、承認者名と鍵内容の sha256 指紋だけを記録する。grant-start / human の
照合は同じ鍵ファイルで行い、AI は代行できない。

#### Scenario: worker から鍵ファイルが読めない
- WHEN worker コマンドで鍵ファイルの cat と ls を試みる
- THEN 失敗し、鍵の内容もファイル名も見えない(tmpfs で空に見える)

#### Scenario: 秘密環境変数が worker に届かない
- WHEN ホスト環境に RANS_HUMAN_KEY が設定された状態で worker を実行し env を出力させる
- THEN worker の環境に変数は存在せず、許可リスト(PATH 等)は届く

