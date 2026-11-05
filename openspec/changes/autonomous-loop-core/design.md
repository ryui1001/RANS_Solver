# Design: autonomous-loop-core

## 1. 構成

```
programs/tools/autonomy/
  __init__.py
  loopctl.py      # argparse サブコマンド: init / status / next / run / restore / human /
                  # grant-start / export-prd
  registry.py     # stages.toml 読込み(段階定義・settings。worker_rw_dirs 含む)
  state.py        # results/loop/state.json の原子な load/save(dataclass・schema_version)
  gate.py         # ゲート実行(run_validation.sh 相当コマンド)と run.json の overall 解釈
  execute.py      # run_worker(bwrap 強制:root RO/repo RW/列挙 RW/criteria RO/pidns+rlimit+
                  # タイムアウト+killpg)/ run_gate(信頼側のホスト実行)。無効化フラグなし
  decision.py     # 結果分類(pass/fail/skip/blocked/awaiting_human)・連続/同一失敗・進展なし
  sync.py         # openspec tasks.md ⇄ ralph prd.json(US-xxx/passes/dependsOn)
  stages.toml     # 段階レジストリ S1〜S10(settings=試験値上限。本番値は人間承認待ち)
programs/tools/scripts/loop_ctl.sh   # run_validation.sh と同じ薄さのラッパ
```

実行主体(worker)は差し替え可能:
- `mock`: 試験用コマンド模板(`{task}` 等展開)。状態機械テストは全てこれ。
- `ralph`: `ralph-tui run --prd <prd.json> --tracker json --agent opencode --headless
  --sandbox=bwrap`(※`--no-network` は Strata 到達不可のため**付けない**。build するだけ
  で実実行は人間の開始許可まで禁止)。
- `opencode1`: `opencode run`(単発)。実モデル配線の検証のみで使う。

## 2. 状態(単一の機械状態)

`results/loop/state.json`:

```json
{
  "schema_version": 1,
  "start_granted": false,
  "stages": {
    "S1": {"title": "...", "depends_on": [], "criteria_files": [],
            "change": "", "status": "planned|in_progress|pass|blocked|awaiting_human",
            "reason": "", "last_verified_commit": "", "verified_tree": "",
            "verified_diff": "", "gate_expected": "",
            "tasks": [{"id": "S1-T1", "title": "...", "status": "unchecked|pass|fail",
                       "attempts": 0, "last_exit": null, "last_signature": "",
                       "best_metric": null, "no_progress_streak": 0}]}
  },
  "stopped": {"reason": "", "note": ""},
  "decisions": [{"text": "...", "by": "...", "key_sha256": "...", "utc": "..."}],
  "counters": {"iterations": 0}
}
```

- タスクの**正本は openspec/changes/<change>/tasks.md のチェックボックス**。state.json は
  試行回数・シグネチャ・メトリクス等の機械カウンタの台帳であり、チェックは「ゲート検証
  合格後だけ」loopctl が反映する(`run` 内)。ralph の prd.json `passes` は候補状態。
- `stage.status=pass` の確定条件: 全タスク pass かつ stage.criteria_files の全 TOML が
  approved+承認メタ完全+ハッシュ一致(criteria_lint と同じ規則)。1 つでも draft なら
  `blocked(reason=criteria 未承認)`。データ不足は registry の data_ready=false → blocked。
- `blocked`/`awaiting_human` の段階があっても、依存しない他段階は `next` が選べる
  (依存グラフで独立なら継続)。

## 3. run(1 タスクの実行)

1. 実行前ガード(いずれも拒否・試行カウントなし): 停止中 / task・stage が pass 済み /
   **depends_on の段階が 1 つでも未 pass** / `git status --porcelain` が非空(クリーン
   状態でないと復旧点の再現性が保証できないため)。
2. 実 worker(ralph-tui/opencode 起動)は allow_real_run=true **かつ** start_granted
   (人間が鍵で grant-start)まで拒否。secret 照合なしに AI では解除不能。
3. worker を execute.run_worker で起動(**常に**サンドボックス化):
   - bwrap: `--die-with-parent --unshare-pid --ro-bind / /` + `--bind <repo>` +
     settings.worker_rw_dirs を `--bind` + criteria を `--ro-bind` で上書き +
     `--dev /dev --proc /proc`(net は**共有**=Strata 維持。外部通信遮断は強制できない
     ことを docs に明記済みのまま)
   - `preexec`: RLIMIT_CPU/AS/FSIZE(試験値は stages.toml settings。本番値は TBD)
   - `start_new_session=True`。経過時間超過で `killpg`(bwrap 経由なら pidns ごと消え、
     setsid で逃げた孫も終端することを試験で実測)
4. worker exit≠0 → fail。判定を decision.py で分類し state 更新(試行+1、シグネチャ
   =正規化ログ末尾の sha256。同一シグネチャの連続=identical_failure、連続失敗
   上限、メトリクス改善>eps なし継続=no_progress、全体反復上限=budget_exhausted)。
5. worker exit 0 → gate(run_validation 相当)を**ホストで**実行(execute.run_gate。
   検証系は信頼側なので包まない=権限分離)。overall=fail → タスク fail(同上)。
   gate pass → tasks.md のチェックを loopctl が反映し、**実装込みで `git add -A` +
   commit**(verified_diff/verified_tree 記録)。全タスク pass+criteria 承認済なら
   stage pass。ゲート比較結果(pass_with_skips 等)も記録。
6. 全実行を `results/loop/<UTC>/`(コマンド・終了コード・stdout/stderr・判定 JSON・
   状態スナップショット)へ保存。summary.md を更新。

## 4. restore(Git 復旧)

`loopctl restore <stage>`: `git reset --hard <last_verified_commit>` → porcelain 空と
tree hash 一致(verified_tree)を確認 → ゲート再実行 → 保存済み期待 overall(gate_expected)
と一致しなければ fail 報告(黙って続行しない)。復旧点は git add -A コミットなので
**実装ファイルを必ず含み**、byte 一致で戻ることを試験で実測。試験は一時独立
リポジトリで実施し、本体履歴は使わない。

## 4b. 開始許可と人間鍵(AI が代行できない部分)

- 鍵ファイルはリポジトリ外(`~/.config/rans/human.key`。`secret=`/`by=` 行)。
  secret は CLI 引数にせず環境変数(RANS_HUMAN_KEY)経由で読む。
- `grant-start --confirm`: 照合成功時のみ state.start_granted=true(1 回のみ・取消不可)。
- `human --decision ...`: 同じ鍵照合で awaiting_human を解除。decisions には
  by と鍵内容の sha256(key_sha256)だけを記録し、平文鍵は state/ログに出ない。

## 5. OpenSpec ⇄ Ralph 同期

- `sync-prd --stage S1`: stage.change の tasks.md(「## 実装タスク」下の `- [ ] ID: 題名`)を
  解析し ralph json tracker 形式 prd.json を生成(userStories[].{id,title,description,
  acceptanceCriteria,priority,passes,dependsOn})。prd は results/loop/ 配下に置く
  (Git 不入り)。正本は常に tasks.md。
- ralph は自分の prd.json の passes を反転するが、**loopctl は gate 合格前の passes を
  pass にしない**。gate fail ならタスクは fail のまま。
- `ralph-tui resume --force` 等の状態破棄はループ側から呼ばない。

## 6. 停止理由の語彙(区別必須)

`completed` / `identical_failure(同一失敗連続)` / `consecutive_failures` / `no_progress` /
`timeout(経過時間連続)` / `budget_exhausted(全体反復)` / `awaiting_human(人間判断待ち)`。
awaiting_human からは `loopctl human --decision ...`(鍵の secret 照合付き)で人間が
解除するまで run 不可。

## 7. 既知の限界(隠さない)

- 実行 UID と AI が同一であるため、基準・承認・状態ファイルの改変は**技術的には可能**。
  保護は「検出+ゲート+コミット分離+人間承認」の多重であり、強制ではない(criteria
  README「保護の限界」同旨。外部配置は人間判断待ちのまま)。
- ネットワーク: Strata(127.0.0.1:8080)維持のため net は共有。外部遮断は強制不可。
  localhost 疎通成功を外部通信制限の証拠と混同しない(isolation_bwrap.sh §5/6 の記録)。
- ralph 実経路(`ralph-tui run`)は未実行。確認済みは doctor/health・CLI 実在・prd.json
  スキーマ(ソース実測)。実経路の初回適用は人間の開始許可後。
