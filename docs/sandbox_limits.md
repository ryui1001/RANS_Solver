# 隔離と資源制限の実測記録(A3)

対応手順: `docs/setup/phase2_completion_procedure.md` A3 / 実施: 2026-11-03
再現スクリプト: `tools/scripts/sandbox/isolation_bwrap.sh`, `tools/scripts/sandbox/resource_limits.sh`,
`tools/scripts/sandbox/loop_stop_demo.py`
測定ログ: `results/sandbox/20261103T050000Z/`(gitignore 済み。要点は本書にも記載)

## 1. ツールの実測対応状況(推測の設定キーは書かない)

| ツール | バージョン | 確認方法 | 確認できた対応 |
|---|---|---|---|
| bwrap (bubblewrap) | 0.11.1 | `bwrap --version` | `--ro-bind`, `--bind`, `--tmpfs`, `--unshare-net`, `--dev` 等の mount 制御 |
| ralph-tui | 0.12.0 (bun 1.4.4) | `ralph-tui run --help`, `config show` | CLI フラグ: `--sandbox`(auto) / `--sandbox=bwrap` / `--sandbox=sandbox-exec` / `--no-sandbox` / `--no-network` / `--parallel [N]`(既定 workers 3) |
| ralph-tui 設定ファイル | — | `ralph-tui config show`(`~/.config/ralph-tui/config.toml` 不在) | 既定値は defaultAgent=claude, defaultTracker=beads-bv, maxIterations=10, iterationDelay=1000, outputDir=.ralph-output のみ。**サンドボックス関連の設定キーは既定に存在しない**ため、本書では CLI フラグのみを記載する |

Ralph のヘルプ・公式資料・既存設定を確認済み。存在が確認できない設定キー(例: 設定
ファイルからの bwrap 追加引数)は記載しない。

## 2. 書き込み/読取/ネットワーク/子プロセス/実判定のポリシー(bwrap 適用形)

| 領域 | 方針 | 実装 |
|---|---|---|
| リポジトリ(ワークツリー + `.git`) | 書き込み可(コミット運用を許可として維持) | `--ro-bind / /` の後、`--bind <repo> <repo>` で上書き |
| `tests/criteria/`(基準と承認レコード) | **読み取り専用を強制** ← プロジェクト内の追加保護 | repo の RW bind の後に `--ro-bind <repo>/tests/criteria <repo>/tests/criteria` を重ねる |
| リポジトリ外(/home 等) | 書き込み拒否 | ルートを `--ro-bind` |
| /tmp | 必要最小限のみ。隔離型は `--tmpfs /tmp` | 内側での書き込みは外側に非可視(実測 §3-2) |
| ネットワーク | Strata(127.0.0.1:8080)の最小限通信のみ許可。外部遮断は `--unshare-net` | 全遮断と localhost 許可の 2 モードを実測(§3-5/6) |
| 承認原本(基準承認の記録) | リポジトリ内の criteria は RO 強制のみ。承認原本のリポジトリ外配置は人間作業(H4)で実施予定 — 現状 AI も criteria を書ける点は運用上の約束で保護(`criteria/README.md` の「保護の限界」参照) | bwrap RO bind + `tools/scripts/check_criteria_change.sh` の二重下検査 |
| 子プロセス | タイムアウト時は `trap "kill 0"`/グループ kill。setsid で逃した子は残留する(実測 §4-3a) | 孤児化するsetsid 実行は使わない運用 |

## 3. bwrap 隔離の実測(isolation_bwrap.sh / PASS 6/6)

| # | 試験 | 結果 |
|---|---|---|
| 1 | ro-bind 直下への書き込み拒否 | PASS `Read-only file system` |
| 2 | tmpfs 隔離(内側の書き込みは外側に非可視、外側 md5 不変) | PASS |
| 3 | リポジトリへの --bind 書き込み許可 | PASS |
| 4 | `tests/criteria/` を RO bind で上書き → 書き込み拒否 | PASS `Read-only file system` |
| 5 | `--unshare-net` で Strata への接続も遮断(`Failed to connect`) | PASS |
| 6 | ネット共有のままで Strata localhost HTTP 200(最小限通信) | PASS |

## 4. 資源制限の実測(resource_limits.sh / PASS 7/7)

| # | 試験 | 設定 | 結果 |
|---|---|---|---|
| 1 | CPU 時間 | `ulimit -t 1` 秒 | PASS(ビジーループ SIGKILL rc=137) |
| 2 | 経過時間 | `timeout 3` 秒 | PASS(sleep 100 rc=124) |
| 3a | 子プロセスの失敗パターン | setsid で別セッションに逃した子 + trap 無し | PASS(孤児が残留 = 対策必須を確認) |
| 3b | setsid 無しの孫 | trap 無し | PASS(この環境の timeout はグループごと終端するが、setsid 逃しは拾わない) |
| 4 | 子プロセス終了の対処 | `trap "kill 0"`(プロセスグループ終端) | PASS(子含むグループ全終端) |
| 5 | RAM | `ulimit -v 300000` KB | PASS(超大配列割当が MemoryError rc=1) |
| 6 | 並列数(コア拘束) | `taskset -c 0` | PASS(1重=0.32s, 4重=1.23s, 比=3.85 ≒ 4 = 単コア拘束) |


### 試験用上限値と CFD 本番値の区別

| 項目 | 小規模試験用値(本書) | CFD 本番値 |
|---|---|---|
| CPU 時間 | `ulimit -t 1` 秒 | **未設定**。格子・スキーム依存。導入は H4 のレビュー対象 |
| 経過時間 | `timeout 3〜10` 秒 | 未設定(同上) |
| RAM | `ulimit -v 300MB` | 未設定(GPU 45GB×2 の既存使用もあり、CPU 側で管理) |
| 並列数 | `taskset -c 0`(1 コア) | 未設定(想定: 複数 MPI ランク/OMP スレッド数) |
| 反復上限 | ループ模擬 10 反復(ralph 既定 maxIterations=10) | 未設定 |

## 5. 停止機構の模擬試験(loop_stop_demo.py / 4 シナリオ全期待どおり)

進展の定義: 暫定最良指標からの改善 > eps(0.1) を「進展」とみなし、
window(4 反)連続の非改善で no_progress。

| シナリオ | 停止理由 | 反復数 |
|---|---|---|
| 毎反復改善(10→8→…→-8) | `max_iterations` | 10(上限到達) |
| 常に失敗 | `consecutive_failures` | 3 |
| 常に 2 秒超過 | `timeout_consecutive` | 3 |
| 安定成功(値不変) | `no_progress` | 5(非改善 4 反連続で停止) |

安定成功の反復でも no_progress が先に反応した(=反復上限より進展検知が有効)。
停止理由・再試行回数は JSON 形式で保存(`loop_stop_demo.json`):
`retry_counts` に連続失敗・タイムアウトの実測回数が入る。

### 過誤の記録(隠さない教育記録)

初回の孤児テストでは `yes > file` を孤児化し、**/tmp に最大 39GB 追記した**
(ディスク quota により自動停止、派生事故はなし)。以降、孤児検出は
cmdline に `orphan_child.py` が残る python 子プロセス(sleep 15 で自然終了)へ
書き換え済み(`resource_limits.sh` 現行版)。孤児テストには書き込み系子
プロセスを使わない方針を採用。

## 6. Strata と GPU

- Strata(LLM)は `127.0.0.1:8080` のみ待受け(ss 確認)、`GET /v1/models` → 200。
- GPU モデルの追加なし。nvidia-smi: 各 GPU 44.7GB / 44.6GB 使用(既存負荷そのまま)。
- 模擬処理は CPU のみ(bwrap + ulimit + 子プロセスの python/bash)で実施。

## 7. Ralph 自身へのサンドボックス適用(非破壊診断のみ)

| 確認 | 方法 | 結果 |
|---|---|---|
| エージェント配線 | `ralph-tui doctor --agent opencode` | HEALTHY(opencode CLI v2.2.3 検出、preflight 応答 2295ms、API 変数フィルタ動作) |
| サンドボックス適用 | `ralph-tui run --sandbox=bwrap --no-network` | **NOT RUN** — `run` の実行は H6(最終承認)待ちの隠された制約。実走での適用確認は PENDING |

外部ラッパー(bwrap 直接実行)での隔離試験と Ralph 自身への適用確認は別物であり、
前者は §3〜5 のとおり実施済み、後者は `run` の初回実行時(H6 承認後)に
`--sandbox=bwrap` の採用を明示的に指定して実施すること。

## 8. 判断の要点

- 書き込み拒否・tmpfs 隔離・net 遮断・criteria RO 強制・CPU/時刻/RAM/並列/子プロセス
  の各停止条件は、プロジェクト内スクリプトで実測・再現可能。
- 判定値の妥当性は手順どおり小規模値のみ。CFD 本番値(A4/A9 段階で設計)は
  H4 承認待ち。
- Ralph 自身の運用は `--sandbox=bwrap` + `--no-network` を初回 run 時に明示指定
  する方針とし、その適用確認は PENDING のまま(今回は非破壊診断のみ)。
