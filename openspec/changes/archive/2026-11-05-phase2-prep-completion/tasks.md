# Tasks: phase2-prep-completion

状態の唯一の情報源は STATUS.md。本 tasks は A1〜A9 の実施記録の対応表
(チェック=実施済み、証拠コミット/ログ付き)。次フェーズへ移すものは理由つきで未完のまま残す。

## A1 既存成果の固定と仕様化

- [x] Git状態・コミット記録(9c43947 までローカル main。push 未実施=人間判断待ち)
- [x] AGENTS/OpenCode/Superpowers/OpenSpec 構成確認(コミット 48a48bd/f167eff、skills 7+5 本)
- [x] OpenSpec へ本変更仕様作成(f167eff。Superpowers フロー運用は autonomy_workflow.md)
- [x] 規則の重複・矛盾整理・AI自己承認禁止(2118ef4。criteria/README.md 承認手順)
- [x] 境界明記(AGENTS.md 原則版。本変更 proposal「Boundaries」)

## A2 検証ハーネスと基準保護の補修

- [x] overall を steps+checks 両方から計算(validation_runner.py compute_overall。cc31a61)
- [x] exit 2 の一律 skip 化禁止(SKIP マーカー方式。同上)
- [x] build 失敗時に古い build/ を証拠化しない(requires 依存ゲート。同上)
- [x] criteria TOML 検査・承認メタデータ必須・ハッシュ照合(ba4c7e7)
- [x] 基準変更検査をパイプライン接続(criteria_change step。差分取得失敗=fail 化)
- [x] 回帰テスト(test_criteria_lint.py・test_validation_runner.py で壊し入力系)
- [x] 生ログ保存(results/validation/<run_id>/ JSON/CSV/MD)
- [x] 人間管理領域配置は設計のみ提示(外部配置自体は人間=現状 H 待ち。保護は運用上の
      約束+検出自体である点は README「保護の限界」に明記済み)

## A3 隔離・資源制限の実測

- [x] Ralph 実在機能確認(run --help/config show で --sandbox=bwrap/--no-network 確認。
      推測キー不使用。sandbox_limits.md §1)
- [x] 書き込み/読取/ネット/子プロセス/Git/criteria RO の実測(isolation_bwrap.sh PASS 6/6、
      results/sandbox/20261103T050000Z)
- [x] CPU/経過/RAM/並列/子プロセス終了の実測(resource_limits.sh PASS 7/7。試験値と
      本番値の区別表 sandbox_limits.md §4)
- [x] タイムアウト/連続失敗/進展なし/上限の停止実演(loop_stop_demo.py 4 シナリオ。
      ただし**デモスクリプト段階。共通機構の実装は次フェーズへ**、孤児テスト過誤記録含む)
- [x] Strata localhost 疎通と追加起動なし(ss/curl 実測。GPU モデル追加なし)
- [x] Ralph 非破壊診断のみ(doctor HEALTHY。run 未実行=PENDING 明記)

## A4 C++/ツール連携/復旧の証拠

- [x] スモーク C++20 をプロジェクト内へ(programs/tests/smoke/。空 build から CMake/CTest)
- [x] clang-format/clang-tidy 正常系+違反検出実走(results/toolchain/*/format_violation.log 等)
- [x] OpenCode+Strata 実モデル模擬タスク(strata_task.log: 読取り→書込み→shell 検証。
      HTTP 200 実測とツール操作を分離記録)
- [x] OpenSpec 変更作成・検証フロー確認(openspec validate。本変更が実例)
- [ ] Git 復旧(コミット→失敗変更→復旧→内容一致)の独立リポジトリ試験 — **未実施。
      loopctl の restore 実装として phase3-loop-core へ移す**(デモ段階のまま実装なし)
- [x] 模擬タスクの記録関連づけ(コミット 287b564/d227f90 とログ)

## A5/A6 文献とベンチマーク台帳

- [x] 文献 001〜024 書誌+主題対応表(knowledge/README.md。未入手 4 件は STATUS.md §2)
- [x] 5 ベンチマーク台帳 13 項目再整理+h1〜h5 訂正(nasa_tmr bump3d 正訂正・GPPS 受領
      フォーム化・SPLEEN 内容確認・Aachen DOI 訂正・LS89 静止 2 次元化)
- [x] CHECKSUMS 実測照合 67/67 OK・生データ Git 不入り継続

## A7 GPPS/スキル

- [x] GPPS 公開情報のみでの比較量・受領/環境指定チェックリスト(gpps README。読解は
      後の人間の明示許可で完了済み=STATUS.md §1)
- [x] 6 領域スキルと既存 7 本の対応整理(ee5cd62)

## A8/A9 ワークフロー統一と報告

- [x] AGENTS/スキル/台帳/criteria/architecture の矛盾整理(2118ef4・bcab9a3)
- [x] readiness_report 15 項目は**廃止し STATUS.md 集約で代替**(c12b447。旧形式への
      再作成は行わない=人間の運用変更指示を優先)
- [x] human_actions は STATUS.md §4 人間待ち表で代替(旧 readiness 系ファイルは削除済み)
