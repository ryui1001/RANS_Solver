# Git ワークフロー(RANS_Solver)

## ブランチ戦略

- `main`: 検証済みの状態。直接コミットは初期フェーズのみ許可。
- 機能開発は `feature/<内容>` ブランチ(または Superpowers の worktree 運用)。
- マージは開発者の承認がある時点でのみ行う。

## コミット

- 1コミット1論理変更。ビルドとテストが通る状態のみをコミットする。
- メッセージ: 英語命令形 50 字以内 + 空行 + 本文(日本語可、何をなぜ変えたか、検証結果)。

```
Add 2nd-order MUSCL reconstruction for convective flux

密度・圧力の限制器を Roe 通量に接続。1D Sod と 2D 渦で
次数確認(pass: 1.93 / 1.97)。spec: reconstruction-muscl
```

- 仕様ID(`spec: <change-name>`)や devlog への参照を本文に含める。

## 禁止事項

- `git push`・リモート作成・公開は開発者の明示的依頼があった時だけ。
- 履歴書き換え(`rebase -i`、`commit --amend` for pushed commits、force push)は原則禁止。
- `.env`、認証情報、バイナリ出力、LLM ログ(会話 JSON 等)はコミットしない。

## タグ

- 検証マイルストーン(例: `v0.1-lin-viz-pass`)には annotated tag を付ける。
