# サードパーティライセンス方針(RANS_Solver)

## 基本方針

- 本体ライセンスは本プロジェクトのライセンス決定まで **未定**(決定前に追加した
  依存は、将来のライセンス選択を拘束しないものに限る)。
- 追加を許可するライセンス: MIT / BSD-2/3-Clause / Apache-2.0 / ISC / Zlib /
  LGPL-2.1+(**動的リンクのみ**、静的リンクは要承認)。
- **原則禁止**: GPL / AGPL / SSPL 等の強いコピーレフト(本体が同じライセンスに
  ならない限り使用しない)。CUDA/NVIDIA 系は再配布条項を確認してから判断する。
- 判断に迷うものは追加せず、devlog に候補・ライセンス・理由を記録して承認を求める。

## 追加手順(必ず順守)

1. `programs/third_party/notices/` に `<ライブラリ名>.md` を作成し、以下を記録する:
   - 正式名称 / バージョン / 配布元 URL(またはコミットハッシュ)
   - ライセンス種別と LICENSE ファイル本文のパス
   - 用途とリンク方法(静的/動的/submodule)
   - 確認した人(エージェント名可)と日付
2. LICENSE / NOTICE ファイルを `programs/third_party/<lib>/licenses/` にそのまま保存する。
3. `programs/third_party/notices/README.md` の一覧表に行を追加する。
4. コミットメッセージは `Add <lib> v<ver> (MIT) for <purpose>` 形式。

## 記録用テンプレート

```markdown
# <library> v<version>

- Upstream: <URL / commit>
- License: <SPDX id>
- Purpose: <何に使うか>
- Linkage: static | dynamic | source | python-dep
- Verified by: <agent|human>, <date>
```

## Python 依存について

`pyproject.toml` の依存は PyPI が正とし、ライセンス確認は追加時に行う。
上記と同じ禁止ライセンスの適用対象とする(記録は `programs/third_party/notices/python.md` に集約)。
