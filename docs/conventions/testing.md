# テスト規約(RANS_Solver)

## 階層

| 層 | 場所 | 内容 | 実行タイミング |
|---|---|---|---|
| 単位テスト | `programs/tests/unit/`(C++)、`programs/tests/verification/test_*.py` | 関数・スキーム単体の数値的正しさ | 変更ごとに |
| 回帰テスト | `programs/tests/regression/` | 既知解との比較、golden データ照合 | マージ前に毎回 |
| 検証研究 | `programs/tests/verification/` | 収束位数検査、manufactured solution、ベンチとの比較レポート | 機能追加時 |

## 原則

1. **数値検証の順序を守る**: 0次→1次→設計次数の収束確認、単一パッチテスト、
   保存量のドリフト確認の順で根拠を増やす。次数確認なしに高次化しない。
2. **テスト可能単位で設計する**: 通量関数・状態方程式・ limiter・幾何演算は
   ソルバループから独立してテストできる境界に分離する。
3. **許容誤差は根拠を書く**: 各アサートの tolerance には基準(マシン epsilon の何倍、
   収束残差の何桁)をコメントで残す。暗黙の「だいたい合う」は禁止。
4. **失敗したバグは必ず再現テスト化**する(Superpowers systematic-debugging の流れ)。
5. golden データの更新は意図的な変更のコミットと同じコミットで行い、
   コミットメッセージに理由を書く。

## 実行コマンド(環境導入後)

```bash
cmake --build build && ctest --test-dir build --output-on-failure   # C++
uv run pytest programs/tests/verification -q                           # Python
uvx ruff check programs/tools/ && uvx clang-format --dry-run -Werror $(git ls-files '*.cpp' '*.hpp' | head)
```

## CI(将来)

リモート公開時に GitHub Actions 等を検討。ローカルでも同じコマンドが通ることを常に保つ。
