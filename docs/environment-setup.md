# 開発環境セットアップ記録

最終更新: 2026-10-31

## マシン概要

| 項目 | 値 |
|---|---|
| OS | Ubuntu 26.04.1 LTS (resolute) x86_64 |
| CPU | 48 スレッド |
| RAM | 123 GiB(+無制限スワップ) |
| GPU | NVIDIA RTX A6000 48GB × 2(CUDA 13.2、nvidia 580.117) |
| Python | 3.14.4 + uv 0.9.9 |
| Git | 2.53.0 |

## 導入済み(ユーザー空間・sudo 不要)

| ツール | 場所 | 備考 |
|---|---|---|
| OpenCode CLI 2.2.3 | `~/.local/bin/opencode` | デスクトップ版バイナリのコピー。ローカルLLM(strata)動作確認済 |
| Superpowers V2 | `~/.config/opencode/opencode.jsonc` の plugin | ロード確認済(brainstorming 等17スキル) |
| OpenSpec CLI 1.15.0 | `~/.local/bin/openspec` | オフィシャルインストーラ(ハッシュ検証済) |
| Bun 1.4.4 | `~/.bun/bin` | 公式インストーラ。`~/.bashrc` に PATH 追記済 |
| Ralph TUI 0.12.0 | `~/.cache/.bun/bin/ralph-tui` | `~/.local/bin/` に symlink。`doctor --live` で OpenCode 接続確認済 |
| cmake / ninja / clang-format / clang-tidy (23.x) | `uvx` 経由 | システム導入は下記の承認待ち |

## 導入済み(管理者承認済み・人間が sudo 実行 / 2026-11-02 検証)

| ツール | 検証結果 |
|---|---|
| g++ / gcc 15.2.0, GNU Make 4.4.1 | `g++ --version` OK。C++20 ソートテスト PASS(std::format 可、std::print は C++23 のため不可) |
| gfortran 15.2.0, OpenMPI(mpif90), libhypre-dev | `gfortran --version` / `which mpif90` OK |
| bubblewrap | `bwrap --version` OK(Ralph 等のサンドボックス用) |
| poppler-utils(pdftotext 26.01.0) | 論文テキスト化に使用。`pdftotext -v` OK |

### 検証に使用したスモークテスト(再現手順)

```bash
mkdir -p /tmp/opencode/smoke && cd /tmp/opencode/smoke
# C++20 + CMake + CTest の一連確認(2026-11-02 PASS)
printf 'int main(){return 0;}\n' > main.cpp
cat > CMakeLists.txt <<'EOF'
cmake_minimum_required(VERSION 3.20)
project(smoke CXX)
add_executable(smoke main.cpp)
enable_testing()
add_test(NAME run COMMAND smoke)
EOF
uvx cmake -B build -G "Unix Makefiles" && uvx cmake --build build
uvx --from cmake ctest --test-dir build   # 1/1 Test PASS
```

## 未実施(承認待ちのまま保留)

```bash
# 3. 最新 LLVM ツールチェーン(clang-format/tidy をシステム導入したい場合)
#    uvx で代替済のため必須ではない。必要になるまで保留でよい
sudo mkdir -p /etc/apt/keyrings
sudo wget -O /etc/apt/keyrings/llvm-snapshot.gpg.key https://apt.llvm.org/llvm-snapshot.gpg.key
echo "deb [signed-by=/etc/apt/keyrings/llvm-snapshot.gpg.key] http://apt.llvm.org/resolute/ llvm-toolchain-resolute-23 main" | sudo tee /etc/apt/sources.list.d/llvm.list
sudo apt update && sudo apt install -y clang-23 clangd-23 clang-tidy-23 libclang-23-dev
# 理由: エージェント型 LSP(clangd)は uvx に無。システム clang-format は CI 互換に便利
# 影響: apt ソースを追加し LLVM 23 系を導入。apt update 時に同リポジトリを参照するようになる
```

## 注意事項

- Strata ローカルLLM(`~/デスクトップ/interests/local_llm/scripts/strata-opencode.sh`、
  ポート8080)は起動済み・GPU占有(~45GB×2)。**多重起動しない**。
- OpenCode デスクトップ版は起動時に `~/.config/opencode/opencode.jsonc` を
  新スキーマへ正規化して書き換える。このファイルの手編集はアプリ再起動後に行い、
  変更が保持されていることを確認すること。
- OpenSpec は MCP サーバーを含まない(v1.15.0)。仕様管理は CLI + プロジェクト内
  `openspec/` ディレクトリで行う(`openspec init --tools opencode` 済)。
- Ralph TUI は接続確認のみ。**ループ起動(`ralph-tui run`)は人間の明示的指示まで禁止**。
