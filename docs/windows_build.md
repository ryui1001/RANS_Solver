# Windows ビルド手順（MSVC ツールチェーン + Ninja）

最終確認: 2026-12-03 / ctest 18/18 合格

Linux（`build.sh` + `uvx cmake` + Unix Makefiles）とは別に、管理者権限不要の
ネイティブ Windows 手順を用意した。WSL は必須ではない。

## 必要なもの

| ツール | 確認済みバージョン | 用途 |
|---|---|---|
| Visual Studio Community 2026（C++ ワークロード） | MSVC 14.51.36231 | Windows SDK / リンカ / CGNS のビルド |
| CMake | 4.4.4 | 構成・ビルド |
| LLVM (clang++) | 23.1.4 | ソルバ本体（MSVC ABI でリンク） |
| Ninja | 1.13.2 | ジェネレータ（`uv tool install ninja`） |
| uv | 0.13.6 | Ninja の導入・Python ツール |

`uv tool install ninja` は `%USERPROFILE%\.local\bin\ninja.exe` を置く。
`uv tool update-shell` でユーザー PATH に追加済み（新しいシェルから有効）。

## 初回セットアップ

```powershell
uv tool install ninja
powershell -NoProfile -ExecutionPolicy Bypass -File programs/tools/scripts/setup_cgns.ps1
```

`setup_cgns.ps1` は CGNS 4.5.0 のソースを `build/CGNS-4.5.0` へ取得し、
ADF のみ・静的・`CGNS_ENABLE_64BIT=ON`（`cgsize_t == int64_t`）で
`build/cgns-bld/src/cgns.lib` を作る。この設定は `docs/s1_design.md` の
既存方針（Linux 版の `libcgns.a` と同等）に合わせている。

## ビルドとテスト

```powershell
powershell -NoProfile -ExecutionPolicy Bypass -File programs/tools/scripts/build.ps1 -Test
```

内部では `vcvars64.bat` を読み、`build/` に対して
`cmake -G Ninja -DCMAKE_BUILD_TYPE=Release` と `cmake --build` を実行し、
`-Test` 指定時に `ctest --output-on-failure` まで走らせる。

この環境では CMake が `C:/Program Files/LLVM/bin/clang++.exe` を自動選択した
（CGNS は MSVC `cl` でビルド。clang は Windows では MSVC ABI なので静的
ライブラリをそのままリンクできる）。OpenMP は clang の `libomp` を使用し、
実行時に `libomp140.x86_64.dll` が必要（LLVM の `bin` はユーザー PATH にある）。

## Windows 向けに入れた変更

- `programs/CMakeLists.txt`
  - CGNS 静的ライブラリ名を `libcgns.a` / `cgns.lib` / `libcgns.lib` から探索
  - `libm` のリンクを非 Windows のみに限定（Windows CRT に独立した libm は無い）
  - `_USE_MATH_DEFINES`（`M_PI`）、`NOMINMAX`、`_CRT_SECURE_NO_WARNINGS` を定義
  - MSVC では `/utf-8`（日本語コメント・文字列の文字化け防止）
- `programs/src/core/parallel_for.cpp`: `setenv` → Windows では `_putenv_s`
- `programs/tests/verification/euler_verification.cpp`: `<sstream>` を明示 include
- `programs/tests/gates/s1_mesh_gate.cpp`: `/tmp/...` → `std::filesystem::temp_directory_path()`
- `programs/tests/gates/s6_field_dump_gate.cpp`: 同上

## 未移植（Windows では未確認）

- `programs/tools/scripts/*.sh`（bash 前提。Git Bash/MSYS2/WSL が必要）
- `programs/tools/scripts/validation_runner.py` 等の POSIX パス前提の後処理
- `datasets/`・`build/CGNS-4.5.0` のシンボリックリンク運用（Linux 環境のもの）
