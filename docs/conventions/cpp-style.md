# C++ コーディング規約(RANS_Solver)

## 基本

- 標準: **C++17 以上**(CMake の `CMAKE_CXX_STANDARD` で固定)
- 整形: `clang-format`(リポジトリ直下の `.clang-format` を正とする)
- 静的解析: `clang-tidy`(`.clang-tidy` 設定、CI・コミット前に実行)
- 実行方法: `uvx clang-format -i <file>` / `uvx clang-tidy <file> -- -std=c++17`

## 命名

| 要素 | 様式 | 例 |
|---|---|---|
| クラス/型 | PascalCase | `FluxSolver`, `PrimitiveVars` |
| 関数/メソッド | snake_case 動詞 | `compute_flux()`, `apply_bc()` |
| 変数 | snake_case | `density`, `cfl_number` |
| 定数・テンプレparam | 大文字+アンダースコア / `T` や `Dim` | `GAMMA_AIR`, `template <Dim>` |
| 物理添字 | 数式と一致させる | `rho`, `rho_u[i]`, `E_tot` |

- 物理量の名前は流体力学表記を正とする(`rho`, `u/v/w`, `p`, `E`, `tau` 応力, `q` 熱流束)。
- 略語は docs/specs の用語集に登録したもののみ使用可。

## レイアウトとイデオーム

- インデント 4スペース、波括弧は同一行制御・関数で新行(K&R 混在不可、`.clang-format` 準拠)。
- ヘッダーは `programs/src/include/rans/`、実装は `programs/src/rans/` に `rans/` プレフィックス付きで対応させる。
- ガードは `#pragma once`。インクルード順: 対応ヘッダー→C標準→C++標準→プロジェクト→第三者。
- 生 `new/delete` 禁止。所有は `std::unique_ptr`、共有は根拠がある場合のみ `std::shared_ptr`。
- 数値コードの熱経路(セルループ)は SoA または固定長 `std::array` を優先し、
  境界チェックはデバッグビルド(`-D_GLIBCXX_ASSERTIONS`)で有効にする。
- 例外: 初期化・設定エラーには可。ソルバ反復ループ内では戻り値/ステータスで扱う。
- 数値定数(1e-8 等)は名前付き `constexpr` にし、出典(どの論文の limiter か)を書く。

## コメント・Doc

- 数値スキームの実装には対応する仕様ID(例: `// spec: flux-roe §2`)と文献参照を書く。
- Doxygen(`///`)は公開クラス・関数のシグネチャ説明に限定。行数稼ぎのコメントは不要。

## ビルド・テスト

- CMake + Ninja(`uvx cmake` / `uvx ninja`)。ビルドディレクトリは `build/`(git 除外)。
- コンパイラ警告: `-Wall -Wextra -Wpedantic`。警告ゼロを原則とする。
- 単体テストはCTest + 軽量フレームワーク(Catch2 または自行アサーション、採否は仕様に記録)。
