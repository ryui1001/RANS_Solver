# S5 計算高速化 設計書（Performance Design）

- 作成日: 2026-11-19
- 対象: S1〜S5 で完成している圧縮性 Navier–Stokes ソルバ（5 ディレクトリ分割構成）
- 実装計画: `docs/superpowers/plans/2026-11-19-s5-performance.md`
- 関連: `docs/s5_newton_step_cost_report.md`（前リファクタ時点の 1 step コスト整理）、`docs/architecture_design.md`

---

## 1. 目的と非目的

**目的**: `pass` を維持したまま、S5 の定常解析（Blasius 平板、Newton–Krylov + Line-SGS + GMRES）および全段階の残差評価を、可能な限り速くする。

**成功の定義**
- 既存の統合 Gate テスト 4 本と ctest 7 件が、変更の前後で全て pass のまま。
- 受け入れ判定（`results/S5/acceptance.json` の合格・不合格）が動かない。
- 計測可能な高速化（ms/step, ms/residual-eval, 収束までの実時間）が、記録した基準値に対して改善している。

**非目的（やらないこと）**
- 離散化精度・数値スキームの作り直し、空间誤差の改善（別課題）。
- S6 以降の機能追加（SA 乱流など）。
- GPU /SIMD への全面書き直し（当面は CPU マルチスレッドと無駄除去に限定）。

## 2. 現状の実測事実（読解による特定、2026-11-19）

| 項目 | 現状 | 根拠 |
|---|---|---|
| 並列化 | **ゼロ**（OpenMP / `std::thread` の痕跡なし、CMake に `find_package(OpenMP)` なし） | `programs/` 全体 grep |
| 失われた並列化 | 旧 `s3_flux/s3_parallel.cpp` の 2-pass 並列流束組立が `f66f24f` で消失（当時の実績 `S3_THREADS=8` で 0.198×） | `docs/s4_implementation.md:588-637` |
| 残差 1 評価あたりのフルパス | 12 回以上 | `equation_system.cpp:39-56` ほか |
| 保存→基本状態量の変換 | 1 評価あたり **3 回**（`reconstructor.cpp:291`, `equation_system.cpp:43`, `viscous_term.cpp:64`）＋ Roe 内で**面あたり 2 回**（`roe_flux.cpp:31-32`） | 読解 |
| 最小二乗勾配 | MUSCL 用（5 変数）と粘性用（4 変数）が**独立にフルパス**、ステンシルと擬似逆行列も二重実装（`reconstructor.cpp:41-105` / `gradient_evaluator.cpp:18-113`） | 読解 |
| 呼出ごとのヒープ確保 | `time_term.cpp:36,94`、`slope_limiter.cpp:78-79,116`、`gmres_solver.cpp:63,66`（256×96 で GMRES 基底 約 355 MB を毎 solve 再確保） | 読解 |
| GMRES | `dot`/`axpy`/MGS が全て直列、reorth 2 パス、無リスタート 360 | `gmres_solver.cpp:30-113` |
| $J v$ | 行列 free の前進/中心差分。Krylov 方向に依存しない幾何・勾配・リミッタまで残差全体を再評価（最悪 720 回/step） | `newton_krylov_integrator.cpp:246-294` |
| 残差の散乱加算 | 流束ループ内で `ws.residual[owner] += f` を直接やっており、これが並列化を阻んでいる | `roe_flux.cpp:161-162` ほか |
| LU-SGS | 点陰解法の前後進スイープがセル番号順で逐次依存、カラーリング無し | `lusgs_integrator.cpp:152-195` |

**前リファクタの実測（参考・同一マシン EPYC 7402P）**: Newton 1 step = 21.9 s @256×96。現行（直列）の実測は次節の基準計測で確定させる。

## 3. 採用方針（比較と選定）

| 案 | 内容 | 利点 | トレードオフ |
|---|---|---|---|
| A | 数値アルゴリズムは変えず、無駄除去とマルチスレッド並列化だけを現行ファイルに入れる | 確実・検証が単純・失われた並列化を回復できる | $Jv$ の重さは根本解決しない |
| B | A に加え $Jv$ を「係数キャッシュ＋連鎖律（接線線形）＋必要な面だけ FD」へ、GMRES をリスタート＋Krylov リサイクルへ | 本命。Newton step で 10〜30 倍の可能性 | 収束経路が変わり検証工数が最大 |
| C | 全変更を新ファイル＋opt-in で並走させ、S5 合格後に既定化 | git 衝突がほぼゼロ | 地味で確実な無駄除去が遅れる |

**採用**: **A → B の段階実施。B のみ C の作法（新ファイル + 既定 OFF）を守る。**
理由: A は相手の作業（S5 判定）と同じファイルを触るが変更が局所で検証が容易、B は収束経路を変えるため main の S5 確定まで既定を切り替えない。

## 4. 数値等価性の契約（合否を動かさないための規則）

1. **合否が第一**: 既存 Gate 4 本・ctest 7 件・`acceptance` の判定結果を変えない。基準（criteria）の緩和はしない。
2. **チェックサムの記録**: 各変更で同一条件の `residual_checksum`（体積重み付き $L_1$/$L_2$）と `state_checksum` を記録し、変更前後・スレッド数 1 と 6 とで比較する。
3. **許容差**: 丸め順序の変化による相対差は `1e-12` 以内を目標（勾配の共有化・散乱→集約の変更で最大この程度を想定）。超える変更は数値挙動の変更として B 案扱いにし、既定 OFF で入れる。
4. **ビット一致を狙える箇所は狙う**: 「面ごとの流束を並列に作って面バッファへ書き、セルは自分の面を固定順で足す」形にすると、**スレッド数に依らずビット一致**になる。これを流束・粘性・勾配の集約規約とする。
5. **例外は明記**: GMRES の `dot` 並列化は固定順序のブロック部分和を使っても直列とは一致しない（Krylov 基底が変わる）。これは B 案扱い・opt-in とする。

## 5. フェーズ別の設計

### フェーズ A1: 計測基盤（他すべての前提）
- `programs/tests/verification/perf_bench.cpp`: 固定条件で `residual` / `lusgs` / `newton` の ms/step とチェックサムを JSON 出力。
- `programs/tools/scripts/perf_run.py`: `taskset` でコア固定、前後 1 秒の割り当てコア使用率を採取、結果 JSON に計測環境（コア数・`OMP_NUM_THREADS`・使用率）を付与し、汚染 run に `contaminated: true` を付ける。
- 判定規則: `contaminated: true` の run は速度の証拠として数えない。

### フェーズ A2: 確保の定常化（ビット一致・低リスク）
- `SteadyLocalTimeTerm` / `UniformTimeTerm` の `max_spec` / `sum_spec` を `ResidualWorkspace` の再利用バッファへ移動。
- `VenkatakrishnanLimiter` の `q_min` / `q_max` / `eps3` をメンバの再利用バッファへ。
- `GmresSolver` の `V_` / `H_` をフラット 1 本バッファの割り当て直し無しで使い回す。

### フェーズ A3: 状態量変換の一元化
- `EquationSystem::evaluate` が `prim_` を 1 回だけ作り、`InviscidTerm` / `ViscousTerm` / 境界条件へ `std::span<const Primitive>` で渡す。
- 再構成部品は面の**基本状態量**も保持し（`wL_` / `wR_`）、Roe/Rusanov は保存量からの変換を再度行わない。

### フェーズ A4: 勾配ステンシルの共有
- MUSCL 用と粘性用で同一の幾何（隣接・オフセット・擬似逆行列）を使うため、`grad/` に共通のステンシル定義を置き、`reconstructor.cpp` と `gradient_evaluator.cpp` が同一実装を参照する（重複実装の解消・メモリ半減）。

### フェーズ A5: 面・セル一括ループの OpenMP 化
- `find_package(OpenMP)` と `OMP_NUM_THREADS` / `RANS_THREADS`。
- 流束・粘性・勾配・リミッタのループを「出力が面別／セル別で競合しない」形に整備し、セル加算は面バッファからの固定順集約に変更（スレッド数非依存のビット一致）。
- 仮想呼び出しはループ外のまま（Batch-Loop Polymorphism 維持、ループ内 `if` を増やさない）。
- Line-SGS 適用は壁法線（y）列が互いに独立なので列単位で並列化（x 方向スイープの逐次依存は B 案で扱う）。

### フェーズ B1: $J v$ の混合評価（接線線形 + 限定 FD）
- Newton 1 step の開始時に、Krylov 方向に依存しない量（primitives、勾配、リミッタ係数、面係数）を 1 回だけ確定。
- $v$ から $Jv$ を連鎖律で進める部品を新ファイル（`time/jacobian_vector_kernel.*`）に実装し、既定 OFF（`NewtonKrylovConfig::jv_mode`）。
- 連鎖律を避けたい箇所（リミッタの `fmin`、特性境界、壁 3 セル再構成、$\epsilon$ 縮退を伴う箇所）は FD に残す。

### フェーズ B2: GMRES の-memory/反復削減
- 既定 OFF でリスタート＋Krylov リサイクル（GCRO-DR 系）を入れ、355 MB 級基底と $O(k^2)$ 直交化を圧縮。

### フェーズ B3: LU-SGS / Line-SGS のカラーリング
- グラフカラーリングまたは波面（wavefront）で前後進スイープを並列化。既定 OFF。

## 6. 検証プロトコル

**基準（baseline）の保存場所**: `results/S5/perf/`（Git 登録しない）。

**標準コマンド**（私は専用 6 物理コア＋SMT 12 スレッドに固定: `node3`）
```bash
python3 programs/tools/scripts/perf_run.py --cores 18-23,42-47 \
  --mode residual --nx 256 --ny 96 --steps 100 --repeats 5 \
  --out results/S5/perf/residual_256x96.json
```
main 側（他 AI）へのおすすめ: `taskset -c 0-17,24-41`（node0-2、18 物理コア）。

**記録する数値**: ms/residual-eval、ms/step、収束までの実時間、GMRES matvec 数/step、スレッド数、割り当てコア使用率。

**各変更の合格条件**
1. `ctest --test-dir build` が 7/7 pass（追加した perf スモーク含む）。
2. `residual_checksum` / `state_checksum` が第 4 節の許容差内。
3. 同一条件・非汚染 run で median が悪化していない（改善したらその比を記録）。
4. 改善しなかった／悪化した変更は、理由を `docs/s5_implementation.md` に記録して差し戻す。数値に合わせて基準をいじらない。

## 7. 環境制約と合意事項

- **コア分割**（合意済み）: 私は `taskset -c 18-23,42-47`（NUMA node3 の 6 物理コア、CCX 2 個を専有）。main 側は `taskset -c 0-17,24-41` を推奨。
- コアを固定しても **DRAM バンドル幅は固定できない**ため、`256×96` のフルラン級は `results/S5/perf/.bench_lock` を取った側だけが実行する。
- `datasets/` は main の実体へのシンボリックリンク（**読み取り専用・絶対に削除しない**）。`build/CGNS-4.5.0`、`build/cgns-bld` も外部ツリーへのリンク同理。
- 削除操作は作らない。ファイルの除去が必要になったら必ず対象を特定して個別に行い、`rm -rf` を使わない。

## 8. 残す判断（実装者の裁量に委ねる）

- 面状態を `Primitive` で持つのか `Conservative` 併記にするか（A3 で決める。両方持つ場合のメモリ増は要計測）。
- OpenMP の schedule（static / guided）と chunk size（実測で決める）。
- チェックサムの重み付けの exact 式（第 4 節の趣旨を満たせば可。ただし変更途中で変えない）。
