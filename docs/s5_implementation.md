# S5 実装・検証記録

## 2026-11-17: Blasius 計測格子の表示

単一格子の診断出力で、参照比較と C-06d/e が実際の格子によらず `256x96` と表示されていた。
これらの値は計測された最細格子に対応するため、その `nx` と `ny` から表示を作る。
R-07 の mass/momentum/energy は選択格子全体の成分別最大値であり、各最大値が別の
格子から来る場合がある。単一格子ではその格子名、複数格子では `all_grids` と表示する。
基準の格子系列・閾値・受入判定は変更していない。

独立テストは128x64単独と全3格子の各1ステップで出力を読み、ラベル・成分別最大値・
実測格子系列を確認する。修正前の出力は誤ラベルで FAIL、修正後は PASS。旧結果は
変更せず、GPPS非共有・ネットワーク遮断の隔離ビルドで
`ctest --test-dir /build -L '^s5$' --output-on-failure` は 10/10 PASS。
このテストは収束・正式受入の証明ではない。R-07個別判定の格子網羅性確認は別途未解決。

## 2026-11-17: R-07 の格子別保存会計

従来のR-07判定は集約値3項目のみを確認し、1格子の値や格子別値を欠いた結果でも
個別IDがPASSになり得た。承認済みC-06格子系列の3格子が重複なく含まれること、
各格子のmass/momentum/energyが有限かつ非負であることを確認し、各成分の最大値を
格子別実測から再計算する。報告済み集約値との一致も検査し、再計算値に従来の
`1e-10` 閾値を適用する。収束フラグの判定は従来どおりC-06bの責務とし、criteriaは変更しない。

独立回帰は単独・欠落・重複格子、非有限値、巨大な不正整数、集約値の過小報告、
格子別の閾値超過、および正常な3格子を検査する。変更前は欠陥ケースで偽PASSを再現し、
変更後 `python3 programs/tests/s5/test_r07_acceptance.py` は隔離環境で7/7 PASS。
候補統合のS5 CTestは11/11 PASS。これは正式なS5合格を意味しない。
P-01の固定必須テスト名一覧へ後発テストを追加する保守性は別件として未解決。

## 2026-11-16: S5 実装と診断の記録

## S5 作業: P-01 のテスト実行漏れ検出（2026-11-16）

- 既存 gate は `ctest -L s5` が0件でも終了コード0なら P-01 を PASS とする欠陥があった。空登録・必須テスト欠落で再現。
- P-01 で必須7件の登録、登録済み S5 全件の起動、listing の終了コード、skip を確認。`measure5` との両ラベルは許容し、`measure5` のみのテストは FAIL。数値基準は変更していない。
- 新規 `programs/tests/s5/test_p01_gate.py` の6ケースを GPPS 非共有・ネットワーク遮断の bwrap 内で実行し 6/6 PASS。修正前の4ケースの失敗も同じ隔離下で確認。コマンド: `python3 programs/tests/s5/test_p01_gate.py`（隔離内で対象ディレクトリと CTest を読取専用共有）。
- 別途隔離コピーのビルドで `ctest --test-dir /build -R '^s5_(kernel|mesh|operator)_tests$' --output-on-failure` は 3/3 PASS、`ctest --test-dir /build -R '^s5_mms_cli$' --output-on-failure` は 1/1 PASS。MMS記録の A-04 は引き続き FAIL。S5全体の受入判定は未再実行。



## S5 作業: Newton 線形残差診断（2026-11-16）

- 既存の Newton 線形残差表示は、GMRES の行列に含む PTC 対角項を省いていた。行スケール済み PTC 作用素を matvec と診断で共有し、診断対象を一致させた。反復の停止条件・数値基準は変更しない。
- 独立の密行列テストは旧式で RED（相対残差 0.14598268）、修正後 GREEN。非一様な行重み・対角と PTC=0 を検証。
- GPPS 非共有・ネットワーク遮断の一時ビルドで `ctest --test-dir /build -L s5 --output-on-failure` は 8/8 PASS。更新後ライブラリで再リンクした既存 kernel/mesh/operator テストは別途 3/3 PASS。初回 build は CMake 再構成前のため対象未登録で失敗、再構成後に成功。既存 narrowing 警告2件あり。
- これは線形残差表示の修正であり、Newton の収束改善・S5 PASS を意味しない。Blasius smoke は40 step。共有 results と S5 全体の正式判定は更新していない。


## S5 作業: Blasius の壁面せん断（2026-11-16）

- C-06 の摩擦係数は壁面の粘性せん断を要求するが、従来は法線成分を含む全粘性 traction の大きさを使用していた。既存 `tau_n` の意味は保持し、接線 traction `tau_t` を追加して Blasius の Cf と摩擦速度に使用。物理 flux・criteria・閾値は変更していない。
- 射影、解析的な混合応力を持つ壁面、Cf 補間の独立テストを追加。不正な壁面番号・座標不足を明示的に拒否。旧式で RED、修正後 GREEN を確認。
- GPPS 非共有・ネットワーク遮断の一時ビルドで `ctest --test-dir /build -L s5 --output-on-failure` 8/8 PASS。実Blasiusの収束・参照比較は未再計測、共有 results の旧記録は更新していない。
- 追加調査: 実格子の流入端は `-0.25490196 L`、criteria記載の `-0.25 L` と約1.49 mm 異なる。固定Nx・等間隔・前縁を格子線に置く整数条件の両立可否と、この差の影響は未解決。


## S5 追加調査: A-04a と Newton 収束（2026-11-16）

- A-04a の二次 Couette 温度場を、現行の壁温＋3セル平均からの三次再構成に入力すると、厳密算術では全格子で壁熱流束誤差がゼロとなり、単調減少の次数は定義できない。binary64 の独立診断で既存誤差列を約 3e-17 以内で再現し、温度復元だけでなく再構成係数・平均値演算にも丸め誤差を確認。`float_floor_kappa_dT_over_h` は独立な床予測ではなく実測最大誤差のコピー。A-04a は承認済み現行基準では引き続き FAIL。
- criteria §5.1.2 の定義では現行の壁温＋セル平均の多項式再構成は G2 に相当し、従来記録の G3（LS 面法線勾配＋Dirichlet）表記と不一致。過去の手法選択記録との整合は未解決。
- Newton の隔離診断: 64x48、warm=200、PTCFIX=200、GMRES restart/max=120/120、tol=1e-3。5 step の preconditioner 0〜6 比較では、既定1が残差比0.500520、0が0.686240、6が0.643037。これは短時間診断で PASS を意味しない。
- 同条件40 step では preconditioner 1 が step8 の残差比0.292856後に停滞、0 は0.350508まで単調減少。0 の延長は step150=0.0971225、step198=0.0904795で線形残差0.836・alpha=0.000244と停滞したため SIGINT（exit 130、200 step未完了）。ログ出力間隔から約112秒。非正値・非有限・abort の記録なし。既定の変更や S5 PASS の主張なし。
- 診断は bwrap `--unshare-all` でGPPS・ネットワーク不可視、出力は `/tmp/rans-s5-comparison/out/`。例: `S5_BLAS_GRID=0 S5_BLAS_MAXSTEPS=200 S5_BLAS_NEWTON=1 S5_BLAS_WARM=200 S5_NEWTON_PTCFIX=200 S5_NEWTON_GMRES=120 S5_NEWTON_GMRES_MAX=120 S5_NEWTON_GMRES_TOL=1e-3 S5_NEWTON_PRECOND=0 s5_navier_cli blasius --out /out/newton.json --dataset /out/empty-dataset`。共有 results は変更していない。


## S5 作業: Newton 前処理の尺度整合（2026-11-16）

- GMRES は行・列スケールされた系を解くが、LU-SGS 系（mode 2–4）と壁法線 line（mode 5）の右前処理にはその逆変換が欠けていた。生空間の近似逆の前後に行・列スケールの逆変換を適用。mode 0/1/6 の既存動作と既定値は保持し、criteria は無変更。
- 独立した既知行列によるdispatch・変換テストを追加。旧raw mapは期待と誤差0.903396で RED、修正後は GREEN。NaN/Inf 拒否とmode 0/1/6の旧式一致も確認。
- 64x48、warm=200、PTC=200、GMRES=120/120、tol=1e-3の mode 2 診断は修正後200 stepで残差比0.00398021、線形残差0.00165、全step alpha=1、非abort・非有限なし、約67.8秒。step capで未収束（基準1e-8）。mode 5 は短時間比較で改善せず。正式結果や既定値は更新していない。
- GPPS 非共有・ネットワーク遮断の一時ビルドで `ctest --test-dir /build -L s5 --output-on-failure` は 9/9 PASS（Blasius は40-step smoke）。既存narrowing警告2件あり。

## 2026-11-17: 20 物理コアの Blasius Newton 診断

- 統合候補の Release ビルド、64×48、`S3_THREADS=20`、物理コア 0–19、`OMP_PROC_BIND=true`, `OMP_PLACES=cores`。GPPS・ネットワーク非共有の bwrap、NASA 参照のみ read-only。
- `S5_BLAS_GRID=0 S5_BLAS_MAXSTEPS=1000 S5_BLAS_NEWTON=1 S5_BLAS_WARM=200 S5_NEWTON_PTCFIX=200 S5_NEWTON_GMRES=120 S5_NEWTON_GMRES_MAX=120 S5_NEWTON_GMRES_TOL=1e-3 S5_NEWTON_PRECOND=2`。
- elapsed 438.34 s（solver 出力 437.55 s）、Newton 1000 step、残差比 `7.685019e-7`、`converged=false`、abort なし。JSON とログは一時領域 `/tmp/s5-thread-eval/bench/`、正式 results は更新なし。
- 以前の1スレッドの200 step記録（67.8 s）とは反復数が異なるため、1000 stepの厳密な高速化率は未測定。S5固有の粘性・熱伝導・Newton は S3 並列化の対象外。
