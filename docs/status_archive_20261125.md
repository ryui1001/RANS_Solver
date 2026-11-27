# 状態アーカイブ（2026-11-25 退避分）

> **このファイルは保存専用**。現在状態の判定根拠には使わない（正本は `STATUS.md`、
> 技術詳細は `docs/s6_implementation.md`）。
> ここでは `STATUS.md` の 5 章セクションから、確定済みの経緯・不成立手法・
> 途中の実測推移だけを退避した。

## 5 章 空間次数と乱流検証（2026-11-24 close）の詳細経緯

### p_obs が 0.90 系にとどまっていた経緯と主因

- 0.9067 / 0.8979（Task 6）→ 0.8997 / 0.8917（6c・誤差 28 % 減どまり）→ **2.0007 / 2.0048（6d）**。
- **主因はハーネスの流入 Dirichlet を解析面上値へ是正**したこと（p 1.246 → 2.204）。
  製品の流出 3 点二次補外は 16/32 で p −0.066 の低下寄与だったため、
  `MusclScalarReconstructor` へ移して着脱可能にした。
- VK 固定 φ=1 でも p = 0.9433 で、リミッタは主因でなかった。
- A〜J の分離実験はコミット `73d53db` 基底。

### 5 章で不成立・不採用とした手法

案 B 完全線形化 / 案 C ジェネリック化 / Task 2 初版の 1 次等価 /
`mesh.faces` 添字統一 / 旧 LU-SGS 絶対値形 / 境界拡散 `0.5(φ_o+face_ext)`。
再現コマンド付きの詳細は `docs/s6_implementation.md` 5.15 節。

### ν̂ クリップの実測推移

旧 LU-SGS は累計 91136 回（大半が桁落ち級）。増分量形（Task 6b）以降は
スモーク・MMS・層流極限で 0、ZPG 長時間実行は初期 ν̂ 由来の 1 step 96 セルのみ。

### `mms.tol_p = 0.05` の第 5 回承認（2026-11-24）

- 判定式 `|p_obs − 2| <= tol_p`（L2・L∞ 両方）。
- 実測偏差は最大 0.0150（連続ペア L∞）、p_obs そのものでは 0.00074 / 0.00481。
  最大偏差の約 3.3 倍の余裕で、p≈0.90 と p≈1.23 を棄却できる。
- criteria へ反映し `content_sha256` を再生成。ハーネスは既定 variant・格子 3 段階以上・
  全格子収束のときだけ判定し、`--quick`（2 格子・p=2.138 で偏差 0.138）は skip のまま exit 0。
- 詳細は `docs/s6_implementation.md` 5.15.9。

## ZPG 平板で「μ_t/μ ≤ 1e-3」と報告していた件（2026-11-25 に誤記と確定）

初版の記録:

> 境界層内 μ_t/μ ≤ 1e-3 で `f_v1` は事実上ゼロである（5.13, 5.14 と矛盾しない）。

**これは誤り**。stdout 診断の `mu_t_max` は次元付き Pa·s であり、それを比と誤読していた。

| 実行 | stdout の `mu_t_max`（Pa·s） | `/μ_mol` した実際の比 |
|---|---|---|
| sa_base | 5.7249265e-06 | **0.31805** |
| sa_long | 2.195401e-05 | **1.2197** |
| sa_t200 | 4.6239385e-05 | **2.5689** |

併せて、壁則 CSV が `mu_t`（直前の平均流評価で `ViscousTerm` がキャッシュ）と
`nu_hat`（最後の輸送更新後）を同じ行に並べていたことも判明した。
出力時点で閉包を再評価した `mu_t_sync` は恒等式
`μ_t = μ_mol·χ⁴/(χ³+c_v1³)` を全 46080 セルで機械精度（最大相対誤差 1.3e-15）で満たし、
キャッシュ値だけが最大 9.4e-02 外れた。閉包・定数・流束受け渡しは正しく、
計算結果は無効にならない。訂正と検証の詳細は `docs/s6_implementation.md` 5.16 節。

---

## 退避: S6 壁距離・メッシュ経路の第 2〜4 回承認詳細（2026-11-25 に STATUS.md から移動・現在判定の根拠にしない）

### 第 2 回承認（2026-11-21 人間 chat）— 曲壁の壁距離は criteria 反映・Gate 合否化まで完了
- **曲壁（非構造／曲面）の壁距離判定 → 反映完了**: `turbulence_2d.toml` の `max_rel_err_analytic_unstructured` を **`max_err_vs_mesh_wall_over_cell_width = 0.25`** へ置き換え（参照を**格子自身の境界面（多面体）への厳密距離**へ変更、理想円筒面との差は報告専用）。Gate `s6_wall_distance_gate` が円筒 8 本すべてで合否を判定し、**実測 worst `|d−d_mesh_wall|/h = 1.080e-01 <= 0.25`（n_θ=32。fine 格子は 1.04e-03）**。JSON へ `polar_cases` を記録。`criteria_lint` pass（新 `content_sha256 = 4dd219f4419ea69d…`、第 1 回ハッシュは commit `921af65`）、`test_criteria_lint.py` 7 passed、`ctest` 9/9。詳細は `docs/s6_implementation.md`「曲壁の判定を criteria へ反映」。
- **Plot3d 格子の扱い**: TMR 2D 格子（`coflowingjet2d/Grids` の `.nmf`+`.p3dfmt/.p2dfmt`、bump2d/backstep2d も同系列）の読み込み・変換経路を **AI 裁量で実装してよい**と承認。`mindist.dat` との 1 対 1 比較はこの経路が通り次第 BLOCKED 解除。実装中も壁距離の実格子比較は skip のまま。
- **メッシュ経路のギャップを調査・記録**（`docs/mesh_io_gap_20261121.md`）: 現行 `cgns_reader.cpp` は Structured zone を拒否（`:176-178`）、体積セルは HEXA_8/TETRA_4 のみで QUAD_4/TRI_3 は境界要素扱い（`:281-289`）、GridConnectivity 未読で多ゾーンを単一 census へ融合（`:272-279`、s1-mesh-io 仕様違反）、BC 型は保持されず PointList/PointRange boco は面 0 枚で `validate()` 落ち。**実データ走査で bump2d の CGNS も `Unstructured` + QUAD_4 と確定** → 壁距離だけでなく **S6 の実格子検証そのものがメッシュ経路の決定に依存**する。候補は A: Python で厚み 1 押し出し HEXA_8 化（現行リーダと `nz=1` 運用をそのまま使う／推奨）、B: リーダに 2D 要素を体積扱いで追加、C: Structured + GridConnectivity を仕様どおり実装（S6b にも効く）。CGNS をライブラリで実際に開いての ZoneType 確認は未実施。

### メッシュ経路（A 案）— Python/C++ 両経路・mindist 定義差実測まで完了（2026-11-22・tasks 2.6）
- 追加（C++）: 共有ビルダ `unstructured_builder.*`（DD 補償幾何・面 census・patch 割当・validate 閉合・`face_radius`）、`.rmesh` リーダ `native_mesh_reader.*`（破損 8 種を全 `SolverError`）、ダンプ CLI `rmesh_field_dump`、Gate `s6_rmesh_gate`。**ctest 10/10**。`cgns_reader.cpp` は CGNS 解析専用に縮小（回帰は `s1_mesh_gate` が継続）。
- 実測（jet2d_3levdn）: 5120 セル全定義・`viscous_solid` 32 面/面積 20・重心 1 対 1 の最大ズレ 4.475e-08。`mindist.dat` との壁距離は**壁直上 n=288 で p95 比 1.0000000003**（ただしこれは壁接セルを混ぜた値で、後に壁接 32 セルが ratio 0.5 と判明。下記【第 3 回承認】を参照）。遠方 n=4832 は median 0.99224・min 0.1224（TMR の zone 別壁集合・分節限定距離との定義差として再現）。診断スクリプト `programs/tools/scripts/mindist_compare.py`。詳細は `docs/mesh_io_gap_20261121.md` ⑧ と `docs/s6_implementation.md` 2026-11-22 節。
- **付随修正（実測で判明）**: 旧壁距離は接平面の無限外挿で、ノズル板延長線上の遠方セルが d=0.0033（真の最近傍壁 149 先）に潰れていた（SA 破壊項 ∝ 1/d²・SST F1 が遠方で暴れる）。前面のみ `d = max(h−q, L−R_f)`（`FaceGeom::face_radius`）で拘束・背面は従来どおり除外（初版の背面 reach 適用＝板裏漏れバグは Gate 10b `nozzle_plate_backface` で固定）。既存検査（平板 0.000e+00・円筒 order 2.861/2.244/2.063・worst /h 1.080e-01）は不変。
- TMR 2D 格子（PLOT3D `.p2dfmt(.gz)` + V2k `.nmf`）を **厚み 1 層 HEXA_8 の内部バイナリ `.rmesh`** へ変換する経路を作った（A 案・承認済み）。追加: `programs/tools/processing/{mesh_reader,grid2d,rmesh}.py`、`programs/tools/scripts/tmr_grid_to_rmesh.py`、テスト `programs/tests/verification/test_mesh_reader.py`（**17 passed** = 合成 13 + 実データ 4）。ruff・mypy は新規 4 ファイル無警告。
- **融合は座標一致では作れない**（ノズル壁 y=0.5 の両側で節点座標が完全一致するが両側とも壁）。**.nmf の one-to-one 宣言だけで**融合し、宣言のない一致節点は統合しない。coflowingjet2d 3levdn: 5347→5281 節点、接続面の節点差 **0.0**、宣言面の内部面化 32/32・32/32。
- **.nmf 面番号の対応を実測確定**（面 1,2=第 3 軸垂直／3,4=退化軸垂直／5,6=第 2 軸垂直。PLOT3D 標準 I/J/K 番号とはズレる）。独立性の確認として `mindist.dat` と突き合わせ、**.nmf が `viscous_solid` とする面 = x∈[-10,0], y=0.5 で全 17 節点が床値 2.003073692e-03**、壁でない面の中央値は 0.225〜201.5。
- 実測（`results/S6/mesh/*.report.json`）: jet 3levdn 5281 節点・5120 セル・ΣV 21000、bump 1levdn 226305・225280・257.4831254、backstep 3levdn 20297・19968・1490。3 例とも全セル正体積・内部面 1 対 1・境界面 1 回だけ・パッチ被覆完了を検査通過。`.nmf` 配付の変種（backstep2d の `Block#` 全行 1 → 振替 **+ warning・exit 1**、LS89 のクォート無し境界名、bump/backstep の範囲分割面）も吸収。詳細は `docs/mesh_io_gap_20261121.md` ⑦。
- **新規ギャップ**: `flatplate2d` には格子が添付されていない（結果 .dat/.nml のみ）→ criteria の「flatplate=quad 545x385」は未充足。平板検証は既存 `flat_plate_generator` の自作格子か別途入手が必要。

### 第 3 回承認（2026-11-22 人間 chat・JST 00:39）— 壁距離の残り 2 項目。うち mindist 判定は同日の実測で無効と判明
- **承認された内容**: ① `max_rel_err_analytic_structured = 1.0e-12` ② `mindist.dat` との比較（壁直上のみ判定・遠方は分布記録のみ）。`content_sha256 = 85ace1398f6aaebbe834d95b…`（第 2 回の 4dd219f4… は commit `ba0c4d0` までの本文）。
- **①は合否へ組み込み完了**: Gate `s6_wall_distance_gate` の平板 1 壁／上下 2 壁／候補数 1／伸縮格子／直墙角の 5 ケースが `max_rel < 1e-12` を判定（**実測 worst max_rel = 0.000e+00**）。Gate の JSON note と末尾印字を「合否へ組み込み済み／判定保留」の区別に更新。
- **②は判定式が無効と判明（実測 fail。基準は緩めていない）**: 承認式（壁直上 mix で `p95 |r−1| ≤ 1e-6` ＋ 外れ ≤ 1%）の実測は **p95 0.500・外れ 32/288 = 11.1%**。原因は参照側の定義で、**`mindist.dat` は壁面上の節点に 0 でなく床値（第一セル高さ Δ）を入れる**（zone0 で床値 2.003074e-03 の節点 33 個が y=0.497997 と y=0.5 の両列にまたがる）。よって壁に接する第一層セルは 4 節点平均が Δ・当方の重心値は Δ/2 で ratio=0.5（32 セルの中央値 0.500000、31 件は 2e-14 以下、最大 9.283e-03 はノズル後端隅の 1 セル）。**実装誤差ではなく承認式の設計ミス**なので、判定キーを空欄へ戻して **skip**（第 3 回承認時に記録した「外れ 1 件」は母集団を分けておらず誤り。正しくは 32 件）。
- **壁接／非接の機械的分類を追加**: `rmesh_field_dump` の CSV へ `n_wall_faces` 列（そのセルが持つ壁 patch 面数。jet2d は 32）。`mindist_compare.py` は壁接 32（`|ratio−0.5|`）と非接 256（`|ratio−1|` の p95・外れ割合）を分けて分布を出し、`--criteria` のキーが揃ったときだけ判定、空欄なら `verdict=skip`。回帰テスト `programs/tests/verification/test_mindist_criteria.py`（10 件）。非接の実測は **p95 = max = 2.914e-10・外れ 0 件**。
- **第 4 回承認（2026-11-22 人間 chat・JST 13:34）で mindist 判定 3 キーが確定 → 判定実施して pass**: 「ゆるくないか」の指摘を受けて締め直した。壁接 32 件は 4 節点平均をやめ、**ファイル内の床値 Δ（zone 別最小）へ向けて `max |d/(Δ/2)−1| ≤ 1.0e-12`**（実測 3.808e-14。手順値 1e-13 に環境差を見て 1 桁。後端隅の 1 件も含む）。非接 256 件は `p95 |r−1| ≤ 1.0e-9`（実測 2.914e-10＝手順値そのもの）と `max ≤ 1.0e-6` の 2 条件。第 3 回承認の 1e-6（手順値 1e-9 より 3 桁ゆるい）と「割合 ≤ 1%」（実測 0 件なのに大外れ 2 件分の予算）は**使わなかった**。`mindist_compare.py --criteria` の verdict=pass（exit 0）。
- 検査: `ctest` **11/11**、`test_python.sh` **127 passed / 3 failed**（既知の 3 件のみ）、ruff・mypy は変更ファイル無警告、clang-tidy error 0。

---

## 退避: S5 の流束棚・前処理強化・高速化の経緯詳細（2026-11-25 に STATUS.md から移動・現在判定の根拠にしない）

- **数値流束部品棚**: `RoeFlux` / `LowMachRoeFlux`（=L2Roe・**従来の本番既定**・`--flux l2roe` で選択可・参考基準 JSON は l2roe 実行のまま）/ `RusanovFlux` / `CentralFlux`（診断）/ `AusmFlux`（AUSM⁺ᵘᵖ・Liou 2006・2026-11-20 追加・`--flux ausm`。Gate 全 PASS・perf は L2Roe 同等だが、Blasius 本番構成（M=0.100）では既定係数で全格子 Newton 中止（機序=圧力連成項 Mp∝Kp/f_a・Kp=1/16 で 64×48 は回避と実測）。**本番既定には不採用（2026-11-20 人間決定）。「選択可能部品として維持」であり `--flux ausm` で利用可・決定時点の既定は l2roe 維持（本日後続の既定切替は下記 SlauFlux 項参照）**。`docs/s5_implementation.md`）/ `ShusFlux`（立石博士論文 Eq.4.12-4.19・2026-11-20 追加・`--flux shus`。Gate 全 PASS。採用テストは ①②④ 全格子合格だが **③ が 128×64（cf 1.81% > 上限 1.58%）・256×96（1.41% > 上限 1.16%）で未達 → 不合格**）/ `SlauFlux`（SU2 ausm_slau kernel 準拠・Δp 散逸項係数は 2026-11-21 B案人間承認で**開発者系 χ/2aF（½ 内側）**へ切替済み（コミット `cbf189d`。旧 spec 採用の ½ 外側 χ/aF は散逸係数 2 倍の既知変種で、開発者公開文献（Kitamura-Shima JCP 245 (2013) Eq.2.3i・ECCOMAS CFD 2010 Eq.4c・CiCP 10(1) 2011 Eq.2.9c）と SU2 v8.6.0 `ausm_slau.cpp` L760 のいずれとも不一致、½ 外側形は第 3 者 arXiv:2502.02570 Eq.3.4 とのみ一致。原文 AIAA J 49(8) 2011 は有料未取得。spec・kernel・Gate 期待値・コメント同時更新）。2026-11-20 追加・`--flux slau`。Gate 全 PASS（SLAU 列は B案係数で再転記済み・静止接触 m=−0.401514 は旧値 −0.803028 の厳密半減）。**採用テストを新係数で再実行し ①〜④ 全格子合格（2026-11-21・HEAD `cbf189d`）**（cf 2.27/1.10/0.71%・bc_max ≤ 2.38e-11（占有 48%）・ratio ≤ 9.70e-9（占有 97%）・wall ≤ 1.5× l2roe（最大 ×1.39）・既定形状（`--flux` なし）は 3 格子の全収束量が `--flux slau` とビット一致）。裕度小: SHUS 64×48 `ratio=9.24e-9`（上限 1e-8 の 92%）・SLAU 64×48 `ratio=9.70e-9`（97%）は再実行で境界を割る可能性が残る（bc_max は旧 4.29e-11=86% から裕度拡大）。**2026-11-20 人間決定により本番既定を SlauFlux へ変更**（`blasius_verification` 既定 `flux_mode=slau`・根拠は採用テスト ①〜④ 全格子合格。l2roe は選択可能部品へ降格。SHUS は③不合格のまま選択可能部品として棚維持で人間確認済み）。`docs/s5_implementation.md` の 2026-11-20 ShusFlux/SlauFlux 節）。AUSM の既定係数は `AusmParams{Kp=1/4, Ku=3/4, sigma=1, M_coaf=1e-2}`（コンストラクタ注入可）。
- **S5.5 前処理強化（2026-11-21 完了・判定「不成立＝現既定維持」）**：観測強化（`matvecs_max_step`・EW eta 分布・`precond_apply_s`・前処理実効値 JSON 記録・数値不変をフルラダー再実行でビット一致確認）と前処理部品の拡充を実施。実測結論: ①既存ノブ（omega/diag_mult/low_mach）に matvec/step の伸びなし（256×96 で 117〜120・消化率 1.01 不変・omega>1.0 は Newton line search 発散・1.0 が両方向局所最適）②nsweeps 2/3 は matvec/step を下げず apply 占比 17→53% のみ（品質頭打ち・誤差源はヤコビアン忠実度側）③RedBlackGS（列並列・既定 sym のまま `--scheme rb` 選択可）は実時間 s/dec −11% だが step あたり品質は xgs が上。**採用候補 rb+lm0+nsweeps2+restart80 のフル受入で C1/C3 不成立**（64×48 が 300 steps 内未収束・ratio 3.01e-05・全 step で matvec 予算枯れ 81/80。C4 cf 一致・C2 wall 1008.9 s は未収束打ち切りのため無効）。既定は restart 120・SymmetricLineGS・low_mach on・nsweeps 1 のまま。restart 80 の成立には前処理の消化率 1.01 打破（P4 ヤコビアン忠実度・解析的 J·v）が前提。表・機序・再現コマンドは `docs/s5_5_preconditioning.md`、機械判定は `programs/tools/judge_s55.py`。新規 CLI: `--scheme sym|rb`・`--nsweeps`・`--omega`・`--diag-mult`・`--low-mach`（既定＝現行・rb は 1/6 スレッドビット一致確認済み）。
### 計算高速化統合（`s5-dev` マージ＋新規部品への横展開完了・2026-11-19）
- **`s5-dev` 統合内容**: Task 1〜9 完了（GMRES 並列・Line-SGS 列並列は main 統合後に既定 ON へ転換、下記 Batch 1 参照）、VK リミッタのセル別 CSR 並列化、LU-SGS スイープ CSR 化＋周期面判定 $O(P+B)$ 化、`parallel_for` 閾値 `4096→512`（採用 13 / 却下 3〔Task 10・Task 15・B3〕 / 中止 1〔Task 10〕）。
- **マージ後の高速化 (2026-11-19, bit-match コントラクト終了; 数値 PASS は Gate の相対許容誤差により保証)**: バッチ1では GMRES 並列リダクションと Line-SGS 列並列をデフォルトの ON に切り替え (`RANS_GMRES_PARALLEL=0` / `RANS_LINE_PARALLEL=0` で無効化; Newton 128×96 で **1.369×** を計測)。バッチ2では flux/recon/viscous の評価ごとの周期ペアループ5つを並列化 (Newton 128×96 プロダクションパス `l2roe+muscl_va` がさらに **1.130×**, 1208 → 1070 ms/step; lusgs 128×96 **1.179×**)。バッチ3では GMRES `vbuf_` 基底バッファのソルブごとのゼロ埋めを削除 (**1.013×**; 読み取りの前には常に current-call 書き込みが行われる)。
- **新規部品への同等高速化適用**:
  - `LowMachRoeFlux`: `compute_faces_impl<bool LowMach>` テンプレートにより `wL/wR` 再利用＋2-pass `parallel_for`＋例外退避＋固定順集約を適用（ループ内分岐ゼロ）。
  - `VanAlbadaLimiter`: `VenkatakrishnanLimiter` と `LimiterCsrCache`／`ensure_limiter_csr`／`gather_neighbour_minmax` を共有し、メッシュ毎 CSR 構築（非周期境界面除外）・固定チャンク `g_min/g_max` 並列還元・メンバ作業領域再利用（毎ステップ確保ゼロ）・ビット一致を達成。
- **並列・ビット一致実測（`perf_bench`、RANS_THREADS=1 vs 6）**:
  - `residual 256×96`: `upwind4+l2roe` `18.90 → 13.55 ms`（**1.39×**）、`muscl_va+l2roe` `31.14 → 15.53 ms`（**2.01×**）、`muscl+roe` `26.45 → 14.32 ms`（**1.85×**）— 全件 checksum/L2 完全一致。
  - `lusgs 128×64 (30 steps)`: `muscl_va+l2roe` `13.15 → 7.74 ms`（**1.70×**）— `residual_checksum`/`state_checksum` 17 桁完全一致。
## S4 の確定状態
- **判定**: **ACCEPTANCE PASS**（23/23 必須 ID 通過、`failed_required_ids = []`、`acceptance_ok = true`）。
- **構成**: `MUSCL2` + `VK-eps`（`K=1.0`）+ `upwind_bound = OFF`（本番既定も OFF 承認済み）。
- **A-02 参照**: S3 と分離した非線形等エントロピー単純波（`V5_nonlinear`、特性曲線 Newton 法）を使用（`p_obs_min = 1.9682 >= 1.9`）。

---

## 退避: 可視化基盤（Task 9）の詳細（2026-11-25 に STATUS.md から移動）

### 可視化基盤の完了（Task 9、2026-11-22）
- **実証**: `validation_runner.py --cases programs/tools/cases/s6_visualization.toml --results-dir results/S6` を実際に走らせた(run directory `results/S6/20261122T181920Z`)。`figures_flatplate_laminar` / `figures_jet2d_mesh` は **pass**(実 PNG: `flatplate_laminar/fig/` 28 枚、`jet2d_mesh/fig/` 11 枚。詳細実測は `docs/s6_implementation.md`「可視化・超過度（2026-11-22）」)。
- **発散実測**: `./build/flat_plate_main --nx 48 --ny 24 --steps 200 --field-out results/S6/diverge_check/field` → exit=0、**`final_res (21963.188) > init_res (1076.598)`**、図 28 枚生成(`results/S6/diverge_check/fig/`)。
- **登録済み限界（未実施のまま）**: 実格子 flow driver 不在のため bump2d 級の図は未生成（未実施）。`--cfl` は local time LU-SGS 経路で実効ゼロ（1e4〜1e8 でビット一致）。
- **criteria 空欄キーは本タスクでも変わっていない**（現行の空欄一覧は「未達・次の判断」参照）。
