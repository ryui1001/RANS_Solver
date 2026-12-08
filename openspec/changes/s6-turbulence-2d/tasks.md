# Tasks

## 1. 前提: criteria 分割と文献収得

- [x] 1.1 `programs/tests/criteria/turbulence_2d.toml` を **draft** で起案する(判定項目・比較量・測点・正規化・閾値案・未決事項を明記。既知の未決は数値を埋めない)
  - 完了 2026-11-21: `turbulence_2d.toml` を draft で追加(`dataset = "nasa_tmr_bump2d"` をアンカーに `datasets` 4 ID、`[thresholds]` 6 テーブル、`[comparison_protocol]`、`[model_form_report]`、`[draft_notes]` 6 項目)。数値を書いたのは TMR 収束 DAT から実測した量だけ(平板 Cf 0.5%・Cd 0.6%、bump2d SA .5/.8/1.0/1.0%、SST .7/.5/.6/.6%、y+ 上限 SST 0.2 / SA 1.0、再付着点 0.40)。導出できない壁距離 3 項目・後方段差の同一モデル参照差・MMS `tol_p` は空欄のまま導出手順を記載。(承認時に `[draft_notes]` は `[approval_decisions]`＋`[pending_second_approval]` へ、`[datasets]` テーブルは `[dataset_roles]` へ更新したので、現ファイルの節名はそちらを参照)
- [x] 1.2 `docs/roadmap.md` の S6 記述を分割後定義へ更新する(S6 = 2D 乱流閉包と 2D 検証、3D TMR bump3d は別段の判定として `nasa_tmr_bump3d.toml` を移す)。S7 の S6 依存が新定義で意味を保つことを明記する
  - 完了 2026-11-21: S6 を「2D 乱流閉包(SA・k-ω SST)・壁距離・2D 検証」へ書き換え、3D bump3d 検証と 3D 高速化を **S6b** として新設(段表・criteria 対応表・未決事項表を分割し、`nasa_tmr_bump3d.toml` は S6b が持つ)。S7 の依存は「乱流閉包の実装」を待つ意味なので不変とし、S6b 未完了のあいだは S7 以降の結果に「3D 乱流は未検証」を明記すると書いた。S6b は `stages.toml` 未登録である旨も明記。
- [x] 1.3 `openspec/specs/criteria-protection` の要求どおり、criteria ファイルの追加がハッシュ記録・承認メタデータの手順に乗っているかを確認する(承認は人間のみ。未承認の間は 2D 検証の判定を skip と記録する)
  - 完了 2026-11-21: `criteria/README.md` の必須キー(`schema_version`/`status`/`dataset`)と承認手順(`[approval]` の `approved_by`/`approved_utc`/`basis`/`content_sha256`)に沿って起案し、承認欄は空のまま。`validation_runner.criteria_lint` で `criteria:turbulence_2d` は **skip**(`status=draft(人間承認前)`)になり、合格判定に使われないことを実測で確認。契約の回帰は `test_criteria_lint.py` 7 passed。`content_sha256` の生成コマンドは README の手順どおり人間承認後に記入(AI は自己承認しない)。
  - 承認取得 2026-11-21(第 1 回・部分承認): 人間 chat の指示で承認メタデータを記入(`approved_by = "inui (human chat 2026-11-21)"`、`approved_utc = 2026-11-21T10:01:06Z`、`content_sha256 = 8b06cc9d0a645500…00362719`)。`criteria_lint` は **pass**、回帰テスト 7 passed を実測。承認範囲は数値の入った項目のみで、合成則 RSS と平板 SST 参照 SSTm も同時に確定。空欄 5 キーは未承認のまま(タスク 2.2・7 章・MMS の判定は skip 継続)。
- [x] 1.4 SST の実装根拠を `datasets/knowledge/` に登録する。正典は Menter (1994) doi:10.2514/3.12149 だが、**保存形式(保存形)の式・全定数・SST-2003 の変更点(誤記の訂正を含む)は TMR の SST 頁に公開されているので、これを 1 次資料として登録する**: `https://tmbwg.github.io/turbmodels/sst.html`(旧 turbmodels.larc.nasa.gov/sst.html)。併せて全文が無料公開されている Menter, NASA TM-103975 (1992) `https://ntrs.nasa.gov/citations/19930013620` を保存形の根拠として登録し、`MISSING.md` の該当項目を更新する。**これが済むまで 6 章に着手しない**
  - 完了 2026-11-21: knowledge 041(Menter 1994 誌面版・第三者ミラー由来)/042(SST-2003 Begell 章)/036(TM-103975)を登録し、`MISSING.md` 更新。式の一次資料は `datasets/knowledge/tmr_equations/temp1sst.tex`(1994) と `temp4sst.tex`(2003 差分・誤記訂正)。**6 章に着手可能**。
- [x] 1.5 圧縮性 RANS への乱流モデル実装手順(`https://tmbwg.github.io/turbmodels/implementrans.html`、`Pr=0.72` / `Pr_t=0.90` / Sutherland、$(2/3)\rho k$ 項と生成項 $P=\mu_t S^2$ 近似の扱いは `noteonrunning.html`)と、SA 変種の一覧(`spalart.html`)を knowledge に登録する。**m / s / e 変種の命名は本プロジェクトの記録でも TMR の表記に揃える**
  - 完了 2026-11-21: `datasets/knowledge/tmr_pages/` に implementrans / noteonrunning / spalart 頁をミラーし、`tmr_pages/README.md` §3 に Pr=0.72 / Pr_t=0.90 / Sutherland と m/s/e 命名を転記。
- [x] 1.6 2D 検証ケースを収得する: VERIF/2DB 「2D Bump-in-channel」`https://tmbwg.github.io/turbmodels/bump.html`(格子と参照解。SA 8 コード、SSTm 4、SST-Vm 3、SST-2003m 3)。既存の `benchmarks/nasa_tmr/bump3d` と同系列なので `benchmarks/nasa_tmr/bump2d/` に置き、取得記録と SHA-256 を付ける
  - 完了 2026-11-21: `datasets/benchmarks/nasa_tmr/bump2d/` に 184 ファイル 245.5 MB(参照解 13 モデル別 + CGNS/UGRID/PLOT3D 格子 5 段階)。README / acquisition.json / CHECKSUMS.sha256 作成済。格子は NASA zip 配布のみと判明(`TMBWG/turbmodels` に `.cgns.gz` は無い)。
- [x] 1.7 2D 検証ケースを収得する: 2DBFS 「2D Backward Facing Step」`https://tmbwg.github.io/turbmodels/backstep_val.html`(格子は `backstep_grids.html`、実測は `Backstep_validation/cp.expnew.dat` / `cf.exp.dat` / `profiles.exp.dat`。Driver & Seegmiller 1985 doi:10.2514/3.8890、ERCOFTAC Classic C.30)。はく離点の公称値 $x/H_{reattach}=6.26\pm0.10$、$Re_H \approx 36000$ を基準記録へ転記する
  - 完了 2026-11-21: `datasets/benchmarks/nasa_tmr/backstep2d/` に 69 ファイル 97.1 MB(実測 cp/cf/profiles + CFL3D 参照 SA/SST/SSTV + Bradshaw d4 + 格子 4 zone 5 段階)。README に $x/H_{reattach}=6.26\pm0.10$、$Re_\theta=5000$($Re_H\approx36000$、旧版 50000 は訂正済み)を転記。
- [x] 1.9 (2026-11-21 追記・実施済み) 2D 検証ケースを収得する: VERIF/2DZP 平板 `https://tmbwg.github.io/turbmodels/flatplate.html`(実装検証)と `flatplate_val.html`(壁則・実験との比較)。格子は `FlatPlate/` quad 545x385、参照は $C_f$・抗力・$u^+$–$y^+$、`Effect_of_yplus` の $y^+$ 感度。**bump 系列に壁距離の数値配布が無いので、壁則適合の第 1 例は平板が主軸になる**
  - 完了 2026-11-21: `datasets/benchmarks/nasa_tmr/flatplate2d/` に原本 211 ファイル 48.2 MB(`FlatPlate/SA`・`FlatPlate/SST`・`FlatPlate_validation/` のモデル別 Cf/$u^+$–$y^+$・`Effect_of_yplus/effect_yplus.dat`)。README / acquisition.json / CHECKSUMS.sha256 作成済、SHA 照合全件 OK。plain SST(1994) の参照が `FlatPlate_validation/sst-cf_cfl3d.dat` にしか無い点(現行 `FlatPlate/SST/` は SST-Vm)を README と criteria `draft_notes` 4 に記録。
- [x] 1.10 (2026-11-21 追記・実施済み) 壁距離の実格子参照を収得する: VERIF/2DCJ 「2D Co-Flowing Jet」`https://tmbwg.github.io/turbmodels/shear.html`(旧称 2D Planar Shear。格子は `shear_grids.html`)の `mindist.dat`(節点ごとの `MinDistancetoNearestWall`。bump/flatplate/backstep 系列には壁距離の数値配布が無い)
  - 完了 2026-11-21: `datasets/benchmarks/nasa_tmr/coflowingjet2d/` に原本 91 ファイル 87.0 MB。`mindist.dat` は Tecplot 3 zone(`17x33, 17x33, 65x65` = 3 段階下の格子に対応)。README / acquisition.json / CHECKSUMS.sha256 作成済、SHA 照合全件 OK。生成アルゴリズムは不明なので **criteria の壁距離閾値は空欄のまま**、実測分布から導き直す運用にした(tasks 2.2)。
- [x] 1.8 `docs/s6_implementation.md` を作成し、方針(分離解・壁距離定義・負値対策・壁処理)と不採用案の理由、および 1.4〜1.7 の出典対応表を記入する
  - 完了 2026-11-21: 方針 7 論点と不採用理由(モノリシック 6×6 棄却の根拠=既存 44 箇所が 5×5 前提、SA-neg 不採用、SST-2003 は差分記録のみ、壁関数不採用、リミッタ定数 20 と 10 の対応)、出典対応表(knowledge 001/002/007/036/041/042 と tmr_equations/tmr_pages、ベンチマーク 4 ID)、閾値導出の実測表と再現コマンド、導出中に判明した注意点、未決 6 項目を記載。(2026-11-21 の承認後、同ファイルの該当節は「承認記録と残る未決事項」へ更新済み。未決は空欄 5 キー＋$S_{ref}/C_{ref}$ 定義)

## 2. 壁距離(A1)

- [x] 2.1 壁距離部品(2D)を追加する。構造格子は解析幾何で厳密、非構造格子は壁面交点探索 + 内挿。定義は「セル中心から最近傍壁面までの距離」に固定する
  - 完了 2026-11-21: `programs/include/rans/mesh/wall_distance.hpp` + `programs/src/mesh/wall_distance.cpp`(451 行)に `WallDistance` / `WallDistanceSpec` / `WallDistanceField` / `kWallDistanceUndefined = -1.0` を実装し、`rans_solver_lib` へ登録。定義は計画どおり「セル中心から最近傍壁面」1 種類に固定し、壁パッチ名は呼び出し側が `wall_patch_names` で明示する(境界側に wall 判定 API が無いため)。
  - **計画との差異(自己判断で変えた点)**: 「非構造格子は壁面交点探索 + 内挿」は実施せず、**構造・非構造で 1 本の経路**にした。理由: 現行 `Mesh` が節点座標を持たず(面中心 `centroid`・面積ベクトル・面積重心のみ)、節点を探して内挿する経路が作れないため。代わりに ①面中心の k-d ツリーで k 最近傍壁面(既定 k=4、同距離は面 index 順で決定論的)を集め ②最近傍壁面 f の内法線 `m = -n_f` と周囲壁面中心の偶数次最小二乗 fit `(a,b,c)` から `d = t − (a U² + b U V + c V²)` を評価し ③正値の最小値を採用する。平面壁では `a=b=c=0` になって平面距離と機械精度で一致し、曲壁では補正が 2 次で収束する(2.2 の実測)。
  - **実装中に判明して修正した 2 点**: ① fit stencil に**法線の違う壁面(直墙角の相手側壁)を混ぜる**と L 字形状に二次面を当てて角近傍だけ距離が壊れる → `dot(m_other, m) <= 0.7`(約 45 度)の面を除外した。除外後は直角 corner が機械精度になった ② stencil を 12 面へ広げると、円に二次面を当てた 4 次項汚染で適合曲率が過大になり(n_θ=32 で 1/(2R) 比 **+14.8%**、曲率誤差の収束次数も **0.98** へ劣化)→ **接する左右 3 面ずつの 6 面**に縮小(+8.7%、次数 2.05/2.01/2.00)。
- [x] 2.2 壁距離の幾何 Gate を追加する。既知形状(平板・円筒断面)で内部セルの相対誤差が許容値以内であることを判定する
  - 完了 2026-11-21(**実測記録まで・閾値の合否は判定していない**): `programs/tests/gates/s6_wall_distance_gate.cpp`(701 行、ctest 登録済)。`s6_wall_distance_gate: ALL PASS`、`ctest` は **9/9 PASS**(gate 5 本)。JSON 証拠: `results/S6/wall_distance_gate.json`(14 cases、`--json` オプション、非登録)。
  - 実測(平板系は解析値に対する相対誤差): 平板 1 壁 / 上下 2 壁 / 直角 corner / 幾何級数伸縮格子(`y_nodes` 40 層、壁第 1 セル ~2e-3) / 候補数 1 — **すべて max_rel = 0.000e+00(機械精度)**。`d_min`/`d_max` も解析値と一致(例: 上下 2 壁 12 等分で d_min=0.0625=Δy/2、d_max=0.6875)。
  - 円筒壁(R=1、手組み O グリッド、n_θ=32/64/128/256、n_r=8)は **整列格子**と**シアー格子**(半径 1 層ごとに Δθ の 0.5 だけねじる。整列格子ではセル中心が壁面中心と同じ方位に載り、曲率補正が完全に不活性化して判別力が無いため追加)の 2 とおき。整列格子は目標式 `ρ − R_c` へ **2.0e-16〜2.5e-16**、シアー格子は **5.95e-4 → 8.19e-5 → 1.73e-5 → 4.14e-6**(n_θ 倍に対して order **2.861 / 2.244 / 2.063** ≥ 1.5)で減少。適合曲率 `curv_rms` は 1/(2R)=0.5 に対して 0.5434→0.5105→0.5026→0.5006 と符号・桁が一致し、誤差は 2.049/2.012/2.003 次で減少。壁距離は全方位列で半径方向に単調増加。
  - **幾何上の限界(第 2 回承認の案に出す)**: 本アルゴリは壁の**面中心だけ**を使うので、一致目標は面中心の載る円 `R_c = R cos(π/n_θ)` であり、理想円筒面との差は格子自身の多面化ゆがみ **sagitta = R(1 − cos(π/n_θ))** で決まる(n_θ=32 で 4.815e-3、64 で 1.205e-3、128 で 3.012e-4、256 で 7.530e-5)。シアー格子の実測誤差は sagitta/2 以内で、**節点座標を持たない `Mesh` 表現では sagitta を越えられない**(アルゴリの誤差ではなく格子の定義差)。よって平板系の「機械精度」と曲壁の「格子依存」を分けて閾値を置くのが妥当。
  - 実格子に対する外部参照 `datasets/benchmarks/nasa_tmr/coflowingjet2d/mindist.dat`(Tecplot 3 zone = 格子 3 段階。bump 系列には図しかないため唯一の実測参照)との 1 対 1 比較は **BLOCKED(pass にしていない)**: TMR 2D 格子は Plot3d 系で、現行の読み込み経路は CGNS Unstructured のみ(`src/mesh/cgns_reader.cpp` の `only Unstructured CGNS zones are supported` で拒否)。Plot3d→内部形式の変換手順の決定が先。Gate 出力にも BLOCKED を印字している。→ **2026-11-21 に変換経路の実装を開始(下記 2.5)。Python 側は完了し、C++ 側リーダと定義差 2 件(節点値 vs セル中心、平面距離 vs 分節限定距離)が残るため、この比較自体は引き続き BLOCKED**。
  - 判定に使う 3 閾値のうち**曲壁 1 項目は 2026-11-21 第 2 回承認で確定**した: `max_rel_err_analytic_unstructured` を `max_err_vs_mesh_wall_over_cell_width = 0.25` へ置き換え、参照を格子自身の境界面(多面体)への厳密距離に変更。Gate が円筒 8 本すべてで合否を判定し(実測 worst `/h = 1.080e-01 <= 0.25`)、JSON へ `polar_cases` を記録。**残る 2 キー(`max_rel_err_analytic_structured` / `max_rel_err_mindist_dat`)は未承認のまま**で実測記録のみ。criteria の `content_sha256` は第 2 回反映後に再生成済(`criteria_lint` pass、第 1 回ハッシュは commit `921af65`)。
  - **2026-11-22 更新**: `max_rel_err_analytic_structured = 1.0e-12` は第 3 回承認で確定し、Gate の 5 ケース(平板 1 壁/上下 2 壁/候補数 1/伸縮/直墙角)が合否を判定(実測 worst `max_rel = 0.000e+00`)。mindist 側は第 3 回承認で作った判定式が**参照側の節点刻みを測る設計**だったため(壁面上節点に床値が入る)キーを空欄へ戻して skip。壁接は床値 Δ 基準 `max |d/(Δ/2)-1| <= 1.0e-12`(実測 3.808e-14)、非接は `p95 |r-1| <= 1.0e-9` と `max <= 1.0e-6`(実測 2.914e-10)という**第 4 回承認(2026-11-22 JST 13:34)で確定し、判定実行して verdict=pass**。`content_sha256 = 85ace1398f6aae…`(`criteria_lint` pass)。
- [x] 2.3 壁を持たない領域・入口/対称境界だけを持つ格子で、壁距離が未定義として検出されること、および暗黙のゼロや無限大が源項へ入らないことを Gate で確認する
  - 完了 2026-11-21: Gate ケース 6/7 で確認。壁 patch 指定なしは**全セル未定義**(`n_undefined = n_cells`)。値は有限の sentinel `kWallDistanceUndefined = -1.0`(NaN・inf は使わない)で、`at()` は `SolverError(InvalidParameter)`、閉包組立前に呼ぶ `check_all_defined()` が `InvalidParameter` で例外を投げるため、暗黙の 0 / inf が源項へ流れない。未知 patch 名は `InvalidBc`、壁 patch への内部面混入は `InvalidMesh`、`n_candidate_faces < 1` は `InvalidParameter`。2D 押し出し格子の `zmin`/`zmax` は非壁なので `wall_patch_names` に含めない(平板ケースは `ymin`/`ymax` のみで全セル定義)。
- [x] 2.4 再計算タイミング(初回 1 回の固定)をコードと文書に固定し、`wall_measures_` の既存使途と競合しないことを確認する
  - 完了 2026-11-21: `compute()` は `(&mesh, n_cells, n_candidate_faces, 壁 patch 名集合)` のキャッシュキーで同一なら再計算しない。Gate で `compute_calls()==1`(3 回呼称)、`reset()` 後は 2 回目で `at(0)` がビット同一(0 誤差)であることを確認。壁集合を変えると再計算されることも、上端セルの最短壁が逆転する(1.4375 ↔ 0.0625)ことで確認した。
  - `wall_measures_` との競合: 既存の `WallMeasure`(`programs/include/rans/bc/boundary_condition.hpp:29`)は面単位の `T_face / Q_w / tau_n / tau_t / mass_flux` など**壁面での熱流・応力の実測**で、`ViscousTerm` がステップごとに埋める別領域。セル中心の壁距離場とはデータも寿命も異なり競合しない。壁距離は新設の `WallDistanceField`(distance[]/defined[]/統計)が唯一の供給元で、**乱流輸送系(3 章)では閉包組立前に `check_all_defined()` を 1 回通す**運用で確定。

- [x] 2.5 TMR 2D 格子(PLOT3D `.p2dfmt` + V2k `.nmf`)を内部形式へ変換する経路を作る(A 案・人間承認済)。ゾーン融合・境界パッチ対応づけ・品質検査・`.rmesh` 書き出しまで
  - 完了 2026-11-21(**Python 側まで。C++ 側リーダは 2.6**): `programs/tools/processing/mesh_reader.py`(Tecplot FEQuadrilateral / PLOT3D 2D / .nmf の形式 reader)、`programs/tools/processing/grid2d.py`(宣言ベースのゾーン融合とパッチ対応づけ)、`programs/tools/processing/rmesh.py`(厚み 1 層 HEXA_8 押し出し → 品質検査 → `.rmesh` 入出力)、`programs/tools/scripts/tmr_grid_to_rmesh.py`(CLI + JSON レポート + 壁距離との突き合わせ)。テスト `programs/tests/verification/test_mesh_reader.py` は **17 passed**(合成 13 + 実データ 4。`datasets/` 不在環境は skip)。ruff / mypy は新規 4 ファイル無警告。
  - **融合は座標一致では作れない**: ノズル壁(y=0.5, x<0)は上下ゾーンで節点座標が完全一致するが両側とも壁。よって **.nmf の one-to-one 宣言だけで**融合し、宣言のない一致節点は別のまま残す。coflowingjet2d 3levdn は 5347 → 5281 節点(2 接続 × 33)、接続面の節点差は最大 **0.0**、宣言面の内部面化は 32/32・32/32。
  - **.nmf 面番号の対応を実測確定**(寸法 (A,B,C)=(退化次元,ni,nj) に対し面 1,2 は C 垂直 / 3,4 は A 垂直 / 5,6 は B 垂直。PLOT3D 標準の I/J/K 番号とはズレる)。coflowingjet2d の 17 面が全て実境界エッジに対応し、**.nmf が `viscous_solid` とする面は x∈[-10,0], y=0.5 で全 17 節点が mindist の床値 2.003073692e-03**、壁でない面の中央値は 0.225〜201.5(2 桁以上の差)。
  - 実測(`results/S6/mesh/*.report.json`、Git 非登録): jet 3levdn 5281 節点 / 5120 セル / ΣV 21000、bump 1levdn 226305 / 225280 / 257.4831254、backstep 3levdn 20297 / 19968 / 1490。3 例とも全セル正体積・内部面 1 対 1・境界面 1 回だけ・パッチ被覆完了を検査通過。backstep2d の `.nmf` は `Block#` 列が全行 `1` なので出現順へ振り替え **warning + exit 1**(黙って直さない)。LS89 のクォート無し境界名と bump/backstep の範囲分割面も reader 側で吸収。
  - **新規ギャップ(記録)**: `flatplate2d` には格子が添付されていない(`FlatPlate/` は結果 .dat と .nml のみ)。criteria の「flatplate=quad 545x385」は未充足で、平板検証は既存 `flat_plate_generator` の自作格子か別途入手が必要。
- [x] 2.6 C++ 側に `.rmesh`(内部バイナリ)リーダと centroid/d ダンプ CLI を追加する。`cgns_reader.cpp:34-125` の census・補償演算を共有ビルダへ抽出し、CGNS 経路の回帰は `s1_mesh_gate` で確認する
  - 完了 2026-11-22: 共有ビルダ `unstructured_builder.{hpp,cpp}`(DD 補償幾何・面 census・patch 割当・validate 閉合・`face_radius` 算出)、`.rmesh` リーダ `native_mesh_reader.{hpp,cpp}`(magic/version/nnpe・寸法と残余バイト・id 範囲・末尾残余の破損を全 `SolverError`)、`cgns_reader.cpp` は CGNS 解析専用に縮小。ダンプ CLI `programs/main/rmesh_field_dump.cpp`(CSV `cell,x,y,z,volume,h,d,d_defined` + 概要 JSON)。新 Gate `s6_rmesh_gate`(合成箱格子の正常系 + 破損 8 種拒否 + 宣言不整合 2 種)。`ctest` **10/10**、変更・新規 C++ は clang-tidy error 0(`box_generator` の既存様式 35 件は HEAD と同一・加算なし)
  - 実測(jet2d_3levdn): 5120 セル全定義・内面 10080/境界面 10560・`viscous_solid` 32 面/面積 20・d_min 1.00154e-03・d_max 195.342。重心 1 対 1 の最大ズレ 4.475e-08(Python 変換と C++ 補償演算の幾何は一致)
  - **付随修正(実測で判明)**: 旧壁距離は接平面の無限外挿で、ノズル板延長線上の遠方セルが d=0.0033(真の最近傍壁 149 先)に潰れていた(SA 破壊項 ∝ 1/d²・SST F1 が遠方で暴れる)。前面のみ `d = max(h−q, L−R_f)`(`face_radius`)で拘束し背面は従来どおり除外。Gate に `finite_wall_clamp`(4 セル 1e-12 厳密)と `nozzle_plate_backface`(同位置法線反向 2 面対・板裏漏れの実測バグ回帰)を追加。**既存検査(平板 0.000e+00・円筒 order 2.861/2.244/2.063・worst /h 1.080e-01)は不変**。詳細は `docs/s6_implementation.md` 2026-11-22 節
  - `mindist.dat` 定義差の実測(`programs/tools/scripts/mindist_compare.py` 新設): 遠方 n=4832 で median 0.99224・p95 1.0000000000141・min 0.1224(ノズル後端直下の細帯=TMR の分節限定距離との定義差)。→ 第 3 回承認(2026-11-22)で壁直上のみ判定するキーを記入したが、**同日の実測で判定式が無効と判明**: 壁直上 mix では p95 0.500・外れ 32/288=11.1% で fail。原因は `mindist.dat` が**壁面上の節点に 0 でなく床値(第一セル高さ Δ)**入れる定義で、壁に接する第一層セルは 4 節点平均 Δ / 当方の重心値 Δ/2 → ratio=0.5(32 セルの中央値 0.500000、31 件は 2e-14 以下、最大 9.283e-03 はノズル後端隅)。第 3 回承認時に「外れ 1 件」と書いたのは誤り(正しく 32 件)。
  - 対応(2026-11-22・AI 裁量): `rmesh_field_dump` CSV へ `n_wall_faces` 列を追加し、`mindist_compare.py` が**壁接 32 / 非接 256** を分けて分布を出すようにした(非接は p95 abs(r−1)=2.914e-10・外れ 0 件)。判定は `--criteria` のキーが揃ったときだけ実施し、空欄なら `verdict=skip`(fail のみ exit 1)。回帰 `programs/tests/verification/test_mindist_criteria.py`(10 件)。**基準は緩めておらず、キー空欄化は「判定しない」側の変更**。第 4 回承認は 1.0e-12(壁接・床値基準)/ 1.0e-9 / 1.0e-6(非接の 2 条件)で確定し、判定実行して pass(`docs/s6_implementation.md` 2026-11-22 節に実測表)

## 3. 乱流輸送系の骨格(A2)

- [x] 3.1 乱流輸送系の部品 API を定義する（輸送変数 n 本、対流・拡散・源項・境界の統一 API。**記憶 layout は n=2 対応〔スカラー主〕、輸送 step は現状スカラー 0 のみ**）。面・セルループ内に分岐を持たない
  - 完了 2026-11-23: `TurbField`（スカラー主・n=0/1/2）／`LeastSquaresGradient::compute_scalar_gradients`／`TransportSource`／`ScalarTransport`／`ScalarLineSgs`／`TurbBcSet` を追加。対流は 1 次上流、拡散は 2 点面差分、模型選択・BC 解決はループ外の 1 回だけ。統合 Gate `s6_turb_transport_gate` は **20 ケース ALL PASS**。
- [x] 3.2 乱流変数を載せる状態フィールドとワークスペースを追加し、既存の平均流 `StateField` / `ResidualWorkspace` の確保・破棄手順に統合する
  - 完了 2026-11-24: `TurbField` は独立部品として保持し、driver の `Solver` 構築箇所で `resize(n_cells, 1)` する（`--turb sa` 経路）。`StateField` / `ResidualWorkspace` は変更せず、`CoupledSolver` の層流パス（n=0）が素の `Solver::run` とビット一致することを Gate `laminar_passthrough_bit_identical` が検査。
- [x] 3.3 閉包 map へ乱流場を渡す経路を追加し、`ViscousTerm` の `mu_t_ / kappa_t_ / mu_eff_` 既存配線をそのまま流用する
  - 完了 2026-11-23: `ViscousTerm` へ `SaModel`（`TurbField` を参照）を注入するだけの配線。Gate `closure_mu_eff_bitexact` が `mu_eff = mu_mol + μ_t` と同一入力 2 回評価のビット一致を検査。
- [x] 3.4 外側連成ループ(平均流解 → $\mu_t$ 更新 → 輸送系解 → 収束判定)を追加する。収束判定は平均流残差と輸送系残差の両方を含む
  - 完了 2026-11-23: `CoupledSolver::run` が平均流 run → 輸送 step × N → L2 記録を行い、平均流収束かつ輸送残差の相対変化（分母は初回 L1）で判定。上限到達時は `converged=false` を正直に返す（`coupled_not_converged_honest`）。2026-11-24 に `flat_plate_main --turb sa` へ配線し、実機で外側 20 反復・未収束を記録。
- [x] 3.5 乱流モデルを層流に設定した S5 承認構成で `ctest` 8/8 と Blasius 検証を再現実行し、change 適用前との一致を記録する(回帰の基礎)
  - 完了 2026-11-23: Blasius 3 格子の全誤差量・格子収束次数（`p_obs_u=1.9641` / `p_obs_cf=1.8450`）は `STATUS.md` の S5 確定値と一致（回帰 PASS）。2026-11-24 の driver 配線後も `./build/flat_plate_main --nx 48 --ny 24 --steps 100` の stdout は変更前と `diff` 完全一致、`ctest` は **13/13**。

## 4. SA 実装(B1〜B3)

- [x] 4.1 SA の生成項・破壊項・輸送拡散を実装する(出典: knowledge 001、低 Re 整理は 002、実装の訂正は 007。式番号をコメントへ対応付ける)
  - 完了 2026-11-24: `SaModel` が temp1.tex Eq.(1)〜(23) の定数・式を実装。破壊括弧は f_t2 込み（一次資料どおり）で、生成 c_b1(1−f_t2)Ŝν̂・c_b2/σ|∇ν̂|²・拡散 (ν+ν̂)/σ。式 ↔ 出典 ↔ 関数の対応表は `docs/s6_implementation.md` 4.4 節。
- [x] 4.2 破壊項の陰線形化を入れ、剛性に対する CFL 下限と発散時の挙動を測定する
  - 完了 2026-11-24: `Λ = c_w1 f_w ν̂_old/d²` を step 入口で凍結し対角 +VΛ へ。cfl ∈ {1, 5, 20, 100, 1000} の再実測表は `docs/s6_implementation.md` 4.2 / 4.5 節。全 cfl で Λ·dt_c ≫ 1 であり、陰化なしは clip 前が負化して D4 が 0 へ戻す。
- [x] 4.3 負 $\tilde\nu$ 対策をクリップ形 1 種類だけで実装し、負許容形を置かないことを確認する
  - 完了 2026-11-24: `TurbField::clip_min()` の 1 本のみ（`src/turb/` に切替フラグ・負許容形なしを diff で確認）。Gate `sa_clip_no_negative` が負向き合成源でも ν̂ ≥ 0 ・ μ_t ≥ 0 を検査。SA-neg 不採用の理由は `docs/s6_implementation.md` 4.8 節。
- [x] 4.4 乱流境界条件を実装する(壁 $\tilde\nu = 0$、入口 $\tilde\nu/\nu = 3$、遠方・流出での保存)
  - 完了 2026-11-24: `TurbWallZeroBc` / `TurbInletRatioBc(3.0)` / `TurbPreserveBc` を配線。Gate 3 ケース（符号付き壁面流束・入口 4.5・遠方ビット一致）と 20×10 チャネルの 20 step スモークが通過。`flat_plate_main --turb sa` では plate=wall、inflow=ratio3、farfield/outflow=preserve。
- [x] 4.5 `s6_sa_gate` を 1 本追加する。同一実行内で conformability(均一流で源項が機械精度)、乱流量の有限性、異常値検知、保存則収支をまとめて判定する
  - 完了 2026-11-24: Gate `s6_sa_gate` は **15 ケース ALL PASS**（元 11 ケース＋`sa_finite_after_coupled_run` / `sa_chi_outlier_detected` / `sa_conservation_identity` / `sa_json_written`）。conformability は s = Λ = 0 の機械精度、異常値検知は ν̂ = 1e6ν で χ > 3e4、保存則収支は ΣR = 境界正味流束 + ΣV(Λφ−s) が誤差 0。`--json` 出力に gate 名・全ケース名・`verdict: ALL PASS` を記録。`ctest` **13/13**。

## 5. SA の 2D 検証(B4) — **2026-11-24 close(人間の承認)**

本章の完了範囲は**段階 1(速度場を凍結した SA 輸送 MMS で空間次数 2 を実測)と層流極限**まで。
未達だった 2 項目(NS+SA 連成 MMS、収束解での壁則検証)は**新章 5b へ移設**した(移設先 5b.1 / 5b.2)。
理由は実測で、連成が `converged=false`・残差比 0.60〜0.97 で未収束のまま収束解に届かないため
本章の判定基準では合格にできない(`docs/s6_implementation.md` 5.15.2・5.15.4)。
`mms.tol_p = 0.05` は 2026-11-24 第 5 回承認で確定し、段階 1 の MMS は `verdict = pass`。

- [x] 5.2 Couette / Poiseuille の層流極限で、$\tilde\nu$ が解に寄与しない条件の速度分布が層流解析解に一致することを測る
  - 完了 2026-11-24: `sa_laminar_limit_verification.cpp` が criteria の収束条件(残差 3 桁低下＋直近 100 step の増減 < 1e-5)を実装し本文 sha256 を固定。Couette 最大誤差 5.56e-10(ny=16/24/32)、Poiseuille 1.28e-4(32/64/128 で単調低減)、SA あり/なし差 ≤ 1e-13、クリップ 0。`--nu-ratio 1.0` で χ 峰 7.8/5.8・速度差 4.24e-2/3.92e-2 m/s へ拡大し、vacuous test でないことを動的に確認。Couette ny≥48 は低下 1.36 桁で skip。
- [x] 5.4 検証結果を `results/S6/` の JSON と診断プロットへ保存し、再現コマンドを `docs/s6_implementation.md` へ記録する
  - 完了 2026-11-24: `results/S6/mms_sa.json` / `mms_sa_task6d.json` / `mms_sa_tolp_approved.json` / `laminar_limit_sa.json`、診断プロット `results/S6/sa_mms_convergence.png` と `results/S6/wall_law/wall_law_comparison.png`(元 CSV 3 本)を保存。再現コマンド・実測表・不成立手法は `docs/s6_implementation.md` 5.9〜5.15 節に記録。`results/` は規則どおり Git 登録外で、`git add -f` は使っていない。

## 5b. 連成 MMS と収束解での壁則検証(B4b) — 2026-11-24 に 5 章から移設

5 章 close 時に未達だった 2 項目を移した章。製品変更を行うこと自体は 2026-11-24 に人間の承認を得ており、**どの形にするかは未確定**。
原因の切り分け状況と外部への調査依頼、および 2026-11-25 の回答への実測結果は `docs/s6_coupled_convergence_consult_20261124.md`(§8・§9)。

**2026-11-25 の外部照合で判明した方向修正**(詳細は `docs/s6_implementation.md` 5.16〜5.18 節):
- 「μ_t との結合が連成停滞の原因」は**棄却**。生残差を平均流更新前／更新後・輸送更新前／輸送更新後の
  3 時点で測り、SA 更新の影響は最大 **+0.07 %**(序盤は 2 % 下げる)と実測。停滞は平均流ソルバ側
  (200 step で生残差 4.9 % しか下がらない)。
- ν̂ が平衡値に育たない原因は**入口条件と S̃ の壁近傍挙動**。壁距離は d/y 偏差が全 46080 セル **0.0000** で棄却、
  対流は他項より **4 桁小さく**(conv/V ~4e-5 に対し s_net ~1)、ν̂ プロファイルは x に依存しない。
  入口近傍の壁第一セルでは Ω=9.97 s⁻¹ に対し ν̂·f_v2/(κ²d²) = **−8.446e+06** が勝って S̃<0 とし、生成が負(ν̂ を破壊)。
- したがって **block-coupled 化では解けない**。

**2026-11-25 の収束速率の切り分けで 5b の前提を解消**(詳細は `docs/s6_implementation.md` 5.19 節):
- 平均流が定常解に達しない原因は**時間進行部品(LUSGS 前進・後退 1 スイープ)の収束速率**と確定。
  格子・境界条件・流束を固定して進行部品だけ差し替えた分離実験で、`lusgs` 2000 step は残差比 0.7679 のまま
  δ_99 が x に一定、`newton` 200 step は残差比 1.789e-5 で δ_99 が成長し Blasius に 3〜8 % 一致。
  LUSGS を 100000 step まで延すと残差比 0.004826 まで下がり δ_99 が成長し始めるので、**構造的な固定点ではなく収束不足**。
- 上記「項別収支」の測定は**未収束の平均流に対するもの**だったため、対流 4 桁小・ν̂ プロファイルが x に依存しない
  という結論は留保付き。収束解での測り直しを 5b.2 の手順に含める。
- 5b で使う平均流の進行部品は `flat_plate_main --mean-solver newton`(`--nk-warm` 既定 200 の LUSGS 予備進行が必須。
  予備進行なしは一様初期状態から線探索が全 step を却下して凍結する)。入口 ν̂ の壁面方向の扱いは収束解を測ってから判断する。

- [x] 5b.1 NS+SA 連成の MMS を設計・実装する(壁を含まない Dirichlet 囲い、既知の製造源を与える)。3 格子系列で空間次数を測定する
  - 完了 2026-12-08: `sa_coupled_mms_verification.cpp` を新設し ctest に `sa_coupled_mms_verification_quick` を登録。32²/64²/128² 全格子で残差 8〜12 桁低下・クリップ 0・`analytic_source_fd_err = 2.99e-10`。`results/S6/mms_coupled.json`（`verdict = "report_only"`）に記録。64→128 の $p_{\mathrm{obs}}(L_2)$ は $\rho=1.211, u=1.400, v=1.297, T=1.194, \tilde\nu=0.968$。$\mu_t=0$ 自己検証で $u$ 誤差 77 倍・$T$ 誤差 2740 倍の変化を確認。次数低下の要因（`ScalarTransport` 境界面 `mdot` と `MmsDirichletBc` のセル中心評価による $O(h)$ 境界誤差）を `docs/s6_implementation.md` 5b.1 節に記録。
- [x] 5b.2 ZPG 平板で $u^+$–$y^+$ 分布と $\tilde\nu$ 分布を取得し、対数則適合と壁第一点 $y^+ \le 1$ を記録する(参照は knowledge 001/002 の図表、定性一致まで)
  - 完了 2026-12-09: 48×240・Newton・`--outer-iters 15 --steps 80 --transport-steps 40 --turb-inlet-ratio 30` で実行（`results/S6/wall_law_5b2/sa48x240_r30_o15.{csv,json}`・`summary.json`）。平均流残差 46708→0.0487（約 6 桁低下）、全断面 $y^+_{\min} \in [0.665, 0.880] \le 1$。$x=0.2928$（$Re_x=7.57\times10^5$）で粘性底層 $|u^+/y^+-1|\le 0.0072$、内対数層（$30\le y^+\le 150$）は $y^+=30.1/59.5/119.6$ で対数則差 $+0.042/+0.168/+0.473$（見かけの $\kappa=0.353$、最大偏差 $0.715$）、$\tilde\nu/(u_\tau d)=0.409\to 0.389\approx \kappa=0.41$、$C_f=3.629\times10^{-3}$（Schlichting $3.950\times10^{-3}$ の約 8 % 差・層流の 4.8 倍）で定性一致を確認。$y^+>200$ は低 $Re_x$ の Coles 伴流により上昇（$30\le y^+\le 300$ で $\kappa=0.306$）。入口比既定 3.0 は不変とし、低 Re（$Re_L=7.88\times10^5$）の $f_{t2}$ 込み SA では比 30 が乱流枝トリガに必要である旨を `docs/s6_implementation.md` 5b.2 節に記録。

## 6. k-ω SST 実装(C1)

- [x] 6.1 $k$ と $\omega$ の輸送 2 本 + 交差拡散項 + F1/F2 ブレンディングを実装する(出典は 1.4 で登録した文献。本番既定は承認済み Menter 1994 SSTm・`temp1sst.tex` Eq.(1)〜(39))
  - 完了 2026-12-08: `SstModel`（`sst_model.{hpp,cpp}`）と `ScalarTransport` 2 変数輸送（`MultiTransportSource` / `set_multi_source` / `set_bc(scalar_idx)`）を実装。既存の 1 変数 SA 経路は不変。
- [x] 6.2 低 Reynolds 数修正と $\omega$ 壁境界($\omega = 60\nu/(\beta_1 d^2)$ 形)を実装する。壁関数は入れない
  - 完了 2026-12-08: `TurbWallOmegaBc(beta1=0.075)` と `TurbWallZeroBc`（$k_{\mathrm{wall}}=0$）を実装し、壁関数は未導入。
- [x] 6.3 $k$, $\omega$ の下限クランプを 1 種類だけ実装し、負値が解へ伝播しないことを確認する
  - 完了 2026-12-08: `TurbField::clip_min` 1 種のみ（$k\ge 0$, $\omega\ge \omega_{\mathrm{floor}}$）。`s6_sst_gate` の `sst_clip_and_bcs` で検査。
- [x] 6.4 $k_\infty$, $\omega_\infty$ の入口条件の定義を決定し、SA の入口条件との対応関係を `docs/s6_implementation.md` に記録する(設計書 D6/D7 の未決事項の解消)
  - 完了 2026-12-08: `TurbInletFixedBc` を追加し、`flat_plate_main --turb sst` で $\omega_\infty = 5 U_\infty / L$、$k_\infty = (\chi_\infty f_{v1}(\chi_\infty))\nu_\infty\omega_\infty$ として SA 入口渦粘性比との対応を `docs/s6_implementation.md` に記録。
- [x] 6.5 SST の閉包 map($F_1/F_2$ 経由の渦粘性・乱流熱伝導率)を 2 章の壁距離と接続する
  - 完了 2026-12-08: `SstModel::compute_eddy_viscosity` が `WallDistanceField`（構築時全定義検査）と 2D 渦度 $\Omega$ から $F_2 \to \mu_t \to \kappa_t = c_p\mu_t/Pr_t$ を計算。

## 7. k-ω SST の 2D 検証(C2)

- [x] 7.1 `s6_sst_gate` を 1 本追加する(conformability、有限性、異常値検知、保存則収支)
  - 完了 2026-12-08: `programs/tests/gates/s6_sst_gate.cpp`（7 ケース ALL PASS、ctest 登録済、`results/S6/s6_sst_gate.json`）。$k, \omega$ 両式の保存則収支を機械精度で確認、`flat_plate_main --turb sst` 実機スモーク通過。
- [x] 7.2 NS+k+ω 連成の MMS を 3 格子系列で実施し、設計次数を測定する
  - 完了 2026-12-09: `sst_coupled_mms_verification.cpp` を新設し ctest に `sst_coupled_mms_verification_quick` を登録。32²/64²/128² 全格子でクリップ 0・`analytic_source_fd_err = 2.78e-10`、`results/S6/mms_sst_coupled.json`（`verdict = "report_only"`）。64→128 の $p_{\mathrm{obs}}(L_2)$ は $\rho=1.210, u=1.392, v=1.377, T=1.025, k=0.964, \omega=0.935$（5b.1 SA 連成と同一の $O(h)$ 境界誤差構造）。$\mu_t=0$ 比較で $u$ 54 倍・$T$ 1186 倍、反復感度 `6.59e-4 <= 0.01`。
- [x] 7.3 ZPG 平板で SST の $u^+$–$y^+$ 分布と壁則適合を測定する(SA と同一格子・同一条件)
  - 完了 2026-12-09: 48×240・Newton・`--outer-iters 15 --steps 80 --transport-steps 40 --turb-inlet-ratio 30` で実行（`results/S6/wall_law_7_3/sst48x240_r30_o15.{csv,json}`）。$y^+_{\min}=0.399\le 1$・粘性底層 $|u^+/y^+-1|\le 0.0318$ は一致したが、$\omega_{\mathrm{wall}}\approx 2.86\times10^7\text{ s}^{-1}$ の壁法線剛性により 1-sweep スカラー LU-SGS が未収束（`transport_l2=6.12e5`、`mean_final_res=1457.9`）となり $C_f=1.296\times10^{-3}$・対数層未到達（$\kappa_{\mathrm{app}}=0.067$）のまま停滞。原因と SA 比較を `docs/s6_implementation.md` 7.3 節へ記録。
- [x] 7.4 検証結果を `results/S6/` へ保存し、再現コマンドを記録する
  - 完了 2026-12-09: `results/S6/s6_sst_gate.json`、`results/S6/mms_sst_coupled.json`、`results/S6/wall_law_7_3/sst48x240_r30_o15.{csv,json}` を保存し、再現コマンドを `docs/s6_implementation.md` 7.2〜7.4 節へ記録。

## 8. 交差検証と統合(C3)

- [x] 8.1 交差検証の 2D 形状を確定する: 第 1 例 VERIF/2DZP 平板、第 2 例 **VERIF/2DB bump-in-channel**(格子と SA/SST 参照解を 1.6 で収得)、第 3 例 **2DBFS backward facing step**(はく離あり・実測ありを 1.7 で収得)。bump2d は収得済みの bump3d と同系列なので、2D で確立した手順を 3D へそのまま移せる
  - 完了 2026-12-09: 3 形状確定。`bump2d_4levdn.rmesh`（3,520 セル、`cfl3d_typical.inp` より `SREF=1.5, CREF=1.5` 確定）と `backstep2d_4levdn.rmesh`（4,992 セル）を `.rmesh` 変換し、汎用ドライバ `programs/main/rmesh_rans_main.cpp` を整備。
- [x] 8.2 SA と SST を同一格子・同一条件で解き、抗力係数・表面圧力分布・はく離点位置の比較表を `results/S6/` に生成する(後処理は `programs/tools/` へ置く)。bump2d では TMR の参照解(SA 8 コード / SSTm 4 コード)との突き合わせを、backstep では実測のはく離点 $x/H=6.26\pm0.10$ と表面 $C_f$・$C_p$ との比較を、それぞれ交差検証に含める
  - 完了 2026-12-09: `programs/tools/scripts/s6_cross_validation.py` で 3 ケースを集計し `results/S6/cross_validation_2d.json` および壁面 CSV（`results/S6/cross_val/*_wall.csv`）を出力。`bump2d` では $C_L$ が SA `0.02386`（CFL3D `0.02350`〜FUN3D `0.02416` の中間）、SST `0.02443`（CFL3D `0.02352`〜FUN3D `0.02514` の中間）と一致。一方、非構造 Block-Jacobi 停滞により `bump2d` の $C_{Dv}$ は TMR 比約 5 倍、`backstep2d` は再付着点未形成（`null`）と正直に記録。
- [x] 8.3 分離連成の収束性を 2D で評価し、収束しないケースがあれば原因を記録して escalate 方針(陰処理範囲拡大 → 交差ヤコビアン → 6×6 化)のどれを採ったかを実測付きで決定する
  - 完了 2026-12-09: 構造 SA 平板は約 6 桁収束、構造 SST 平板は $\omega$ 壁剛性（1-sweep LU-SGS 不足）で停滞、非構造 `.rmesh`（bump2d / backstep2d）は Block-Jacobi フォールバックで 1〜1.5 桁停滞と特定。Escalate 方針は**第 1 段階（陰処理範囲拡大: 非構造 v2 壁法線 Line-SGS ＋ スカラー壁法線三重対角陰緩和）**を優先採用と決定し、`docs/s6_implementation.md` 8.3 節へ記録。
- [x] 8.4 `STATUS.md` を S6 進行中の最新状態へ更新し、`docs/s6_implementation.md` に不成立手法・実測表・再現コマンドを確定させる
  - 完了 2026-12-09: `docs/s6_implementation.md` 7.3〜8.5 節および `STATUS.md` を最新実測値へ更新。`ctest` **21/21 PASS**。
- [x] 8.5 2D 検証の機械判定を `results/S6/acceptance.json` へ出力する(criteria 未承認の項目は skip とし、pass にしない)
  - 完了 2026-12-09: `results/S6/acceptance.json` 生成（**6 PASS / 0 FAIL / 5 SKIP**、`all_required_pass = false`, `s6_pass_claimable = false`）。未承認キー・単一粗格子・未収束ベンチマークはすべて正直に `skip` として記録。
  - 追補 2026-12-09（非構造格子対応 v2 ＋ スカラー壁法線ライン陰解法による再測定完了）: `LineSgsPreconditioner` 壁法線鎖 CSR 化と `ScalarLineSgs::solve_line` を実装（`s6_unstructured_recon_gate` 13/13 PASS、`ctest` 21/21 PASS）。再測定により SST 48×240 平板は `transport_l2` 260 倍低下・$C_f=3.818\times 10^{-3}$（Schlichting 差 3.3%・SA 差 5.2%・対数層平均偏差 `+0.022`）へ到達、`bump2d` は $C_D$ 20〜28% 改善・SA⇔SST 差 2.6% へ収束、`backstep2d` は SA `x/H=2.652` / SST `x/H=2.684` で剥離再付着渦を初検出（詳細 `docs/s6_implementation.md` 8.6 節）。

## Workflow follow-up

- [x] criteria `turbulence_2d.toml` の人間承認(閾値・必須合否条件の確定、承認メタデータと本文ハッシュの記入)を取得する
  - 完了 2026-11-21(第 1 回・部分承認): 承認値と判断は上文の 1.3 と `docs/s6_implementation.md` の承認記録に転記。`criteria_lint` は `criteria:turbulence_2d` で **pass**
- [x] criteria `turbulence_2d.toml` の**第 4 回承認**を取得した(2026-11-22 JST 13:34・mindist 判定 3 キー)。第 1〜3 回(2026-11-21 / 2026-11-21 / 2026-11-22)で確定済み: 数値入りの項目、曲壁 `max_err_vs_mesh_wall_over_cell_width = 0.25`、`max_rel_err_analytic_structured = 1.0e-12`(Gate が合否判定済)。**mindist 判定は第 3 回承認の式が無効と判明して空欄へ戻した**(参照側が壁面上節点に床値を入れるため壁接/非接を分ける必要がある)。確定値は 1.0e-12(壁接は床値 Δ 基準)/ 1.0e-9 / 1.0e-6(非接)。割合条項と判定帯は廃止。`docs/s6_implementation.md` 2026-11-22 節に実測表。判定実行済みで `verdict=pass`
- [ ] criteria の**残る空欄 1 キー**(後方段差の同一モデル参照差 `reattach_vs_same_model_ref_abs_tol`)を、実測値から案を作って承認を取る。承認されるまで該当比較は skip。**MMS `tol_p` は 2026-11-24 第 5 回承認で 0.05 が確定**し、段階 1 の SA 輸送 MMS は `verdict = pass`(`docs/s6_implementation.md` 5.15.7・5.15.9)。不使用のまま残した mindist 旧キー 3 は判定に使わない
- 承認済みの閾値で 2D 検証を実行 → `acceptance.json` の合格化(空欄 4 キーは skip のまま) → S6 判定を人間へ提出(段階 close は人間の宣言)
- 3D 段(`s6b-3d-preconditioning`)の OpenSpec change を起案する。内容は 3D 前処理と無言フォールバックの禁止、matvec 軽量化(fp32 複素歩幅・限制子 active set 凍結)、分離連成の Anderson 加速、TMR bump3d の格子系列と criteria 比較
- [x] 可視化基盤（visualization Tasks 1–9: 解場ダンプ `--field-out` → `field_io.py`/`field_derived.py` 導出 → `case_violations.py` 判定/超過度場 → `plot_case.py` 7 場+超過度マップ+診断図+一覧 → `validation_runner` ケースマニフェストモード）を実データ 2 系組（`flatplate_laminar` flow / `jet2d_mesh`）で実測し、`docs/s6_implementation.md` の「可視化・超過度（2026-11-22）」に実測記録（セル数・サイズ・時間・枚数・発散実行）を完了（2026-11-22）
- [x] `--field-out` 契約を第 3 章以降の載せ台として固定
