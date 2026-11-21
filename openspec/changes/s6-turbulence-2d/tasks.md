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

- [ ] 2.1 壁距離部品(2D)を追加する。構造格子は解析幾何で厳密、非構造格子は壁面交点探索 + 内挿。定義は「セル中心から最近傍壁面までの距離」に固定する
- [ ] 2.2 壁距離の幾何 Gate を追加する。既知形状(平板・円筒断面)で内部セルの相対誤差が許容値以内であることを判定する
  - 実格子に対する外部参照として `datasets/benchmarks/nasa_tmr/coflowingjet2d/mindist.dat` を使う。TMR が公式に配布する節点ごとの `MinDistancetoNearestWall`(Tecplot 3 zone、`17x33, 17x33, 65x65` = 3 段階下の格子に対応)。bump 系列には壁距離の数値配布が無い(`bump_mindist.jpg` 等の図のみ)ため、実格子での検証はこの 1 件が唯一の参照になる
  - 判定に使う 3 閾値(`max_rel_err_analytic_structured` / `_unstructured` / `_mindist_dat`)は criteria で**未承認の空欄**。よって本 Gate は「実測分布の記録」までを行い、合否は判定しない。初測値から `max(相対誤差) を 2 倍して上切り`した案を提示し、**第 2 回承認**を取ってから合格化する方法を追加する
- [ ] 2.3 壁を持たない領域・入口/対称境界だけを持つ格子で、壁距離が未定義として検出されること、および暗黙のゼロや無限大が源項へ入らないことを Gate で確認する
- [ ] 2.4 再計算タイミング(初回 1 回の固定)をコードと文書に固定し、`wall_measures_` の既存使途と競合しないことを確認する

## 3. 乱流輸送系の骨格(A2)

- [ ] 3.1 乱流輸送系の部品 API を定義する(輸送変数 n 本、対流・拡散・源項・境界の統一 API、n = 1 / 2 を同一配線で扱う)。面・セルループ内に分岐を持たない
- [ ] 3.2 乱流変数を載せる状態フィールドとワークスペースを追加し、既存の平均流 `StateField` / `ResidualWorkspace` の確保・破棄手順に統合する
- [ ] 3.3 閉包 map へ乱流場を渡す経路を追加し、`ViscousTerm` の `mu_t_ / kappa_t_ / mu_eff_` 既存配線をそのまま流用する
- [ ] 3.4 外側連成ループ(平均流解 → $\mu_t$ 更新 → 輸送系解 → 収束判定)を追加する。収束判定は平均流残差と輸送系残差の両方を含む
- [ ] 3.5 乱流モデルを層流に設定した S5 承認構成で `ctest` 8/8 と Blasius 検証を再現実行し、change 適用前との一致を記録する(回帰の基礎)

## 4. SA 実装(B1〜B3)

- [ ] 4.1 SA の生成項・破壊項・輸送拡散を実装する(出典: knowledge 001、低 Re 整理は 002、実装の訂正は 007。式番号をコメントへ対応付ける)
- [ ] 4.2 破壊項の陰線形化を入れ、剛性に対する CFL 下限と発散時の挙動を測定する
- [ ] 4.3 負 $\tilde\nu$ 対策をクリップ形 1 種類だけで実装し、負許容形を置かないことを確認する
- [ ] 4.4 乱流境界条件を実装する(壁 $\tilde\nu = 0$、入口 $\tilde\nu/\nu = 3$、遠方・流出での保存)
- [ ] 4.5 `s6_sa_gate` を 1 本追加する。同一実行内で conformability(均一流で源項が機械精度)、乱流量の有限性、異常値検知、保存則収支をまとめて判定する

## 5. SA の 2D 検証(B4)

- [ ] 5.1 NS+SA 連成の MMS を設計・実装する(壁を含まない Dirichlet 囲い、既知の製造源を与える)。3 格子系列で空間次数を測定する
- [ ] 5.2 Couette / Poiseuille の層流極限で、$\tilde\nu$ が解に寄与しない条件の速度分布が層流解析解に一致することを測る
- [ ] 5.3 ZPG 平板で $u^+$–$y^+$ 分布と $\tilde\nu$ 分布を取得し、対数則適合と壁第一点 $y^+ \le 1$ を記録する(参照は knowledge 001/002 の図表、定性一致まで)
- [ ] 5.4 検証結果を `results/S6/` の JSON と診断プロットへ保存し、再現コマンドを `docs/s6_implementation.md` へ記録する

## 6. k-ω SST 実装(C1)

- [ ] 6.1 $k$ と $\omega$ の輸送 2 本 + 交差拡散項 + F1/F2 ブレンディングを実装する(出典は 1.4 で登録した文献。定数は 2003 訂正版に揃える)
- [ ] 6.2 低 Reynolds 数修正と $\omega$ 壁境界($\omega = 60\nu/(\beta_0 d^2)$ 形)を実装する。壁関数は入れない
- [ ] 6.3 $k$, $\omega$ の下限クランプを 1 種類だけ実装し、負値が解へ伝播しないことを確認する
- [ ] 6.4 $k_\infty$, $\omega_\infty$ の入口条件の定義を決定し、SA の入口条件との対応関係を `docs/s6_implementation.md` に記録する(設計書 D6/D7 の未決事項の解消)
- [ ] 6.5 SST の閉包 map($F_1$ 経由の渦粘性・乱流熱伝導率)を 2 章の壁距離と接続する

## 7. k-ω SST の 2D 検証(C2)

- [ ] 7.1 `s6_sst_gate` を 1 本追加する(conformability、有限性、異常値検知、保存則収支)
- [ ] 7.2 NS+k+ω 連成の MMS を 3 格子系列で実施し、設計次数を測定する
- [ ] 7.3 ZPG 平板で SST の $u^+$–$y^+$ 分布と壁則適合を測定する(SA と同一格子・同一条件)
- [ ] 7.4 検証結果を `results/S6/` へ保存し、再現コマンドを記録する

## 8. 交差検証と統合(C3)

- [ ] 8.1 交差検証の 2D 形状を確定する: 第 1 例 VERIF/2DZP 平板、第 2 例 **VERIF/2DB bump-in-channel**(格子と SA/SST 参照解を 1.6 で収得)、第 3 例 **2DBFS backward facing step**(はく離あり・実測ありを 1.7 で収得)。bump2d は収得済みの bump3d と同系列なので、2D で確立した手順を 3D へそのまま移せる
- [ ] 8.2 SA と SST を同一格子・同一条件で解き、抗力係数・表面圧力分布・はく離点位置の比較表を `results/S6/` に生成する(後処理は `programs/tools/` へ置く)。bump2d では TMR の参照解(SA 8 コード / SSTm 4 コード)との突き合わせを、backstep では実測のはく離点 $x/H=6.26\pm0.10$ と表面 $C_f$・$C_p$ との比較を、それぞれ交差検証に含める
- [ ] 8.3 分離連成の収束性を 2D で評価し、収束しないケースがあれば原因を記録して escalate 方針(陰処理範囲拡大 → 交差ヤコビアン → 6×6 化)のどれを採ったかを実測付きで決定する
- [ ] 8.4 `STATUS.md` を S6 進行中の最新状態へ更新し、`docs/s6_implementation.md` に不成立手法・実測表・再現コマンドを確定させる
- [ ] 8.5 2D 検証の機械判定を `results/S6/acceptance.json` へ出力する(criteria 未承認の項目は skip とし、pass にしない)

## Workflow follow-up

- [x] criteria `turbulence_2d.toml` の人間承認(閾値・必須合否条件の確定、承認メタデータと本文ハッシュの記入)を取得する
  - 完了 2026-11-21(第 1 回・部分承認): 承認値と判断は上文の 1.3 と `docs/s6_implementation.md` の承認記録に転記。`criteria_lint` は `criteria:turbulence_2d` で **pass**
- [ ] criteria `turbulence_2d.toml` の**第 2 回承認**を取得する。対象は空欄 5 キー(壁距離 3 閾値、後方段差の同一モデル参照差 `reattach_vs_same_model_ref_abs_tol`、MMS `tol_p`)。初測の実測値から案を作って提示し、承認後に本文ハッシュを再生成する。承認されるまで該当比較は skip
- 承認済みの閾値で 2D 検証を実行 → `acceptance.json` の合格化(第 2 回承認前の空欄 5 キーは skip のまま) → S6 判定を人間へ提出(段階 close は人間の宣言)
- 3D 段(`s6b-3d-preconditioning`)の OpenSpec change を起案する。内容は 3D 前処理と無言フォールバックの禁止、matvec 軽量化(fp32 複素歩幅・限制子 active set 凍結)、分離連成の Anderson 加速、TMR bump3d の格子系列と criteria 比較
