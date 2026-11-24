# 外部調査依頼: 圧縮性 Newton-Krylov ソルバの前処理停滞（GMRES が毎 step 予算を使い切る問題）の検証結果と相談事項

- 作成日: 2026-11-21（対象リポジトリ HEAD `02aba52`・ブランチ `s5-dev`）
- 依頼の趣旨: 下記の実装・測定は完了済みです。**「診断（前処理行列のヤコビアン忠実度不足）が妥当か」「この停滞を破る既知の方策と実践値は何か」**について、文献・実務経験に基づく外部調査を依頼したい。
- 内部詳細議事録（本文の数値の出典）: `docs/s5_5_preconditioning.md`（日本語）・受入 JSON `results/S5/precond/`

---

## 1. 対象ソルバと運転点（公開ベンチマーク）

| 項目 | 内容 |
| --- | --- |
| 支配方程式 | 圧縮性 2D ラミネア Navier-Stokes（定粘性・熱伝導） |
| 対象流 | 層流平板境界層（NASA GRC  laminar flat plate 公開データと比較） |
| 運転点 | 自由流 Mach 0.100、Re_L = 1.994e5、壁は断熱 |
| 格子 | 構造四角 3 段ラダー 64×48 / 128×64 / 256×96（24,576 cells）。格子連続シード（粗→密補間起動） |
| 流束 | SLAU（低マッハ散逸項係数 χ/2aF）+ 4 次上流再構成 Upwind4 + Van Albada 系リミッタ |
| 時間進行 | 局所時間進行 CFL 8。外側 Newton（line search 付き）＋内側 GMRES(m)（matrix-free J·v）。Eisenstat-Walker 型外内収束連成（内側 tol 下限 η=1e-3） |
| 前処理 | 壁法線方向 5×5 ブロック三重対角 Line-SGS（Block-Thomas）＋主流方向対称 Gauss-Seidel（x 結合）。非構造時は 5×5 Block Jacobi |
| 収束判定 | 連続量残差の初項比 ratio ≤ 1e-8 を 300 steps 内。境界収支 bc_max ≤ 5e-11（別工程の polish で達成） |
| 計算機 | 6 スレッド CPU（GMRES・前処理・流束評価とも並列化済み・スレッド数非依存の決定論を確認） |

## 2. 目的と現状課題

**目的**: 本番 3 格子の収束 wall を既定比 −20% 以上短縮し、その一環として GMRES restart を m=80 まで下げる（メモリ制約: GMRES 基底 = (m+1)×5cell×8B、大規模格子で m が支配的）。

**課題の核心（実測）**: **GMRES が毎 step 予算をほぼ必ず使い切る**。

| 指標 | 既定 (m=120) | 候補構成 (m=80) |
| --- | ---: | ---: |
| ステップ別 GMRES 反復数の最大 / restart | 121 / 120 | 81 / 80 |
| 消化率（= 約 1.01） | 1.01 | 1.01 |
| matvec 通算 / Newton step | 約 118 | 約 81 |
| Eisenstat-Walker 内側 tol 実効値 | 下限 1e-3 に常時貼り付き | 同左 |

内側反復が前処理なしと変わらず打ち切りまで走るため、**Newton step あたりの誤差低下量が restart に比例して減る**。結果、m=120 では収束する（3 格子 282/241/315 steps・合計 1679.5 s）が、**m=80 では先頭格子 64×48 が 300 steps 内に収束しない**（3.01e-05 まで低下継続のまま打ち切り）。restart を下げるほど悪化するのは単調で、m=40 では Newton が破綻する（物理量誤差 57〜63%）。

問われているのは **「前処理 M の品質で matvec/step を 118 → 60 以下にできるか」**である。

## 3. 調査を経て立てた仮説と検証結果（いずれも期待する結果は得られなかった）

測定系: probe（単独格子 256×96・近似起動・順位付け専用）と本番受入（格子連続・3 格子・判定はこれのみ）を分離。指標は matvec/step・消化率・秒/デケード（Newton wall ÷ log10 低下量）。

### 仮説 H1: 既存前処理ノブ（松弛 ω・対角倍率・低マッハ補正）の最適化で matvec/step が下がる

- **検証**: ω {0.8, 1.0, 1.2, 1.4} × 低マッハ補正 {on, off} × 対角倍率 {1.0, 1.1} の 12+2 点グリッドスキャン（2026-11-21・14 点）。
- **結果**: 成功した 4 点の matvec/step は **117.1〜118.9（差 1%）・消化率 1.01 は全点同一**。ω>1.0 は 8 起動すべて Newton 初期 step で line search 失敗（方向崩壊）、ω=0.8 は低下が遅化（秒/デケード 52〜55 vs ω=1.0 の 38〜40）。
- **判定**: **期待不成立**。既存ノブに品質改善の余地なし。ω=1.0 は両方向局所最適と確認。

### 仮説 H2: 壁法線 Line 求解後の主流方向スイープを反復化すれば（対称 SGS の一般化）、x 伝播誤差が解けて matvec/step が下がる

- **実装**: `PrecondOptions.nsweeps`（既定 1＝従来高速経路のまま・ビット一致保証）。>1 では元ブロックから完全残差 A·x を構成する Gauss-Seidel 更新へ一般化。
- **検証**: nsweeps {1, 2, 3}（低マッハ補正 on/off と交差）。
- **結果**: matvec/step は **117.8 → 117.9 と一切下がらない**一方、前処理 apply の step 時間占比が 17% → 41% → 53% と線形増し、秒/デケードは 38.3 → 50.3 → 64.5 と悪化の一途。final ratio も微悪化（1.15e-5 → 1.60e-5）。
- **判定**: **期待不成立**。追加スイープで解ける誤差（x 伝播の遅れ）は GMRES 予算枯れの主原因ではない。設計時の判断基準「nsweeps=3 でも matvec/step が 60% 以下にならないなら品質頭打ち」に該当。

### 仮説 H3: 主流方向の逐次性を赤黒 Gauss-Seidel（TCPGS-RBGS 系）に置き換え、列並列化で原価を下げれば実時間収束が速くなる

- **実装**: `StreamScheme::RedBlackGS`（x 列 2 色・同色列独立で列並列・既定 SymmetricLineGS のまま選択式併存・スレッド数非依存のビット一致確認済み）。
- **検証**: probe で rb × nsweeps {1,2}。次いで上位構成の本番単独走行 2 点（256×96）。
- **結果**: **原価は下がった**（apply 占比 17% → 10%。秒/デケード 33.96 = 現行比 −11%で probe 最良。単独格子 878.8 s vs 1178.3 s）。しかし**step あたり品質は xgs 以下**（final ratio 4.8e-5 vs 1.15e-5・matvec/step 118.9）。単独格子では低マッハ補正 off の xgs が step 90 で Newton 滞空（ratio 9.48e-3 でほぼ停止・物理未収束）し、rb は 300 steps まで連続低下（ratio 1.96e-5・物理解は基準一致）という耐ぜい弱性も確認。
- **判定**: **部分的成立（実時間のみ）・採用不成立**。ステップ数基準（300 steps 内収束）とは相反。

### 仮説 H4: 上記の勝者構成なら restart m=80 でも 300 steps 内収束する

- **検証**: 勝者構成（rb・nsweeps 2・低マッハ補正 off・m=80）で本番フル受入 3 格子を実行し、人間承認済みの受入基準 C1〜C4（① ratio ≤ 1e-8 ② bc_max ≤ 5e-11 ③ 物理誤差 ≤ 参考ソルバ+0.5pt ④ wall ≤ 1.5×参考、C2 合計 wall ≤ 1344 s、C3 m≤80・64×48 が 300 steps 内収束、C4 物理量一致 ≤ 0.1pt）を機械判定。
- **結果**: 3 格子とも 300 steps で打ち切り（64×48: 3.01e-05、128×64: 2.78e-08、256×96: 4.31e-08）。**C1/C3 不成立**。全 step で matvec 予算枯れ（81/80）が続いた。C4（物理解の一致）は全格子成立 — 残差は残るが cf 分布は収束値と一致していた。60/40 は「budget 枯れ＋単調悪化」の機序から不実行と宣言済み。
- **判定**: **期待不成立。既定維持**（m=120・現行前処理）。m=80 は前処理品質の飛躍なしには構造的に不可能と確定した。

## 4. 現行の自己診断（検証を依頼したい内容）

上記 4 仮説がすべて外れたことから、我々は次のように解釈している:

1. **M と J の作用素乖離が支配的**。J·v は流束関数そのもの（SLAU + Upwind4 再構成 + 粘性）から評価される一方、M は流束の**スペクトル半径系の近似**（時間項 + 面法線散逸項 + 線形化対角）で、(a) Upwind4 再構成が作る 2nd-neighbor 依存、(b) SLAU の Δp/Δu 連成の係数構造、(c) y+ ≈ 0.76〜1.53 の低-Re 壁セル近傍の剛性、を反映していない。
2. 反復型スイープ（H2/H3）は「M の枠内の伝播順序」を変えるだけで、**作用素乖離そのものは縮まらない**ため消化率 1.01 が動かない。
3. EW 内側 tol が下限 1e-3 に貼り付くのは、内側収束が悪いのでなく**外側 line search が緩い内側残差を許さない**ためと見ており、これは前処理品質とは別の律速の可能性もある（未確定）。

## 5. 依頼したい調査項目

1. **診断の妥当性**: 「matrix-free Newton-Krylov + Line-GS 前処理で、restart の GMRES が毎 step 使い切られる」停滞の報告例と、その原因分類（作用素乖離 / 剛性 / 外内収束連成 / CFL）。我々の診断（作用素乖離支配）と矛盾する知見はあるか。特に CFL 8・M=0.1・低-Re 壁という組合せの既知の落としどころ。
2. **高次上流再構成を反映した前処理の手法体系**: matrix-free（J·v）と Line/Block 直接法の併用で、再構成依存（2nd-neighbor）を M に入れる実用手法の文献調査。候補の例: 再構成勾配を凍結した近似ヤコビアン、面ヤコビアンの線形和による ILU/ILU(S)、cell 対角＋上下 2 近傍ブロックの band 直接法、近似を避け M 自体を flux Jacobian から厳密構築する matrix-based 路線（Mavriplis の NASA 系報告、Wind-US/NFOAM 系 CFD ソルバの Newton-Krylov 実装報告、Park et al. の solver comparison、Turkel・all-speed 前処理、等）。**各手法について、層流・低マッハ条件での実践的な matvec/step 数・restart 値**を整理してほしい。
3. **restart と Newton step 数のトレードオフの実践値**: laminar boundary layer 相当の Newton-Krylov で restart m=80 以内・Newton 300 steps 以内で ratio 1e-8 に到達する構成の報告例。m が小さいほど線形解が浅くなる場合の標準的回避策（deflation、Augmented GMRES、再開時のシード、外側多重反復 inner-outer の別収束順序）。
4. **Eisenstat-Walker 下限と line search の相互作用**: η が下限に貼り付く運用で内側予算を有効に使う実践（truncated line search・全局収束と品質保証の切り分け）の文献。
5. **低マッハ数前処理**: M=0.1 の圧縮性層流で「低マッハ補正 on/off が step あたり収束に効かない」のは想定内か。Turkel 前処理・all-speed 流束と Line-GS 前処理の組合せの有効性。
6. **（任意）再現検証**: 希望があれば当方ソルバの該当部分（Newton-Krylov 駆動・Line-SGS 前処理・受入ドライバ、C++ 約 1500 行）と実行手順（6 コア CPU で本番受入約 28 分）を提供可能。

## 6. 参考（公開文献・調査対象の例）

- Knoll & Keyes, *Newton-Krylov methods: a survey of approaches and applications*, JCP 2004
- Eisenstat & Walker, *Choosing the η parameter in a forcing term of Newton's method*, SIAM J. Sci. Comput. 1996
- Saad & Schultz, *GMRES*, SIAM J. Sci. Stat. Comput. 1986
- Martin & Jameson, *Implicit LU-SGS algorithm for high-dimensional problems*, AIAA 1998-3237
- Yoon & Jameson, *Lower-upwind symmetric Gauss-Seidel (LU-SGS) implicit procedure*, AIAA J. 1988
- Park, et al., *CFD solver comparisons using a common computational geometry*, AIAA 2006-0127（Newton-Krylov の CFL・収束挙動の比較報告）
- Mavriplis, 各種 NASA CR/TN（Wind-US 系 Newton-Krylov 実装の収束性報告・restart・プリコンディショナ評価）
- Turkel, *Preconditioned methods for solving the incompressible and low speed compressible equations*, JCP 1987 / all-speed 前処理の応用文献
- 立石敦 博士論文 (2015) 第 4 章（Line-SGS・TCPGS 系 SGS 前処理の系譜。国内実装の最近傍文献）

（数値の実測詳細・JSON・再現コマンドは `docs/s5_5_preconditioning.md` と `results/S5/precond/` に保全済み。必要に応じて転記提供します。）
