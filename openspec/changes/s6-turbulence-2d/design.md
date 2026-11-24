# Design

## Context

動機は proposal.md を参照。ここでは実装状態の事実のみを書く。いずれも本 worktree で確認したもの。

- **閉包の配線は既にある。** `ViscousTerm` が `mu_mol_ / kappa_mol_ / mu_t_ / kappa_t_ / mu_eff_ / kappa_eff_` と `wall_measures_` を保持し、`TurbulenceModel` を差し替え可能な部品として持つ。`mu_eff_` は粘性項・farfield/wall 境界・Newton 前処理(`NewtonPreconditioner::build` が `mu_eff` を受理)まで配線済み。したがって閉包側は「`LaminarModel` を本物に置き換える」形で済む
- **輸送方程式の置き場が無い。** `TurbulenceModel` の公開 API は `compute_eddy_viscosity()` のみで、対流・拡散・源項・境界を持たない。乱流変数を載せる状態配列も無い
- **平均流は 5×5 前提で固まっている。** `using M5 = std::array<double, 25>` が `include/rans/` と `src/` で 44 箇所に出現し、Block Thomas 分解(`factor_block_tridiagonal`)、Line-SGS、Weiss–Smith 低マッハ前処理が全て 5×5 を型に埋め込んでいる
- **Line-SGS の構造検出は 2D 専用で、3D では静かに劣化する。** `line_sgs_preconditioner.cpp` 49〜98 行は `cell_centroid` の x/y 成分から `(nx_, ny_)` を推定する。3D hex では面の対応が `±1` / `±nx` に一致せず、エッジ配列が空のまま `structured_ok_ = true` になる。つまり **警告なしに Block Jacobi 相当へ化ける**。本 change の対象外だが、3D 段で最初に潰すべき障害として `s6b-3d-preconditioning` へ引き継ぐ
- **乱流モデルの文献は片側しかないが、実装根拠は確保できる。** knowledge に 001(SA 原典)、002(低 Re 領域での挙動)、007(SA 実装の訂正・明確化)、006/010/013(検証集)がある。一方 **Menter 1994 は `datasets/knowledge/MISSING.md` 5 行目に未収得として明記**されている。ただし NASA TMR の SST 頁が保存形の式・全定数・境界条件・SST-2003 差分(原論文の誤記と訂正)を公開しており、無料公開の NASA TM-103975 が保存形の根拠になる。TMR サイトは 2026-02-24 に `turbmodels.larc.nasa.gov` から `tmbwg.github.io/turbmodels/` へ移転したため、既知の旧 URL は読み替えが必要(`datasets/benchmarks/nasa_tmr/bump3d/README.md` の 5〜6 行目は旧 URL のまま)
- **2D の乱流検証ケースは TMR に存在する。** VERIF/2DB bump-in-channel は格子とともに SA(8 コード)・SSTm(4)・SST-Vm(3)・SST-2003m(3) の参照解を持ち、2DBFS backward facing step は実測($x/H_{reattach}=6.26\pm0.10$)と格子を持つ。bump2d は収得済みの bump3d と同系列なので、**2D で確立した手順を 3D 検証へそのまま移せる**

## Goals / Non-Goals

**Goals:**

- SA と k-ω SST を、互いに独立に検証できる 2 つの部品として 2D で完成させる
- 平均流側の離散(5×5 ブロック・前処理・限制子・時間進行)を**一切変更しない**
- 実測データなしで実装の正しさを判定できる検証(MMS・極限解・壁則・conformability)を先に置く
- SA と SST の差を model-form 感度として定量化し、S7/S9 のモデル選択の材料を作る

**Non-Goals:**

- 3D 対応前処理、matvec 軽量化(fp32 複素歩幅・限制子凍結)、外側固定点の Anderson 加速 — いずれも 3D 段の `s6b-3d-preconditioning` に移す。ただし本 change の設計はこれらを受け入れる余地を残す
- 壁関数。低 Reynolds 数処理のみを採る(理由は Decisions D5)
- 遷移モデル、曲率・回転補正(SA の回転源項は別タスク)、RSM
- TMR bump3d との数値比較

## Decisions

### D1: 連成は分離解(平均流 5×5 のまま、輸送系を独立スカラー系として解く)

**採用。** 平均流ソルバは現状のまま 5×5 を保ち、乱流輸送系は本数 1 または 2 の独立した線形系として解き、$\mu_t$ を遅らせて外側で往復させる固定点にする。

- 棄却案 A: モノリシック 6×6 / 7×7。`M5` を `M(5+n)` へ一般化すると Block Thomas・Line-SGS・Weiss–Smith・境界ヤコビアンが全数書き直しになり、1 式と 2 式で型が変わる。S6 の範囲では検証対象が膨張して収拾がつかない
- 棄却案 B: SA だけモノリシック、SST だけ分離。同一配線を流せず、両モデル交差検証の意味が薄れる
- 受け入れた代償: 外側が固定点になるため収束が slower になる領域(剥離・強結合)がある。対策は 3D 段の Anderson 加速に委ねるが、**分離固定点が 2D で既に収束しない場合は 6×6 化を検討する**判断基準を 8.3 のタスクに置く

### D2: 輸送系の離散は既存の平均流部品をスカラーへ適用する

対流項は既存の上流系(既存の数値流束をスカラーへ適用した形)、拡散項は既存の勾配復元 + 面補間を再利用する。独立した新離散を作らない。新部品として置くのは**源項(生成・破壊・交差拡散)とその陰線形化**のみ。

- 理由: 出典と実装の対応を 1 対 1 に保つ規約に従い、失敗時の切り分けを源項に集中させる
- 剛性対策として破壊項・$\omega$ 消失項は陰処理を推奨(SA の既知の落とし穴)。陰化できない項は CFL を下げて発散を防ぎ、その事実を記録する

### D3: 壁距離の定義は「セル中心から最近傍壁面までの距離」に固定

- 候補: (a) センタロイドから壁面幾何への最小距離、(b) 隣接壁面の重心距離、(c) 壁面高さの体積再構成
- 採用 (a)。SST の $F_1$ は壁距離の二乗で効くため定義差が解に直接効き、(a) が参照コード(CFL3D/FUN3D 系)との比較で説明が最も少ない
- 構造格子は解析幾何で厳密に求め、非構造は壁面交点探索 + 内挿(Brkovic 系)を用いる
- 再計算タイミング(初回のみ / 毎反復)は移動境界を使わない限り初回 1 回で固定し、判定結果に記録する

### D4: 負値・異常値の扱いは 1 種類だけを置く

- $\tilde\nu$: 原典系の**クリップ形のみ**(負許容形は置かない)
- $k$, $\omega$: 下限クランプを 1 種類
- 併置・実行時切替は禁止(スキルが明示的に禁止している)

### D5: 壁処理は低 Reynolds 数形のみ、壁関数は採用しない

S5 で承認済みの Blasius 検証・格子系列と同じ流儀に揃え、$\omega$ の壁境界は TMR の SST 頁が推奨する $\omega_{wall} = 10 \cdot 6\nu / (\beta_1 (\Delta d_1)^2)$、$k_{wall}=0$ を用いる。壁関数を入れると格子 $y^+$ 依存が検証に混ざる。第一点の $y^+ \le 1$ を検証条件に含める。

### D6: SST は 1994 版を標準とし、2003 版は変種として区別して記録する

- 標準: Menter (1994) doi:10.2514/3.12149。保存形での書き直しが必要で、その根拠は Menter NASA TM-103975 (1992、NTRS で全文公開) と TMR の SST 頁が示す保存形表記を用いる
- 2003 版(Menter, Kuntz, Langtry, "Ten Years of Industrial Experience with the SST Turbulence Model," *Turbulence, Heat and Mass Transfer 4*, Begell House, 2003, pp.625-632)は (i) $\mu_t$ の定義が $\Omega$ から $S$ へ、(ii) 生成項のリミッタを $k$・$\omega$ 両式に適用し定数 20→10、(iii) $CD_{k\omega}$ の下限を $10^{-20}\to10^{-10}$、(iv) $\gamma_1=5/9$、$\gamma_2=0.44$、という差分を持つ。**原論文には $\omega$ 式の生成項に誤記があり、訂正版は $\alpha \tilde{\cal P}_k/\nu_t$** であることも TMR 頁に明記されているため、原論文の誤記を実装しないための担保が得られている
- 実装は **1 種類**(標準 1994 版)を本番既定とし、2003 版との差分が解に与える影響は記録のみ行う(両方を切り替え可能にしない、という D4 の方針は乱流モデルの**変種**にも適用する)
- 生成項のリミッタは 1994 頁が `min(P, 20 β*ρωk)`、2003 頁が `min(P, 10 β*ρωk)`(`temp1sst.tex` / `temp4sst.tex` で確認)。$(2/3)\rho k \delta_{ij}$ 項・$P=\mu_t S^2$ 近似の扱いは TMR の命名(m / s / e)で記録する。本プロジェクトでは **(SSTm)**(慣用形)を既定候補とする
- Klinker 等の追加補正、遷移モデル、SST-RC は入れない。入口条件は 1.6 で収得する bump2d ケースの定義を正典とする

### D9: 乱流モデルの自由流条件は収得ケースの定義に合わせる

SA の入口 $\tilde\nu/\nu$ と SST の $k_\infty, \omega_\infty$ は、VERIF/2DB と 2DBFS のページが定める値をそのまま使う。Menter (1994) の自由流条件は幅のある範囲提示($10^{-5}U_\infty^2/Re_L < k_\infty < 0.1 U_\infty^2/Re_L$ など)で、これだけでは 1 通りに決まらないため、**ケース定義を正典とする判断が交差検証の成否を分ける**。Spalart & Rumsey (2007) doi:10.2514/1.29373 の sustaining 項(SST-sust)は本 change では入れず、外部流で自由流が崩れる場合は別タスクとして起案する

**収得済みデータで具体値が確定した**(出典: `datasets/knowledge/tmr_equations/tempsstbump.tex` と `tempsstflat.tex`。TMR の式は画像だけでなく LaTeX ソースが `TMBWG/turbmodels` の `Equation_tex_files/` に公開されており、これを収得済み)。

VERIF/2DB bump2d (SST):

```
k_farfield     = 9e-9 * a_inf^2
omega_farfield = 1e-6 * rho_inf * a_inf^2 / mu_inf
mu_t/mu_inf    = 0.009          (B=1)
```

VERIF/2DZP 平板 (SST、$Re_L = 5\times10^6$)。TMR は 2 組を載せており、自由流感度をそのまま見られる:

```
基準:     k = 9e-9  a^2 = 1.125 U^2/Re_L ,  omega = 1e-6 rho a^2/mu = 125 U/L
別セット: k = 4e-10 a^2 = 0.05  U^2/Re_L ,  omega = 4e-8 rho a^2/mu = 5   U/L
```

SST 壁境界は `temp1sst.tex` に $\omega_{wall} = 10\cdot 6\nu/(\beta_1(\Delta d_1)^2)$、$k_{wall}=0$。
生成項リミッタは 1994 頁が $\min(\mathcal{P}, 20\beta^*\rho\omega k)$、2003 頁(`temp4sst.tex`)が $10$。
定数は $\beta^*=0.09$、$\kappa=0.41$、$a_1=0.31$、$\gamma_2=\beta_2/\beta^*-\sigma_{\omega2}\kappa^2/\sqrt{\beta^*}$。
**SA の入口条件(bump・平板で $\tilde\nu_\infty/\nu = 3$ 系)と SST 上表を同一のケース表に並べて criteria へ書く。**

### D7: MMS は壁を含まない製造解で設計する

$k \sim \omega \sim y^{-2}$ の壁挙動は MMS の残差に剛性項として乗り、次数判定を汚す。よって乱流 MMS は Dirichlet 境界で囲んだ内部領域で設計し、壁則適合は別の検証(D5 の ZPG 平板)で見る。乱流源項には既知の製造源を足し込み、残差が既知量と一致することも同時に確認する

### D8: criteria は 2 分割し、2D 段は新規ファイルで判定する

- 新規 `programs/tests/criteria/turbulence_2d.toml`: MMS 次数、層流極限誤差、conformability、壁則適合帯域、SA⇔SST 差の帯域、保存則残余。**draft で起案 → 2026-11-21 部分承認(空欄 5 キーは第 2 回承認まで判定 skip)**
- 既存 `nasa_tmr_bump3d.toml`: 3D 段へ移す(内容・閾値案は変更しない)
- `docs/roadmap.md` の S6 記述を分割後定義へ更新し、S7 の依存辺が新定義で意味を保つかを明記する。段階番号の扱いはroadmap 更新時に確定する

### D10: 乱流 MMS の空間次数目標は 2 次（平均流と同じ）に固定する

**決定（2026-11-24）**: 5.1 着手前に保留していた Open Question を解消し、乱流 MMS の
設計次数を平均流と同じ **2 次**に固定する。輸送系を 1 次上流のまま受ける選択は採らない。
速度場固定の段階 1 を 32/64/128 格子で実測し、`p_obs` L2 = 2.0007427 /
L∞ = 2.0048131（連続ペア L2 2.0079 / 1.9936、L∞ 2.0150 / 1.9947）を得た。

- 採用した離散は案 A（deferred correction）で、陰行列は 1 次上流のまま変更しない。
  案 B（`ΔF` の完全線形化）は対角優位性の崩壊と発散リスク、案 C（`MusclReconstructor`
  のジェネリック化）は平均流コードへの接触を理由に不採用とした。
- 次数回復の主因は検証ハーネスの流入 Dirichlet データを解析面上値へ是正したことで、
  製品側の流出二次補外は 16/32 格子で p を −0.066 低下させる寄与に留まる。
  FVM の未知量がセル平均でも境界面流束積分は面上中点値で 2 次精度になることを根拠とする。
- criteria の `mms.tol_p` は **2026-11-24 第 5 回承認で 0.05 が確定**（L2・L∞ 両方）。
  判定式は承認案どおり `|p_obs − 2| <= tol_p` を適用し、連続ペアの最大偏差 0.0150 に対して
  約 3.3 倍の余裕を持つ。criteria へ反映して `content_sha256` を再生成し、段階 1 の MMS は
  `verdict = pass`（`docs/s6_implementation.md` 5.15.7・5.15.9）。判定は既定 variant・
  格子 3 段階以上・全格子収束のときだけ行う（2 格子の `--quick` は skip のまま）。
- 段階 2（NS+SA 連成 MMS）と収束解での壁則検証は未到達のまま、**2026-11-24 に 5 章を close し、
  該当タスクは新章 5b（tasks 5b.1・5b.2）へ移設した**。壁則は定性不一致（pass ではない）で、
  連成収束には平均流ソルバまたは収束判定の製品変更が必要。変更を行うこと自体は承認済みだが
  **どの形にするかは未確定**で、原因の切り分け状況と質問を
  `docs/s6_coupled_convergence_consult_20261124.md` にまとめて外部調査に付す。

## Risks / Trade-offs

- **分離固定点が剥離流で収束しない** → 8.3 で判定し、収束しない場合は (i) 陰処理の範囲拡大 (ii) 交差ヤコビアンの追加 (iii) 6×6 化、の順で escalate。いずれも実測を添え、基準は緩めない
- **SST 文献が未収得で C1 が着手できない** → タスク 1.4 を全タスクに先行させる。未取得の式は実装せず、BLOCKED として記録する
- **壁則適合が格子 $y^+$ に依存して失敗する** → 全検証で格子系列と $y^+$ 分布を必須記録とし、失敗時は「モデルの誤り」と「格子不足」を切り分けて提出する
- **乱流 MMS の次数が設計値に届かない** → MMS スキルに従い源項・境界・時間離散を順に疑う。輸送系の対流項を低次で受けている場合は次数を明記し、次数要件を勝手に下げない
- **SA と SST の差が大きすぎて比較が診断にならない** → 差そのものを model-form 感度として記録し、まず格子収束と収束残差で数値起因を潰してからモデル起因へ帰す
- **`TurbulenceModel` API 変更が既存 8/8 テストを壊す** → 閉包 API は後方互換に保ち(既存 `compute_eddy_viscosity` の責務は閉包として維持)、輸送系は新部品として追加する。回帰は 3.3 で機械確認する

## Migration Plan

1. 新規部品・新ファイルの追加が中心で、既存 `.cpp` の挙動変更は輸送系を閉包へ渡す配線のみ
2. 乱流モデルを層流に設定した構成(S5 承認構成)で `ctest` 8/8 と Blasius 検証の再現を確認してから次に進む
3. 各段の完了時に `docs/s6_implementation.md` へ手法・実測・再現コマンドを記録し、`results/S6/` へ JSON を残す
4. ロールバックは change ブランチを止めればよい。平均流側の変更が無いので、main への影響は新部品の追加に限定される

## Open Questions

- **解消済み(2026-11-24・D10 参照)**: 乱流 MMS の空間次数目標。平均流と同じ **2 次**に固定した(輸送系を 1 次上流のまま受ける案は採らない)。段階 1 の 3 格子実測で p_obs L2 = 2.0007427 / L∞ = 2.0048131。criteria の `mms.tol_p` は提案 `0.05` を提示済みだが**未承認(承認待ち)**で、承認まで空欄・`verdict = skip` を維持する
- bump2d の TMR 参照解との突き合わせ許容差。SA 8 コード / SST 4 コードのばらつき幅を実測してから起案するため、1.6 の収得後に数値を埋める
