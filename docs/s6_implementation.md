# S6 実装・検証記録（2D 乱流閉包 SA / k-ω SST）

## 2026-11-21: 方針確定・出典とベンチマーク収得・criteria 閾値の導出

### 位置付け
- S6 を **2D 段（本 change `s6-turbulence-2d`）** と **3D 段（S6b `s6b-3d-preconditioning`）** へ分割した。2D 段の第一目標は、SA（1 式）と k-ω SST（1994 版・TMR 命名 SSTm）を両方 2D で完成させ、**SA⇔SST の交差検証（C3）まで**を通すこと。3D TMR bump3d との数値比較は S6b の判定に移した（`docs/roadmap.md` S6/S6b）。
- 基準は `programs/tests/criteria/turbulence_2d.toml`（**approved／2026-11-21 の部分承認**）。数値の入った項目で 2D 検証を判定してよい。空欄 5 キー（壁距離 3、後方段差の同一モデル参照差、MMS `tol_p`）は未承認のままなので、それらを含む比較は **skip のまま**とし pass にしない（第 2 回承認で確定）。

### 採用する方針と不採用案の理由

| 論点 | 採用 | 不採用とした案とその理由 |
|---|---|---|
| 平均流と乱流の連成 | **分離解**。平均流 5×5 と既存前処理は不変。輸送系は独立 n 本（SA=1、SST=2）として解き、$\mu_t$ を遅らせて外側で往復させる固定点 | モノリシック 6×6 / 7×7。`M5` が 44 箇所で 5×5 を前提（Block Thomas・Line-SGS・Weiss–Smith・境界ヤコビアン）で全面書き直しになり、1 式と 2 式で型が変わる。受け入れた代償: 剥離・強結合域で外側固定点の収束が遅れる。対策の Anderson 加速は 3D 段へ |
| 壁距離の定義 | **「セル中心から最近傍壁面」の 1 種類に固定**。構造格子は解析幾何で厳密、非構造格子は壁面交点探索＋内挿（Brkovic 系） | 壁関数を使う場合に備えた混合距離や、複数の距離定義を併置して実行時に切り替える設計。対策の併置は仕様（1 種類のみ）に反する |
| SA の負 $\tilde\nu$ 対策 | **クリップ形の 1 種類**のみ。発動位置と回数はログへ出す | SA-neg（負値域をそのまま輸送する定式化）。対策を 2 種類並べると実行時切替になり、実装の正しさを 1 箇所に絞れない |
| SST の版 | **Menter (1994)** を本番既定（TMR 命名 SSTm） | 2003 版は本番にしない。差分は記録のみ: $\mu_t$ の定義が $\Omega$→$S$、生成項リミッタの定数 20→10、$CD_{k\omega}$ の下限 $10^{-20}$→$10^{-10}$、$\gamma_1=5/9$、$\gamma_2=0.44$。原論文の $\omega$ 式生成項には誤記があり、TMR 頁の訂正版 $\alpha\tilde{\mathcal{P}}_k/\nu_t$ を使う（誤記を実装しないための担保） |
| 壁処理 | **壁関数なしの低 Reynolds 数形のみ**。$k_{wall}=0$、$\omega_{wall}=10\cdot 6\nu/(\beta_1(\Delta d_1)^2)$ | 壁関数、Klinker 等の追加補正、遷移モデル、SST-RC。$k\sim\omega\sim y^{-2}$ の壁挙動は MMS の残差に剛性項として乗り、次数判定を汚す |
| 生成項リミッタ | 1994 頁の $\min(\mathcal{P},\,20\beta^*\rho\omega k)$ | 2003 頁の定数 10 は使わない（対象が 1994 版なので 20 が対応） |
| 自由流条件 | **収得したケース定義を正典**（design D9）。bump2d SST: $k=9\times10^{-9}a_\infty^2$、$\omega=10^{-6}\rho_\infty a_\infty^2/\mu_\infty$、$\mu_t/\mu_\infty=0.009$。平板 SST 基準: $k=9\times10^{-9}a^2=1.125U^2/Re_L$、$\omega=125U/L$。SA: $\tilde\nu_\infty/\nu_\infty=3.0$ | Menter (1994) の自由流条件には幅があり、ケース定義で確定できない値をソルバ既定に埋め込まない |

### 出典対応表（tasks 1.4〜1.7）

| 対象 | 一次資料の所在 | この記録・基準での用途 |
|---|---|---|
| SA 原典 | knowledge **001**（Spalart & Allmaras 1992） | 輸送方程式の形、壁境界 $\tilde\nu_w=0$、$\tilde\nu_\infty/\nu_\infty=3$ |
| SA の低 Reynolds 数領域 | knowledge **002** | 壁近傍の destruction 項と $f_{v2}$、$d$ の扱い |
| SA 実装の訂正・明確化 | knowledge **007** | $f_{t3}$/$f_{t4}$、$r^\*$ などの実装上の注意 |
| SST 保存形の式・定数 | knowledge **036**（Menter, NASA TM-103975, 1992）＋ `datasets/knowledge/tmr_equations/temp1sst.tex`（1994）、`tempsstbump.tex`、`tempsstflat.tex` | 実装する式表記、$\beta^*=0.09$、$\kappa=0.41$、$a_1=0.31$、$\gamma_2=\beta_2/\beta^*-\sigma_{\omega2}\kappa^2/\sqrt{\beta^*}$ |
| SST 原典（誌面版） | knowledge **041**（doi:10.2514/3.12149。第三者ミラー由来。出版社版は 403） | 版の確定・引用 |
| SST-2003 の差分と誤記訂正 | knowledge **042**（Begell 章）＋ `tmr_equations/temp4sst.tex`、`tmr_pages/sst.html` | 2003 版を本番にしない根拠、原論文誤記の回避 |
| 壁境界・自由流条件の式 | `datasets/knowledge/tmr_pages/`（`sst.html`、`spalart.html`、`implementrans.html`） | $\omega_{wall}$ の式、$y^+\le 1$ 相当の要求 |
| bump2d（VERIF/2DB） | `datasets/benchmarks/nasa_tmr/bump2d/`（原本 184f 245.5 MB） | $C_L$/$C_D$/$C_{D,p}$/$C_{D,v}$ 参照、格子 `bump_quad_1409x641`、SST/SA の入口条件 |
| flatplate2d（VERIF/2DZP） | 同 `flatplate2d/`（原本 211f 48.2 MB） | $C_f$・$C_D$ 参照、格子 `545x385`、`Effect_of_yplus/effect_yplus.dat` |
| backstep2d（2DBFS） | 同 `backstep2d/`（原本 69f 97.1 MB） | 実測 `cf.exp.dat` と CFL3D 参照 5 モデル、再付着点の実測 6.26±0.10 |
| coflowingjet2d（VERIF/2DCJ） | 同 `coflowingjet2d/`（原本 91f 87.0 MB） | 壁距離の唯一の実格子公式参照 `mindist.dat`（節点値、3 zone = 3 段階下格子） |

各 ID には README・acquisition.json・CHECKSUMS.sha256 を添付し、SHA-256 照合は全件合格、`.gz` は `gzip -t` 合格。原本は改変していない。

### 閾値の導出（criteria の根拠）

手順は `programs/tests/criteria/README.md`「閾値の定め方」に沿う。
(1) 参照側の不確かさ = 同一格子レベルでの TMR 公式コード間ばらつき（CFL3D↔FUN3D）
(2) 計算側感受性 = 同一コードの格子 1 レベル差分 + 壁第一点 $y^+$ 感度
(3) (1) ⊕ (2) を RSS 合成し、上切りした値を案とする

再現コマンド（リポジトリ直下）:

```
python3 programs/tools/processing/s6_criteria_derivation.py \
  --datasets datasets/benchmarks/nasa_tmr --out results/S6/criteria_derivation_2d.json
```

実測値（`results/S6/criteria_derivation_2d.json` の出所、単位 %）:

| 比較量 | コード間 | 格子 1 レベル差分 | RSS | criteria（承認値） |
|---|---|---|---|---|
| bump2d SA $C_L$ | 0.307 | 0.248 | 0.395 | 0.5 |
| bump2d SA $C_D$ | 0.570 | 0.142 | 0.587 | 0.8 |
| bump2d SA $C_{D,p}$ | 0.243 | 0.722 | 0.762 | 1.0 |
| bump2d SA $C_{D,v}$ | 0.668 | 0.245 | 0.711 | 1.0 |
| bump2d SST $C_L$ | 0.443 | 0.291 | 0.530 | 0.7 |
| bump2d SST $C_D$ | 0.336 | 0.055 | 0.340 | 0.5 |
| bump2d SST $C_{D,p}$ | 0.356 | 0.191 | 0.404 | 0.6 |
| bump2d SST $C_{D,v}$ | 0.427 | 0.054 | 0.430 | 0.6 |
| 平板 $C_f(x=0.97008)$ | 0.008 | 0.041 | 0.042 | 0.5 |
| 平板 $C_D$ | 0.258 | 0.159 | 0.303 | 0.6 |

壁第一点 $y^+$ の感度（基準 $y^+=0.09$、$C_D$）: $y^+=0.19$ で SA 0.009 / SST 0.413、$y^+=0.37$ で SA 0.052 / SST 1.139、$y^+=0.74$ で SA 0.178 / SST 2.337。SST が $y^+$ に強いため上限を `yplus_max_sst = 0.2`、`yplus_max_sa = 1.0` にした。

後方段差の再付着点（Cf の負→正ゼロ交差を線形内挿）:

| データ | $x/H$ | 実測 6.26 との差 |
|---|---|---|
| 実測データへ本手順を適用 | 6.279 | 公称 6.26±0.10 と 0.019 差（手順の妥当性） |
| CFL3D SA | 6.066 | −0.194 |
| CFL3D k-kl | 6.230 | −0.030 |
| CFL3D SST-V | 6.351 | +0.091 |
| CFL3D SST | 6.543 | +0.283 |
| CFL3D Wilcox2006 | 6.815 | +0.555 |

**教訓: 「実測 ±0.10」は検証閾値に使えない。** 同じ手順の公式参照解がモデル形式だけで 6.066〜6.815（幅 0.749）にばらつき、実測を外す。よって再付着点の閾値は `reattach_vs_exp_abs_tol = 0.40`（SA/SST 参照を内包し余裕 0.11）とし、実装の正しさは**同一モデル参照との差**で見ることにした。ただし TMR の backstep 参照解が 5 段階格子のどのレベルか不明で格子収束残余を参照側から取れないため、その閾値は空欄とし、自前 3 段階の Richardson 差分 $d_{grid}$ を実測してから `max(2*d_grid, 0.10)` を案として提示する。

交差検証で報告する model-form 差（**判定には使わない**）: bump2d 細格子 $N=901{,}120$ の CFL3D 値で SA→SST が $C_L$ +0.592、$C_D$ +0.900、$C_{D,p}$ +10.291、$C_{D,v}$ −0.224。平板 $y^+=0.09$ で $C_D$ 0.632、$C_f$ 1.157。$C_{D,p}$ の 10% は圧力抗力が小さいことによる見かけの拡大で、実装誤差と混同しない。

### 導出中に判明した注意点
- 平板の plain SST(1994) 参照は `FlatPlate_validation/sst-cf_cfl3d.dat` にしか無い。`FlatPlate/SST/` の現行ファイルは SST-Vm で、plain SST は `_old` 扱い。本 change の実装は SSTm なので同一形式の plain SST が筋だが、TMR の現行推奨 SST-Vm との差も報告する必要があり、参照の選択を人間へ諮った（**2026-11-21 承認で SSTm 基準で合格判定、SST-Vm との差は報告のみ**に確定）。
- `Effect_of_yplus` の $y^+$ 感度は CFL3D の 1 系統のみ。別コードの $y^+$ 感度は無いので、SST の上限 0.2 は CFL3D 実測に基づく要求である。
- 参照 DAT に「どの格子レベルの値か」が書かれていないものがある。レベル不明の値を閾値の根拠にしない（bump3d の $C_{D,p}$ で問題になったのと同じ論点）。

### criteria 承認記録（2026-11-21 第 1 回・部分承認）と残る未決事項

**承認された範囲**（人間 chat 2026-11-21、`approved_by = "inui (human chat 2026-11-21)"`、`approved_utc = 2026-11-21T10:01:06Z`、`content_sha256 = 8b06cc9d0a645500…00362719`）:

| 項目 | 承認値 | 判定に使うか |
|---|---|---|
| 平板 `cf_x097_rel_tol` / `cd_rel_tol` | 0.005 / 0.006 | する |
| 平板 `yplus_max_sst` / `yplus_max_sa` | 0.2 / 1.0 | する（格子要件） |
| bump2d SA `cl/cd/cd_p/cd_v_rel_tol` | .005/.008/.010/.010 | する |
| bump2d SST `cl/cd/cd_p/cd_v_rel_tol` | .007/.005/.006/.006 | する |
| 後方段差 `reattach_vs_exp_abs_tol` | 0.40 | 報告用（実測は閾値にしない方針も承認） |
| 併せて確定した判断 | 合成則は **RSS**、平板 SST 参照は **SSTm（1994）**で SST-Vm との差は報告のみ | — |

**未承認のまま（空欄 5 キー。該当比較は skip）**。いずれも導出根拠がまだ生成できていないため、初測値から案を作って**第 2 回承認**を取る。AI が数値を埋めない。

1. 壁距離の 3 閾値（`max_rel_err_analytic_structured` / `_unstructured` / `_mindist_dat`）。初測の実測分布から導き直す。TMR 値の生成アルゴリズムは不明
   → **2026-11-21 第 2 回承認で曲壁 1 項目を確定**（`_unstructured` を `max_err_vs_mesh_wall_over_cell_width = 0.25` へ置き換え。下記「曲壁の判定を criteria へ反映」）。残りは `_structured` と `_mindist_dat` の 2 項目
2. 後方段差の同一モデル参照との差（`reattach_vs_same_model_ref_abs_tol`）。自前 3 段階の格子収束残余 $d_{grid}$ の実測が前提で、案は `max(2*d_grid, 0.10)`
3. 乱流 MMS の `tol_p`。S5 の既存 MMS 実測と揃えるか別値にするか

**判定に使わない残務**: bump2d の $S_{ref}/C_{ref}$ の公式定義（典型入力との突き合わせが未完了）。突き合わせが済むまで bump2d の絶対値比較は、参照と同じ定義で揃えた相対比較に限定する。

### 確認コマンド

```
# criteria の lint（approved は承認メタデータ＋本文ハッシュ照合で pass になる）
python3 -c "import sys,pathlib; sys.path.insert(0,'programs/tools/scripts'); \
import validation_runner as vr; \
[print(c['status'], c['id'], c['detail']) for c in vr.criteria_lint(pathlib.Path('programs/tests/criteria'))]"

# 本文ハッシュの再計算（criteria/README.md の手順。content_sha256 行を除く）
python3 -c "import sys,pathlib; sys.path.insert(0,'programs/tools/scripts'); \
import validation_runner as vr; \
print(vr.criteria_content_hash(pathlib.Path('programs/tests/criteria/turbulence_2d.toml')))"

# lint 契約の回帰テスト
PYTHONPATH=programs/tools/scripts .venv/bin/python -m pytest \
  programs/tests/verification/test_criteria_lint.py -q
```

実行結果（2026-11-21 承認後）: `criteria:turbulence_2d` は **`pass`（承認済み by inui (human chat 2026-11-21) @ 2026-11-21T10:01:06Z）**、ハッシュ一致。回帰テスト 7 passed。`ruff check` と `mypy` は `programs/tools/processing/s6_criteria_derivation.py` で clean。承認前の lint（`skip`）は同日第 1 回コミット `8dfb4e6` で実測済み。

---

## 2026-11-21: 壁距離(A1)の実装と Gate 実測（tasks 2.1〜2.4）

### 部品と式
- `programs/include/rans/mesh/wall_distance.hpp` + `programs/src/mesh/wall_distance.cpp`（451 行、`rans_solver_lib` に登録）。
- API: `WallDistanceSpec{wall_patch_names, n_candidate_faces=4}` → `WallDistance::compute(mesh)` が `const WallDistanceField&` を返す。
  `WallDistanceField` は `distance[]` / `defined[]` / `n_undefined` / `d_min` / `d_max` / `n_wall_faces` / `n_curvature_fit_fallback` / `curv_rms` と `at()` / `is_defined()` / `all_defined()` / `check_all_defined()` / `check_finite_positive()`。未定義マーカーは `kWallDistanceUndefined = -1.0`（NaN・inf は使わない）。
- 壁パッチ名は呼び出し側が `wall_patch_names` で明示する（境界側に「壁か」を判定する API が無いための取決め）。2D 押し出し格子の `zmin`/`zmax` は非壁なので含めない。
- 距離（1 本の経路）: 最近傍壁面 f の内法線 `m = -n_f`、接平面基底 `(t1, t2)`、`Δx = x_c - x_f` として

  ```
  t = Δx·m,  U = Δx·t1,  V = Δx·t2
  d = t - (a U² + b U V + c V²)
  ```

  `(a,b,c)` は f の周囲壁面中心から決める偶数次曲面 `z = a u² + b uv + c v²` の最小二乗。対角が極小の項（2D 使用時の厚み方向）は落として解き、解けなければ平面仮定 `a=b=c=0` へ落ちる（件数は `n_curvature_fit_fallback` に記録）。平面壁では `a=b=c=0` になり、距離は平面への垂直距離と機械精度で一致する。
- 探索は面中心の k-d ツリーによる k 最近傍（既定 k=4、同距離は面 index 昇順で決定論的）。曲率 fit は自身を除く **6 面（接する左右 3 面ずつ）**、法線が約 45 度以上変わる面は除外する。
- **計画 2.1 の「非構造格子は壁面交点探索 + 節点内挿」は不採用**。現行 `Mesh` が節点座標を持たず（面中心・面積ベクトル・面積重心のみ）節点の内挿経路が作れないため、構造・非構造で同じ 1 経路にした。曲壁で 2 次収束することは Gate で実測した（下表）。

### 実装中に棄却した案（実測付き）
| 論点 | 棄却した案 | 実測で分かったこと |
|---|---|---|
| fit stencil の法線フィルター | 異法線の壁面も近い順に混ぜる | 直角 corner で相手側壁を混入させ、L 字形状に二次面を当てて**角近傍だけ数 % 壊れた**。`dot(m_other,m) > 0.7`（約 45 度）で除外した後は max_rel = 0.000e+00 |
| fit stencil の幅 | 12 面（自身を除く） | 円に二次面を当てた 4 次項汚染で適合曲率が **1/(2R) 比 +14.8%**（n_θ=32）、曲率誤差の収束次数も **0.98** へ劣化。**6 面**で +8.7%、次数 2.049/2.012/2.003 |
| 曲壁の合否を絶対許容値で置く | 平板と同じ相対許容値 | 一致目標が面中心の載る円 `R_c = R cos(π/n_θ)` になるため、理想円筒面との差は**格子自身の多面化ゆがみ sagitta** で支配される（下の限界節）。平板とは別の立て方が必要 |

### 幾何上の限界（閾値の立て方に効く）
壁距離は壁の**面中心だけ**を使う。n_θ 等分の円筒壁で面中心は半径 `R_c = R cos(π/n_θ)` の円に載るので、アルゴリの一致目標は `ρ - R_c` であり、criteria 案が書く `d = |x - x0| - R`（理想円筒面）との差は

```
sagitta = R (1 - cos(π/n_θ))     n_θ=32: 4.815e-3  64: 1.205e-3  128: 3.012e-4  256: 7.530e-5
```

で決まり、**節点座標を持たない `Mesh` 表現ではこれを越えられない**（アルゴリの誤差ではなく格子の定義差）。よって曲壁の閾値は「相対誤差の実測 2 倍上切り」をそのまま当てると格子依存になり、第 2 回承認で定義を詰める必要がある（**2026-11-21 に承認完了。下記「曲壁の判定を criteria へ反映」のとおり参照を格子自身の壁面へ変更した**）。

### Gate 実測（`s6_wall_distance_gate`、2026-11-21、ALL PASS）
`ctest` は **9/9 PASS**（gate 5 本 + verification quick 3 + `perf_bench_smoke`）。JSON 証拠: `results/S6/wall_distance_gate.json`（14 cases、非登録）。

平面壁（BoxMeshGenerator、`nz=1`。参照は `d=y` / `min(y, Ly-y)` / `min(x,y)`）:

| ケース | セル数 | max 相対誤差 | rms 相対誤差 | d 範囲 |
|---|---|---|---|---|
| 平板 1 壁（8x12） | 96 | 0.000e+00 | 0.000e+00 | [6.250e-02, 1.438e+00] |
| 平板 上下 2 壁 | 96 | 0.000e+00 | 0.000e+00 | [6.250e-02, 6.875e-01] |
| 直角 corner（xmin+ymin） | 100 | 0.000e+00 | 0.000e+00 | [5.000e-02, 9.500e-01] |
| 幾何級数伸縮格子（ratio 1.09、40 層） | 240 | 0.000e+00 | 0.000e+00 | [2.220e-03, 7.368e-01] |
| 同上・候補数 1 | 96 | 0.000e+00 | 0.000e+00 | [6.250e-02, 6.875e-01] |

円筒壁（手組み O グリッド、R=1、厚み 0.2、n_r=8。**整列**=方位揃い、**シアー**=半径 1 層ごとに Δθ の 0.5 ねじり。整列格子はセル中心が壁面中心と同じ方位に載り曲率補正が不活性化するので、補正を効かせるケースとしてシアーを併設）:

| n_θ | 整列 max\|d-(ρ-R_c)\| | シアー max\|d-(ρ-R_c)\| | シアー order | curv_rms（1/2R=0.5） | 曲率誤差 order | sagitta |
|---|---|---|---|---|---|---|
| 32 | 2.290e-16 | 5.950e-04 | — | 5.434e-01 | — | 4.815e-03 |
| 64 | 1.943e-16 | 8.190e-05 | 2.861 | 5.105e-01 | 2.049 | 1.205e-03 |
| 128 | 2.082e-16 | 1.729e-05 | 2.244 | 5.026e-01 | 2.012 | 3.012e-04 |
| 256 | 2.498e-16 | 4.136e-06 | 2.063 | 5.006e-01 | 2.003 | 7.530e-05 |

付随する判定: 全ケースで `n_curvature_fit_fallback = 0`（平面化フォールバック無し）、壁距離は全方位列で半径方向に単調増加、シアー格子の誤差は sagitta/2 以内。Gate 側の実装要件は平板系が max 相対誤差 < 1e-12、整列格子が < 1e-11·(d_max+1)、シアー格子が < sagitta/2 かつ n_θ 倍で order ≥ 1.5（期待値 2、丸め項を見込んだ下限で、**実測へ合わせていない**）。

### 曲壁の判定を criteria へ反映（2026-11-21 第 2 回承認）
`programs/tests/criteria/turbulence_2d.toml` の `[thresholds.wall_distance]` で、**`max_rel_err_analytic_unstructured` を `max_err_vs_mesh_wall_over_cell_width = 0.25` へ置き換えた**（人間 chat 2026-11-21・`second_round_utc = 2026-11-21T14:06:52Z`）。承認の要点は「参照を理想円筒面ではなく**格子自身の境界面（多面体）への厳密距離**へ変更し、絶対誤差を壁面法線方向の局所セル幅 `h_local` で割って判定する。理想円筒面との差は報告専用」。

判定量の定義: `max_c |d(c) - d_mesh_wall(c)| / h_local(c)`。`d_mesh_wall` は格子の境界面（ここでは弦分節）までの厳密距離、`h_local` は `Mesh::cell_h`（本 fixture では dr = 厚み/n_r = 0.025）。

| n_θ | max\|d−d_mesh_wall\| | /h_local | 判定（0.25） |
|---|---|---|---|
| 32 | 2.699e-3 | **1.080e-01** | pass |
| 64 | 4.707e-4 | 1.883e-02 | pass |
| 128 | 1.067e-4 | 4.269e-03 | pass |
| 256 | 2.603e-5 | 1.041e-03 | pass |

- 閾値 0.25 は `criteria/README.md` の手順（worst 実測 0.108 を 2 倍して上切り）で、承認済みの値。Gate 側の実測は 0.108 で**閾値へ合わせて緩めていない**。
- Gate `s6_wall_distance_gate` が円筒ケース 8 本すべてでこの判定を通し、JSON へ `polar_cases` 配列（`max_abs_vs_target` / `max_abs_vs_mesh_wall` / `max_vs_mesh_wall_over_h` / `max_abs_vs_circle` / `h_local` / `sagitta` / `r_face` / `curv_rms` / `curv_exact` / `n_curvature_fit_fallback`）を記録した。acceptance 側はここ読んで criteria と照合する。
- `criteria_lint` は **pass**（承認メタデータ＋本文ハッシュ一致）。新 `content_sha256 = 4dd219f4419ea69dd31d9803652346dd4d3a65159a44a3fc4800efd8e9cb02f3`。第 1 回承認時の本文ハッシュ `8b06cc9d…00362719` は git commit `921af65` に残る。回帰テスト `test_criteria_lint.py` 7 passed。
- **残る未承認は壁距離 2 キー**（`max_rel_err_analytic_structured`…案 1e-12、`max_rel_err_mindist_dat`…Plot3d 経路の実測後）と後方段差 1 キー、MMS `tol_p`。これらを含む比較は skip を続ける。

### Gate で確認した例外とキャッシュ（tasks 2.3 / 2.4）
- 壁 patch 指定なし → 全セル未定義（`n_undefined = n_cells`、値は `-1.0` の有限値）。`at()` は `InvalidParameter`、`check_all_defined()` は閉包組立前に `InvalidParameter` で弾く（暗黙の 0 / inf が源項へ流れない）。`check_finite_positive()` は未定義のみなら通す。
- 未知 patch 名 `InvalidBc` / 壁 patch への内部面混入 `InvalidMesh` / `n_candidate_faces < 1` は `InvalidParameter`。
- `compute()` のキャッシュキーは `(&mesh, n_cells, n_candidate_faces, 壁 patch 名集合)`。同一なら再計算ゼロ（3 回呼んで `compute_calls()==1`）、`reset()` 後は再計算され `at(0)` はビット同一。壁集合を変えると再計算される（上端セルの最短壁が 1.4375 ↔ 0.0625 で逆転）。
- 既存 `WallMeasure`（`boundary_condition.hpp:29`、面単位の `T_face/Q_w/tau_n/tau_t/mass_flux`）は `ViscousTerm` がステップごとに埋める別データで、セル中心の壁距離場とは競合しない。

### BLOCKED（pass にしていない）
- `datasets/benchmarks/nasa_tmr/coflowingjet2d/mindist.dat` との 1 対 1 比較（tasks 2.2 の実格子参照）: TMR 2D 格子は Plot3d 系で、現行の読み込み経路は CGNS Unstructured のみ（`src/mesh/cgns_reader.cpp` の `only Unstructured CGNS zones are supported` で拒否）。**Plot3d→内部形式の変換手順の決定が先**。Gate 出力にも BLOCKED を印字している。S6 の検証 4 ID すべてに効く問題なので、判断を優先して諮る。
- 壁距離のうち `max_rel_err_analytic_structured` と `max_rel_err_mindist_dat` は未承認なので実測記録のみ（曲壁の `max_err_vs_mesh_wall_over_cell_width = 0.25` は 2026-11-21 第 2 回承認済みで、Gate 側の円筒ケースで合否判定した）。
- **進捗（2026-11-21）**: 変換経路は A 案で実装開始。**Python 側（形式 reader・ゾーン融合・厚み 1 層 HEXA_8 化・品質検査・`.rmesh` 書き出し・CLI）は完了**し、coflowingjet2d / bump2d / backstep2d の 3 格子を実際に変換して全検査を通過させた。C++ 側に `.rmesh` リーダ（tasks 2.6）が無いので `mindist.dat` との 1 対 1 比較は **引き続き BLOCKED**。定義差 2 件（TMR は節点値・分節限定距離／当方はセル中心・平面上距離）も同じ段で実測する。詳細と実測表は `docs/mesh_io_gap_20261121.md` ⑦。
- **進捗（2026-11-22）**: tasks 2.6 完了（C++ 側 `.rmesh` リーダ + 共有ビルダ + ダンプ CLI + Gate）。`mindist.dat` との 1 対 1 比較は**診断実測まで完了**（定義差が数値として確定。壁距離の遠方クランプ修正が必要だった → 下記 2026-11-22 節）。判定キー `max_rel_err_mindist_dat` のみ人間承認待ちで skip 継続。

### 再現コマンド
```
bash programs/tools/scripts/build.sh
./build/s6_wall_distance_gate --json results/S6/wall_distance_gate.json
uvx --from cmake ctest --test-dir build --output-on-failure   # 9/9
uvx clang-tidy -p build programs/src/mesh/wall_distance.cpp   # 新規ファイルは警告なし
```

## 2026-11-22: tasks 2.6 完了 — `.rmesh` の C++ 経路・壁距離の遠方クランプ・mindist 定義差実測

### 追加・変更した部品
- `programs/{include/rans/mesh,src/mesh}/unstructured_builder.*`: **共有ビルダ**。DD 補償幾何
  (TwoSum/TwoProd の面法線 ΔS・体積)、面 census(整列頂点集合ハッシュ)、patch 割当、`validate()` までを
  CGNS 経路と `.rmesh` 経路で共有する。面の実寸 `face_radius`(= 面内の最遠頂点距離)もここで計算する。
- `programs/{include/rans/mesh,src/mesh}/native_mesh_reader.*`: 内部バイナリ `.rmesh` リーダ。
  magic `RMESH1` / version 1 / nnpe 8 の整合、寸法と残余バイト数の照合(壊れた寸法での巨大確保防止)、
  patch index・節点 id の範囲、末尾残余をすべて `SolverError` で拒否する。
- `programs/src/mesh/cgns_reader.cpp`: CGNS API の解析専用に書き換え(幾何は共有ビルダへ)。
  節点の大域 id = zone オフセット + CGNS id − 1 はセル・境界要素で共通。
- `programs/main/rmesh_field_dump.cpp`: 検証支援 CLI。CSV `cell,x,y,z,volume,h,d,d_defined` + 概要 JSON。
  壁距離は `WallDistance`(A1)をそのまま使い、未定義は sentinel `-1` を正直に書く。
- `programs/tests/gates/s6_rmesh_gate.cpp`: 合成 2 列箱格子の正常系(体積・重心・面数・patch 割当・
  validate 閉合・壁距離 0.5 厳密)+ 破損 8 種の拒否(magic / version / nnpe / 切り詰め / 末尾残余 /
  patch index 超過 / 節点 id 超過 / winding 反転の負体積)+ 宣言不整合 2 種(実在しない面・未カバー)。
- `FaceGeom::face_radius`(= max|vertex − centroid|)を `Mesh` の欄として追加し、共有ビルダ・
  `box_generator`(面の実寸 from dx,dy,dz)が設定。`Mesh::validate()` は有限かつ ≥0 を要求
  (0 は「実寸情報なし」= 壁距離は面中心距離までの保守的フォールバック)。

### 壁距離の遠方クランプ(実測で判明した欠陥の修正)
`mindist.dat` との 1 対 1 診断(`programs/tools/scripts/mindist_compare.py` を新設)で、旧定義
(接平面・曲面外挿の無限延長)はノズル上面 `viscous_solid`(x∈[-10,0], y=0.5)の延長線上、
最近傍壁が約 149 先にあるセルで d=0.0033(= 平面距離。TMR は 149.1)を出した。この d を乱流源項
(SA 破壊項 ∝ 1/d²、SST F1 の引数 ∝ 1/d²)へ入れると遠方が暴れるため修正した:

- **前面のみ面実寸で拘束**: `h − q > 0`(候補平面の前側)の面に限り `d = max(h − q, L − R_f)`
  (`L` = 接平面内の横距離、`R_f` = `face_radius`)。面直上(`L ≤ R_f`)は従来式そのまま。
- **背面は従来どおり候補から落とす**。初版は背面にも下限を適用し、ノズル板のように同じ位置へ
  法線反向の面が並ぶ格子で板裏の reach が表に漏れ、x 同一列の全セルが d=0.0351 に張り付いた
  (実測で発見・Gate 10b で固定)。
- Gate 実測: 平板 0.000e+00・円筒整列 2.0e-16・シアー order **2.861/2.244/2.063**・worst
  `|d−d_mesh_wall|/h = 1.080e-01` は**すべて不変**(クランプは無関係)。新規セクション
  10 `finite_wall_clamp`(床 4 面中 2 面だけ壁。d = max(h, L−R) を 4 セル 1e-12 で厳密)と
  10b `nozzle_plate_backface`(同位置法線反向の 2 面対。両セル d=0.5 厳密)を追加。`ctest` **10/10**。

### jet2d_3levdn 実測(定義差の確定)
ダンプ: 5120 セル全定義、内面 10080 / 境界面 10560、patch 6(`viscous_solid` 32 面・面積 20)。
`d_min = 1.00154e-03`(= 壁第一セル高さ 2.00307e-03 の半分の重心距離で物理と整合)、`d_max = 195.342`。

| 量 | 旧定義(無限外挿) | クランプ後 | 備考 |
|---|---|---|---|
| 重心 1 対 1 対応の最大ズレ | 4.475e-08 | 4.475e-08 | 幾何は TMR と一致(絶対値・格子スケール ~200 に対して 2e-10) |
| 壁直上 n=288 の比 median / p95 | 1.0000000000000 / 3e-10 | 同一 | 定義差なし(機械精度)。min 0.4907 は 1 セル(最近傍壁の切り替わり) |
| 遠方 n=4832 の比 median / p95 | 0.0437 / 1.0000000000 | **0.99224 / 1.0000000000141** | p95 は機械精度で一致 |
| 遠方の比 min | 2.213e-05 | **0.1224** | ノズル後端直下(x≈0.32, y≈0.5)の細帯。TMR=分節限定・当方=面半径限定。旧平面距離 0.036 と同程度でゼロ崩壊は解消 |
| `d_min` | 9.149e-05 | 1.00154e-03 | 遠方潰れが解消し床値の半分へ |

`results/S6/mesh/jet2d_3levdn.cells.csv` / `.dump.json` / `.mindist_compare.json`(Git 非登録)。

### 第 3 回承認の反映と、mindist 判定式の無効判明(2026-11-22)

第 3 回承認(chat JST 2026-11-22 00:39)で壁距離の残り 2 項目を toml へ記入した。

- **a) `max_rel_err_analytic_structured = 1.0e-12`(承認済み・合否へ組み込み完了)**: Gate
  `s6_wall_distance_gate` の平板 1 壁 / 上下 2 壁 / 候補数 1 / 伸縮格子 / 直墙角の 5 ケースが
  `s.max_rel < 1e-12` を判定する形がそのまま該当キーの判定で、**実測 worst max_rel = 0.000e+00**。
  実測 0 なので「max を 2 倍して上切り」が適用できず、二重精度の丸め(eps=2.2e-16)を内包する
  上界 1e-12(eps の約 4500 倍)を案として承認を受けた。
- **b) mindist 判定(承認された式は無効と判明。skip に戻した)**: 承認式は壁直上 mix の
  `p95 |r−1| ≤ 1e-6` + `|r−1| > 1e-3` は 1% 以下。実測は **p95 = 5.000e-01、外れ 32/288 = 11.1%
  で fail**。第 3 回承認の議事(上記 272 行表)に「外れ 1 件」と書いたのは母集団を分けておらず
  誤り。正しくは 32 件で、全員が**壁に接する第一層セル**だった。

原因は参照側の定義にある(`mindist.dat` の節点値)。**壁面上の節点に 0 ではなく床値(= その zone
の第一セル高さ Δ)が入る**。検証は zone 別の節点値で、zone0 の最小値 2.003074e-03 を持つ節点
33 個の y が 0.497997(第一内側列)と 0.5(壁面列)の両方にまたがる。よって壁接第一層セルは
4 節点平均が Δ、当方の重心値は Δ/2(= 幾何的に厳密)で、ratio = ours/tmr は原理的に 0.5 になる。

壁接/非接を**格子から機械的に**分けるため、`rmesh_field_dump` の CSV へ `n_wall_faces` 列
(そのセルが持つ壁 patch の面数。jet2d_3levdn は 32)を追加し、`mindist_compare.py` が
分布を分けて出すようにした。実測(2026-11-22・同一格子・wall=viscous_solid 32 面):

| 分類 | n | 比 ours/tmr | 判定量 | 実測 |
|---|---|---|---|---|
| 壁に接する第一層 | 32 | 中央値 0.5000000000000067 | `max abs(r − 0.5)` | **9.283e-03**(31 件は 2e-14 以下) |
| 接しない近傍 | 256 | min 0.999999999871785 / 中央値 1.0000000000000135 | `p95 abs(r − 1)` | **2.914e-10**(= max) |
| 接しない近傍 | 256 | 同上 | `abs(r − 1) > 1e-3` の割合 | **0 / 256** |
| 遠方(判定対象外) | 4832 | 中央値 0.99224 / min 0.1224 | 分布記録のみ | 定義差(分節限定距離) |

`max 9.283e-03` の 1 件はノズル後端(x=0)隅の節点を持つセルで、そこだけ TMR がコフロウ側
(zone 1)の第一セル高さ 2.154648e-03 を入れていた(4 節点平均 2.040967e-03)。当方側の値は
他の 31 件と同じ Δ/2 で変わらない。

**第 4 回承認(2026-11-22 chat JST 13:34)で確定。判定を実行して verdict=pass**。人間から
「ゆるくないか」と指摘を受けて、第 3 回承認の値(1.0e-6 と 割合 1%)は使わずに締めた:

| キー(承認値) | 判定量 | 実測 | 導出 |
|---|---|---|---|
| `mindist_wall_adjacent_floor_ratio_max_dev = 1.0e-12`(壁接 32 件) | `max abs(d_ours/(Δ/2) - 1)` | **3.808e-14** | 手順値 1e-13(2 倍上切り)に FMA・libm 差を見て 1 桁 |
| `mindist_near_interior_p95_rel_err = 1.0e-9`(非接 256 件) | `p95 abs(r - 1)` | **2.914e-10** | 手順どおり(2×2.914e-10 → 上切り) |
| `mindist_near_interior_max_rel_err = 1.0e-6`(同上) | `max abs(r - 1)` | **2.914e-10** | p95 だけだと 256 件中 12 件の大外れを通すため別条項 |

壁接セルの比較量を 4 節点平均から**ファイル内の床値 Δ(zone 別最小)へ向けた比較**へ変えたので、
4 節点平均で失敗していた後端隅の 1 件も含めて全員が機械精度で一致した(例外リスト・除外セルは
作っていない)。第 3 回承認の「判定帯 1e-3 を越える割合 ≤ 1%」は、実測 0 件なのに大外れ 2 件分の
予算を作るため**廃止**(`mindist_outlier_band` は不使用)。壁接の ratio=0.5 は報告専用として
JSON に残す。

合否判定の実装は `mindist_compare.py --criteria` が担当し、キーが空欄なら判定せず
`verdict=skip`(exit 0)、fail のみ exit 1。回帰は `programs/tests/verification/
test_mindist_criteria.py`(閾値は toml から読む／空欄は skip／壁接 0 件・非接 0 件は raise)。
**基準を実測へ合わせて緩めておらず、判定キーを空欄へ戻したのは「判定しない」側の変更**。

### 再現コマンド
```bash
bash programs/tools/scripts/build.sh
./build/rmesh_field_dump --mesh results/S6/mesh/jet2d_3levdn.rmesh \
  --out results/S6/mesh/jet2d_3levdn.cells.csv --wall viscous_solid \
  --json results/S6/mesh/jet2d_3levdn.dump.json
python3 programs/tools/scripts/mindist_compare.py \
  --mindist datasets/benchmarks/nasa_tmr/coflowingjet2d/mindist.dat \
  --csv results/S6/mesh/jet2d_3levdn.cells.csv \
  --out results/S6/mesh/jet2d_3levdn.mindist_compare.json \
  --criteria programs/tests/criteria/turbulence_2d.toml   # verdict=pass(第 4 回承認の 3 キー)
uvx --from cmake ctest --test-dir build        # 11/11
./build/s6_wall_distance_gate --json results/S6/wall_distance_gate.json
bash programs/tools/scripts/test_python.sh -q  # 127 passed / 3 failed(既知の 3 件のみ)
```

## 可視化・超過度（2026-11-22）

実データ 2 系組（`flatplate_laminar` flow / `jet2d_mesh` mesh）を validation runner で実際に走らせ、出た実測をそのまま記録する。図本体は git に載せない（記録は数値と再現コマンドだけ）。

### 実行日
- Runner 実行開始: `2026-11-22T18:19:20Z`（run directory `results/S6/20261122T181920Z`）。

### Step 1: 数値不変の証跡（実測）

```
.venv/bin/python programs/tools/scripts/mindist_compare.py \
  --mindist datasets/benchmarks/nasa_tmr/coflowingjet2d/mindist.dat \
  --csv results/S6/mesh/jet2d_3levdn.cells.csv \
  --out results/S6/mesh/jet2d_3levdn.mindist_compare.json \
  --criteria programs/tests/criteria/turbulence_2d.toml
```

exit 0。stdout:
```
  mindist_wall_adjacent_floor_ratio_max_dev: measured=3.808e-14 limit=1.000e-12 pass
  mindist_near_interior_p95_rel_err: measured=2.914e-10 limit=1.000e-09 pass
  mindist_near_interior_max_rel_err: measured=2.914e-10 limit=1.000e-06 pass
criteria judgment: pass(壁直上のみ。壁接 32 + 非接 256 セル)
```

実測（JSON `results/S6/mesh/jet2d_3levdn.mindist_compare.json` へ書き出し）:
- `mindist_wall_adjacent_floor_ratio_max_dev`: `3.808064974464287e-14`（n=32、壁接セル、`dev_vs_floor_half` の max）
- `mindist_near_interior_p95_rel_err`: `2.91367152627231e-10`（n=256、非接セル、`abs_gap_vs_one.p95`）
- `mindist_near_interior_max_rel_err`: `2.91367152627231e-10`（n=256、非接セル、`abs_gap_vs_one.max`）
- `criteria_judgment.verdict`: `pass`（承認済みキー 3 キーすべて pass、exit 0）

2026-11-22 記録との一致（参照版の `criteria_judgment.checks` 実測: `3.808064974464287e-14 / 2.91367152627231e-10 / 2.91367152627231e-10`): 3 判定値は完全一致。その他の不変値: `n_cells=5120`・`centroid_match_gap_max=4.475480323181686e-08`・`near_wall.wall_adjacent.dev_vs_floor_half`（min 1.3322676295501878e-14 / median=p95=max 3.808064974464287e-14）・`near_wall.not_wall_adjacent.abs_gap_vs_one`（min 5.551115123125783e-16 / median 2.127409359786725e-11 / p95=max 2.91367152627231e-10）・`far_field.ratio_ours_over_tmr`（min 0.12242116403735438 / median 0.9922384330553463 / p95 1.000000000014092 / max 1.0000000002160983）。

診断系列の突合（誤記の訂正と確認方法）: 計測中、`near_wall.not_wall_adjacent.ratio_ours_over_tmr` が 2026-11-22 記録と違う値になったと誤記した（現実測 {min 0.999999999871785, median 1.0000000000000135, p95/max 1.0000000002913672} は参照版と**一致**している。上の `abs_gap_vs_one` の値と取り違えていた）。裁定のためにリファクタ前（コミット 855d489 の親）の `mindist_compare.py` を同じ入力で再実行し、`near_wall`（wall_adjacent / not_wall_adjacent）・`far_field`・判定 3 キー・`verdict=pass` が**全フィールド一致**することを直接確認した。判定値のみならず診断系列もリファクタ前後で不変である。

### Step 2: 実解ケース（validation runner）

```
mkdir -p results/S6/flatplate_laminar
./build/flat_plate_main --nx 96 --ny 48 --steps 120 --field-out results/S6/flatplate_laminar/field
.venv/bin/python programs/tools/scripts/validation_runner.py --cases programs/tools/cases/s6_visualization.toml --results-dir results/S6
```

- ダンプの実測（旧セマンティクスでは runner の入力前置チェック `Path("results/S6/flatplate_laminar/field.rsfld").is_file()` を満たすための手作業だったが、現行セマンティクスではこのダンプはケースの `cmd` が生成するため前置作業は不要。dump 書き手は親ディレクトリを作らない): exit 0。stdout: `flat_plate_main: nx=96 ny=48 viscosity=constant flux=roe recon=upwind4 steps=120 local_time=true init_res=3045.079 final_res=54733.49 converged=false aborted=false`。`time` 実測: `real 0m0.436s`(user 4.986s, sys 0.253s)。
- runner: exit 0。`overall=pass_with_skips`。run directory `results/S6/20261122T181920Z`。
- runner step: `steps/flatplate_laminar` pass(exit 0, `duration_s=0.43`（再ダンプ）)・`steps/jet2d_mesh` pass(exit 0, `duration_s=0.05`（再ダンプ）)。
- run.json: `figures_flatplate_laminar` **pass**("期待図集合を揃えた(図 29 件)")・`figures_jet2d_mesh` **pass**("期待図集合を揃えた(図 12 件)")。

#### flatplate_laminar（flow 系）
- セル数: **4608**(96×48)（`read_field_dump(results/S6/flatplate_laminar/field).n_cells`）。壁面 rows: 76(plate patch)。
- サイズ（`ls -l`）: `field.rsfld` **1,487,580 B**、`field.rsfld.meta.json` **972 B**（meta: `n_cells=4608, n_wall_rows=76, n_face_rows=18576`, run: `steps=120, initial_residual_l2=3045.0790157002543, final_residual_l2=54733.489778414165, converged=false`）。
- ダンプ時間: runner step `duration_s=0.43`（再ダンプ）。
- 図生成時間: `time` 実測（同じ plot コマンドを再実行）`real 0m8.090s`(user 11.812s, sys 0.796s)。
- 図の枚数: `ls results/S6/20261122T181920Z/flatplate_laminar/fig/*.png | wc -l` = **28**。
- `--plan` 照合: `plot_case --plan` で 29 エントリ（28 PNG + `violations.csv`）（runner 側の期待図欠落チェックも pass）。
- `violations.csv` 主な記載: `flatplate2d.cf_x097_rel_tol`/`flatplate2d.cd_rel_tol` は `not_run`（"供給元は 3 章以降"）。`flatplate2d.yplus_max_sst`/`yplus_max_sa` は `not_run`（"層流実行のため乱流 y+ 判定は未実施"）。`wall_distance.*` は `not_run`/`skip`。

#### jet2d_mesh（mesh 系）
- セル数: **5120**（`results/S6/mesh/jet2d_3levdn.dump.json` の `n_cells`。CSV データ行も 5120）。
- サイズ: `jet2d_3levdn.rmesh` **961,504 B**、`jet2d_3levdn.dump.json`（meta JSON）**677 B**、`jet2d_3levdn.cells.csv` **550,626 B**（step 再実行で書き換え）。
- ダンプ時間: `steps/jet2d_mesh` `duration_s=0.05`（再実行。stdout: `cells 5120, interior faces 10080, boundary faces 10560, patches 6` / `wall patches: viscous_solid` / `d_min=0.00100154 d_max=195.342 n_undefined=0`）。
- 図生成時間: `time` 実測（再実行）`real 0m9.076s`(user 13.133s, sys 0.458s)。
- 図の枚数: `ls results/S6/20261122T181920Z/jet2d_mesh/fig/*.png | wc -l` = **11**。
- `--plan` 照合: `--plan` = 12 エントリ（11 PNG + `violations.csv`）。
- `violations.csv`（判定値は実測）: `wall_distance.mindist_wall_adjacent_floor_ratio_max_dev` measured **3.808064974464287e-14** limit 1e-12 **pass**(n=32)・`wall_distance.mindist_near_interior_p95_rel_err` measured **2.91367152627231e-10** limit 1e-09 **pass**(n=256)・`wall_distance.mindist_near_interior_max_rel_err` measured **2.91367152627231e-10** limit 1e-06 **pass**(n=256)。

### Step 3: 壊れた実行（未収束・残差増大）でも図が出ること（実データ実証）

```
mkdir -p results/S6/diverge_check
./build/flat_plate_main --nx 48 --ny 24 --steps 200 --field-out results/S6/diverge_check/field; echo "exit=$?"
.venv/bin/python programs/tools/plot_case.py --case flatplate_laminar --manifest programs/tools/cases/s6_visualization.toml --stem results/S6/diverge_check/field --out results/S6/diverge_check
ls results/S6/diverge_check/fig/*.png | wc -l
```

- 実行: exit=0（中断なし）。stdout: `flat_plate_main: nx=48 ny=24 viscosity=constant flux=roe recon=upwind4 steps=200 local_time=true init_res=1076.598 final_res=21963.188 converged=false aborted=false`。
- 実測確認: **`final_res (21963.188) > init_res (1076.598)`**（約 20.4 倍の増加）。
- ダンプ: `results/S6/diverge_check/field.rsfld` **375,740 B** + meta JSON **972 B**。セル数 1152(48×24)・壁面 rows 38。`time` 実測: `real 0m0.213s`(user 0.532s, sys 0.078s)。
- 図の枚数: `ls results/S6/diverge_check/fig/*.png | wc -l` = **28**（flow ケースの計画集合と同一。1 枚も欠けていない。plot exit 0）。

### Step 4（参考）: `effect_yplus.dat` の y+ 刻みと当方定義の違い

- ファイル: `datasets/benchmarks/nasa_tmr/flatplate2d/FlatPlate_validation/Effect_of_yplus/effect_yplus.dat`。`variables="dmin","y+","C_d","C_{f,x=1.5}"`。ゾーン: "SA, CFL3D" / "SST/SST-V, CFL3D" / "SSG/LRR-RSM-w2012, CFL3D" / "Wilcox2006-klim, CFL3D" / "K-kL-MEAH2015, CFL3D"。
- 実測刻み（先頭列 `dmin`）: `5.e-7, 1.e-6, 2.e-6, 4.e-6, 8.e-6, 16.e-6, 32.e-6`（いずれのゾーンも同一）。2 列目 `y+`: `0.09 → 0.19 → 0.37 → 0.75/0.74 → 1.50/1.46 → 3.01/2.89 → 6.13/5.80/5.82/5.85/5.86`。
- 当方定義: `y_plus = d * u_tau * rho / mu_mol`（`d` は A1 壁距離 `WallDistanceField.distance`（セル重心値）、`u_tau = sqrt(tau_w/rho)` は壁面尺度（`WallMeasure`）、`rho` はセル密度、`mu_mol` は分子粘度）— `programs/src/io/field_dump.cpp:284-287` で計算し、ダンプの壁テーブル列 `y_plus` に書き込む（当方実行では 4608 セル・76 壁面で全行が実測値であり、判定未使用）。
- 違いの要点: 参照ファイルの `y+` 列は TMR の独自刻みデータ（`dmin` 列の系列）であり、当方の `y_plus` とは参照が異なる。また本ファイルは `flatplate2d` 抗力/Cf 比較の参照として未設定（`flatplate2d` に格子が添付されていない）なので、本実証では系統として記録する。

### 実行上の既知の限界（未実施のまま記録）
- 実格子 flow driver 不在のため、bump2d 級の図は本タスクでは生成されない（未実施であり pass/fail ではない。`docs/superpowers/plans/2026-11-22-field-visualization.md` の Global Constraints: "`.rmesh` を読んで流れを解くケースドライバは本計画で作らない"）。
- `--cfl` は local time の LU-SGS 経路で実効ゼロ（`docs/superpowers/plans/2026-11-22-field-visualization.md:245`: `--nx 24 --ny 16 --steps 60` で `--cfl` を 1e4〜1e8 に振っても `init_res=613.70919 / final_res=20969.256` がビット一致）。
- 評価前の例外（例 `--steps -1`）は exit 3・ダンプ不在（`flat_plate_main` の `SolverError` パス。ダンプが存在しないことが正しい振る舞い。空配列を書いてダンプが出たことにはしない）。

### 検査（Step 6）
- `bash programs/tools/scripts/build.sh`: OK
- `uvx --from cmake ctest --test-dir build`: **11/11 pass**
- `bash programs/tools/scripts/test_python.sh -q`: **127 passed / 3 failed**（既知の `programs/tests/verification/test_checksums_format.py` 3 件のみ（`datasets/CHECKSUMS.sha256` トップレベル台帳不在）。変更なし）
- `uvx ruff@latest check --config programs/tools/pyproject.toml`: 変更ファイル（`programs/tools/plot_case.py`、`processing/case_violations.py`、`scripts/validation_runner.py`）は **0 件**（リポート全体 63 件は既存基準。本タスクでは変更なし）
- `uvx mypy@latest --ignore-missing-imports` 対象 5 ファイル: **0 件**
- `python3 /tmp/opencode/s6acq/check_jp3.py . docs/s6_implementation.md STATUS.md openspec/changes/s6-turbulence-2d/tasks.md programs/tools/plot_case.py programs/tools/processing/case_violations.py`: **0 件**

---

## 2026-11-23: 3 章 乱流輸送系骨格（tasks 3.1〜3.5）

### 位置付けと構成
- 平均流 5×5 離散（`M5` 44 箇所）と `ViscousTerm` の `mu_eff_` 配線より下流は**一切変更せず**、スカラー n 本の乱流輸送系を独立部品として追加した（分離解 D1）。**記憶 layout は n=2 対応（スカラー主、`values[s·n_cells+c]`）、輸送 step は現状スカラー 0 のみ**（`scalar_transport.cpp` は `field.scalar(0)` 固定・`out[0]` のみ設定、`coupled_solver.cpp` は `current.front()` のみ監視）。n=2 を実際に解く配線は未実装で、旧記述の「n=1/n=2 同一配線」は訂正する。
- 既定は層流のまま。`LaminarModel` 既定の `ctest` と Blasius 検証が回帰ゲートになる。
- 本タスク（3 章回帰）では**コード・テストを変更していない**。ビルドと検証の実行、および本記録の追記のみである。

### 新規・変更ファイル一覧（Task 1〜4）

| Task | 新規／変更 | ファイル | 役割 |
|---|---|---|---|
| 1 | 新規 | `programs/include/rans/turb/turb_field.hpp` / `programs/src/turb/turb_field.cpp` | `TurbField`（n 本のスカラー場）、`resize` / `scalar` / `clip_min` / `max_chi` |
| 1 | 変更 | `programs/include/rans/grad/gradient_evaluator.hpp` / `programs/src/grad/gradient_evaluator.cpp` | `LeastSquaresGradient::compute_scalar_gradients`（Primitive 4 本と同じ stencil・同じ丸め順） |
| 2 | 新規 | `programs/include/rans/turb/scalar_transport.hpp` / `programs/src/turb/scalar_transport.cpp` | 1 次上流対流＋2 点面差分拡散＋源項フック、陰 Euler `step`、体積重み L2 残差 |
| 2 | 変更 | `programs/src/turb/scalar_transport.cpp` | Task 3 で `set_bc` の実配線を追加（境界面の BC 値を面マスタ構築時に解決） |
| 2 | 新規 | `programs/include/rans/turb/scalar_line_sgs.hpp` / `programs/src/turb/scalar_line_sgs.cpp` | LU-SGS の forward/backward sweep を `M5` から `double` スカラー版へ置き換え |
| 3 | 新規 | `programs/include/rans/turb/turb_bc.hpp` / `programs/src/turb/turb_bc.cpp` | `TurbBcSet` / `TurbWallZeroBc` / `TurbInletRatioBc` / `TurbPreserveBc` |
| 4 | 新規 | `programs/include/rans/solver/coupled_solver.hpp` / `programs/src/solver/coupled_solver.cpp` | 平均流 `run` と輸送 `step` の外側固定点ループ、`CoupledReport` |
| 1〜4 | 変更 | `programs/CMakeLists.txt` | lib ソース行と gate 列挙 `s6_turb_transport_gate` を追加 |
| 1〜4 | 変更 | `programs/tests/gates/s6_turb_transport_gate.cpp` | 20 ケースの統合 Gate（下表） |

### 主要裁定（2026-11-23）
- **TurbField はスカラー主レイアウト**: `values[s*n_cells + c]`。`scalar(s)` が連続 span を返す契約と両立するこちらを正本とし、計画書の旧記述（セル主）を訂正した（commit `d2fee50`）。
- **拡散は 2 点面差分**: `coef·(ν̂_n − ν̂_o)` を残差と LU-SGS 線形化で同一作用素にした。LS 勾配の算術面平均は陰化と不整合になるため採用せず、LS 勾配は源項の `|∇ν̂|²` のみに使う（commit `d163e18` / `70ce61b`）。
- **`dt_c` の対流寄与は ρ なし**: `dt_c = cfl·V_c / (Σ_f |u_f·n_f|A_f + Σ_f (ν+ν̂_f)/σ·A_f/δ_f)`。流束の `mdot_f` は ρ 付きのまま。ν̂ の CFL を速度基準にした（Gate `decay_uniform_implicit_rho2` で固定）。
- **収束判定の分母は初回外側残差 `L_1`**: `|L_k − L_{k−1}| / max(|L_1|, ε) < transport_rel_tol`。前回値を分母にすると残差の幾何減衰で変化率がほぼ定数になり判定が機能しない（commit `c756cee`）。
- **σ = 2/3 はハードコード**: `ScalarTransport` と `TurbField` には拡散プラントル数を外部から供給する口がない。6 章で SA の σ を渡す経路を追加するまで定数のままとする（既知の制約）。

### LU-SGS 対流発散の不具合（fix round 2・commit `ce708af`）
- **症状**: 対流優勢（u=100）＋入口 BC 駆動で ν̂ がステップごとに約 4 倍へ増大し、300 ステップ後最大値 **2.2e97** に発散した。
- **真因**: `ScalarTransport::prepare()` は対角・源項和・`dt_c` を毎ステップ零埋めしていたが、`off_coef_` と `lam_off_` をリセットしていなかった。オフ行列がステップ間で累積し、対角（毎回ゼロへ戻る）との対応が崩れて `D+L+U = A` が成り立たなくなった。壊れた暗黙作用素で陰 Euler を解き続けたことが発散の原因である。
- **修正**: `prepare()` の冒頭で `off_coef_[c]` と `lam_off_[c]` もセルごとに零埋めする（6 行追加）。暗黙作用素 `A` 自体とその分割は変更していない。
- **実測**: 修正前 **2.2e97** → 修正後 **0.0266**（入口外部値 0.03 の 1.5 倍の上限 0.045 を下回る）。
- **再現 Gate ケース**: `convective_uniform_flow_bounded`（10×1 直交メッシュ、u=100、300 ステップ）。

### Gate ケース表（`s6_turb_transport_gate`、20 件 ALL PASS）
`./build/s6_turb_transport_gate` の出力およびソースから列挙した（計画書の「12 件」は執筆時点の古い数）。

| # | ケース名 | 検査内容 |
|---|---|---|
| 1 | `field_resize_zero_fill` | `resize` 後の零埋めとセル数・スカラー数の更新 |
| 2 | `field_scalar_span_layout` | `scalar(s)` の連続 span と `clip_min` の他スカラー非干渉 |
| 3 | `field_max_chi` | χ = max(ν̂/ν) の算出と不正 ν の拒否 |
| 4 | `field_invalid_rejected` | サポート外スカラー数・範囲外 s・不正 ν の `SolverError` |
| 5 | `scalar_gradient_linear_exact` | 一様直交格子で線形関数の LS 勾配が机械制造値と一致（worst を JSON へ記録） |
| 6 | `uniform_field_zero_residual` | 一様流＋一様 ν̂ で内部面の対流・拡散残差が機械精度 0 |
| 7 | `linear_field_diffusion_exact` | 流束 0・ν 一定で線形 ν̂ の拡散残差 < 1e-10 |
| 8 | `decay_uniform_implicit` | 単一セル・減衰源で陰 Euler の厳密解と一致 |
| 8b | `decay_uniform_implicit_rho2` | ρ=2 でも `dt_c` の対流寄与は ρ なし（0.25 で不変） |
| 9 | `line_sgs_diag_dominant` | 対角優位の合成連立を上三角・下三角の双方で 1 sweep 厳密解 |
| 10 | `bc_wall_zero` | 壁面 `face_value = 0` と壁接セルの拡散残差が正 |
| 11 | `bc_inlet_ratio` | 入口比 BC（既定 3.0、ν=2 → 6.0） |
| 12 | `bc_preserve` | 未登録 patch は owner 値（preserve）として振る舞う |
| 13 | `bc_set_lookup` | 未登録 patch は nullptr・同名再登録は `SolverError` |
| 14 | `bc_inlet_upwind` | 流入 face で BC 値が対流流束へ効き、流出向きでは消える |
| 15 | `closure_mu_eff_bitexact` | `μ_eff = μ_mol + kρν̂` が `cell_mu_eff()` まで到達し、2 回評価がビット一致 |
| 16 | `laminar_passthrough_bit_identical` | `n_scalars()==0` の `CoupledSolver` が素の `Solver::run` とビット一致 |
| 17 | `coupled_test_model_converges` | 合成源項で外側ループが収束し、輸送残差が単調減少 |
| 18 | `coupled_not_converged_honest` | `max_outer=1` で `converged=false`・履歴 1 件・例外なし |
| 19 | `convective_uniform_flow_bounded` | 対流優勢 u=100 で ν̂ が有界（fix round 2 の回帰） |

### スカラー LU-SGS の sweeps（5 章 Step 6 で決着）
- `ScalarLineSgs::solve` の `sweeps >= 2` は数学的に no-op だった: 前進スイープは `rhs` と下側隣接の star 値のみから `x*` を決め、後退スイープは `x*` と上側隣接の更新済み値のみから `x` を決める。どちらも前 sweep の解を読まないため 2 回目以降は 1 回目と完全同一になる。
- **選択: `ScalarTransportSpec::line_sweeps` を削除し 1 sweep 固定と宣言した（真の Gauss-Seidel 形には直さない）**。理由は 2 点:
  1. 旧既定は `line_sweeps=2` だが実挙動は 1 sweep とビット同一なので、削除は数値的に no-op であり、既存 Gate のリテラルや ctest の期待値を一切変えずに済む（「既存テストの期待値を変更しない」制約を守れる）。
  2. 前進スイープが上側隣接の現行値を読む真の Gauss-Seidel 形へ書き換えると、1 sweep 目の更新そのものが変わり、`s6_turb_transport_gate` / `s6_sa_gate` の対流依存リテラル（Task 4 が対象とする 36 ケース）を書き換える必要が生じる。次数測定の基準がまだ固まっていない段階で離散の挙動を変えるのは避ける。
- 変更: `ScalarTransportSpec` から `line_sweeps` を削除し、`ScalarTransport::step` は `sgs_.solve(..., 1)` を固定で呼ぶ。`sweeps<1` の入口ガードは部品側 `ScalarLineSgs::solve` に残し、`s6_sa_gate` の入力ガードケースは同部品の直接呼び出しへ移行した（ケース数・合否は不変）。
- 検証: `ctest` **14/14**、`s6_turb_transport_gate` **20/20**、`s6_sa_gate` **15/15**。`line_sgs_diag_dominant` の計数も不変。
- **Task 6b での方針転回**: 上記は「1 sweep のまま離散を変えない」という当時の判断だったが、
  MMS レビューで絶対値形の不動点が残差零と一致しない製品欠陥が確定したため、
  **1 sweep 固定は維持したまま増分量形へ変更**した（5.10 節）。`sweeps>=2` を復活させてはいない。

### 回帰検査（Step 1・2）
- `bash programs/tools/scripts/build.sh`: OK
- `uvx --from cmake ctest --test-dir build --output-on-failure`: **12/12 PASS**（gate 8 + verification 3 + `perf_bench_smoke`）
- `bash programs/tools/scripts/test_python.sh -q`: **130 passed / 3 failed**。失敗は既知の `programs/tests/verification/test_checksums_format.py` 3 件のみ（`datasets/CHECKSUMS.sha256` トップレベル台帳不在）。テストは書き換えていない。

### Blasius 層流回帰（Step 3・4）
再現コマンド（リポジトリ直下）:

```
./build/blasius_verification --acceptance --no-field --steps 300 --out results/S6/blasius_regression.json
```

- 実行は完了（pid 3664729、ログ `/tmp/opencode/s6_blasius_regression.log`、出力 `results/S6/blasius_regression.json`）。3 格子すべて `converged=true` / `aborted=false`。
- キー対応: `steps = grids[i].steps`、`ratio = grids[i].residual_ratio`、`bc_max = max(grids[i].boundary_account.{mass,momentum,energy})`、`e_max_u = grids[i].e_max_u`、`e_max_cf = grids[i].e_max_cf`、格子収束次数 = `cases.S5-C-06.subcriteria.S5-C-06c.{p_obs_u,p_obs_cf}`。

#### 比較対象の訂正
- 初回の比較では `/home/inui/.local/share/opencode/worktree/775ca8/s5-dev/results/S5/blasius.json` を「S5 正本」として使ったが、これは**誤った比較対象**だった。証拠は JSON 自身の `solver.scheme = "Roe"`・`solver.max_steps = 150` とファイル時刻 2026-11-18 19:35 で、`STATUS.md` の S5 節が確定値とする L2Roe・steps 300・2026-11-19 統合後実測（例: `ratio = 7.866e-9`、`e_max_u = 0.004771`）と一致しない。
- よって回帰基準を **`STATUS.md` の S5 確定値**（「検証状況（統合後・最新確定値）」節）へ切り替えた。数値のすり合わせや基準の緩和は行っていない。
- 平均流離散化経路の無変更は `git log 8de67c2..HEAD` で裏取り済み。`terms` / `flux` / `time` / `core` / `bc` の実装ファイルは変更なし、`solver` は `gas()` アクセサ追加のみ、`blasius_verification.cpp` と `blasius_report.cpp` も無変更（壁距離・`.rmesh` は層流 Blasius で非使用）。

#### 確定値（STATUS.md S5 節）との比較 — 回帰 PASS
STATUS 側の確定値は有効数字 3〜5 桁で記録されているため、比較はその有効数字の半桁を相対許容として判定した（整数の `steps` は完全一致）。

| 格子 | 量 | S6 回帰（JSON 実数） | STATUS 確定値 | 判定 |
|---|---|---|---|---|
| 64x48 | `steps` | 110 | 110 | 一致 |
| 64x48 | `ratio` | 7.86605042138453e-09 | 7.866e-9 | 一致 |
| 64x48 | `bc_max` | 2.3471917233324427e-11 | 2.347e-11 | 一致 |
| 64x48 | `e_max_u` | 0.004771182727003054 | 0.004771 | 一致 |
| 64x48 | `e_max_cf` | 0.02130528981249788 | 0.021305 | 一致 |
| 128x64 | `steps` | 69 | 72 | 不一致 |
| 128x64 | `ratio` | 1.424817595680751e-10 | 1.055e-10 | 不一致 |
| 128x64 | `bc_max` | 1.7515297524797683e-11 | 2.134e-11 | 不一致 |
| 128x64 | `e_max_u` | 0.0028082870765280266 | 0.002808 | 一致 |
| 128x64 | `e_max_cf` | 0.010845625366037922 | 0.010846 | 一致 |
| 256x96 | `steps` | 101 | 101 | 一致 |
| 256x96 | `ratio` | 2.249407714981223e-10 | 2.263e-10 | 不一致 |
| 256x96 | `bc_max` | 1.7093384304358164e-11 | 1.834e-11 | 不一致 |
| 256x96 | `e_max_u` | 0.003032284987833034 | 0.003032 | 一致 |
| 256x96 | `e_max_cf` | 0.006613473733517118 | 0.006613 | 一致 |
| — | `p_obs_u` | 1.9641428646928496 | 1.9641 | 一致 |
| — | `p_obs_cf` | 1.8450017712067508 | 1.8450 | 一致 |

- **判定: 回帰 PASS**。全誤差量（`e_max_u` / `e_max_cf`）と格子収束次数（`p_obs_u` / `p_obs_cf`）が確定値と一致し、64x48 の反復経路量も一致した。層流パス不変の目的は達成している。
- 128x64 の `steps` / `ratio` / `bc_max` と 256x96 の `ratio` / `bc_max` は確定値と異なるが、収束経路の中間量のみで解の誤差量・収束次数には効いていない。**差の原因（実行ゆらぎか 2026-11-19 測定時との条件差か）は未特定**。決定性チェックは `--no-grid-seq` 構成が一様流開始で 1 step 約 3.2 分（300 step で約 16 時間）の見込みで、実行コストに見合わないため中止した。数値のすり合わせや基準の緩和は行わない。

#### 参考: 誤った比較対象（旧 Roe 実行）との差分（経過記録）
初回に使った s5-dev の `results/S5/blasius.json`（`Roe` / `max_steps=150` / 2026-11-18）との比較を経過記録として残す。下表の「不一致」は**比較対象の誤りによるもの**で、回帰判定には使わない。

| 格子 | 量 | S6 回帰 | 旧 Roe 実行 | （参考） |
|---|---|---|---|---|
| 64x48 | `steps` | 110 | 103 | 不一致 |
| 64x48 | `ratio` | 7.86605042138453e-09 | 7.9340221459384e-09 | 不一致 |
| 64x48 | `bc_max` | 2.3471917233324427e-11 | 4.563944830661939e-11 | 不一致 |
| 64x48 | `e_max_u` | 0.004771182727003054 | 0.02439757834427625 | 不一致 |
| 64x48 | `e_max_cf` | 0.02130528981249788 | 0.06419618320616247 | 不一致 |
| 128x64 | `steps` | 69 | 61 | 不一致 |
| 128x64 | `ratio` | 1.424817595680751e-10 | 1.841127985692615e-09 | 不一致 |
| 128x64 | `bc_max` | 1.7515297524797683e-11 | 1.0757378521899278e-10 | 不一致 |
| 128x64 | `e_max_u` | 0.0028082870765280266 | 0.024900071754116793 | 不一致 |
| 128x64 | `e_max_cf` | 0.010845625366037922 | 0.06815798599202397 | 不一致 |
| 256x96 | `steps` | 101 | 67 | 不一致 |
| 256x96 | `ratio` | 2.249407714981223e-10 | 4.050688585052034e-09 | 不一致 |
| 256x96 | `bc_max` | 1.7093384304358164e-11 | 5.9840931576084e-11 | 不一致 |
| 256x96 | `e_max_u` | 0.003032284987833034 | 0.025298553041826044 | 不一致 |
| 256x96 | `e_max_cf` | 0.006613473733517118 | 0.06957253016507306 | 不一致 |
| — | `p_obs_u` | 1.9641428646928496 | 2.6823000141400906 | 不一致 |
| — | `p_obs_cf` | 1.8450017712067508 | 2.2005015260584146 | 不一致 |

---

## 2026-11-24: 4 章 SA 破壊項の陰線形化・負値クリップ・CFL 下限実測（tasks 4.2/4.3）

### 4.1 源項契約の訂正（fix round 1）と Λ 凍結の確認

- **二重計上の不具合（認定済み・修正前の実測）**: 初版の契約は `s_out` に破壊の主項 `−c_w1 f_w(ν̂_old/d)²`（当時のコメントでは `D` と呼称。現在の `D` は Eq.(1) の括弧全体 `[c_w1 f_w − c_b1/κ²·f_t2](ν̂/d)²` を指す）を含み、かつ `assemble_system()` が対角へ `+V·Λ`（`Λ = c_w1 f_w ν̂_old/d²`）を載せていた。残差が `V(Λφ − s)` 形なので定常不動点（φ = ν̂_old = ν̂）の有効源は `s − Λφ = P − 2×(破壊の主項) + f_t2' + grad` となり、temp1.tex Eq.(1) の `P − (破壊の主項) + f_t2' + grad` と不一致（**破壊の二重計上**）。`s6_sa_gate` の f_t2 ケースでは修正前 `s = −2.433`、陰項込みの有効源は `−5.6720678167757281`（= −2.433 − 3.239）で Eq.(1) と 2D だけずれた。Task 7 初回に観測した「陰化 on/off が分子 `ν̂_old + dt_c·s` を共有し厳格単調減少が成立しない」現象は、この不具合の兆候だった。
- **正本契約（2026-11-24 裁定・計画書コミット `156a396`）**: 破壊項は陰項 `−Λ·ν̂_new` で完全に表現する。`s_out = P + (c_b1/κ²)·f_t2·q + (c_b2/σ)·|∇ν̂|²`（`q=(ν̂_old/d)²`）、`Λ = c_w1 f_w ν̂_old/d²` は不変。修正後は `s = 0.8060678167757289`、有効源 `s − Λν̂ = −2.433`（= 旧 s_out = temp1.tex Eq.(1)）。`f_t2` の破壊括弧内寄与は正（生成側）なので明示・ν̂_old 凍結で `s_out` へ残し、対角には入れない。`sa_model.cpp` / `sa_model.hpp` の数式コメントも裁定どおり同期した。
- **Λ の step 入口凍結**は T2 の `d_implicit_out` 経路で実装済み。`ScalarTransport::prepare()` が step ごとに 1 回だけ `src_->evaluate(ctx, s_src_[c], lam_src_[c])` を呼び、`assemble_system()` が `diag += V·Λ`、`rhs += V·s` へ載せる（LU-SGS sweep 内では再評価しない）。`sa_model.cpp` の `evaluate()` も `nh = max(0, ctx.nu_hat)` を ν̂_old として `Λ = c_w1 f_w nh/d²` を返す。
- D4（クリップ形 1 種類・負許容形なし・実行時切替なし）は `TurbField::clip_min()`（`value = max(value, floor)`）の 1 本のみ。`src/turb/` に新しいクリップ形・切替フラグは無い（レビュー検査項目）。

### 4.2 発散時の挙動

単一合成セル（`nx=ny=nz=1`、各辺 1.0）で `d = 2e-3`、`ν̂_old = 1`、速度 0（流束 0）、`μ_mol = 1`（ν = 1）、`line_sweeps = 2`、**10 step** を回した実測。陰化 on は `SaModel`（新契約）、off は Gate 内テスト源 `ExplicitSaSource`（新契約の `s` へ `−Λν̂_old = −(破壊の主項)` を戻した**全明示形** `s = P − (破壊の主項) + f_t2' + grad`、`Λ = 0`）で、dt・初期値は同一。

`clip 前 ν̂` は `assemble_system()` と同じ 1 セル更新式 `(ν̂_old + dt_c·s)/(1 + dt_c·Λ)` へ実測の `s` / `Λ` / `dt_c` を代入した厳密値。`step 後` の ν̂ と残差は `step()` / `residual_l2()` の出力そのまま（推定・外挿なし）。

| cfl | 陰化 | Λ | dt_c | Λ·dt_c | clip 前 ν̂（step 1） | ν̂（step 1 後） | res（step 1 後） | ν̂（10 step 後） | res（10 step 後） |
|---|---|---|---|---|---|---|---|---|---|
| 1 | on | 1.62372424600705225e+06 | 2.77777777777777762e-02 | 4.51034512779736688e+04 | 9.04442882207215360e-02 | 9.04442882207215221e-02 | 6.84862405643579132e+03 | 9.01179798402872982e-06 | 4.93989342477859687e-05 |
| 1 | off | 1.62372424600705225e+06 | 2.77777777777777762e-02 | 4.51034512779736688e+04 | -4.10240112865511328e+04 | 0 | 0 | 0 | 0 |
| 5 | on | 1.62372424600705225e+06 | 1.38888888888888895e-01 | 2.25517256389868387e+05 | 9.04281555008905058e-02 | 9.04281555008905197e-02 | 6.84575877974465129e+03 | 2.60710829521100534e-06 | 4.13431816842784164e-06 |
| 5 | off | 1.62372424600705225e+06 | 1.38888888888888895e-01 | 2.25517256389868387e+05 | -2.05124056432755664e+05 | 0 | 0 | 0 | 0 |
| 20 | on | 1.62372424600705225e+06 | 5.55555555555555580e-01 | 9.02069025559473550e+05 | 9.04251305522100479e-02 | 9.04251305522100479e-02 | 6.84522161495951605e+03 | 1.01482982747557120e-06 | 6.26426294921229045e-07 |
| 20 | off | 1.62372424600705225e+06 | 5.55555555555555580e-01 | 9.02069025559473550e+05 | -8.20499225731022656e+05 | 0 | 0 | 0 | 0 |
| 100 | on | 1.62372424600705225e+06 | 2.77777777777777768e+00 | 4.51034512779736705e+06 | 9.04243238958305495e-02 | 9.04243238958305218e-02 | 6.84507837499508605e+03 | 4.42047395685330167e-07 | 1.18855807389651041e-07 |
| 100 | off | 1.62372424600705225e+06 | 2.77777777777777768e+00 | 4.51034512779736705e+06 | -4.10250012865511328e+06 | 0 | 0 | 0 | 0 |
| 1000 | on | 1.62372424600705225e+06 | 2.77777777777777786e+01 | 4.51034512779736742e+07 | 9.04241423979479791e-02 | 9.04241423979479653e-02 | 6.84504614623393354e+03 | 2.69759632509482632e-07 | 4.42625485762229405e-08 |
| 1000 | off | 1.62372424600705225e+06 | 2.77777777777777786e+01 | 4.51034512779736742e+07 | -4.10250102865511328e+07 | 0 | 0 | 0 | 0 |

**修正前（二重計上）との対比（cfl=1000・同上条件の実測）**: 陰化の clip 前 ν̂ は `-9.09575835430800228e-01`、明示は `-4.10250102865511328e+07`、step 後は両者とも ν̂=0・res=0。旧 `s = -1.4769004063158408e6`（= 破壊の主項込み）を陰化・明示が共有していたため符号が同じで、厳格単調減少も「step 後の残差増大」も観測できなかった。修正後は陰化の分子 `ν̂+dt·s = 1 + 27.78×1.4682383969121153e5 > 0` となり、clip 前 ν̂ は `+9.04e-2`（正）、step 後も正で 10 step すべて厳格単調減少、残差も減衰する。明示は従来どおり clip 前 `-4.1e7` へ負化し D4 が 0 へ戻す。**分子共有の不具合は解消した**。

観察（いずれも実測のみ）:

- `d = 2e-3` では Λ ≈ `1.62e6` で全 cfl が `Λ·dt_c ≫ 1`。修正後の陰化の step 1 後 ν̂ は全 cfl で `9.04e-2` 前後（Λ·dt_c にほぼ依存しない。陰化の極限 `s/Λ ≈ 0.0904` に一致）。明示の clip 前 ν̂ は `-4.1e4` 〜 `-4.1e7` で Λ·dt_c に比例し、D4 が 0 へ戻す。
- 陰化 on の残差は step 1 で `6.85e3` 前後、10 step 後には cfl が高いほど小さい（`9.01e-6` → `4.43e-8`）。明示 off は ν̂≡0 が適合性の不動点（`ν̂=0` で `s=Λ=0`）なので残差は全行 0。
- 厳格単調減少は修正後に成立する（Gate の `sa_destruction_implicit_stable` が 10 step すべて `ν̂[k+1] < ν̂[k]` を検査）。初回の RED は二重計上によるもので、契約訂正で解消した。

実行方法（使い捨てスクリプトはコミットしない）:
1. 上表は一時 C++ プログラム（`/tmp/opencode/sa_cfl_table.cpp`）を `librans_solver_lib.a` へリンクして実行し、標準出力をそのまま転記した。Gate と同じ `BoxMeshGenerator` / `SaModel` / `ScalarTransport` / 全明示版 `ExplicitSaSource` を用い、各 cfl で 10 step 回して ν̂ と `residual_l2()` を読む。clip 前値は更新式から実測の `s` / `Λ` / `dt_c` で算出した。
2. Gate 側の対照 2 本は `./build/s6_sa_gate` で再現できる。全 cfl の走査は本節の使い捨て計測に留め、Gate には cfl=1e3 の 1 ケースだけを残す。

### Gate ケースと検査（fix round 1 後）

| ケース名 | 検査内容 | 実測値 |
|---|---|---|
| `sa_destruction_implicit_stable` | 新契約の陰化は 10 step すべて有限・正・厳格単調減少。全明示版は clip 前の更新値が負化 | `preclip_implicit = 9.044242397947979e-02`（正）、`preclip_explicit = -4.102501028655113e+07`、陰化 ν̂ は `0.0904 → … → 2.70e-7`、明示 step 後は常に 0 |
| `sa_clip_no_negative` | `s = -1e6` の負向き合成源で step 後 ν̂ ≥ 0、クリップ済み ν̂ から `SaModel::compute_eddy_viscosity` の μ_t ≥ 0 ・有限 | `ν̂ = 0`、`μ_t = 0`、`κ_t = 0` |
| `sa_destruction_ft2` | 新契約の `s_out` リテラルと f_t2 on/off 差・Λ 不変・陰項込み有効源が Eq.(1) と一致 | `s = 0.8060678167757289`、`s − Λν̂ = -2.433`（旧 s_out と一致）、`Λ = 3.2390678167757287` |

`ctest` は **13/13**、Gate は **7/7 ALL PASS**。`s6_turb_transport_gate` は **20/20** 不変。変更した `.cpp` の clang-tidy 新規指摘 0 件、混入走査 0 件。

---

## 2026-11-24: 4 章の確定（SA 閉包・源項・境界・driver 配線まで）

### 4.4 式と実装の対応（temp1.tex 登場順の式番号）

| 式 | `datasets/knowledge/tmr_equations/temp1.tex` | 実装 |
|---|---|---|
| χ = ν̂/ν、ν = μ/ρ | Eq.(2)、(25) | `ScalarTransport::prepare`（`nu_[c]`）、`SaModel::compute_eddy_viscosity` |
| μ_t = ρν̂f_v1(χ)、f_v1 = χ³/(χ³+c_v1³)、κ_t = c_p μ_t/Pr_t | Eq.(3)、(22)、(23)、tmr_pages §3（Pr_t = 0.90） | `SaModel::f_v1` / `compute_eddy_viscosity` |
| Ŝ = Ω + ν̂f_v2/(κ²d²)、f_v2 | Eq.(4)、(5) | `ScalarTransport::prepare`（ω = \|∂v/∂x − ∂u/∂y\| を `ctx.omega` へ）と `SaModel::evaluate` |
| r = min[ν̂/(Ŝκ²d²), 10]、g = r + c_w2(r⁶−r)、f_w、f_t2 | Eq.(8)、(7)、(6)、(9) | `SaModel::evaluate`、`SaModel::f_w` |
| P = c_b1(1−f_t2)Ŝν̂ | Eq.(1) 第 1 項 | `SaModel::evaluate` の `s_out` |
| 破壊括弧 [c_w1 f_w − c_b1/κ²·f_t2](ν̂/d)² | Eq.(1) 第 2 項 | `s_out` の +(c_b1/κ²)f_t2·q と陰項 −Λ·ν̂_new（Λ = c_w1 f_w ν̂_old/d²）に分割。定常不動点の有効源 s − Λν̂ が Eq.(1) と一致（Gate `sa_destruction_ft2` で −2.433 を実測） |
| c_b2/σ·\|∇ν̂\|² と拡散 (ν+ν̂)/σ ∂ν̂ | Eq.(1) 第 3 項 | `SaModel::evaluate`（源項）と `ScalarTransport::prepare`（`face_coef_`） |
| ν̂_wall = 0、ν̂_farfield = 3ν∞ | Eq.(10)、(11) | `TurbWallZeroBc` / `TurbInletRatioBc(3.0)` / `TurbPreserveBc`、`flat_plate_main` の初期値 3ν∞ |
| 定数 c_b1, σ, c_b2, κ, c_w1, c_w2, c_w3, c_v1, c_t3, c_t4 | Eq.(12)〜(21) | `SaModel` の `kCb1` 〜 `kCt4`（`kCw1` は Eq.(16) から算出） |

### 4.5 CFL 下限・発散時の挙動（T7 の再実測値）

全表は前述「4.2 発散時の挙動」の表を正本とする。破壊括弧の訂正後に再実測した cfl 掃引のうち陰化 on の要約を再掲する（初期 ν̂ = 1、d = 2e-3、10 step）。

「clip 前 ν̂」は更新式の算出値（クリップ適用前）であり、D4 適用後の `ν̂（n step 後）` とは異なる量である。

| cfl | Λ | Λ·dt_c | ν̂（10 step 後） | res（10 step 後） | 全明示の clip 前 ν̂ |
|---|---|---|---|---|---|
| 1 | 1.62372424600705225e+06 | 4.51034512779736688e+04 | 9.01179798402872982e-06 | 4.93989342477859687e-05 | -4.10240112865511328e+04 |
| 5 | 同上 | 2.25517256389868387e+05 | 2.60710829521100534e-06 | 4.13431816842784164e-06 | -2.05124056432755664e+05 |
| 20 | 同上 | 9.02069025559473550e+05 | 1.01482982747557120e-06 | 6.26426294921229045e-07 | -8.20499225731022656e+05 |
| 100 | 同上 | 4.51034512779736705e+06 | 4.42047395685330167e-07 | 1.18855807389651041e-07 | -4.10250012865511328e+06 |
| 1000 | 同上 | 4.51034512779736742e+07 | 2.69759632509482632e-07 | 4.42625485762229405e-08 | -4.10250102865511328e+07 |

陰化は全 cfl で 10 step すべて有限・正・厳格単調減少（Gate `sa_destruction_implicit_stable` が検査）。全明示は clip 前が負化し D4 が 0 へ戻す。**「CFL を下げれば陰化なしでも耐える」範囲はこの条件には無く、cfl = 1 でも Λ·dt_c ≫ 1** である点を記録する。

### 4.6 保存則収支の自己整合検査と診断アクセサ

`ScalarTransport` に診断・検証専用の `residual_cells()` と `net_boundary_flux_sum()` を追加した。`residual_l2()` は `residual_cells()` を再利用するようリファクタしたが、体積重みと丸め順は不変で、既存 Gate の残差リテラル（48.125 / 50.625 など）はすべて一致している。恒等式は

`Σ_c R_c = net_boundary_flux_sum + Σ_c V_c (Λ_c φ_c − s_c)`

で、内部面流束は owner/neighbour で打ち消し、残るのは境界面の正味流束だけ。Gate 内では流束ループを書き直さず、右辺を診断アクセサ（面流束）と公開 API `SaModel::evaluate`（源項）から組み立てる。実測は 4×3 チャネルで源項なし `ΣR = 303.75 = net_boundary_flux_sum`（誤差 0）、SaModel あり `ΣR = 955.548893140102 = 303.75 + 651.798893140102`（誤差 0）。`--json` 出力は gate 名・全 15 ケース名・`verdict: ALL PASS` を読み返して検査する（`sa_json_written`）。

### 4.7 実機スモーク（flat_plate_main --turb sa）

ログ: `results/S6/flat_plate_sa_smoke.log`（Git 登録外）。

| 項目 | 実測 |
|---|---|
| コマンド | `./build/flat_plate_main --nx 48 --ny 24 --steps 100 --turb sa` |
| 終了コード | 0 |
| 外側反復数 | 20（既定 `OuterControl::max_outer` に到達） |
| 最終輸送残差 L2 | 1.356904e-03 |
| converged | false（平均流・輸送とも未収束。上限到達を隠していない） |
| 平均流 steps / final_res | 100 / 1244.6983 |
| 全場有限性 | `--field-out` 併用で 1152 セルを検査。ρ, u, v, p, T, a, μ_mol, μ_t, 残差, 座標, 体積, 壁距離は全セル有限。μ_t は 1.219e-64 〜 2.383e-06 で非負。`k` / `omega` 列は SST 未実装のプレースホルダで層流・SA ともに NaN（既存挙動で今回の変更ではない） |
| 層流 stdout 回帰 | 変更前バイナリと同一コマンドの stdout は `diff` 完全一致（exit 0）。`init_res=1076.598 final_res=30987.219` 不変 |

SA 経路では `WallDistance` を EquationSystem 構築前に 1 回計算し、`SaModel` と解場ダンプで共有する。層流経路の `dump_field` 内にある遅延計算には手を入れておらず、計算順序・回数は変更前のまま。`--field-out` の書式も層流と同一で、ν̂ 列は追加していない（5 章で形式変更を相談する）。

### 4.8 不採用: 負 ν̂ 許容形（SA-neg）

負値対策は `TurbField::clip_min()`（ν̂ = max(ν̂, 0)）のクリップ形 1 種類のみを採用し、負 ν̂ を状態として保持する形は採用しない。理由は 3 点ある。① χ < 0 では f_v1 = χ³/(χ³+c_v1³) が特異点付近で不正な符号・大きさを取り、μ_t = ρν̂f_v1 の非負性を定理として示せなくなる。② 破壊項の陰係数 Λ は ν̂_old から作るため、ν̂_old < 0 を許すと Λ < 0 となり陰化の安定化機構（対角 +VΛ）が破れる。現実装は `max(0, ctx.nu_hat)` で回避しているが、負を保持する意味は失われる。③ D4（クリップ形 1 種類のみ・実行時切替なし）と両立せず、`mu_eff ≥ 0` を平均流 5×5 離散の下流へ保証する経路が複雑化する。`src/turb/` に負許容形・切替フラグは存在しない（レビュー検査済み）。

### 4.9 4 章の検査結果

`ctest` **13/13**、`./build/s6_sa_gate` **15/15 ALL PASS**（JSON は 15 ケース＋`verdict`）、`test_python.sh` は既知 3 件のみ fail、変更・新規 `.cpp` の clang-tidy 新規指摘 0 件、混入走査 0 件。層流既定パスは `diff` で完全一致を確認済み。4 章は完了とし、次は 5 章（SA の 2D 検証・乱流 MMS）へ進む。MMS の空間次数目標は人間相談事項のまま変更しない。

---

## 2026-11-24: 5 章 既存 Gate 36 ケースの対流依存リテラル・トリアージ（Task 4）

設計書 7.4 の方針どおり、**従来リテラルは書き換えず**、1 次対流の挙動を検証しているケースへ `FirstOrderScalarReconstructor` を明示注入した。既定の再構成部品は 1 次のまま（既定切替は Task 5）。

### 5.1 プローブ 1: 既定を 2 次へ一時切替しての実測

- 手順: `scalar_transport.hpp` の既定引数を一時的に `MusclScalarReconstructor(std::make_unique<ScalarVenkatakrishnanLimiter>())` へ替えてビルドし、`s6_turb_transport_gate`（20 件）と `s6_sa_gate`（16 件）を実行。両 Gate の stdout 全文を 1 次既定のベースラインと行単位で比較した。プローブ後ヘッダは復元済み（SHA-256 `0a85431ba8561b98452b11cf9cd468b2175a924380f7c16e2f484b40cc40bbde`）。
- 結果: **失敗ケース 0 件**、**値が変わったケース 5 件**（輸送 3 件・SA 2 件）。`coupled_not_converged_honest` は元の Gate が値を印字しないため、プローブ時だけ一時 print を入れて実測し、直後に復元した。

| Gate | ケース | 1 次既定の実測 → 2 次既定の実測 | そのケースが主張する物理 | 分類／採った手 |
|---|---|---|---|---|
| transport | `coupled_test_model_converges` | 輸送 L2 `4.4586007277009971e-10 8.9701392016320555e-22 1.804678129224695e-33` → `4.8520271815710928e-10 1.0949262022645769e-21 2.4502006025385105e-33`（outer=3 は不変） | 外側反復の収束と残差の単調減少。空間次数の検証ではない | **従来値を維持**／1 次を明示注入 |
| transport | `coupled_not_converged_honest` | 1 回目 L2 `4.4586007277009971e-10` → `4.8520271815710928e-10` | 未収束時に例外を投げず `converged=false` を報告すること | **従来値を維持**／1 次を明示注入（ケース 17 と同じ履歴） |
| transport | `convective_uniform_flow_bounded` | `convective max nu_hat = 0.026642638183439156` → `0.030021016307229378`（上限 0.045 は両方クリア） | LU-SGS 発散修正（2.2e97 → 0.0266）の回帰。1 次対流の履歴そのものが判定対象 | **従来値を維持**／1 次を明示注入 |
| sa | `sa_flatplate_channel_smoke` | 列 0 min `2.4308402981054935` → `2.4313929819232731`、列 4 min `0.021048127015966929` → `0.020446349640621406`、列 8 min `0.00018892570929185599` → `0.00016981274659344308`、列 12 min `2.057389481052371e-06` → `1.7444269335223292e-06`、列 16 min `3.6836740995422889e-06` → `3.5749582889879953e-06`、壁行 max `2.4308402981054935` → `2.4313929819232731`（全列の min/max が変化） | 壁から離れるほど ν̂ が単調非減少する境界層形状。次数ではなく SA 源項と壁 BC の物理を検証 | **従来値を維持**／1 次を明示注入 |
| sa | `sa_finite_after_coupled_run` | `final transport L2 = 498.63686402703166` → `503.57699538201399` | 連成 5 外側反復後の全場有限性・ν̂/μ_t 非負（ロバストネス） | **従来値を維持**／1 次を明示注入 |

残り **31 件は値が変わらなかった**（＝「そもそも無関係」）。内訳は ① スカラー輸送部品を使わないケース、② 一様場・一様流で再構成勾配が零になるケース、③ u = 0 で対流流束がゼロのケース、④ 1 セルで内部面が無いケース。いずれも 2 次再構成が 1 次と同じ値を返す。「2 次ケースとして新設」に該当する既存ケースは無く、空間次数の実測は Task 5 以降の MMS で行う（実測値から目標値を捏造しない）。

### 5.2 編集

- `s6_turb_transport_gate.cpp` の 3 箇所（ケース 17 / 18 / 19）と `s6_sa_gate.cpp` の 2 箇所（ケース 11 / 12）で、`ScalarTransport` 構築時に `std::make_unique<FirstOrderScalarReconstructor>()` を明示注入した。
- 期待値・境界処理・陰行列（`diag_spatial_` / `off_coef_` / `lam_sum_` / `lam_off_`）・`dt_c`・criteria は無変更。`git diff` で期待値の数字を変えた行が無いことを確認済み。ケース数も 20 / 16 のまま。

### 5.3 プローブ 2: 既定 2 次での不変性確認

`scalar_transport.hpp` の既定を再度 2 次へ一時切替してビルド・実行し、直後に 1 次へ復元した。コマンドと実測出力:

```
bash programs/tools/scripts/build.sh
./build/s6_turb_transport_gate
./build/s6_sa_gate

s6_turb_transport_gate: ALL PASS   (20 PASS)
  coupled transport L2: 4.4586007277009971e-10 8.9701392016320555e-22 1.804678129224695e-33 (outer=3, converged=1)
  convective max nu_hat: 0.026642638183439156 (limit 0.045)
s6_sa_gate: ALL PASS               (16 PASS)
  wall row max=2.4308402981054935 inlet column max=2.8956114103976756
  coupled outer=5 final transport L2=498.63686402703166
```

両 Gate の stdout 全文が 1 次既定のベースラインとバイト単位で一致（`diff -u` の差分 0 行）。すなわち既定を 2 次へ切り替えても既存 36 ケースは旧リテラルのまま全 PASS し、Task 5 の既定切替に対して Gate は不変である。

---

## 2026-11-24: 5 章 Task 5 — SA 対流の既定 2 次化と実機スモーク実測

### 5.4 既定切替と Gate の対応

`programs/include/rans/turb/scalar_transport.hpp` の ctor 既定引数を
`std::make_unique<MusclScalarReconstructor>(std::make_unique<ScalarVenkatakrishnanLimiter>())`
へ変更した（κ = 0、制限関数の k = 1.0 は設計書どおりの既定）。`flat_plate_main.cpp` の SA 経路は
`ScalarTransport transport(mesh, gas, wf);` のままなので、main 側の変更は診断出力のみで
再構成部品の選択はしていない。`--turb_recon` のような実行時切替オプションは追加していない。

`s6_scalar_recon_gate` のケース 12 は「既定（1 次）== 明示 1 次」を見ていたため、
既定が 2 次へ変わると要求そのものが無効になる。そこで既定依存を外し、
**切替前に実測した 1 次値**（2026-11-24・全 12 セル）を固定基準として照合する形へ書き換えた。
これはテスト期待値の書き換えではなく、検証対象の置き換えである。

| セル | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| 1 次基準値 | 1.2748254995647954 | 1.0091581607178406 | 1.1667848813641484 | 1.3350019481711075 | 1.7879127247501034 | 1.4272581601290528 |

| セル | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|
| 1 次基準値 | 1.5748984730129205 | 1.8123878248407308 | 2.4577083841084160 | 2.1102935107980305 | 2.2698127048192362 | 2.5736549012262384 |

新ケース `default_reconstruction_is_second_order_bitwise` を 1 本立てた。
既定と「同じ部品（κ=0 MUSCL + Venkatakrishnan k=1）の明示注入」がビット一致すること、
および 1 次明示注入とは差が出ること（実測 `default vs first-order max gap = 4.0475308232024165e-04`）
を同時に見るので、一致が自明（補正ゼロ）でないことを担保している。

- **RED（切替前）**: 新ケースが `field_default.scalar(0)[c] == field_muscl2.scalar(0)[c]` で FAIL（exit 1）。
  ケース 12 の基準照合は切替前後とも PASS（明示 1 次は既定に依存しないため）。
  旧ケース 12 の「既定 == 明示 1 次」を残していたなら切替後に FAIL する形でもある。
- **GREEN（切替後）**: `s6_scalar_recon_gate` **17/17 ALL PASS**（新ケースを含む）。
- 他の Gate には既定依存で 1 次数値を読むケースは残っていない（`s6_turb_transport_gate` 20/20、
  `s6_sa_gate` 16/16 が旧リテラルで全 PASS）。Ruling 6(b) の見落としは該当なし。

### 5.5 層流 stdout の回帰

```
./build/flat_plate_main --nx 48 --ny 24 --steps 100 > /tmp/opencode/s6acq/fp_laminar_before_ch5.txt
# 切替後
./build/flat_plate_main --nx 48 --ny 24 --steps 100 > /tmp/opencode/s6acq/fp_laminar_after_ch5.txt
diff /tmp/opencode/s6acq/fp_laminar_before_ch5.txt /tmp/opencode/s6acq/fp_laminar_after_ch5.txt
```

`diff` の終了コード 0・差分 0 行。`init_res=1076.598 final_res=30987.219 converged=false` は不変。

### 5.6 実機スモーク（2 次既定）

ログ: `results/S6/flat_plate_sa_smoke_ch5.log`（`.gitignore` により Git 登録外）。

| 項目 | 実測 |
|---|---|
| コマンド | `./build/flat_plate_main --nx 48 --ny 24 --steps 100 --turb sa` |
| 終了コード | 0 |
| 外側反復数 | 20（既定 `OuterControl::max_outer` に到達） |
| 最終輸送残差 L2 | 1.4645138e-03 |
| converged | **false**（4 章末と同様に未収束。上限到達を pass にしていない） |
| 平均流 steps / final_res | 100 / 1244.6983 |
| クリップ発動数（直近 step / 全 step 累計 / 発動 step 数） | 244 / 91136 / 396（400 step 中） |
| μ_t 範囲 | 0 〜 3.7845287e-06（有限・非負） |
| 有限性 | 残差・μ_t とも有限。NaN・発散は検出されず |

クリップ発動数は `ScalarTransport::step()` の末尾で、既存の `field.clip_min(0, 0.0)` の直前に
`clipped += static_cast<std::size_t>(value < 0.0);` のブール加算で数えた。
セルループ内に `if` は置かず、クリップ形は D4 の 1 種類のみ。`clip_min` の署名・戻り値も変更していない。
計測値は解・陰行列・`dt_c`・収束判定へは一切使わない。

### 5.7 1 次系との実機差（`/tmp` 配下の一時ビルド・コミット外）

同じクリップ計測を入れたまま既定だけを 1 次へ戻した一時ツリー
`/tmp/opencode/s6acq/first_order_tree` を `/tmp` に作り、同一コマンドで比較した。
コミット対象のファイルは変更していない。

| 項目 | 1 次（明示相当の既定） | 2 次（今回の既定） |
|---|---|---|
| 外側反復数 / converged | 20 / false | 20 / false |
| 最終輸送残差 L2 | 1.356904e-03 | 1.4645138e-03（約 +7.9%） |
| 平均流 steps / final_res | 100 / 1244.6983 | 100 / 1244.6983 |
| クリップ発動（直近 / 累計 / step 数） | 0 / 53 / 1 | 244 / 91136 / 396 |
| μ_t 範囲 | 1.2192059e-64 〜 2.3833885e-06 | 0 〜 3.7845287e-06 |
| 最も深い生 ν̂（クリップ前・一時計測） | -2.1518741e-05 | -2.1518741e-05 |

2 次化で輸送残差が変わり、Gate のビット一致ケースと合わせて実機でも 2 次系が効いていることを確認した。
クリップ発動回数は 53 回から 91136 回へ増えた。内訳を一時計測で調べたところ、
生 ν̂ < -1e-15 が 47854 回、< -1e-12 が 21500 回、< -1e-9 が 3896 回、< -1e-6 が 47 回で、
大半は桁落ちレベルの微小な負値である。最も深い負値は 1 次と同じ -2.1518741e-05 で、
発散・NaN・μ_t の負値は出ていない。ただし発動回数の急増は事実として記録し、
未収束（`converged=false`）と併せて **DONE_WITH_CONCERNS** の根拠とする。
数値をいじって収束させたことは一度もない。

### 5.8 検査結果

- `bash programs/tools/scripts/build.sh`: 成功。
- `./build/s6_scalar_recon_gate`: **17/17 ALL PASS**（ケース 12 は既定非依存化、新ケース 1 本を含む）。
- `./build/s6_turb_transport_gate`: **20/20 ALL PASS**。
- `./build/s6_sa_gate`: **16/16 ALL PASS**。
- `uvx --from cmake ctest --test-dir build --output-on-failure`: **14/14**。
- `bash programs/tools/scripts/test_python.sh -q`: 130 passed / 3 failed。失敗は既知の
  `programs/tools/test_checksums_format.py` 3 件（`datasets/CHECKSUMS.sha256` が無い）のみ。
- 変更した 3 つの `.cpp` の clang-tidy: 新規指摘 0 件（既存ヘッダの baseline 5 件は変更外）。
- 混入走査 `python3 /tmp/opencode/s6acq/check_jp3.py . <変更ファイル>`: 0 件。
- `git diff` 目視: 書き換えたリテラルはケース 12 の 1 次基準値のみで、他の Gate 期待値は不変。
  `results/` は Git 登録外（`git check-ignore` で確認）。

### 5.9 速度場固定の SA 輸送 MMS（Task 6・2026-11-24）

#### 5.9.1 Step 1 実行コストの実測

商品コードを一切変えず、`/tmp/opencode/s6_mms_probe.cpp` から
`build/librans_solver_lib.a` をリンクした最小プローブで計測した（100 step・壁時間）。

| 格子 | セル数 | 100 step の壁時間 | μs/step/cell |
|---|---|---|---|
| 16×16×1 | 256 | 0.0219 s（再計測 0.0220 s） | 0.86 |
| 24×24×1 | 576 | 0.0311 s | 0.54 |
| 32×32×1 | 1024 | 0.1964 s | 1.92 |
| 64×64×1 | 4096 | 0.2810 s | 0.69 |
| 128×128×1 | 16384 | 0.8612 s | 0.53 |

3 格子系列（32 / 64 / 128）を 1000 step ずつ回す見積りは約 13 s。
1 実行が 30 分を超える見込みはなく、そのまま完走した（実測の全実行は 45 s）。
なお初回の 24 格子で 0.427 s が出たが、再計測で 0.031 s に収まっており
OpenMP の初回起動コストによるゆらぎと判断した。

#### 5.9.2 実装と製造源の導出

`programs/tests/verification/sa_mms_verification.cpp` を追加した。
`--quick`（16 / 32 の 2 格子）と `--out <path>` は既存
`navier_mms_verification.cpp` の様式に揃えた。

- 製造解: ν̂ = ν0 + αx + βy + γ(x²+y²)、ν0=0.10, α=0.03, β=0.02, γ=0.01。
  値域 [0.10, 0.16] で振幅 0.06 より offset 0.10 が大きく（Ruling 7 (a) を最初から充足）、
  勾配 (0.03+0.02x, 0.02+0.02y) は正で臨界点を持たない。
- 速度: u=2+y, v=0.5−x（発散零）、ρ=1, ν=μ_mol/ρ=0.004、Ω=|∂v/∂x−∂u/∂y|=2。
  ν̂/ν ≒ 25 として r を 10 のクリップへ乗せず、SA 源の剛性を抑えた。
- 壁距離: d=0.5+0.1(1+sin(πx)cos(πy)) を `WallDistanceField` の公開メンバへ直接埋め、
  `check_all_defined()` / `check_finite_positive()` を通す。距離ソルバは使わない。
- Dirichlet: 2 次多項式なので各 patch の外部値は「セル中心値＋patch ごとの定数」になる。
  `ShiftDirichletBc::face_value(interior, nu) = interior + shift` を全 6 patch へ登録し、
  `TurbPreserveBc` は使わない。

コードの定常残差は `R_c/V = ∇·(ρuν̂) − ∇·((ν+ν̂)/σ∇ν̂) + Λν̂ − s_SA` なので、
これを打ち消す製造源を

```
S = ρ(u·∂xν̂ + v·∂yν̂) − [((ν+ν̂)/σ)∇²ν̂ + |∇ν̂|²/σ] + Λν̂ − s_SA
```

と置き、`TransportSource::evaluate` で `s_out += S`、陰係数 Λ は `SaModel` の値をそのまま返す。
`s_SA` と Λ を打ち消す向き（＝残差の符号反転）に源を足す操作に相当する。
∇·u=0 なので ρuν̂ の発散は ρu·∇ν̂ に等しい。

**既知解代入の機械精度検査**: `analytic_terms()` が返す解析残差
`conv − diff + Λν̂ − s_SA − S` は全セルで厳密に 0（`analytic_source_err = 0`）。
源部品を実際に通した有効源 `s_out − Λν̂` と `conv − diff` の相対差は
2.7755576e-17（32 格子）、1.3877788e-17（64 格子）で機械精度である。
さらに正確解を入れた離散残差を 1 セルで見ると R/V = −3.4694531e-15 となり、
符号規約と源の対応が裏取れた。

#### 5.9.3 収束方法の変更理由（製品コードは未変更）

当初は既定の `ScalarTransport::step()` で陰 Euler を回したが、製造解近傍から出発しても
ν̂ が 0 側へ流れ、残差が下がらなかった。切り分けの結果、製品の LU-SGS は
`(D−L)x* = rhs` と `(D−U)x = Dx*` で **絶対値 φ** を解くため、その不動点は

```
R₂(φ) + ½ Σ_f λ_f (φ_o − φ_nb) = 0
```

を満たし、`residual_cells()` の残差零とは一致しない。
裏取りとして、一様場 ν̂≡2・一様速度・源なし・全 patch Dirichlet 2 のケースで
`residual_cells()` が厳密に 0 であるにもかかわらず、`step()` を 1 回適用すると
φ が約 0.62 へ飛び残差 L2 が 383 まで上昇した（一時的なログ計測のみで製品コードは復元済み）。

  **訂正（Task 6b・2026-11-24）**: 上の不動点条件はラグ項だけを挙げていたが、実際には
  因子分解誤差 `L D⁻¹ U φ` も残る（正しくは `R₂ + ½Σλ_f(φ_o−φ_nb) + L D⁻¹ U φ = 0`）。
  検証ファイル内 Newton–GMRES を選んだ直接の理由は「製品コードを触らなかったこと」だが、
  製品 `step()` の欠陥の証拠としても扱う。製品側の修正と再実測は **5.10 節**。

このため検証ファイル内に行列を明示しない Newton–GMRES（有限差分 Jv・
Krylov 20・再起動 2 回）を置き、公開 API `residual_cells()` が返す 2 次空間残差そのものを零にした。
平均流は解かず、`prim` は製造速度場のまま凍結する。
製品コードの `src/`, `include/`, `main/` は一切変更していない（一時デバッグは `git checkout` で復元）。

#### 5.9.4 3 格子系列の収束表

`results/S6/mms_sa.json`（Git 登録外）。反復は Newton ステップ数。

| N | セル数 | 反復 | 残差低下桁数 | E_L2 | E_L∞ | E_L2（内部） | clip_cells_total | clip_steps | 製品 step() の clip |
|---|---|---|---|---|---|---|---|---|---|
| 32 | 1024 | 13 | 10.92 | 1.1656683e-04 | 2.5625345e-04 | 1.1302428e-04 | 0 | 0 | 0 |
| 64 | 4096 | 33 | 10.21 | 6.2820022e-05 | 1.3922536e-04 | 6.1883702e-05 | 0 | 0 | 0 |
| 128 | 16384 | 106 | 10.05 | 3.3166914e-05 | 7.3803668e-05 | 3.2922660e-05 | 0 | 0 | 0 |

全格子で残差が初期値に対し 10 桁以上低下しており、3 桁条件を満たす。
Ruling 7 により、クリップカウンタは全格子で 0 である。
よって (a) offset 拡大・(b) 振幅低減・(c) クリップセル除外のいずれも不要と判断した。
「2 次」の宣言は下記のとおり p_obs が届かないため行わない（カウンタ 0 は必要条件であって十分条件ではない）。

#### 5.9.5 p_obs の実測と次数不足の切り分け

`p_obs = ln(E(h1)/E(h2))/ln(h1/h2)` を最初と最後の格子で評価した。

| 量 | 実測 |
|---|---|
| p_obs（L2） | **0.9067** |
| p_obs（L∞） | **0.8979** |
| 連続ペア（L2） | 0.8919（32→64）, 0.9215（64→128） |
| 連続ペア（L∞） | 0.8801, 0.9157 |

**2 次には届いていない。数値は一切いじっていない。**
疑わしい原因を実測で切り分けた結果は次のとおり。

1. **クリップは原因でない**: 全格子で `clip_cells_total = 0`, `clip_steps = 0`,
   製品 `step()` を 1 回適用したときのカウンタも 0。ν̂ の取りうる値は [0.10, 0.16] で
   桁落ちで 0 を跨ぐ余地がない。
2. **境界隣接セルの制限関数と拡散係数が O(h) を運ぶ**:
   線形 ν̂ で `FirstOrderScalarReconstructor` を入れると内部セルの離散残差は
   6.675e-15（機械精度）だが、既定の MUSCL + Venkatakrishnan では境界隣接セルに
   6.53e-06 の残差が残る。VK の φ は角落のセルで 0.99955 と h に依らず 1 を下回り、
   境界での拡散係数も ν̂_f=(φ_o+φ_bnd)/2 を face 中心 (h/4 の位置) で評価するため
   O(h) の流束誤差が生じる。この O(h) の境界駆動が領域内へ伝わり、次数を 1 付近に抑える。
   内部領域だけ（境界 2 層を除外）で測っても p≈0.79 で、境界を除くだけでは回復しない。
3. **製造解の形に起因しない**: 線形 ν̂ と、各境界で法線微分が零になる cos×cos 型 ν̂
   （境界値は一定）でも p≈0.8〜1.1 にとどまった。特定の関数形の偶然ではない。
4. **収束不足ではない**: 全格子で残差が 10 桁以上低下しており、打ち切りによる汚染はない。

上記 2 は製品の境界離散の性質に由来し、Global Constraints で製品コード変更が禁じられているため、
本ラウンドでは解消していない。 Gate（固定点ケース）は 2 次補正の符号を検証しており
今回の次数不足と矛盾しない。次数 2 の主張は MMS 実測で裏取れるまで行わない。

#### 5.9.6 出力・判定・検査

- JSON: `results/S6/mms_sa.json`（Git 登録外）。`levels` に各格子の残差・誤差・
  `clip_cells_total` / `clip_steps` / 製品カウンタを記録し、`nu_hat` に p_obs と
  ペアごとの次数を記録する。
- 診断プロット: `programs/tools/plot_sa_mms.py results/S6/mms_sa.json --out results/S6/sa_mms_convergence.png`
  （生成物は `results/S6/sa_mms_convergence.png`、Git 登録外）。
- `criteria/turbulence_2d.toml` の `mms.tol_p` は空欄のまま。**埋めていない**。
  JSON の `criteria.verdict` は `skip` で、合格・不合格の宣言は行わない。
- 検査: `bash programs/tools/scripts/build.sh` 成功、`ctest` **15/15**
  （`sa_mms_verification_quick` が verification ラベルで追加された）、
  `test_python.sh -q` は 130 passed / 3 failed（既知の `test_checksums_format.py` 3 件のみ）、
  新規 `.cpp` の clang-tidy 新規指摘 0 件、混入走査 0 件。
- `git diff --stat` で `src/`, `include/`, `main/` が空であることを確認した。

## 2026-11-24: 5 章 Task 6b — スカラー LU-SGS の不動点が残差零と一致するようにする

### 5.10.1 確定した欠陥と選んだ修正方針

`ScalarLineSgs::solve` が `x_star` を零初期化して絶対値 `(D−L)x*=rhs`・`(D−U)x=Dx*`
を解いていたため、陰行列 `A = D − lower − upper` に対する反復演算子は
`B = (D−U)⁻¹D(D−L)⁻¹` となり、不動点は

```
rhs − Aφ = L D⁻¹ U φ    ⇔    R₂ + ½Σλ_f(φ_o−φ_nb) + L D⁻¹ U φ = 0
```

を満たした。**ラグ項と因子分解誤差の両方**が残差零 `R₂ = 0` と一致しない。
レビューのプローブでは一様 ν̂≡2・一様速度・源なし・全 patch Dirichlet 2 で
`residual_l2 = 0` なのに 1 回の `step()` で φ が 0.627922〜1.762398 へ動き、
1001 回後も残差 L2 = 3.73e2 の非一様な誤固定点へ収束していた。

| 候補 | 評価 | 採用 |
|---|---|---|
| 1. 増分量 LU-SGS（`(D−L)Δ*=R`、`(D−U)Δ=DΔ*`、`x+=Δ`） | `R=0 ⇒ Δ*=Δ=0` が構造的に成り立つ。ステンシル・1 sweep 固定・係数配列はそのまま。`R` を `−R₂` にすればラグ項も消える | **採用** |
| 2. 前進右辺へ `U φⁿ` を載せる絶対値形 | 因子分解誤差は軽減しても、陰行列に残した `½Σλ` のラグと `L D⁻¹ U` の両方が依然として固定点に残る。1 sweep では消せない | 不採用 |
| 3. 対称 Gauss-Seidel（前進＋後退を 1 組） | 同じくラグの打消しが必要。さらに既存 `line_sgs_diag_dominant` は「片側（下三角のみ／上三角のみ）の 1 スイープで厳密解」を検査しており、SGS にすると下三角側の後退が解を壊す。期待値を根拠なく書き換えることになる | 不採用 |

採用した形では、`step()` が `assemble_system()` から得る `diag` / `lower` / `upper` で
`A = D − lower − upper` を定義し、`accumulate_residual()`（＝`residual_cells()` と同じ経路）
が返す補正込み 2 次残差の符号反転 `R = −R₂` をそのままソルバへ渡す。
`R = 0` なら前進・後退の増分は厳密に 0 で `x` は 1 ビットも動かない。逆に増分が 0 なら
`(D−U)Δ = DΔ*` と `diag > 0` より `Δ* = 0`、したがって `R = (D−L)Δ* = 0` なので
**不動点集合は `R = 0`、すなわち `R₂ = 0` と完全一致する**。

**陰行列の定義は変更していない**。Task 3 の「陰行列は 1 次上流のまま（安定性の主張）」は
維持し、`diag = V/dt + diag_spatial + VΛ + 0.5·lam_sum`、`lu = 0.5·lam_off − off_coef` は
従前どおり。3 章で発散を抑えた `½Σλ` の対角安定化も陰行列へ残したままである。
妥当性は「右辺側の `Aφ` に同じラグが含まれるため定常条件では打ち消し合う」ことによる。
すなわち暗黙の右辺は `rhs = V/dt·φ + V·s + bc + deferred + ½Σλ(φ_o−φ_nb)` であり、
`R = rhs − Aφ = −R₂` になる。陰行列から `½Σλ` を落とす案は 3 章の発散回帰
（`convective_uniform_flow_bounded`）を再導入するため採らなかった。

deferred correction の整合も保つ。`ΔF = F2_conv − F1_conv` は
`face_conv_corr_ → face_flux_at() → accumulate_residual() → R₂ → −R₂` の 1 本の経路で
右辺と残差の両方へ同じ符号で載る（owner `+ΔF` / neighbour `−a·ΔF`）。
旧 `bc_rhs_` / `deferred_rhs_` は右辺配列を廃止したことで参照箇所が消えたため削除し、
コメントを上記の経路に合わせて訂正した（Task 3 の「固定点で F2+拡散+源項=0」という
主張は、増分量形になった今は実際に成立する）。

### 5.10.2 TDD 証拠（RED → GREEN）

新 Gate 2 本を先に追加し、製品コードを触る前に RED を保存した。

RED（自己参照を避けた 2 ケース）:
```
$ bash programs/tools/scripts/build.sh
$ ./build/s6_turb_transport_gate
  uniform step: residual max=3.5527136788005009e-15 phi drift max=0.63696141258089245 min=1.3630385874191076 max=1.8492983399705096
FAIL ...:879: drift < 1.0e-12
  nonuniform steady residual max=0
  nonuniform step: phi drift max=0.90095392947637176 min=1.3364726606958088 max=1.8645420516251292
FAIL ...:940: drift < 1.0e-12
```
（非一様側の RED は一様側のチェックを一時的に無効にして取得し、その後ソースを復元した。）

GREEN（最終実測）:
```
$ bash programs/tools/scripts/build.sh
$ ./build/s6_turb_transport_gate
  uniform step: residual max=3.5527136788005009e-15 phi drift max=0 min=2 max=2
  step_uniform_zero_residual_no_drift: PASS
  nonuniform steady residual max=0
  nonuniform step: phi drift max=0 min=2.0550347222222221 max=2.3508680555555554
  step_nonuniform_zero_residual_no_drift: PASS
s6_turb_transport_gate: ALL PASS   (22/22)
```

| 新 Gate ケース | 離散残差（step 前） | `step()` 前後の場の最大変化 | 合否 |
|---|---|---|---|
| `step_uniform_zero_residual_no_drift` | 3.5527136788005009e-15 | **0（ビット一致）** | PASS |
| `step_nonuniform_zero_residual_no_drift` | 0 | **0（ビット一致）** | PASS |

非一様ケースは既知の二次場 `ν̂ = 2 + 0.25x + 0.15y + 0.1(x²−y²)` に対し、
「源を置かない離散残差 `R_c/V_c` をそのまま明示源として保持する」離散製造源を使う。
場 → 源 の一方向の構成であり、`transport` の写像から不動点を逆算する自己参照はない。
一様ケースでは消えるラグ項と因子分解誤差を、このケースで同時に捕まえている。

### 5.10.3 既存 Gate リテラル変更のトリアージ

「数値をいじって既存 Gate を合わせる」ことはしていない。変更はすべて
solver 意味変更に伴う**意図的な経路値の変化**として実測根拠を添える。

| Gate / ケース | 項目 | 旧値 | 新値 | 根拠 |
|---|---|---|---|---|
| `s6_scalar_recon_gate` / `deferred_correction_zero_for_first_order_part` | 12 セル固定スナップショット（アサーション） | 下記表 | 下記表 | 1 次明示注入の 1 ステップ経路値。増分量形＋ラグ打消しにより経路が変わったため、実測値を新基準として固定。ΔF=0 という検証対象（1 次部品の注入）自体は不変 |
| `s6_turb_transport_gate` / `coupled_test_model_converges` | 印刷値のみ（合否は残差単調減少・`converged`） | `4.4586007277009971e-10 8.9701392016320555e-22 1.804678129224695e-33` | `0.01110329806912403 5.2098832827261711e-07 2.4458560352269583e-11` | 同上の solver 変更。合否条件のリテラル（`transport_rel_tol=1e-3` 等）は未変更で、単調減少・収束は継続 |
| `s6_turb_transport_gate` / `convective_uniform_flow_bounded` | 印刷値のみ（合否は `worst <= 0.045`） | `0.026642638183439156` | `0.030747737738250173` | 同上。上限 0.045 は変更せず、実測は内側 |
| その他（`line_sgs_diag_dominant`、`s6_sa_gate` 全件、1 次減衰ケース等） | — | — | — | **変更なし**。対角優位ケースの残差は 0 のまま、16/16 PASS |

`deferred_correction_zero_for_first_order_part` のスナップショット（セル 0〜11）:

| セル | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| 旧 | 1.2748254995647954 | 1.0091581607178406 | 1.1667848813641484 | 1.3350019481711075 | 1.7879127247501034 | 1.4272581601290528 |
| 新 | 1.8212766581824342 | 2.1035204491468682 | 2.5100825735958692 | 2.8761047780903732 | 3.3067108890694414 | 3.6831398228752739 |

| セル | 6 | 7 | 8 | 9 | 10 | 11 |
|---|---|---|---|---|---|---|
| 旧 | 1.5748984730129205 | 1.8123878248407308 | 2.4577083841084160 | 2.1102935107980305 | 2.2698127048192362 | 2.5736549012262384 |
| 新 | 4.1053363204086706 | 4.5003176665723315 | 4.8172300136824120 | 5.2308566372996781 | 5.6540908026367172 | 6.0552474994856977 |

旧値は 5.4 節の Task 5 スナップショットと同一。経路値が変わっても
`default_reconstruction_is_second_order_bitwise` の「既定と明示 2 次のビット一致」および
「1 次明示との差」（実測 `default vs first-order max gap = 0.00040475308232035268`）は成立した。

### 5.10.4 実機スモーク再測（改善しなかった事実を含む）

コマンド: `./build/flat_plate_main --nx 48 --ny 24 --steps 100 --turb sa`

| 項目 | Task 5 実測 | Task 6b 実測 | 判定 |
|---|---|---|---|
| 終了コード | 0 | 0 | 不変 |
| 外側反復数 | 20 | 20 | 不変 |
| 最終輸送残差 L2 | 1.4645138e-03 | **0.15626664** | **悪化（約 107 倍）。改善していない** |
| converged | false | false | 不変（上限到達を pass にしていない） |
| 平均流 steps / final_res | 100 / 1244.6983 | 100 / 4295.0483 | 変化（μ_t 分布の変化に伴う） |
| クリップ（直近 / 累計 / 発動 step 数） | 244 / 91136 / 396 | **0 / 0 / 0** | 改善（桁落ち由来の微小負値が消えた） |
| μ_t 範囲 | 0 〜 3.7845287e-06 | 1.1614306e-10 〜 0.00076557027 | 有限・非負を維持 |
| 有限性 | 発散・NaN なし | 発散・NaN なし | 不変 |

**解釈**: 不正な固定点へ収束して大量の微小負 ν̂ をクリップしていた状態は解消し、
クリップ発動は 0 になった。しかし 400 transport step（20 outer × 20 step）時点の
輸送残差は 1.46e-03 から 0.156 へ上昇し、**収束は改善しなかった**。
旧残差は「誤った不動点への収束」だったため単純な良し悪しの比較はできないが、
数値をいじって見かけを合わせてはいない。この事実と `converged=false` は
Task 8（ZPG 平板・連成収束）に引き継ぐ未解決事項として記録する。
criteria・収束判定・外側反復制御・クリップ形（D4 の 1 種類のみ）は一切変更していない。

層流既定出力は `diff /tmp/opencode/s6acq/fp_laminar_before_ch5.txt <new>` が
終了コード 0・差分 0 行でビット一致（平均流 5×5 離散・`ViscousTerm`・
`EquationSystem`・`ResidualWorkspace` は無変更）。

### 5.10.5 検査結果（最終）

- `bash programs/tools/scripts/build.sh`: 成功
- `./build/s6_scalar_recon_gate`: **17/17 ALL PASS**
- `./build/s6_turb_transport_gate`: **22/22 ALL PASS**（新 2 本を含む）
- `./build/s6_sa_gate`: **16/16 ALL PASS**
- `uvx --from cmake ctest --test-dir build --output-on-failure`: **15/15 PASS**
- `bash programs/tools/scripts/test_python.sh -q`: **130 passed / 3 failed**
  （既知の `programs/tools/test_checksums_format.py` 3 件のみ。テストは書き換えていない）
- 変更した 4 つの `.cpp` の clang-tidy: exit 0、新規指摘 0 件
  （既存 `state.hpp` の warning のみ）
- 混入走査 `python3 /tmp/opencode/s6acq/check_jp3.py . <変更 6 ファイル>`: 指摘 0 件
- `git status`: `datasets/`・`results/`・`.superpowers/` は登録していない（`git add -f` 不使用）

## 2026-11-24: 5 章 Task 6c — 境界拡散係数の 2 次化と MMS 再測

### 5.11.1 選んだ方針とその理由

Task 6 のレビューで、`prepare()` の面ループ（旧 `:283-287`）が境界面でも
`ν̂_f = 0.5(φ_o + other_phi)` としていることを 1 次誤差の所在と特定した。
内面は `a=1` で `other_phi = φ_nb`（両者セル中心）だから算術平均は面中心値となり
2 次精度だが、境界面は `a=0` で `other_phi = face_ext_` が**面上の Dirichlet 値**なので、
平均の評価点は面から `h/4` 内側へずれる。

| 候補 | 評価 | 採用 |
|---|---|---|
| 1. 境界面の `ν̂_f` に `face_ext_`（面上値）をそのまま使う | `TurbBc::face_value(interior, nu)` の契約は「境界面の外部値」で、`TurbWallZeroBc`（0）・`TurbInletRatioBc`（ratio·ν）・`ShiftDirichletBc`（面上値）はいずれも面上の値を返す。`TurbPreserveBc` は owner 値だが preserve 面は `diff_coef=0` で無影響。`a` の重み 1 行で分岐なく書ける | **採用** |
| 2. 2 次片側外挿で面値を作る | 追加のステンシルと勾配が必要で、面ループ外の準備も増える。`face_ext_` が既に正確な面上値を保持している本設計では冗長 | 不採用 |

採用した形は次一行のみである（ループ内分岐なし、`std::min` / `std::max` も増やしていない）:

```
const double nu_hat_f = a * 0.5 * (phi[o] + phi[n]) + (1.0 - a) * face_ext_[fi];
```

境界面の拡散距離は `f.d_neighbour = 0` なので `delta = d_owner`（直交格子で `h/2`）。
線形場なら `(φ_c − φ_f)/(h/2)` が厳密であることを下記 Gate で実証した。
`other_phi` は対流の deferred correction（`:345`）と流束評価（`:450`）で従前どおり使い、
owner `+ΔF` / neighbour `−a·ΔF` の符号・1 次上流との整合は変更していない。
内面の 2 点面差分、平均流 5×5 離散、`ViscousTerm`、`EquationSystem`、`ResidualWorkspace`、
クリップ形（D4 の 1 種類のみ）も不変である。

### 5.11.2 TDD 証拠（RED → GREEN）

新 Gate ケース `boundary_diffusion_coefficient_second_order` を先に追加した。
9×7 直交格子に線形場 `ν̂ = 0.3 + 0.8x − 0.5y` を全 patch Dirichlet で囲み、
`u = v = 0`（純拡散・`mdot = 0`）で、境界面の合計流束を解析値と比べる。
同時に境界に接しない 35 セルの残差を 2 点面差分の解析値と比べ、内面が不変である証拠とする。

RED（製品コード修正前・`./build/s6_scalar_recon_gate`）:
```
  interior diffusion residual max |err| (cells=35): 2.0816681711721685e-16
  boundary diffusion flux: numeric=-0.79057500000000192 exact=-0.84105000000000196 |err|=0.050475000000000048
FAIL at .../s6_scalar_recon_gate.cpp:988: err_bnd < 1.0e-12
```

GREEN（修正後）:
```
  interior diffusion residual max |err| (cells=35): 2.0816681711721685e-16
  boundary diffusion flux: numeric=-0.84105000000000207 exact=-0.84105000000000196 |err|=1.1102230246251565e-16
  boundary_diffusion_coefficient_second_order: PASS
s6_scalar_recon_gate: ALL PASS   (18/18)
```

境界流束の差は O(h) の `0.050475` から機械精度の `1.11e-16` へ、
内面残差は RED・GREEN ともに `2.08e-16`（ビット一致）で、内面を壊していない。

### 5.11.3 MMS 3 格子再測

`./build/sa_mms_verification --out results/S6/mms_sa.json`（Git 登録外）。
製造解・速度場・壁距離・Dirichlet・Newton–GMRES は Task 6 のハーネスをそのまま使った。

| N | セル数 | Newton 反復 | 残差低下桁数 | E_L2 | E_L∞ | E_L2（内部） | clip_cells_total | clip_steps | 製品 step の clip |
|---|---|---|---|---|---|---|---|---|---|
| 32 | 1024 | 12 | 10.13 | 8.362852e-05 | 1.8562188e-04 | 8.1064346e-05 | 0 | 0 | 0 / 0 / 0 |
| 64 | 4096 | 37 | 10.22 | 4.5201278e-05 | 1.0107653e-04 | 4.4524365e-05 | 0 | 0 | 0 / 0 / 0 |
| 128 | 16384 | 94 | 10.00 | 2.4026055e-05 | 5.39222e-05 | 2.3848728e-05 | 0 | 0 | 0 / 0 / 0 |

初期残差 L2 は 0.06124 / 0.06118 / 0.06115、最終残差 L2 は
4.56e-12 / 3.70e-12 / 6.05e-12（全格子で 10 桁以上低下、Ruling 7 のクリップ 0 も維持）。

| 量 | Task 6 実測 | 今回（Task 6c） |
|---|---|---|
| p_obs（L2） | 0.9067 | **0.8997**（0.8996976217057157） |
| p_obs（L∞） | 0.8979 | **0.8917**（0.8917077583652745） |
| 連続ペア L2 | 0.8919 / 0.9215 | 0.8876 / 0.9118 |
| 連続ペア L∞ | 0.8801 / 0.9157 | 0.8769 / 0.9065 |
| E_L2（32 / 64 / 128） | 1.1657e-4 / 6.2820e-5 / 3.3167e-5 | 8.3629e-5 / 4.5201e-5 / 2.4026e-5 |

**誤差の絶対値は全格子で約 28 % 低減したが、空間次数は 2 に届かなかった。**
数値・criteria・収束判定はいじっていない。JSON の `criteria.verdict` は `skip` のまま、
`mms.tol_p` は空欄のまま（人間の承認対象）。

### 5.11.4 残る 1 次要因の切り分け（数値は変更せず）

次数が回復しない原因を、製品コードを触らず検証ハーネスの一時コピー
（`results/S6/task6c_mms_probe.cpp`、`results/S6/task6c_mms_diagnosis.log`。いずれも Git 登録外）
で切り分けた。16 / 32 の 2 格子の E_L2 から求めた p を併記する。

| 設定 | E_L2(16) | E_L2(32) | p | 解釈 |
|---|---|---|---|---|
| A: 線形 ν̂（γ=0）＋無制限 MUSCL | 1.62e-13 | 1.76e-13 | — | 離散そのものは線形場を機械精度で再現。境界処理・対流・拡散の定数勾配部分に誤差は無い |
| B: 二次 ν̂・既定（VK＋既存 BC シフト） | 1.606e-4 | 8.363e-5 | 0.94 | 現状と同じ |
| C: 二次・無制限 MUSCL | 1.611e-4 | 8.376e-5 | 0.94 | **VK リミッタは主因でない**。η²=(Kh)³/Δ_f² は h に依らず O(1) で φ≈0.99955 も h に依らないが、その O(h) 寄与は 1−φ≈4.5e-4 倍で数量的に小さい |
| D: 二次・BC シフトへセル平均補正 +γh²/4 | 4.934e-5 | 2.081e-5 | 1.24 | `ShiftDirichletBc` のシフトが「セル中心の点値 → 面上値」で設計されており、FV の未知量がセル平均であることと O(h²) だけ食い違う。補正で誤差は 4 分の 1 に減るが次数は回復しない |
| E: 二次・対流ゼロ・BC 補正あり | 6.938e-6 | 1.744e-6 | **1.99** | 拡散・SA 源経路は 2 次。**残る O(h) は対流経由で入る** |
| F: 二次・一様速度（S=0）・BC 補正あり | 2.770e-5 | 1.064e-5 | 1.38 | 速度剪切は副次的。対流自体の境界閉包が残る |

補足の実測: 厳密場を入れたときのセル残差の最大値は N=16 → 32 で
9.26e-6 → 2.12e-6（p≈2.1）と既に 2 次であり、離散の整合性自体は保たれている。
しかしその残差は境界セルに集中し（`res_exact` の L2 は h^0.5 で減る）、
対流を含む楕円型の連成を通じて解誤差として O(h) が領域全体へ伝わる。
すなわち今回直した「係数の評価点」は 1 次要因のひとつを確かに除いたが
（Gate で実証）、支配的な残因は**二次製造解に対する境界での対流流束の離散化**で、
これは本タスクの変更範囲（境界面の拡散係数 1 行）外にある。
次数 2 の主張は、この残因を別ラウンドで対処し MMS で裏取れるまで行わない。

### 5.11.5 既存 Gate リテラルのトリアージ

「数値を書き換えて合格させた」のではない。境界面の係数定義が
`(ν + 0.5(ν̂_o+ν̂_ext))/σ` から `(ν + ν̂_ext)/σ` へ変わったことに伴い、
テスト側の**解析期待値の導出式**を実測と突き合わせて更新した。
すべての新値は数字の上書きではなく、新しい導出式から計算した値と一致する。

| Gate / ケース | 項目 | 旧値 | 新値 | 根拠（実測と導出） |
|---|---|---|---|---|
| `s6_turb_transport_gate` / `bc_wall_zero` | 壁面 coef | 3.6 | 2.1 | `(0.7+ν̂_ext=0)/(2/3)/0.5`。実測残差 L2 = 2.1000000000000001 |
| `s6_turb_transport_gate` / `bc_preserve` | 壁側残差 | 3.6 + 1 = 4.6 | 2.1 + 1 = 3.1 | 同上＋preserve の対流 `mdot·ν̂_o = 1`。実測 3.1000000000000001 |
| `s6_turb_transport_gate` / `bc_inlet_upwind` | 流入 coef / 残差 | 5.25 / 13.125 | 8.4 / 19.74 | `ν̂_f = ext = 2.1` より `(0.7+2.1)/(2/3)/0.5 = 8.4`、`(-1-8.4)·2.1 = -19.74`。実測 19.739999999999998 |
| 同 / 流出側残差 | 11.025 | 17.64 | `-8.4·2.1`。実測で確認 |
| `s6_sa_gate` / `sa_bc_wall_zero_face` | signed flux | 50.625 | 20.25 | 旧 coef 11.25 → 新 coef `(1.5+0)/(2/3)/0.5 = 4.5`、`4.5·ν̂=4.5` で 20.25。実測 20.25 |
| `s6_sa_gate` / `sa_bc_inlet_ratio_3` | 残差 L2 | 48.125 | 66.5 | `coef_in=(1.5+4.5)/(2/3)/0.5=18`、`F_xmin=-67.5`、`+F_xmax=1`。実測 66.5 |
| `s6_sa_gate` / `sa_bc_farfield_preserve` | 残差 L2 | 48.125 | 66.5 | 同上。未登録 preserve とのビット一致も継続 |
| `s6_scalar_recon_gate` 既存 17 ケース | — | — | — | **変更なし**。BC 未設定（preserve）のため `ν̂_f = φ_o` で修正前後とも同一 |

合否を決める許容値・判定条件（`1.0e-12` 等）は一切変更していない。

### 5.11.6 検査結果（最終）

- `bash programs/tools/scripts/build.sh`: 成功
- `./build/s6_scalar_recon_gate`: **18/18 ALL PASS**（新ケース 1 本を含む）
- `./build/s6_turb_transport_gate`: **22/22 ALL PASS**
- `./build/s6_sa_gate`: **16/16 ALL PASS**
- `uvx --from cmake ctest --test-dir build --output-on-failure`: **15/15 PASS**
- `bash programs/tools/scripts/test_python.sh -q`: **130 passed / 3 failed**
  （既知の `programs/tools/test_checksums_format.py` 3 件のみ）
- 変更した 4 つの `.cpp` の `uvx clang-tidy -p build`: exit 0、
  変更ファイルからの新規指摘 0 件（既存 `farfield_bc.hpp` / `state.hpp` の warning のみ）
- 混入走査 `python3 /tmp/opencode/s6acq/check_jp3.py . <変更 5 ファイル>`: 指摘 0 件
- 層流既定出力 `./build/flat_plate_main --nx 48 --ny 24 --steps 100` は
  `diff /tmp/opencode/s6acq/fp_laminar_before_ch5.txt <new>` が終了コード 0・差分 0 行でビット一致
- `git status`: `datasets/`・`results/`・`.superpowers/` は登録していない（`git add -f` 不使用）

---

## 5.12 境界対流閉包の分離と空間次数の再測（Task 6d・2026-11-24）

Task 6c で境界面の拡散係数を 2 次化しても `p_obs` は 0.8997 / 0.8917 に留まった。
レビューが対流経由であることを確定させたが、境界対流のどの部品が支配的かは未分離だった。
ここでは **検証ハーネスに `--variant` を追加して再現可能な分離実験を行い、支配要因を
特定して 3 格子で再測した**。結果は `p_obs` L2 = **2.0007** / L∞ = **2.0048** で、
5 章の中心目標（空間次数 2 の実測）を達成した。

**寄与の内訳（訂正・レビュー指摘対応）**: 次数 2 の主因は**検証ハーネスの流入 Dirichlet
データを解析面上値へ正したこと**であり、製品側の流出二次補外ではない。
16/32 格子でハーネス是正のみ p=2.204、現 HEAD（是正＋補外）p=2.138、
是正を戻した現 HEAD（補外のみ）p=1.229（実測値は 5.12.4 の表）。
製品補外はこの格子対では p を約 0.066 下げており、「製品修正で次数 2 を達成」という
記述は誤りである。製品補外は 2 次部品（`MusclScalarReconstructor`）の境界閉包として
着脱可能に保持し、寄与は限定的であることを明示する。

### 5.12.1 分離実験の再現方法

`programs/tests/verification/sa_mms_verification.cpp` に `--variant <name>` と
`--list-variants` を追加した（既存の `--quick` / `--steps` / `--out` と併用可能）。
変種は `+` 区切りで複合指定できる。計測ログは `results/S6/task6d_separation.log`
（Git 登録外）に保存した。

```
bash programs/tools/scripts/build.sh
./build/sa_mms_verification --quick --variant shift_point+inflow_shift      # B
./build/sa_mms_verification --quick --variant shift_cavg+inflow_shift       # D
./build/sa_mms_verification --quick --variant shift_cavg+inflow_shift+noconv # E
./build/sa_mms_verification --quick --variant shift_cavg+inflow_exact       # I
```

**分離表 A〜J は Task 6c の基底コミット `73d53db` に本ハーネスのみを当てて計測した。**
製品側の二次境界補外は分離完了後に導入したため、下の表の E_L2 は補外導入前の値である。
現 HEAD で再現できるのは K 行相当の既定 (`--variant default`) と
旧流入 BC (`--variant inflow_shift`) で、共に `--list-variants` に列挙している。
A〜J の数値を再現するには `73d53db` へ本ハーネスのみを当ててビルドする
（この構成には製品の二次補外が入らないため、表の数値と一致する）。
製品へ診断フックは追加していない（切替えはすべて検証側の再構成ラッパ）。

### 5.12.2 分離表（N=16 / 32・2 格子）

| 変種 | 内容 | E_L2(16) | E_L2(32) | p | 誤差最大点 |
|---|---|---|---|---|---|
| A | 線形製造解＋無制限 MUSCL | 1.622e-13 | 1.763e-13 | — | 機械精度 |
| B | 二次・点値仮定シフト（Task 6c 既定） | 1.606e-04 | 8.363e-05 | 0.941 | (0,0) 角落 |
| C | 二次・無制限 MUSCL（φ=1） | 1.611e-04 | 8.376e-05 | 0.943 | (0,0) 角落 |
| D | 二次・セル平均補正シフト +γh²/4 | 4.934e-05 | 2.081e-05 | 1.246 | (1,0) 境界 |
| E | 二次・対流ゼロ・補正シフト | 6.938e-06 | 1.744e-06 | 1.992 | (15,15) |
| F | 二次・一様速度・補正シフト | 2.770e-05 | 1.065e-05 | 1.380 | (1,0) 境界 |
| G | 二次・境界セル LS 勾配を解析値へ | 8.969e-05 | 2.863e-05 | 1.647 | 境界 |
| H | 二次・境界面の両側面値を解析値へ | 1.151e-05 | 3.066e-06 | 1.909 | 境界 |
| I | 二次・流入 `phi_R` のみ厳密 Dirichlet 値へ | 3.928e-06 | 8.525e-07 | 2.204 | 境界 |
| J | 二次・`ext` を面上解析点値へ（反例） | 3.016e-04 | 1.535e-04 | 0.974 | 境界 |

### 5.12.3 支配要因の判定

1. **VK リミッタは主因でない**（C≈B・差 0.3% 以下）。再疑いしない。
2. **拡散側は 2 次に回復済み**（E = 1.9917）。Task 6c の修正が有効。
3. **点値仮定シフトの不整合は副因**（B→D で誤差 1/3・p +0.30）。
   シフトは「セル中心点値→面上点値」を仮定しているが FV 未知量はセル平均で、
   `ext = 面上点値 + γ(hx²+hy²)/12` になる。+γh²/4 の補正で拡散の 2 点勾配が
   厳密になり、既定の正しい MMS 設定とした。
4. **境界セルの片側 LS 勾配も副因**（D→G で p +0.40）。勾配誤差は ±γh で、
   面値へは O(h²) で乗る。
5. **支配要因は流入境界の対流面値 `phi_R` で、その是正先は検証ハーネス側**
   （D→I で p 1.246→2.204・誤差 1/12）。`ShiftDirichletBc` の `ext` は流通では
   O(h²) ずれており、流入上風流束へそのまま載る。厳密 Dirichlet 値（解析解の面上値）
   を課すと次数が回復する。J の反例が示すとおり `ext` を単に面上点値へすると拡散の
   2 点差分が 1 次へ退化するため、**対流には厳密面上値、拡散にはセル平均整合値、
   と役割を分ける必要がある**。この是正は製品コードではなく検証側の MMS 入力データである
   （Ruling 8 で承認）。

### 5.12.4 寄与の内訳と製品側の変更（訂正）

次数 2 の主因を正しく記録するため、同じ 16/32 格子で寄与を分離した実測を添える。

| 構成 | 流入 BC データ | 製品の流出補外 | E_L2(16) | E_L2(32) | p |
|---|---|---|---|---|---|
| 基底 `73d53db` 相当（D） | 点値仮定シフト | なし | 4.934e-05 | 2.081e-05 | 1.2456 |
| 基底＋ハーネス是正（I） | 解析面上値 | なし | 3.928e-06 | 8.525e-07 | **2.2039** |
| 現 HEAD `--variant inflow_shift` | 点値仮定シフト | あり | 4.798e-05 | 2.047e-05 | 1.2288 |
| 現 HEAD 既定 | 解析面上値 | あり | 4.058e-06 | 9.218e-07 | 2.1381 |

→ **ハーネス是正で +0.96（主因）、製品補外は −0.066（16/32 ではわずかに低下）**。
3 格子既定では補外込みで p_L2=2.0007 / L∞=2.0048 であり、次数 2 の結論は変わらない。

- `programs/include/rans/turb/scalar_reconstructor.hpp` / `src/turb/scalar_reconstructor.cpp`:
  流出側の 3 点二次補外を **`MusclScalarReconstructor` の責務へ移した**（レビュー Ruling 9）。
  内側 2 セルの添字は `ensure_boundary_cache()` でメッシュ 1 つにつき 1 回だけ探索し
  （セットアップ時）、面ループ内では重み `w = bc_flag·bnd_w_` で補外を選ぶだけ（分岐なし）。
  流入側 `phi_R` は BC 規定の外部値を保持する（Gate `bc_inlet_upwind` の契約を維持）。
  1 次部品（`FirstOrderScalarReconstructor`）を注入すると補外は効かず純 1 次になる
  （着脱可能性を回復。新 Gate 20 番で検査）。
- `programs/tests/verification/sa_mms_verification.cpp`:
  流入側へ厳密 Dirichlet 値を課す（`inflow_exact` を既定化）のは**検証側の MMS 設定**
  であって製品修正ではない。製品へ解析解を渡すフックは追加していない。
- `programs/src/turb/scalar_transport.cpp` からは補外コードを撤回（525 行に戻る）。
  内面 2 点面差分・平均流 5×5・`ViscousTerm`・`EquationSystem`・陰行列は不変。
  deferred correction の owner `+ΔF` / neighbour `−a·ΔF` と保存則恒等式も不変。
  クリップは D4 の 1 種類のみで増やしていない。

**適用範囲の留意**: 二次補外のセル平均→点値補正は `d2/12`（等方な x-y 曲率を仮定）で、
MMS のように x,y とも同じ二次係数の場では厳密である。非等方・非構造格子では
近似になるため、6 章以降で一般化が必要なら別ラウンドで扱う。

### 5.12.5 TDD Evidence（新 Gate ケース）

`programs/tests/gates/s6_scalar_recon_gate.cpp` に 2 ケース追加（18→20 件目）。

**(a) `outflow_boundary_convection_second_order`**: 9×9 直交格子に等方二次場
`ν̂ = 0.5+0.3x+0.2y+0.1(x²+y²)` のセル平均を入れ、一様 `u=1`・全 patch
`ext = interior`（境界面の拡散流束は零）で `net_boundary_flux_sum()` を解析値と比較する。

- RED（製品の二次補外を一時的に無効化）:
  ```
  outflow boundary convection flux: numeric=0.38100446012333566 exact=0.38281893004115231 |err|=0.0018144699178166412
  FAIL at .../s6_scalar_recon_gate.cpp:1041
  ```
- GREEN（修正後）:
  ```
  outflow boundary convection flux: numeric=0.38281893004115203 exact=0.38281893004115231 |err|=2.7755575615628914e-16
  outflow_boundary_convection_second_order: PASS
  ```

**(b) `first_order_injection_stays_first_order_at_bc`（着脱可能性・Ruling 9）**:
同じ二次場・BC に `FirstOrderScalarReconstructor` を注入し、正味流束が
純 1 次値 `Σh(q(1−h/2,y)−q(h/2,y))` へ一致することを見る。

- RED（旧製品側補外を一時復元し、注入部品に関わらず補外が効く構成）:
  ```
  first-order injection at BC: numeric=0.38281893004115203 exact_1st=0.3555555555555554 exact_2nd=0.38281893004115231 |err_1st|=0.027263374485596625
  FAIL at .../s6_scalar_recon_gate.cpp:1092
  ```
- GREEN（補外を二次部品へ移した現構成）:
  ```
  first-order injection at BC: numeric=0.3555555555555554 exact_1st=0.3555555555555554 exact_2nd=0.38281893004115231 |err_1st|=0
  first_order_injection_stays_first_order_at_bc: PASS
  s6_scalar_recon_gate: ALL PASS（20/20）
  ```

既存 18 ケースはリテラル変更なしで全 PASS（リテラル変更表は「なし」）。

### 5.12.6 MMS 再測表（3 格子・修正ラウンド 1 の出力先は
`/tmp/opencode/s6acq/task6d_round1_mms.json`・`results/` は上書きしない）

| N | セル数 | Newton 反復 | 残差低下桁数 | E_L2 | E_L∞ | clip_cells_total | clip_steps | 製品 step clip |
|---|---|---|---|---|---|---|---|---|
| 32 | 1024 | 7 | 10.83 | 9.2180841e-07 | 2.3380530e-06 | 0 | 0 | 0 |
| 64 | 4096 | 12 | 10.50 | 2.2920102e-07 | 5.7847740e-07 | 0 | 0 | 0 |
| 128 | 16384 | 34 | 10.25 | 5.7553736e-08 | 1.4515653e-07 | 0 | 0 | 0 |

初期残差 L2 = 0.06124 / 0.06118 / 0.06115、最終残差 L2 = 8.8e-13 / 1.9e-12 / 3.3e-12。
`all_converged = true`、`all_finite = true`、`clip.all_zero = true`（Ruling 7 を全格子で充足）。

| 量 | Task 6 | Task 6c | Task 6d（今回） |
|---|---|---|---|
| p_obs（L2） | 0.9067 | 0.8997 | **2.0007427250475307** |
| p_obs（L∞） | 0.8979 | 0.8917 | **2.004813127840092** |
| 連続ペア L2 | 0.8919 / 0.9215 | 0.8876 / 0.9118 | 2.0079 / 1.9936 |
| 連続ペア L∞ | 0.8801 / 0.9157 | 0.8769 / 0.9065 | 2.0150 / 1.9947 |
| E_L2(N=128) | 3.3167e-05 | 2.4026e-05 | 5.7554e-08（約 417 倍低減） |

次数 2 を 3 格子すべての連続ペアで実測した。修正ラウンド 1（補外の部品化）後も
p_L2 / p_Linf はビット単位で不変（2.0007427250475307 / 2.004813127840092）。
次数 2 の主因は 5.12.4 のとおりハーネス側の流入 BC 是正である点を強調する。
JSON の `criteria.verdict` は `skip`、`mms.tol_p` は空欄のまま
（人間の承認対象・AI は埋めない）。

### 5.12.7 検査結果（最終）

- `bash programs/tools/scripts/build.sh`: 成功
- `./build/s6_scalar_recon_gate`: **20/20 ALL PASS**（新ケース 2 本）
- `./build/s6_turb_transport_gate`: **22/22 ALL PASS**（Task 6b のビット一致ケース含む）
- `./build/s6_sa_gate`: **16/16 ALL PASS**
- `uvx --from cmake ctest --test-dir build --output-on-failure`: **15/15 PASS**
- `bash programs/tools/scripts/test_python.sh -q`: **130 passed / 3 failed**
  （既知の `programs/tools/test_checksums_format.py` 3 件のみ）
- 変更した 3 つの `.cpp` の `uvx clang-tidy -p build`: 新規指摘 0 件
- 混入走査 `python3 /tmp/opencode/s6acq/check_jp3.py . <変更 4 ファイル>`: 指摘 0 件
- 層流既定出力 `./build/flat_plate_main --nx 48 --ny 24 --steps 100` は
  `diff /tmp/opencode/s6acq/fp_laminar_before_ch5.txt <new>` が終了コード 0・差分 0 行

---

## 2026-11-24: 5 章 Task 7 — Couette / Poiseuille の層流極限（SA を付けても層流解に乗る）

### 5.13.1 ケース定義と収束条件

新規検証ドライバ `programs/tests/verification/sa_laminar_limit_verification.cpp`
（CMake 登録・`ctest` の `sa_laminar_limit_verification_quick`）で、平均流のみの層流実行と
SA を注入した実行を同じ格子・同じ初期条件で走らせた。共通条件は
`H = 0.01 m`、`T_wall = 300 K`、`μ = 1.8e-5`、`κ = μ c_p / Pr`、`CFL = 50`
（局所時間 LUSGS）、最大 5000 step、100 step ごとに状態をサンプリングするチャンク実行である。

| ケース | 格子 | 駆動・境界 | 解析解 | ν̂ 条件 |
|---|---|---|---|---|
| Couette | `nx=1, ny=16/24/32, nz=1`、x/z 周期 | 下壁静止・上壁 `U=2 m/s`、両壁等温 | `u(y)=U y/H`（μ 一定なら発熱しても線形） | 壁 ν̂=0、初期 ν̂/ν=0.01 |
| Poiseuille | `nx=24, ny=32/64/128, nz=1`、z 周期 | 両壁等温 no-slip、x 両端に解析状態を Dirichlet（圧力勾配 `G=8μu_max/(ρH²)=2.4477`） | `u(y)=4u_max(y/H)(1−y/H)`、`u_max=GH²/(8μ)=2 m/s` | 壁 ν̂=0、入口 ν̂/ν=0.01、出口 preserve |

Couette の上壁移動は既存 `navier_cases_verification.cpp` と同じ
`NoSlipWallBc(..., {U,0,0})` で実現した。Poiseuille は「体積力＋周期 x」と
「SubsonicInflow/Outflow」を先に試したが、前者は残差が 20000 step でも
6.5e-5 のフロアに張り付き、後者は入口プロファイルを一様にしか指定できず
壁近くとの不連続で密度が負になった。このため検証側に解析 Dirichlet BC
（`AnalyticChannelBc`）を実装し、圧力勾配を両端の圧力差として課す方式へ変更した。
製品コード・criteria は変更していない。

収束条件は `turbulence_2d.toml [comparison_protocol].convergence` をそのまま検査した。
すなわち (a) 平均流残差 L2 が初期値の 1e-3 以下（3 桁低下）、
(b) 直近 100 step（1 チャンク）の中心速度の相対増減 < 1e-5 の両方を満たす実行だけを
比較対象とし、満たさなければ `skip`＋理由を JSON に残す。SA の輸送残差は診断のみとし、
層流極限では χ と μ_t/μ の実測値で「ν̂ が寄与しない」ことを別途示した。

### 5.13.2 実測表（残差低下桁数／直近 100 step 増減／最大誤差）

`results/S6/laminar_limit_sa.json`（Git 登録外、criteria SHA-256 =
`20f67636c4e142321d3740ecab3b89090a0f3586dc20553a845549099efdfd0f`）。
速度誤差はセル平均（4 点 Gauss）の解析解に対する最大絶対誤差である。

| ケース | ny | step | 層流: 低下桁数 / 100step増減 / 最大誤差 | SA: 低下桁数 / 100step増減 / 最大誤差 | SA−層流 最大差 |
|---|---|---|---|---|---|
| Couette | 16 | 2300 | 3.438 / 1.48e-12 / 1.865e-09 | 3.480 / 1.48e-12 / 1.865e-09 | 4.39e-14 |
| Couette | 24 | 1500 | 3.451 / 8.40e-13 / 9.136e-10 | 3.520 / 8.39e-13 / 9.136e-10 | 5.24e-14 |
| Couette | 32 | 1100 | 3.047 / 5.32e-13 / 5.563e-10 | 3.006 / 5.25e-13 / 5.563e-10 | 2.61e-14 |
| Poiseuille | 32 | 700 | 3.250 / 7.79e-07 / 6.943e-04 | 3.250 / 7.79e-07 / 6.943e-04 | 6.08e-14 |
| Poiseuille | 64 | 1100 | 3.307 / 6.55e-07 / 2.667e-04 | 3.307 / 6.55e-07 / 2.667e-04 | 7.46e-14 |
| Poiseuille | 128 | 1600 | 3.030 / 3.19e-07 / 1.279e-04 | 3.030 / 3.19e-07 / 1.279e-04 | 9.96e-14 |

全 6 実行とも収束条件を充足し、各ケースの `verdict = pass`。
SA あり/なしの速度差は最大 1e-13 m/s（相対 5e-14）で、SA 導入が層流解を壊していない。
Poiseuille の最大誤差は格子を倍にするごとに 6.94e-4 → 2.67e-4 → 1.28e-4 と
単調に低減する（壁近くの G3 勾配とセル平均の O(h²) 差が主因）。

| ケース | ny | χ=ν̂/ν 最大 | μ_t/μ 最大 | clip_cells_total | clip_steps |
|---|---|---|---|---|---|
| Couette | 16 / 24 / 32 | 1.45e-12 / 1.65e-05 / 8.21e-04 | 1.25e-50 / 2.09e-22 / 1.27e-15 | 0 / 0 / 0 | 0 / 0 / 0 |
| Poiseuille | 32 / 64 / 128 | 9.99e-03 / 9.99e-03 / 9.99e-03 | 2.78e-11 / 2.79e-11 / 2.79e-11 | 0 / 0 / 0 | 0 / 0 / 0 |

壁 ν̂=0 と入口 ν̂/ν=0.01 の条件で ν̂ は減衰し、μ_t/μ は最大 2.8e-11 に留まった。
`clip_cells_last_step` も全実行で 0（D4 のクリップは発動せず）。

### 5.13.3 圧縮性の扱いと不成立だった設定の記録

- 両ケースとも `Ma = 0.00576`、`Br = 9.56e-6`。不可圧解析解との比較だが、
  Poiseuille の圧力差は `Δp/p = 4.83e-6`、発熱に伴う温度変化も同オーダーで、
  密度変化は O(1e-5) である。最細格子の相対誤差 6.4e-5 より小さく、
  圧縮性補正は離散化誤差に埋もれると判定した。温度初期値には発熱込みの
  解析プロファイル（Couette: 二次、Poiseuille: 四次）を入れ、
  遅い熱緩和モードが収束判定を妨げないようにした。
- Ma を 0.002 へ下げる試みも行ったが、残差の絶対値が下がる一方で離散化フロアは
  ほぼ不変となり Couette で 3 桁低下に到達しなかった（skip）。Ma=0.006 を採用した。
- Couette の `ny >= 48` では残差が初期値の 1e-3 まで下がらず
  （低下 1.36〜1.84 桁、中心速度は 1e-14 オーダーで定常）、criteria に従い
  skip 相当となる。そこで Couette は到達可能な 16/24/32 の 3 段階を採用した。
  `ny=48/64/128` を走らせた生データは `/tmp/opencode` 配下の実験ログに記録し、
  本ドライバの既定格子系列には含めていない。
- 体積力駆動（周期 x）では 20000 step 後も平均流残差が 6.5e-5 に留まり
  （エネルギー成分が支配）、壁から 2 セル目に 0.005 m/s の局所誤差が残った。
  skip として採用せず、解析 Dirichlet 方式へ切り替えた経緯をここに残す。

### 5.13.4 実行時間と検査結果

- 1 実行（`--quick`・1 格子 2 ケース・SA あり/なし計 4 実行）: 約 1.0 s。
- 全格子（Couette 3 段＋Poiseuille 3 段・計 12 実行・`results/S6/laminar_limit_sa.json`）: 約 15 s。
  30 分枠に対して十分小さく、コスト上の懸念なし。
- `bash programs/tools/scripts/build.sh`: 成功。
- `ctest --test-dir build --output-on-failure`: **16/16 PASS**
  （新規 `sa_laminar_limit_verification_quick` が verification ラベルで登録）。
- Gate: `s6_scalar_recon_gate` **20/20**、`s6_turb_transport_gate` **22/22**、
  `s6_sa_gate` **16/16**、いずれも ALL PASS（不変）。
- `bash programs/tools/scripts/test_python.sh -q`: 130 passed / 3 failed
  （既知の `programs/tools/test_checksums_format.py` のみ）。
- 新規 `.cpp` の `uvx clang-tidy -p build`: 新規指摘 0 件。
- 混入走査 `python3 /tmp/opencode/s6acq/check_jp3.py . <変更ファイル>`: 0 件。

## 2026-11-24: 5 章 Task 8 — ZPG 平板の壁則適合と連成収束の実測

### 5.14.1 Step 1: 格子 1 段階と実行時間の実測

壁第一点 `y+ <= 1` を満たす格子を 1 段階だけ用意し、まず実行時間を測った。
`FlatPlateGenerator` の η 規則では `ny >= 97` で `n_lo = round(2ny/3)` となり、
第一セル中心高さは `0.5 * (4/n_lo) * sqrt(2 nu L / U)` で与えられる。
`ny = 480` は `n_lo = 320`・第一セル中心 `y = 3.0355833e-06 m` であり、
既存 48x24 格子の実測 `y+ = 5.15〜12.41` の 1/16 程度になる。
`nx = 96`（前縁から下流 76 セル・`dx = 4.0105e-03 m`）を合わせた。

| 実行 | 格子 | 設定 | 実測時間 |
|---|---|---|---|
| 時間 probing | 96x480 | `--steps 5 --outer-iters 20`（外側 20・平均流 100 step） | 12.89 s |
| 本番 1 | 96x480 | `--steps 200 --outer-iters 20 --transport-steps 20 --cfl 8` | 113.05 s |
| 収束試行（最長） | 96x480 | `--steps 20000 --outer-iters 2 --transport-steps 200 --cfl 32` | 1072.57 s（17.9 分） |

最長実行でも 30 分を下回ったため相談は不要と判断した。
一方、連成が未収束のままであること（5.14.4）と、格子を絞っても
未収束の原因が分離できないことから、`y+ <= 1` の格子系列は 3 段階に広げず、
1 段階の実測と step・CFL・外側反復の走査に時間を使った。
これは収束を省略したものではなく、未収束を記録した上での系列サイズ判断である。

### 5.14.2 壁第一点 y+ と u_tau の算出方法

`--field-out` は書式を一切変えず、SA 経路に `--wall-law-out <csv>` を追加して
壁則用の独立 CSV を出した。CSV の列は
`cell_id,x,y,d,u,v,rho,mu_mol,mu_t,nu_hat,u_tau,y_plus,u_plus,cf` で、
ν̂ は `TurbField::scalar(0)` をそのまま記録する（`--field-out` に ν̂ 列は追加しない）。

`u_tau` は壁面せん断応力から次の式で求める。

- `tau_w = tau_t` = `NoSlipWallBc::apply_viscous` が構成した壁面粘性応力の接線成分。
  壁面法線微分は G2/G3 の一側差分（壁面値・第 1 セル・第 2/第 3 セルを通る
  2 次/3 次補間）で、最小二乗勾配の法線成分を取り除いた接線成分のみを使う。
- `u_tau = sqrt(tau_w / rho_c)`（`rho_c` は壁面 owner セルの密度）。
- 同じ x 列の壁面 `u_tau` をその列の全セルへ対応付け、
  `y+ = d * u_tau * rho_c / mu_mol,c`、`u+ = u_c / u_tau` をセル中心で評価する。
  `d` は `WallDistanceField` の壁面重心距離で、`--field-out` の `y_plus` と同一定義。

1 次壁面勾配 `mu * u_1 / d_1` との比較では、いずれの実行も第一セル `y+ < 1` で
差は 0.5 % 以内（sa_base 0.995 倍・sa_t200 1.001 倍・sa_long 1.002 倍）だった。
したがって `u+` 分布が 1 次勾配で系統的にずれる心配はこの格子では小さい。
格子・Re に対する `u_tau` 単独の収束性は別途 3 格子系列が必要で、本タスクでは未実施。

壁第一点 `y+`（壁面ダンプの全 76 面・最大値）の実測:
sa_t200 は 0.299777〜0.760866、sa_long は 0.292600〜0.763452。
`--field-out` を取得できなかった sa_base は CSV から 0.393〜0.777 を確認した。
3 実行すべてで `y+ <= 1` を満たす。

### 5.14.3 対数則との比較と判定

図: `results/S6/wall_law/wall_law_comparison.png`（左: u+–y+、中央: ν̂/ν、右: u プロファイル）。
元データ: `results/S6/wall_law/{sa_base,sa_t200,sa_long}_walllaw.csv`、
再現スクリプト: `results/S6/wall_law/plot_wall_law.py`（いずれも Git 登録外）。

`x ~ 0.1 m` での実測（「U+ 到達」は `u > 0.99 U_inf` となる最初の `y+`）:

| 実行 | u_tau [m/s] | U+ | U+ 到達 y+ | y+ 30〜300 の `d u+/d ln y+` | ν̂/ν 峰值（y+） |
|---|---|---|---|---|---|
| sa_base | 2.547 | 15.5 | 35.9 | 0.034 | 3.30 (18.7) |
| sa_t200 | 2.098 | 18.8 | 63.7 | 0.636 | 6.47 (34.5) |
| sa_long | 1.480 | 26.9 | 75.5 | 2.627 | 5.26 (27.3) |

粘性底則 `u+ = y+` は `y+ <= 8〜10` 程度で追従するが、その後すぐに立ち上がり、
対数則 `u+ = (1/0.41) ln y+ + 5.0（または +5.5）` が続く領域は無い。
`d u+/d ln y+` は sa_long で 2.627 と勾配だけは 1/0.41 = 2.44 に近いが、
切片は 13.6 で古典的な 5〜5.5 から大きく外れ、かつ y+ 75 で既に U+ に達する。
ν̂/ν は遠方で初期・入口値 3 に戻り、壁近く y+ 20〜35 で 3.3〜6.5 の峰を持つだけで、
平衡乱流境界層の `ν̂ ≈ κ u_tau y` のような対数領域を形成していない。

**判定: 定性不一致（pass ではない）。** 形状は層流側に寄った薄い境界層で、
壁面摩擦が大きく、速度がごく小さい `y+` で自由流れに達する。
平均流が未収束（5.14.4）なので、この分布は物理的な収束解としての壁則ではなく、
現状の実測形状として記録する。数値閾値は新たに設けず、
「対数領域が存在しない」という形状比較のみで判定した。

### 5.14.4 連成収束の実測と入れた調整

「収束」の定義は `CoupledSolver::run` の既存条件そのもので、
(1) その外側反復の平均流が `final_residual_l2 <= 1e-8 * initial_residual_l2` を満たす、
(2) `|L_k - L_{k-1}| / max(|L_1|, eps) < 1e-3`（`L` は ν̂ の輸送残差 L2）、
の両方が成立すること。`StepControl::residual_tol = 1e-8` も
`OuterControl::transport_rel_tol = 1e-3` も変更していない。

`flat_plate_main` には実行時パラメータ `--outer-iters`（外側反復上限）と
`--transport-steps`（外側 1 回あたりの輸送 step 数）を追加した。
既存既定値 20 / 20 を変えないため、層流の既定出力と `--field-out` 書式は不変。
`--cfl` は既存オプションをそのまま使った。

| 実行 | steps / 外側 / 輸送 step / CFL | 平均流 初→終（比） | 輸送 L2（最終） | converged | クリップ total / steps | 時間 |
|---|---|---|---|---|---|---|
| sa_base | 200 / 20 / 20 / 8 | 10402.54 → 9889.47 (0.951) | 1.0171753e-03 | false | 96 / 1 | 113.05 s |
| cfl32 | 200 / 20 / 20 / 32 | 7836.03 → 7562.54 (0.965) | 1.2442890e-03 | false | 96 / 1 | 115.76 s |
| sa_t200 | 500 / 20 / 200 / 32 | 4572.71 → 4416.04 (0.966) | 1.0761579e-03 | false | 96 / 1 | 352.07 s |
| long1 | 5000 / 1 / 20 / 32 | 116557.76 → 6423.41 (0.0551) | 8.1289181e-03 | false | 96 / 1 | 135.36 s |
| long20k | 20000 / 1 / 20 / 32 | 116557.76 → 2193.59 (0.0188) | 1.2344741e-02 | false | 96 / 1 | 519.20 s |
| sa_long | 20000 / 2 / 200 / 32 | 2309.37 → 1387.79 (0.601) | 3.5258965e-03 | false | 96 / 1 | 1072.57 s |

調整の理由と前後:

- `--cfl 8 -> 32`: 平均流 200 step では残差比が 0.95 程度でほぼ動かなかったため、
  局所時間刻みを 4 倍にして収束を早める試み。最終残差は 9889 → 7563 に下がったが、
  比は 0.965 でほぼ不変、輸送残差は 1.02e-3 → 1.24e-3 と悪化した。
- `--transport-steps 20 -> 200`: 輸送は平均流凍結で 20 step では固定点に届かないため、
  外側 1 回あたりの step を 10 倍にした。1 回目の輸送残差は 9.22e-3 → 6.66e-4 に
  改善したが、外側反復とともに 2.43e-4（3 回目）→ 1.08e-3（20 回目）と再上昇し、
  平均流側も比 0.966 で停滞した。
- `--steps 200 -> 500/5000/20000`: 平均流を長く回すと単独では
  116558 → 6423（5000 step）→ 2194（20000 step）と確実に下がる。
  しかし連成では外側ごとに ν̂ の更新が平均流を乱し、
  200 step あたりの残差比は 0.95〜0.97 に戻る。
  20000 step × 2 外側でも比 0.601 と 1e-8 には到達しなかった。

よって **連成は未収束（実測記録、skip を pass にしない）**。
クリップは全実行で `clip_last = 0`・`clip_total = 96`・`clip_steps = 1` で、
初期 ν̂ = 3ν∞ の壁近くで 1 回だけ D4 下限が発動した後は発動していない。
収束判定を緩める、残差を後処理で書き換える等の操作は行っていない。

### 5.14.5 実装上の変更と検査結果

- `programs/main/flat_plate_main.cpp`: SA 経路に `--wall-law-out`、
  共通の実行時パラメータとして `--outer-iters` / `--transport-steps` を追加。
  u_tau の算出式は冒頭コメントと CSV 出力部に明記。
  層流 stdout は `/tmp/opencode/s6acq/fp_laminar_before_ch5.txt` とビット一致、
  `--field-out` の列名・列順・書式は不変（ν̂ 列なし）。
- `criteria` と製品コード（`src/`・`include/`）は変更していない。
  `git add -f` は使わず、`results/S6/wall_law/` は Git 登録外。
- `bash programs/tools/scripts/build.sh`: 成功。
- `uvx --from cmake ctest --test-dir build --output-on-failure`: **16/16 PASS**。
- Gate: `s6_scalar_recon_gate` **20/20**、`s6_turb_transport_gate` **22/22**、
  `s6_sa_gate` **16/16**、いずれも ALL PASS（不変）。
- `bash programs/tools/scripts/test_python.sh -q`: 130 passed / 3 failed
  （既知の `programs/tools/test_checksums_format.py` のみ）。
- 変更 `.cpp` の `clang-tidy -p build`: 指摘 5 件はいずれも既存ヘッダの
  `performance-enum-size` 等で、変更ファイル自体は新規指摘 0 件。
- 混入走査 `python3 /tmp/opencode/s6acq/check_jp3.py . <変更ファイル>`: 0 件。

---

## 2026-11-24: 5 章の確定（Task 9・全実測の取りまとめ）

5.9〜5.14 に分散した実測を確定値として 1 箇所へ集約する。数値は `results/S6/` の
JSON・ログと既存節の表から突き合わせて転記し、推定や丸めの足し合わせは行っていない。
**段階 2（NS+SA 連成 MMS）と収束解での壁則検証は未到達のまま**で、
到達済みの記述と混ぜていない。

### 5.15.1 空間次数（MMS 段階 1: 速度場固定の SA 輸送）

ハーネスは `programs/tests/verification/sa_mms_verification.cpp`
（`--quick` / `--out` / `--variant` / `--list-variants`）。Newton–GMRES で公開 API
`residual_cells()`（補正込み 2 次残差）を零にしてから誤差を評価する定常評価で、
時間誤差は入っていない。参照値は 4 点 Gauss のセル平均、誤差は体積重み L2、
`h = L/N` である。

| N | セル数 | Newton 反復 | 残差低下桁数 | E_L2 | E_L∞ | clip_cells_total | clip_steps |
|---|---|---|---|---|---|---|---|
| 32 | 1024 | 7 | 10.83 | 9.2180841e-07 | 2.3380530e-06 | 0 | 0 |
| 64 | 4096 | 12 | 10.50 | 2.2920102e-07 | 5.7847740e-07 | 0 | 0 |
| 128 | 16384 | 34 | 10.25 | 5.7553736e-08 | 1.4515653e-07 | 0 | 0 |

| 量 | 確定値 |
|---|---|
| p_obs（L2） | **2.0007427**（完全精度 2.0007427250475307） |
| p_obs（L∞） | **2.0048131**（完全精度 2.004813127840092） |
| 連続ペア（L2） | 2.0079（32→64） / 1.9936（64→128） |
| 連続ペア（L∞） | 2.0150（32→64） / 1.9947（64→128） |

全格子で残差が 10 桁以上低下して 3 桁条件を充足し、`all_converged` / `all_finite` は真、
全格子で `clip_cells_total = 0`・`clip_steps = 0` である。JSON の `criteria.verdict` は
`skip`（`mms.tol_p` が空欄のため。承認待ち。5.15.8）。

次数が上がるまでの経緯も不成立手法の記録として残す。Task 6 は 0.9067 / 0.8979、
Task 6c（境界拡散係数を面上値へ是正）は誤差 28 % 低減にとどまり 0.8997 / 0.8917、
Task 6d で 2.0007 / 2.0048 へ回復した。**回復の主因は検証ハーネスの流入 Dirichlet
データを解析面上値へ是正したこと**で、製品側の流出 3 点二次補外ではない。
16/32 格子でハーネス是正のみ p=2.204、是正を戻した現 HEAD は p=1.229、
現 HEAD 既定（是正＋補外）は p=2.138 で、補外は p を −0.066 低下させている
（寄与分離表は 5.12.4）。ハーネス是正を承認した根拠は、FVM の未知量がセル平均でも
境界面流束積分は面上中点値で 2 次精度になることと、実機の `TurbBcSet` も点値を
与えることである（5.12.3）。支配要因の切り分け実測は対流ゼロ p=1.9917、
一様速度 p=1.3797、剪切あり p=1.2456、VK リミッタを φ=1 に固定しても p=0.9433
（既定 0.9413 と差 0.3 % 以下）で、リミッタは主因ではない。
分離実験 A〜J は基底コミット `73d53db` で計測したもので、現 HEAD で再現できるのは
既定と `--variant inflow_shift` などである（5.12.1〜5.12.3）。

### 5.15.2 段階 2（NS+SA 連成 MMS）の到達状況

5.15.1 は**速度場を凍結した段階 1**の実測である。`tasks.md` 5.1 が要求する
「NS+SA 連成の MMS」は実装しておらず、平均流を解かないため $\mu_t$ の
フィードバックを含む連成系の空間次数は未測定である。したがって 5.1 にはチェックを
付けず、理由を同ファイルへ記載した。段階 2 を「達成」と書かない。

### 5.15.3 Couette / Poiseuille の層流極限

`programs/tests/verification/sa_laminar_limit_verification.cpp` で、平均流のみと
SA 注入ありを同一格子・同一初期条件で比較した。criteria 本文の収束条件
（残差 3 桁低下＋直近 100 step の増減 < 1e-5）を実装し、本文の sha256 を
コードへ固定している。

| ケース | 採用格子 | 最大誤差 | SA−層流 最大速度差 | 備考 |
|---|---|---|---|---|
| Couette | ny=16 / 24 / 32 | 1.865e-09 / 9.136e-10 / **5.563e-10** | ≤ 2.61e-14 m/s | ny≥48 は低下 1.36 桁で skip |
| Poiseuille | ny=32 / 64 / 128 | 6.943e-04 / 2.667e-04 / **1.279e-04** | ≤ 9.96e-14 m/s | 32→64→128 で単調低減 |

全 6 実行で収束条件を充足し `verdict = pass`。SA あり/なし差は ≤ 1e-13 m/s、
クリップは 0 である。Ma=0.00576、Br=9.56e-6、Δp/p=4.83e-6 で、
圧縮性寄与 O(1e-5) は最細格子の誤差 6.4e-5 より小さい。

**vacuous test でないことの証明**: `--nu-ratio 1.0` では χ 峰 7.8 / 5.8、
μ_t/μ 峰 4.46 / 2.03 に達し、SA−層流速度差は Couette 4.24e-2 /
Poiseuille 3.92e-2 m/s へ拡大した（既定 0.01 では 2.61e-14 / 6.08e-14）。
ν̂ を上げれば平均流が実際に変わる＝結合は生きている。

### 5.15.4 ZPG 平板の壁則と連成収束

壁第一点 y+ = 0.293〜0.777 で全実行が y+ ≤ 1 を満たす。`u_tau = sqrt(tau_t/rho)`
を壁面せん断から求め、CSV の 1 次壁面勾配 `μu₁/d₁` との比が 0.999〜1.000 であることを
実データで裏取った。**壁則は定性不一致（pass ではない）**: 粘性底則の後に
対数領域が無く、形状は層流側へ寄った薄い境界層で、数値閾値は設けていない。

連成は `converged=false` を維持し、残差比 0.60〜0.97 で未収束である。
`main/` の実行時パラメータ（CFL 8→32、輸送 20→200、外側 1/2/20、
steps 200→20000＝17.9 分）を掃引したが全て未収束だった。
支配要因の診断は次のとおり。

- 平均流 LU-SGS の収束遅さが主因。`Solver::run` が外側ごとに
  `initial_residual_l2` を再基準化するため、`final <= 1e-8 × initial` を
  各外側の max_steps 内で達成する必要がある。200 step で比 0.95、
  5000 step で 0.055、20000 step でも 0.0188 にとどまる。
- ループ構成（100 step 平均流→10 step 輸送）は増幅因子であって主因でない。
  ν̂ の初期値・入口値（3ν∞）も残差の絶対規模を変えるだけで主因ではない。
- 独立した論点として ν̂ が境界層で育たない。ν̂/ν の峰は 3.30 / 6.47 / 5.26
  （y+ 18〜35）で遠方は入口値 3 へ戻り、平衡 SA が要求する O(100)×ν∞ に届かない。
  **ただし本節の初版が書いた「μ_t/μ ≤ 1e-3・`f_v1` は事実上ゼロ」は誤り**で、
  実測は μ_t/μ = 0.14〜0.34（峰は y+ ≈ 19）である。誤りの発生源と訂正は 5.16 節。

収束解での壁則検証には製品コード変更（平均流ソルバ、または外側間の ν̂ 変化に
基づく収束判定への再定式化）が必要で、**人間の判断対象**として提起する。
基準を緩めて収束させたことは一度もない。

### 5.15.5 クリップ発動（D4 の 1 種類のみ）

旧 LU-SGS（絶対値形）の実機スモークでは累計 91136 回発動し、
大半は生 ν̂ < -1e-15 の桁落ち級だった。増分量 LU-SGS へ直した Task 6b 以降は、
実機スモーク（48×24・100 step）・MMS 3 格子・層流極限 6 実行すべてで
クリップ 0 である。ZPG 平板の長時間実行では初期 ν̂ = 3ν∞ の壁近くに由来する
1 step のみ 96 セルで発動し、以降は発動していない。クリップ形は D4 の 1 種類のみで、
追加・実行時切替はない。

### 5.15.6 不成立だった手法（5 章）

| 手法 | 判定 | 理由・実測 |
|---|---|---|
| 案 B: `ΔF` の完全線形化（陰行列も 2 次へ） | 不採用 | 面値が隣接勾配に依存し非対角へ入るため対角優位性が崩れ、発散リスクと工数が最大。3 章の発散実績（2.2e97）を再発させない |
| 案 C: `MusclReconstructor` のジェネリック化 | 不採用 | 平均流の再構成コードに触れ、層流既定のビット一致保証コストと影響範囲が最大 |
| 案 A: deferred correction（陰 1 次＋明示 2 次） | **採用** | 収束解の次数は明示側で決まり、安定化は実績のある 1 次陰行列で確保。陰行列・平均流 5×5 は不変 |
| Task 2 初版の 1 次等価「全面 `phi_R = q[owner]`」 | 不採用 | 負流束の内面で既存上流流束 `F1` と不一致となり `ΔF = 0` が壊れる。正しくは内面 `q[neighbour]` / BC 境界 `external` / preserve `q[owner]` |
| 配列添字を `mesh.faces` index へ統一 | 不採用 | 周期面が `periodic_pairs` から追加スロットとして作られ破綻する。`ScalarFaceGeom` を呼び出し側が渡す API へ変更 |
| 旧 LU-SGS（絶対値形・`x_star` 零初期化） | 不採用 | 一様場で 1 step 後に φ=0.627922〜1.762398 へ動き、1001 回後も残差 L2=3.73e2。増分量形へ変更し、不動点＝残差零を Gate でビット一致検証（5.10） |
| 境界面拡散係数 `0.5(φ_o + face_ext)` | 不採用 | 評価点が面から h/4 内側へずれ O(h) 誤差。面上値 `face_ext` を直接用いて機械精度へ（5.11） |
| Poiseuille の体積力駆動＋周期 x / SubsonicInflow-Outflow | 不採用 | 前者は 20000 step でも残余 6.5e-5、後者は入口プロファイル制約で密度が負。解析 Dirichlet 方式へ変更（5.13.1） |
| Ma=0.002 への低減 | 不採用 | 離散化フロアはほぼ不変で Couette が 3 桁低下に到達せず skip。Ma=0.006 を採用 |

### 5.15.7 `mms.tol_p` の承認（**2026-11-24 第 5 回承認で確定**）

判定式は承認された案どおり `|p_obs − p_design| <= tol_p`、`p_design = 2`（SA 対流の設計次数）、
**承認値 `tol_p = 0.05`（L2・L∞ の両方へ適用）**。承認は human chat 2026-11-24T12:00:03Z。
`programs/tests/criteria/turbulence_2d.toml` の `[thresholds.mms].tol_p = 0.05` と
`[approval].basis`【第 5 回承認】が正本で、`content_sha256` は反映後に再生成している。

実測の全部を添える。確定 p_obs は L2 2.0007427 / L∞ 2.0048131、
連続ペアは L2 2.0079 / 1.9936、L∞ 2.0150 / 1.9947（5.15.1）。
すなわち 2 からの偏差は p_obs で 0.00074 / 0.00481、連続ペアの最大で 0.0150 である。
0.05 はこの最大偏差 0.0150 に対して約 3.3 倍の余裕を持ち、
格子系列や実行環境による小さなゆらぎを吸収する一方、
不成立だった 1 次由来の p≈0.90（偏差 ≈1.10）や寄与分離の p≈1.23（偏差 ≈0.77）は確実に棄却できる。
Task 6 / 6c の 0.9067 / 0.8997 は是正前の境界データの仮定・設定に由来する値なので
許容値の導出には使わず、是正後の 3 格子実測のみを根拠とした。

承認の適用範囲も criteria に明記したとおり、本キーの実測根拠は**速度場固定の段階 1**である。
NS+SA 連成 MMS（`tasks.md` 5.1）は未実施のままなので、5.1 を走らせる場合は同じ tol_p を
そのまま適用し、結果をこの節へ追記する（基準の追加承認が要るかは実施後に判断を求める）。

### 5.15.8 承認反映前の検査（変更は文書のみ）

- `uvx --from cmake ctest --test-dir build --output-on-failure`: **16/16 PASS**。
- Gate: `s6_scalar_recon_gate` **20/20**、`s6_turb_transport_gate` **22/22**、
  `s6_sa_gate` **16/16**、いずれも ALL PASS（不変）。
- `bash programs/tools/scripts/test_python.sh -q`: 130 passed / 3 failed
  （既知の `programs/tools/test_checksums_format.py` のみ）。
- 混入走査 `python3 /tmp/opencode/s6acq/check_jp3.py . <変更ファイル>`: 0 件。
- `git diff` に `turbulence_2d.toml`・製品コード・テスト・CMake は出現しない。

### 5.15.9 第 5 回承認の反映（2026-11-24）

承認された `tol_p = 0.05` を criteria と検証ハーネスへ適用した。変更は 5 ファイル。

| ファイル | 変更 |
|---|---|
| `programs/tests/criteria/turbulence_2d.toml` | `[thresholds.mms].tol_p = 0.05`、`[approval].fifth_round_utc`、basis へ【第 5 回承認】、`approval_scope` と `pending_second_approval` の空欄キー一覧から `tol_p` を外す。`content_sha256` を `104b2bca…` へ再生成 |
| `programs/tests/verification/sa_mms_verification.cpp` | `kPDesign = 2.0` / `kTolP = 0.05` を追加し、`criteria` ブロックに `tol_p`・`p_design`・`dev_L2`・`dev_Linf`・`judged`・`verdict`・`source` を出力。判定は既定 variant かつ格子 3 段階以上かつ全格子収束のときだけ行い、それ以外は skip |
| `programs/tests/verification/sa_laminar_limit_verification.cpp` | `kCriteriaSha` を承認反映後のファイル sha256 `ea4d760f…` へ更新（収束条件の本文がどの承認状態を指すかの記録） |
| `programs/tests/verification/test_case_violations.py` | 未承認キー数の回帰ガードを 5 → 4 の数値合わせにせず、**残る 4 キー名を集合で固定**（今後の承認で意図的に更新しないと通らない形） |
| `docs/s6_implementation.md` / `STATUS.md` | 承認記録を「第 5 回承認済み」へ更新 |

**判定対象外を skip にした理由**: `--quick` は 2 格子（16/32）で `p_obs = 2.1380551`（偏差 0.138 > 0.05）。
criteria `[comparison_protocol].grid` は 3 段階以上を要求するため、2 格子で合否を出すと
**格子不足で悪化した値を fail にしてしまう**。ctest の `sa_mms_verification_quick` は
`judged = false` / `verdict = skip` / exit 0 のまま緑で、判定は 3 格子の実行だけが行う。

確定 3 格子の実測（`results/S6/mms_sa_tolp_approved.json`。再現: `./build/sa_mms_verification --out <path>`）:

| 量 | 値 |
|---|---|
| `p_obs` L2 / L∞ | 2.0007427250475307 / 2.004813127840092 |
| 偏差（`tol_p = 0.05` に対し） | 0.00074273 / 0.00481313 |
| `clip_cells_total` / `clip_steps` | 全格子 0 / 0 |
| `all_converged` / `all_finite` | true / true |
| **`verdict`** | **pass**（exit 0） |

`p_obs` は承認前の実測（5.15.1）とビット一致で、判定追加による数値変化はない。

検査（HEAD `77b66f5` からの差分。実行系は 5.15.8 と同じ）:

- `bash programs/tools/scripts/build.sh`: 成功。
- `uvx --from cmake ctest --test-dir build --output-on-failure`: **16/16 PASS**。
- Gate: `s6_scalar_recon_gate` **20/20**、`s6_turb_transport_gate` **22/22**、`s6_sa_gate` **16/16**、いずれも ALL PASS。
- `bash programs/tools/scripts/test_python.sh -q`: **130 passed / 3 failed**（既知の `programs/tools/test_checksums_format.py` のみ）。
  変更直後は `test_registry_covers_every_criteria_key` が 1 件増えたが、これは空欄キー 5 → 4 を
  正しく検知したもので、上記のとおり集合固定へ更新して解消（基準の緩和はしていない）。
- `criteria_lint`（`validation_runner.criteria_lint`）: `turbulence_2d` **pass**（`content_sha256` 一致）。
- `./build/sa_laminar_limit_verification`: `all_criteria_met = true`、exit 0。
- `uvx clang-tidy -p build <変更 2 ファイル>`: 変更行の新規指摘 **0 件**。
  `sa_laminar_limit_verification.cpp` の `bugprone-easily-swappable-parameters` 5 件は
  未変更の関数シグネチャ（91 / 122 / 145 / 191 / 251 行）に残る既存指摘で、本変更では増やしていない。
- 混入走査 `python3 /tmp/opencode/s6acq/check_jp3.py . <変更 5 ファイル>`: **0 件**。

## 2026-11-27: 非構造格子対応 v1（Mesh::structured / Upwind4 fail-fast / recon 既定ヘルパ / MUSCL Gate）

承認済み設計 `docs/superpowers/specs/2026-11-26-unstructured-mesh-support-design.md` の v1（§7.1〜§7.4）を
実装した。計画は `docs/superpowers/plans/s6-unstructured-mesh-v1.md`。v2（Line-SGS 検出緩和・§7.5）は
別ラウンドで未実装。

### 実装内容

1. **`Mesh::structured` フラグ**（`851459b`）: `programs/include/rans/mesh/mesh.hpp` の `Mesh` に
   `bool structured = true;` を追加。設計 §6.1 の案 A（ビルダが真実を持つ）。Box/FlatPlate 経由は既定
   true のまま、`UnstructuredMeshBuilder::build()` 末尾で `mesh.structured = false` を明示する。
   ヒューリスティック検出は不採用（誤検出で Upwind4 が黙って無効化される経路を作らない）。
2. **Upwind4 fail-fast**（`6d61210`）: `Upwind4Reconstructor::reconstruct_faces` 冒頭（count-mismatch
   チェックより前・入口 1 回）で `!mesh.structured` なら
   `SolverError(ErrCode::InvalidParameter, "Upwind4 requires a structured mesh …")` を投げる。
   等間隔 4 点 Lagrange 重みは非構造配置では成立しないため、静黙フォールバックを置かず即座に失敗させる
   （設計 §7.2 案 A。ユーザー決定）。ガードはメソッド入口に置くことで全ドライバ・全経路に同じ保証を
   与え、面・セルループ内分岐ゼロ方針は維持する。
3. **recon 既定ヘルパ**（`1511a7d`）: `programs/{include/rans/recon,src/recon}/recon_factory.*` に
   `make_default_recon(mesh)`（構造 → `Upwind4Reconstructor` / 非構造 →
   `MusclReconstructor(VenkatakrishnanLimiter(1.0))`、κ=0）と表示名ヘルパ `recon_auto_name(mesh)`
   （`"upwind4"` / `"muscl2"`）を追加。`flat_plate_main` の `--recon` 既定を「空 = 自動選択」に変更し、
   構造格子の既定 upwind4（S3/S4/S5 受入構成）は不変。明示 `--recon upwind4` は mesh.structured を
   参照せず、非構造では Upwind4 側のガードで拒否される（ドライバでの黙った切替はしない）。
4. **統合 Gate `s6_unstructured_recon_gate`**（`851459b` 追加、`4f150e0` 拡張）: 手組み HEXA_8 の
   2D 相当格子 `make_hex_grid(nx, ny, shear, bend)`（節点位置 = i + shear·j + bend·j²、z 厚 1、
   全境界面 `set_default_patch("wall")`）で 11 ケースを検査。

### Gate 実測（11/11 PASS・`results/S6/unstructured_recon.json`）

| ケース | 内容 | 結果 |
| --- | --- | --- |
| `mesh_flag_structured_true` | BoxMeshGenerator → `structured == true` | PASS |
| `mesh_flag_unstructured_false` | 手組み HEXA_8 2×2 → `structured == false`（n_cells=4） | PASS |
| `upwind4_rejects_unstructured` | 非構造 + Upwind4 → `SolverError(InvalidParameter)` | PASS |
| `upwind4_structured_ok` | 構造 4×4 + Upwind4 → 全内面 5 成分 finite・rho>0・p>0 | PASS |
| `default_recon_structured_upwind4` | `make_default_recon` 構造 → Upwind4 / 名 "upwind4" | PASS |
| `default_recon_unstructured_muscl` | `make_default_recon` 非構造 → MUSCL / 名 "muscl2" | PASS |
| `first_order_unstructured_finite` | 直交 4×4 + FirstOrder（線形 ramp 状態） | PASS |
| `muscl_ortho4x4_finite` | 直交 4×4 + MUSCL（Venkatakrishnan 1.0、κ=0） | PASS |
| `muscl_sheared2x2_finite` | 平行四辺形 2×2（shear=0.3）+ MUSCL | PASS |
| `muscl_bent3x3_finite` | 曲がった 3×3（shear=0.2、bend=0.1）+ MUSCL | PASS |
| `muscl_uniform_face_exact` | 一様状態 + MUSCL → 全内面 wL/wR が隣接セル値と 1e-12 以内 | PASS |

MUSCL（LS 勾配 + 実幾何 r ベクトル）は既存実装のまま非構造 HEXA_8（直交・せん断・曲がり）で
全成分有限・正圧力を満たし、均一流不動点も機械精度で成立した。製品側の MUSCL 変更は不要だった。
finite 系は線形 ramp 状態（rho = 1.225 + 0.05x、u = 100 + 5x、p = 101325 + 500x）で検査し、
全セル体積正も同時に確認している。

### 検証（HEAD `4f150e0`）

- `bash programs/tools/scripts/build.sh`: 成功。
- `uvx --from cmake ctest --test-dir build --output-on-failure`: **17/17 PASS**（gate 11 + verification 5 + perf 1。
  `s6_unstructured_recon_gate` を追加し 16 → 17）。
- `./build/flat_plate_main --steps 5 --nx 8 --ny 6`: `recon=upwind4`（構造メッシュの自動既定が従来どおり）。
  `--recon muscl2` / `--recon bogus`（invalid 表示）の明示指定も従来どおり動作。
- `bash programs/tools/scripts/test_python.sh -q`: **130 passed / 3 failed**。3 件は既知の
  `programs/tools/test_checksums_format.py`（`datasets/CHECKSUMS.sha256` がリンク先に存在しないための
  失敗で、本変更・Git 管理対象外データの欠損。5.15.x 記録時点でも同じ既知失敗）。
- 混入走査（変更ファイル対象の grep）: 0 件。

### 次（v2・未実装）

Line-SGS の線検出緩和（設計 §7.5: 壁法線方向の鎖ベース検出、col=0=最下流、y_slot=0=壁最寄り、
検出失敗時の Block-Jacobi フォールバック維持）は v1 完了後に別承認・別計画で着手する。
## 2026-11-25: 外部照合への対応（μ_t/μ の誤記と CSV の時点混在を特定）

`docs/s6_coupled_convergence_consult_20261124.md` を外部へ送ったところ、コード照合の回答が返った。
指摘は (a) 依頼文の再現コマンドが照合対象コミットに存在しない、(b) 平均流の既定再構成は
`muscl2` ではなく `upwind4`、(c) 報告された「μ_t/μ ≤ 1e-3」は同一セルの恒等式
`μ_t/μ_mol = χ⁴/(χ³+c_v1³)` と両立しない、の 3 点。指示された順序（版の特定 → 峰 1 セルの照合 →
収束の遅さは別系統）で調査し、(c) は**こちらの誤記**だと確定した。

### 5.16.1 実測版の特定

| 項目 | 実測結果 |
|---|---|
| `--wall-law-out` 導入コミット | `5f72013`（2026-11-24T18:00:18+09:00）。照合対象の `976f75d` には**存在しない**（外部の指摘どおり） |
| CSV 生成時刻 | 17:14〜17:53 JST ＝ `5f72013` の**直前**。実測ビルドは `0b4de4b`（14:10 JST）＋ 未コミット差分で、その差分は `5f72013` としてコミット済み |
| 再現性 | 現 `Qwen`（`368241e`）で sa_base を再実行 → `transport_l2=0.0010171753`、`mean_final_res=9889.468`、`clip_total=96/1`、`mu_t_max=5.7249265e-06` が**元の実測とビット一致**。版の同一性を確認 |
| 平均流の既定再構成 | `flat_plate_main` の `recon_mode` 既定は **`upwind4`**（`Upwind4Reconstructor`＝4次片側増分式＋接触不連続センサ）。依頼文に書いた MUSCL2+VK は誤り。`sa_base.json` にも `"recon":"upwind4"` と記録されていた |

### 5.16.2 「μ_t/μ ≤ 1e-3」の発生源（単位の誤読）

stdout の診断 `mu_t_max` は**次元付き Pa·s** であり、比ではない。

| 実行 | stdout の `mu_t_max`（Pa·s） | `/μ_mol` した比 | CSV の最大比 |
|---|---|---|---|
| sa_base | 5.7249265e-06 | **0.31805** | 3.180515e-01 |
| sa_long | 2.195401e-05 | **1.2197** | 1.219667e+00 |
| sa_t200 | 4.6239385e-05 | **2.5689** | 2.568855e+00 |

`mu_t_max` の値そのものが 1e-3 未満だったため、これを比と誤読したのが発生源である。
**実際の μ_t/μ は 0.32〜2.57 で、2 桁の誤りだった。** 再発防止として stdout と JSON に
無次元の `mu_t_ratio_max` を追加した。

### 5.16.3 恒等式の検査と CSV の時点混在

壁則 CSV は `mu_t` を `ViscousTerm::mu_t()`（**直前の平均流評価でキャッシュ**）、`nu_hat` を
`TurbField::scalar(0)`（**最後の輸送更新後**）から書いており、同じ行でも評価時点が違った。
出力時点で閉包を再評価した `mu_t_sync` と `chi` を列追加して検証した（sa_base 相当を再実行）。

| 比較対象 | 恒等式 `μ_t = μ_mol·χ⁴/(χ³+c_v1³)` との相対誤差（全 46080 セル） |
|---|---|
| `mu_t`（キャッシュ） | 最大 **9.415e-02**（cell_id 2615、χ=3.098） |
| `mu_t_sync`（出力時点再評価） | 最大 **1.278e-15**（機械精度） |

`mu_t_sync` が機械精度で一致し、`mu_t` だけが外れるため、閉包・定数・流束受け渡しは正しく、
**不一致は CSV の時点混在**である。外側ループは「平均流 run（ν̂ は凍結）→ 輸送更新」の順で、
最後の輸送更新後に平均流を解き直さないため、最終状態は ν̂⁽ᴷ⁾ と μ_t⁽ᴷ⁻¹⁾ が混在する。
緩結合（Gauss-Seidel）としては各外側反復内で自己整合なので、**計算結果は無効にならない**
（外部指示 3.4 の「CSV だけの不具合」に該当）。

### 5.16.4 訂正後の物理量（sa_base・同期値）

| 量 | 値 |
|---|---|
| μ_t/μ の全領域最大 | **0.340**（x=0.0100、y+=18.0、χ=3.41） |
| 最下流列 x=0.3028 の境界層内 | 0.14〜0.21（峰 0.300 @ y+=18.7） |
| 壁第一セル（y+≈0.5） | χ=0.198、μ_t/μ ≈ 0 |
| 境界層内の χ | 2.7〜3.0（入口値 3 からほぼ育たない） |
| `f_v1(χ=3)` | 0.070（「事実上ゼロ」ではない） |

**結論の修正**: 「乱流が弱く対数領域が形成されない」という定性的方向は変わらないが、
根拠は「μ_t が無視できる」ではなく「**χ が入口値 3 にとどまり、平衡境界層なら対数層で
O(10〜50) になる μ_t/μ が 0.2〜0.3 しかない**」に置き換える。次は外部指示 §6（凍結平均流で
SA の離散収支を複数 x 断面で調べる）と §7（生残差を 3 時点で記録）に進む。

### 5.16.5 変更と検査

- `programs/main/flat_plate_main.cpp`: 壁則 CSV へ `chi` と `mu_t_sync` を追加（既存列は不変）、
  stdout と JSON へ `mu_t_ratio_max`、JSON へ `cfl` と `transport_steps_per_outer` を追加
  （再現に必要な実行条件が JSON に無かったため）
- 検査: `ctest` 16/16、Gate 3 本 ALL PASS、`test_python.sh` は既知 3 件のみ、
  層流既定 stdout は基準ファイルとビット一致、混入走査 0 件

## 2026-11-25: 外部指示 §7 — 平均流生残差を 3 時点で測り、停滞の主因を切り分け

外部指示 §7 は「生残差（正規化前の値）を平均流更新前／平均流更新後・SA 更新前／SA 更新後の
3 時点で記録し、平均流更新後に残差が下がらないなら平均流ソルバ側、SA 更新後に悪化するなら
μ_t との結合の問題」という判別法だった。閾値は一切変えていない。

### 5.17.1 実装

- `Solver::evaluate_residual_l2(const StateField&)`: 状態を進めずに `eq_.evaluate` →
  `ws_.l2_norm` で生残差 ||R||_2 を返す診断用アクセサ
- `OuterControl::residual_probe`（既定 false）と `CoupledReport::residual_probes`
  （`OuterResidualProbe{iteration, before_mean, after_mean, after_transport}`）
- `flat_plate_main --residual-probe` で JSON へ `residual_probes` を出力

`evaluate` は μ_t を現在の ν̂ から再計算するので、`after_transport` は新しい ν̂ に対する
平均流残差になる。既定（フラグ off）の経路は 1 命令も増えない。

### 5.17.2 probe が解を乱さないことの確認

sa_base と同一条件（96×480・steps 200・outer 20・transport 20・cfl 8）で off / on を比較した。

| 量 | off | on | 判定 |
|---|---|---|---|
| `transport_l2_history`（20 本） | — | — | **ビット一致** |
| `transport_l2` | 0.0010171752674620615 | 同左 | 一致 |
| `mean_initial_res` / `mean_final_res` | 10402.538249082154 / 9889.467993487016 | 同左 | 一致 |
| `mu_t_ratio_max` | 0.3180514719790262 | **0.3398944556702437** | 意図的な相違 |

`mu_t_ratio_max` だけが違う。これは最後の probe 評価が μ_t を**最終 ν̂ で再計算**するためで、
5.16.3 の時点混在が解消された値である（0.33989 は CSV の `mu_t_sync` 最大比 0.3399 と一致）。
probe on 時は μ_t 診断が時点一致になる、と README 的に覚えておく。

### 5.17.3 実測（sa_base・outer 20 反復）

`mean内低減` = after_mean / before_mean（1 外側あたりの 200 step でどれだけ生残差が下がるか）。
`SA後の比` = after_transport / after_mean（輸送更新が残差に与える影響）。

| iter | before_mean | after_mean | after_transport | mean内低減 | SA後の比 |
|---|---|---|---|---|---|
| 1 | 1.165578e+05 | 8.854333e+04 | 8.682407e+04 | 0.7597 | 0.9806 |
| 2 | 8.682407e+04 | 5.092860e+04 | 5.089125e+04 | 0.5866 | 0.9993 |
| 3 | 5.089125e+04 | 3.751761e+04 | 3.750721e+04 | 0.7372 | 0.9997 |
| 5 | 3.188195e+04 | 2.762348e+04 | 2.762486e+04 | 0.8664 | 1.0000 |
| 10 | 1.852538e+04 | 1.714105e+04 | 1.714773e+04 | 0.9253 | 1.0004 |
| 15 | 1.328078e+04 | 1.263752e+04 | 1.264456e+04 | 0.9516 | 1.0006 |
| 20 | 1.040254e+04 | 9.889468e+03 | 9.896546e+03 | 0.9507 | 1.0007 |

`before_mean[k]` と `after_transport[k−1]` は全反復で一致し、probe 自体の整合も確認した。

### 5.17.4 判定

- **SA 更新は残差を悪化させていない**（最大でも +0.07 %、序盤はむしろ 2 % 下げる）。
  「μ_t との結合が停滞の原因」という仮説は**このケースでは棄却**される。
- **平均流 run 内の低下が遅い**。200 step で 4.9 %（iter 20）しか下がらず、低下率は外側が進むほど
  0.76 → 0.95 と悪化している。外部判別の「平均流更新後に残差が下がらない」に該当し、
  **停滞の主因は平均流ソルバ側**（定常収束の速率）である。
- したがって 5b の製品変更は block-coupled 化より先に、**平均流の定常収束速率**を扱うべき。
  sa_long（1 実行 20000 step）で残差比 0.0188 という実測があり、step あたり換算で約 0.9998 と
  低速なのは同じ傾向。次は生残差がどのセル・どの境界に集中しているかをみる。

### 5.17.5 検査

`ctest` 16/16、Gate 3 本（scalar_recon 20 / turb_transport 22 / sa 16）ALL PASS、
層流既定 stdout は基準ファイルとビット一致、clang-tidy 変更 3 ファイル 0 件、混入走査 0 件。

## 2026-11-25: 外部指示 §6 — 凍結平均流での SA 離散収支（ν̂ が育たない原因）

`--sa-balance-out` を追加し、連成終了後の状態（平均流は解き直さない）で
SA 輸送の 1 セルあたり離散収支を項別に出力した。ケースは sa_base と同一
（96×480・steps 200・outer 20・transport 20・cfl 8・入口 ν̂=3ν）。
出力は `results/S6/wall_law/sa_base_balance.csv`（46080 行）。

### 5.18.1 実装と自己検証

- `TransportSource::evaluate_terms()` / `SaModel::evaluate_terms()`: 生成・f_t2・勾配・破壊・
  Λ・Ŝ・r・f_v1・f_v2・f_t2・f_w を返す。**`evaluate()` はこの結果から
  `s_out = production + ft2 + grad`、`d_implicit = lambda` を組み立てる**（二重実装を避ける）。
  リファクタ前後で sa_base の `transport_l2_history` 20 本・全スカラー・`residual_probes` まで
  **ビット一致**を確認（式と丸め順は不変）
- `ScalarTransport::cell_balance()`: 面流束を対流（`conv_o·φ_o + conv_e·other + ΔF`）と
  拡散（`diff·(φ_o − other)`）へ分離し、owner + / neighbour −active でセルへ配分。
  `convection + diffusion + source_implicit − source_explicit` と `residual_cells()` の
  総残差の相対差は **全 46080 セルで 0.000e+00**

### 5.18.2 仮説の判定

| 外部が挙げた仮説 | 実測による判定 |
|---|---|
| 壁距離の誤り | **棄却**。`d/y` の 1 からの偏差は全 46080 セルで **0.0000**（機械精度で d ≡ y） |
| S̃ の制限が効きすぎ | **該当せず**（上限 r=10 に触れていない。実測 r ≤ 0.98）。ただし S̃ の中身が主因（5.18.3） |
| 境界条件 | **主因の一部**。入口 ν̂=3ν が壁近傍で消滅させられる（5.18.3） |
| 解像度不足 | このケースでは主因でない。壁第一セル y+=0.50、対数層相当 y+>30 に 100 行以上ある |

### 5.18.3 収支の実測（単位体積あたり）

入口近傍 x=−0.07018 の壁第一セル（d=3.036e-6 m）:

| 量 | 値 |
|---|---|
| Ω（渦度） | **9.97 s⁻¹**（一様流なので物理的にほぼ零） |
| ν̂·f_v2/(κ²d²) | **−8.446e+06 s⁻¹** |
| Ŝ = Ω + 上の項 | **−8.446e+06 s⁻¹**（Ω の 85 万倍が f_v2 項） |
| 生成 P | **−17.88**（負＝ν̂ を破壊） |
| 破壊 D | 0（Ŝ ≤ 0 で active=0 → r=0 → f_w=0） |

下流 x=+0.30279 の壁第一セル: Ω = 4.273e+05、ν̂f_v2/(κ²d²) = +1.574e+06、Ŝ = 2.001e+06、
P = −0.146、D = 3.101、s_net = P+f_t2+grad−D = **−1.394**。
同列 y=3.946e-5（y+≈8.5）では **P = 0.8928、D = 0.8910（P/D = 1.002）** で局所平衡。

**対流は完全に無視できる**（壁近傍で |convection| ~1e-14〜1e-12、|diffusion| ~1e-8。
セル体積 ≈2.4e-8 m³ で割ると conv/V ~4e-5 に対し s_net ~1 で **4 桁差**）。
実際 ν̂ プロファイルは x に依存しない（χ の 9 行目の値が x=0.018 / 0.114 / 0.303 で
2.545 / 2.557 / 2.557）。**SA は局所の拡散–源バランスだけで決まっており、
流れ方向の発達が起きていない。**

### 5.18.4 対数層に届かない定量的理由

最下流列で ν̂/(u_τ d) をみると（u_τ = 2.547 m/s）、

| y+ | 0.50 | 2.52 | 7.57 | 14.6 | 29.8 | 60.2 | 119.8 | 250.2 | 502.7 | 1001.6 |
|---|---|---|---|---|---|---|---|---|---|---|
| ν̂/(u_τ d) | 0.393 | 0.380 | 0.313 | 0.219 | 0.099 | 0.047 | 0.025 | 0.012 | 0.0058 | 0.0030 |
| χ = ν̂/ν | 0.198 | 0.958 | 2.366 | 3.206 | 2.946 | 2.807 | 2.960 | 2.991 | 2.939 | 2.969 |

対数層では ν̂ = O(u_τ d)、すなわち χ ≈ y+ が期待値だが、**χ は y+ > 30 で入口値 3 に張り付き、
ν̂/(u_τ d) は y+ とともに 1/d で減衰する**。ν̂ の供給源が入口値 3ν だけで、
壁近傍では Ŝ < 0 により消滅し、外側では平衡に達しないまま流される、という状態。

### 5.18.5 調査中に確認した 2 点（訂正・潜在不整合）

1. **`c_w1 = c_b1/κ² + (1+c_b2)/σ = 3.239` は正しい**。当初 c_b3=0.35 を使うべきと疑ったが、
   原典系（Wikipedia 掲載の SA 原定義・OpenFOAM 文書・複数の再現実装）はいずれも c_b2 を使い、
   c_b3 は k-ω SST / DDES 系の実在定数だった。**誤りとして報告しない**。
   `f_w = g[(1+c_w3⁶)/(g⁶+c_w3⁶)]^(1/6)`、`g = r + c_w2(r⁶−r)`、`S̃ = Ω + ν̂f_v2/(κ²d²)` も
   原定義どおりを実測で確認した（r=0.552 で f_w=0.396 が手計算と一致）。
2. **ρ スケールの潜在的不整合**（今回未修正）。対流は `mdot = ρ_f(u·n)A` を使うのに、
   拡散係数 `(ν+ν̂)/σ·A/δ` と源項 `V·s` は ρ を含まない。SA の原形は
   `∂ν̃/∂t + u_j∂ν̃/∂x_j = RHS`（ρ をどこにも入れない）で、密度を微分内へ入れる変種は
   原著者が非推奨としている。**実測では対流が他項より 4 桁小さいため本ケースへの影響は無い**が、
   MMS ハーネスは `analytic_terms()` の `t.conv = kRho*(u·∇)ν̂`（`sa_mms_verification.cpp:147`）で
   同じ規約を織り込んでいるため、**この不整合は MMS では検出できない**。検証の空白として記録する。

### 5.18.6 結論

ν̂ が境界層で平衡値に育たないのは、**ソルバの収束不足でも壁距離の誤りでもなく、
入口 ν̂=3ν が壁近傍で S̃<0（ν̂f_v2/(κ²d²) が Ω を 5〜6 桁上回る）により消滅し、
その後は拡散–源の局所平衡と入口値に張り付くため**である。対流が 4 桁小さいので、
流れ方向の発達（= 本来の境界層成長）がこの解には存在しない。
次章で扱うべきは「入口条件と S̃ の壁近挙動」であり、block-coupled 化ではない。

> **2026-11-25 訂正（5.19 節）**: 上記の測定対象だった平均流は、LUSGS の収束不足で
> 定常解に達していなかった（δ_99 が x に依存しない凍結状態）。したがって
> 「壁距離の誤りではない」「f_v2・c_w1 の実装は原典どおり」はコード照合なので有効だが、
> 「対流が他項より 4 桁小さい」「流れ方向の発達がこの解に存在しない」は
> **未収束状態の帰結である可能性**が残る。`--mean-solver newton` の収束解で
> 測り直すまで確定した結論として扱わない。

## 2026-11-25: 平均流が定常解に達しない原因 — LUSGS の収束速率（`--mean-solver` を追加）

### 5.19.1 動機

5.18 までの ν̂ が育たない原因の追跡は、いずれも「8000〜20000 step 回した後の平均流」に
対する測定だった。その平均流が定常解に達しているかを確認したところ達しておらず、
原因は物理でも境界条件でもなく **平均流の時間進行部品（LUSGS）の収束速率** であった。
本節はその切り分けと、交換用部品 `--mean-solver newton` の追加を記録する。

層流 96×480（cfl 32）で既に取れていた実測:

- δ_99 が x=0.05〜0.30 で 3.216e-4 m に張り付き、cf も 0.00506 で一定。
  Blasius は δ_99 が 6.88e-4→1.678e-3、cf が 0.00183→0.00075 と発達する。
- CFL を 32/64/128/256 と 8 倍に振っても δ_99 は 3.216→3.337e-4 m（+3.8 %）だけ。
- step を 2000→8000→20000 で残差比 0.12637→0.04430→0.02165、step あり低減率が
  0.99897→0.99981 と悪化（床）。

疑似時間刻みが足りないだけなら CFL を上げて動くはずで、CFL 非依存は進行部品自体が
進んでいないことを示唆する。

「床」が構造的な固定点なのか単なる収束不足なのかを、LUSGS を 100000 step（約 50 分）
まで延ばして解場ごと保存し、Blasius 参照（δ_99 = 5.0√(νx/U)、cf = 0.664/√Re_x）と
比較した。

| 実行（96×480・cfl 32・層流） | 残差比 | δ_99 @x=0.05→0.30 | cf/Blasius @x=0.05→0.30 |
|---|---|---|---|
| 8000 step | 0.04430 | 3.216e-4 → 3.216e-4（x に一定） | 2.75 → 6.66 |
| 100000 step | 0.004826 | 6.592e-4 → 1.131e-3（成長） | 1.010 → 1.875 |

100000 step では δ_99 が x と共に成長し始めるので、**解は Blasius へゆっくり近づいて
いるだけで、境界条件や離散が作る構造的な固定点ではない**。8000 step まで見えていた
「x に依存しない線形 Rayleigh 層」は、単に進行が追いついていない状態だった。
そこで **ソルバ機構・格子・境界条件・流束を固定し、時間進行部品だけを入れ替える**
分離実験を既存ハーネスで行った。

### 5.19.2 既存 Blasius 検証ハーネスでの分離（64×48・η 相似格子・SLAU・Re_L=199403）

`programs/tests/verification/blasius_verification.cpp` は S5 で Blasius 再現に合格した
構成（Newton-KGMRES + Line-SGS 前処理・SER・Eisenstat-Walker・線探索）をそのまま使い、
`--solver` だけ切り替えた。

| 実行 | step | 残差（初期→最終） | 残差比 | u の最大誤差 | cf の最大誤差 |
|---|---|---|---|---|---|
| 既定（newton） | 200 | 5843.28 → 0.0082917 | 1.419e-6 | 0.531 % | 2.269 % |
| `--solver lusgs` | 2000 | 1352.07 → 655.03 | 0.4845 | 46.9 % | 235 % |

同じ格子・境界条件・流束で、**LUSGS は 2000 step でも Blasius 解に届かない**
（u の最大誤差 46.9 %）。Newton は 200 step で残差を 6 桁下ろし、cf を 2.3 % まで寄せる。
「Blasius 平板が解けない」はソルバ機構・離散・境界条件の問題ではなく、LUSGS の
収束速率の問題に確定する。

付記: Newton 実行の初期残差 5843 は LUSGS 予備進行 200 step 後の値で、一様初期状態からの
残差は 1352 である（どちらも `Solver::run` の同じ残差ノルム定義）。同じ経路の
200 step 後の値なので、LUSGS は起動直後に残差を **上げる**（1352 → 5843）ことも読める。

### 5.19.3 `flat_plate_main` に `--mean-solver` を追加（実装）

平均流の時間進行部品を交換できるように `rans/time/integrator_factory.{hpp,cpp}` を新設し、
`flat_plate_main` の層流経路・SA 経路の部品組み立て 2 箇所（ループ外 1 回）で使うようにした。

- `make_time_integrator("lusgs")` → `LusgsIntegrator(omega=1)`（従来どおり）
- `make_time_integrator("newton")` → `NewtonKrylovIntegrator` + `LineSgsPreconditioner`
  （既定設定は S5 Blasius 検証で採用した構成と同じ）
- 既定は `lusgs` のまま据え置き。**既定経路の数値はビット一致**
  （`--nx 48 --ny 24 --steps 100` で `init_res=1076.598 final_res=30987.219` が
  2026-11-24 の記録と完全一致。標準出力には `mean_solver=lusgs` 欄が増えるのみ）
- 未知のモードは `ErrCode::InvalidParameter` で終了し、選択可能な値を列挙して表示する
- `--nk-warm N`（既定 200）: newton 選択時の LUSGS 予備進行 step 数。0 で無効

**Newton には LUSGS 予備進行が必須**であった。一様初期状態から直接 Newton を走らせると
線探索が全 step を却下して凍結する（24×16・同一条件の実測）:

| 実行（24×16・Roe・cfl 8） | 残差（初期→最終） | 残差比 |
|---|---|---|
| Newton のみ（`--nk-warm 0`） | 613.709 → 604.034 | 0.984 |
| LUSGS 200 step 予備進行 → Newton | 15200.9 → 3.0918 | 2.034e-4 |

S5 の Blasius 検証ハーネスが既定で `--warm 200` を持っていたのはこのためで、
同じレシピ（予備進行は常に LUSGS + LaminarModel）を `flat_plate_main` にも配った。
予備進行後の残差を `nk_warm_res` として標準出力と JSON に記録する（既定の層流経路では
欄自体を出さない）。

統合 Gate テスト `programs/tests/gates/s6_mean_solver_gate.cpp` を 1 本追加し、
① 部品選択の契約（型・Line-SGS 前処理の有無・既定が lusgs・未知モードは
InvalidParameter）、② 同一小問題で Newton 経路の残差が LUSGS 経路より 100 倍以上小さい、
③ Newton 経路が予備進行後から 2 桁以上下がる、④ 予備進行なし Newton は凍結する
（残差比 > 0.9）— を検査する。実測は ② 4.9e3 倍、③ 2.034e-4、④ 0.984 で PASS。

### 5.19.4 S6 と同一条件での対比（flat_plate_main・64×48・Roe・Riemann 遠方・cfl 8・Re_L=787650）

格子は 96×480 と同じ η 相似分布である（`flat_plate_main` は `eta` を渡さないが、
`FlatPlateGenerator` は空のとき `blasius_eta_nodes(ny)` を使う。96×480 では境界層内
Δy≈6.07e-6 m、全高 0.0243 m）。時間進行部品だけが差になるよう揃えた。

| 実行 | step | 残差（初期→最終） | 残差比 | δ_99 @x=0.05→0.30 | cf/Blasius @x=0.05→0.30 |
|---|---|---|---|---|---|
| `--mean-solver lusgs` | 2000 | 3045.079 → 2338.197 | 0.7679 | 6.143e-4 → 6.016e-4（ほぼ一定） | 2.52 → 6.17 |
| `--mean-solver newton` | 200 | 3045.079 → 0.054458 | 1.789e-5 | 7.136e-4 → 1.538e-3 | 0.998 → 1.057 |

Blasius 参照は δ_99 = 5.0√(νx/U)、cf = 0.664/√Re_x。Newton は 1/10 の step 数で残差を
4 桁下ろし、δ_99 が x と共に成長して Blasius に 3〜8 %、cf に 0.2〜5.7 % で一致する。
LUSGS は 2000 step でも δ_99 が x に依存せず（= 流れ方向の発達が解に存在しない）、
cf は 2.5〜6.2 倍に離れる。

### 5.19.5 自前比較スクリプトの cf 参照式の誤り（訂正）

`/tmp/opencode/s6acq/blasius_compare.py` は Blasius 参照を `cf = 0.332/√Re_x` としていたが、
これは C_f/2 の値で、局所 skin-friction は `cf = 0.664/√Re_x` が正しい。誤りのままでは
Newton 実行の cf 比が全測站 1.996→2.115 と「ちょうど 2 倍」になり、ソルバ側の 2 倍誤差と
見分けがつかない。5.19.4 の表は参照を 0.664 に修正後の実測である。

### 5.19.6 本番格子 96×480 の実測（Newton / LUSGS 100000 step）

同じ条件（Roe・Riemann 遠方・cfl 8・層流）で本番格子まで延ばした。Newton は
LUSGS 予備進行 200 step（`nk_warm_res`）の後に 200 step 進めている。

| 実行（96×480・46080 セル） | step | 残差（初期→最終） | 残差比 | δ_99 @x=0.05→0.30 | cf/Blasius @x=0.05→0.30 |
|---|---|---|---|---|---|
| `--mean-solver lusgs --cfl 32` | 100000 | 96293.853 → 464.73388 | 0.004826 | 6.592e-4 → 1.131e-3 | 1.010 → 1.875 |
| `--mean-solver newton`（予備進行 200） | 200 | 83803.254 → 1.2621317 | 1.506e-5 | 6.811e-4 → 1.518e-3 | 0.998 → 1.069 |

Newton の方が 1/500 の step 数で残差を 2 桁以上下回し、δ_99 は Blasius の
0.996〜0.909、cf は 0.998〜1.069 に収まる。LUSGS は 100000 step（約 50 分）でも
下流ほど cf が 1.9 倍に離れる。**5b で本番格子の平均流を解くときは Newton を使う**。

### 5.19.7 SA 連成への影響（本番格子 96×480 では ν̂ は育たない）

平均流を Newton に替えると SA スカラーが実際に育つかを、壁則 CSV
（`--wall-law-out`）の x≈0.299 断面で見た。

| 実行 | y+ 最小 | u_tau | μ_t/μ 最大 | χ = ν̂/ν @y+=10 / 100 / 1000 | ν̂/(u_tau·d) @y+=100 |
|---|---|---|---|---|---|
| `sa_base`（LUSGS・96×480） | 0.393 | 2.547 | 0.32 | 2.73 / 2.94 / 2.97 | 0.030 |
| `sa96_newton`（Newton・96×480） | 0.165 | 0.842 | 0.59 | 3.00 / 3.03 / 3.00 | 0.030 |
| `sa64_newton`（Newton・64×48） | 3.021 | 1.526 | **23.47** | 3.67 / **22.65** / 2.99 | 0.227 |

**本番格子では平均流を収束させても ν̂ は育たなかった**。`sa96_newton` は平均流が残差比
1.81e-4（83803.3 → 15.182）まで下がり `nk_warm_res` からの低下も 5.19.6 と同じ水準だが、
χ は y+ > 10 の全域で入口値 3 に張り付き、μ_t/μ は 0.59 までしか上がらない。
壁則は u+ が y+ ≈ 60 で U_inf に達して飽和し（対数領域は無い）、
cf = 9.0e-4 は層流 Blasius の 1.18 倍だった。

64×48 で見えた μ_t/μ = 23.5 の発展は**粗格子由来**である。64×48 は y+ 最小 3.02 で、
壁近傍の破壊項（c_w1 f_w (ν̂/d)²）が支配的な領域を解いていない。細かくすると
その領域が現れて ν̂ が削られ、μ_t が育たないため平均流も層流のままという
自己整合的な状態に落ちる。SA が自然遷移を予測しないことは既知で、
入口 ν̂ 比が低いと細格子ほど層流側に倒れる。

局所バランスの確認: 対数層の平衡値は production = destruction から
ν̂ ≈ (c_b1/c_w1)·u_tau·d/κ = 0.102·u_tau·d。`sa96_newton` の y+=100 では
ν̂/(u_tau·d) = 0.030 で平衡値 0.102 の 3 分の 1 なので、生成が破壊に勝って
ν̂ が育つはずの領域である。つまり「平衡値が低い」のではなく**輸送が釣合に届いていない**。
外側反復数（6）が足りない可能性と、入口 ν̂ 比（3.0）が遷移トリガとして足りない可能性を、
48×240（y+ 最小 0.33・コスト 1/4）で `--outer-iters 20` と `--turb-inlet-ratio 10 / 30` を
組み合わせて切り分けている。

### 5.19.8 入口 ν̂ 比が支配因で、比 30 で乱流解に乗った（48×240・Newton）

`--turb-inlet-ratio` を追加して 48×240（y+ 最小 0.33・11520 セル・step 150・Newton）で測った。
x≈0.301 断面の実測:

| 入口 ν̂/ν | 外側反復 | 平均流残差（最終） | transport_l2 | クリップ | μ_t/μ 最大 | cf | u_tau |
|---|---|---|---|---|---|---|---|
| 3（従来） | 6 | 15.182（96×480） | 3.30e-3 | 96 | 0.59 | 9.0e-4 | 0.842 |
| 10 | 6 | 0.0451 | 4.31e-3 | 40 | 13.04 | 2.27e-3 | 1.335 |
| 30 | 6 | 4.220 | 7.39e-2 | 151 | **48.97** | **4.31e-3** | 1.837 |

層流 Blasius の cf = 7.54e-4、乱流経験式（Schlichting・1/7 乗）の cf = 3.9e-4 に対して、
**比 30 の cf = 4.31e-3 は乱流側の値と 10 % 以内に収まる**。比 3 の 9.0e-4 は層流側の値に近く、
比 10 はその中間だった。つまり入口 ν̂ 比が解を層流枝と乱流枝のどちらに乗せるかを決めており、
**SA が自然遷移を予測しないことの直接の現れ**である。

u+–y+ は比 30 で初めて対数則の傾きに近づく（48×240・x≈0.301）:

| y+ | 15.3 | 29.8 | 60.4 | 120.1 | 299.7 | 809.5 |
|---|---|---|---|---|---|---|
| u+（比 30） | 9.35 | 11.05 | 12.47 | 14.25 | 18.31 | 21.63 |
| ln(y+)/0.41+5 | 11.65 | 13.28 | 15.00 | 16.68 | 18.91 | 21.33 |
| 差 | −2.30 | −2.24 | −2.53 | −2.43 | −0.60 | +0.30 |

30≤y+≤300 の 162 点あてはめで見かけの κ = 0.308（真値 0.41 の 75 %）、最大偏差 0.892。
外側（y+ ≈ 800）は対数則に 0.3 以内で載るが、内側（y+ 15〜120）は −2.4 ほど下にずれる。
**対数則の適合としてはまだ不合格**で、考えうる原因は (a) 48×240 の格子分解能、
(b) 連成の未収束（transport_l2 = 7.4e-2・クリップ 151）、(c) 入口比 30 という外乱レベル自体が
作る過渡、の 3 つ。切り分けは 96×480（y+ 最小 0.165）での実測を待つ。

比 10 は μ_t/μ = 13 まで育つが u+ プロファイルが過ちにぶく（y+=302 で u+ = 29.3、
対数則 +10.3）。比 30 のほうが乱流として整合的で、**入口比は「大きくすればよい」では
ない**（輸送の収束が悪化しクリップも増える）。

### 5.19.9 判定

- **「平均流が定常解に達していない」は確定**。原因は **LUSGS（前進・後退 1 スイープ、
  残差平滑化・multigrid・Newton 無し）の収束速率**。
- 棄却した仮説: 境界条件の構造的固定点（Newton は同じ境界条件で Blasius に一致）、
  格子の y 分布（両実行で同一）、SA 結合（層流のみでも同じ床に沈む）、
  疑似時間刻みの不足（CFL 8 倍で δ_99 は +3.8 %）。
- **5.18 の結論は留保付きに格下げ**する。5.18 の項別収支は LUSGS が凍結させた未収束の
  平均流に対する測定であり、「対流が他項より 4 桁小さい」「流れ方向の発達が解に存在しない」
  は未収束状態の性質である可能性が残る。収束解での測り直しを 5b の前提に含める。
- 平均流については 5b は `--mean-solver newton`（LUSGS 予備進行 200 step 付き）で
  着手できる。ただし **SA 側は入口 ν̂/ν = 3 のままでは本番格子で育たない**（5.19.7）。
  平均流の収束は必要条件だったが十分ではなかった。
- ν̂ が育たない支配因は**入口 ν̂ 比**（5.19.8）。比 30 で乱流枝に乗り、cf は乱流経験式の
  10 % 以内、見かけの κ = 0.308 まで近づく。ただしこれは**ケース定義の変更**で、
  5b.2 の判定に入る前に人間の判断を要する（入口乱れレベルの定義は設計書 D6/D7 の未決事項
  とも接続する）。対数則の適合自体は、格子分解能・連成収束・入口過渡の切り分けが
  残っており、現時点では不合格のままとする。

### 5.19.10 再現コマンド

```bash
bash programs/tools/scripts/build.sh
uvx --from cmake ctest --test-dir build            # 17/17（s6_mean_solver_gate 含む）
./build/s6_mean_solver_gate                        # 単体（約 43 s）

# 既定経路が従来とビット一致することの確認（2026-11-24 記録と同じ値が出る）
./build/flat_plate_main --nx 48 --ny 24 --steps 100
#   init_res=1076.598 final_res=30987.219

# 5.19.4 の対比（64×48・各 3 分程度）
./build/flat_plate_main --nx 64 --ny 48 --steps 2000 --field-out /tmp/fp_lam_lusgs
./build/flat_plate_main --nx 64 --ny 48 --steps 200 --mean-solver newton --field-out /tmp/fp_lam_newton

# 5.19.6 の本番格子（Newton 約 15 分、LUSGS 100000 step は約 50 分）
./build/flat_plate_main --nx 96 --ny 480 --steps 200 --mean-solver newton --field-out /tmp/lam96_newton
./build/flat_plate_main --nx 96 --ny 480 --steps 100000 --cfl 32 --field-out /tmp/lam_100k

# 予備進行の凍結（24×16・1 分程度）
./build/flat_plate_main --nx 24 --ny 16 --steps 200 --mean-solver newton --nk-warm 0
#   init_res=613.70919 final_res=604.0341（残差比 0.984）
./build/flat_plate_main --nx 24 --ny 16 --steps 200 --mean-solver newton
#   nk_warm_res=15200.888 final_res=3.0917964（残差比 2.034e-4）

# 5.19.7 の壁則（64×48・約 13 分）
./build/flat_plate_main --nx 64 --ny 48 --turb sa --mean-solver newton \
  --steps 150 --outer-iters 6 --wall-law-out /tmp/sa64_newton_walllaw.csv

# 5.19.7 本番格子の SA 連成（96×480・約 1 時間 50 分）
./build/flat_plate_main --nx 96 --ny 480 --turb sa --mean-solver newton \
  --steps 150 --outer-iters 6 --wall-law-out /tmp/sa96_newton_walllaw.csv

# 5.19.8 の入口 ν̂ 比の切り分け（48×240・outer 6 で約 28 分）
for r in 3 10 30; do
  ./build/flat_plate_main --nx 48 --ny 240 --turb sa --mean-solver newton \
    --steps 150 --outer-iters 6 --turb-inlet-ratio $r --wall-law-out /tmp/r$r.csv
done
```

δ_99・cf の Blasius 比較と壁則のあてはめは `/tmp/opencode/s6acq/blasius_compare.py`
（`--field-out` の `.rsfld` を読む）と `walllaw_eval.py`（`--wall-law-out` の CSV を読む）で、
参照式は δ_99 = 5.0√(νx/U)、cf = 0.664/√Re_x、対数則 u+ = ln(y+)/0.41 + 5。
両スクリプトは作業用ディレクトリのものでリポジトリには入れていない。

---

## 5b.1 NS + SA 連成 MMS の実装と 3 格子実測（2026-12-08）

### 実装概要
- 設計 `docs/superpowers/specs/2026-11-25-s6-5b-coupled-mms-design.md` に従い、`programs/tests/verification/sa_coupled_mms_verification.cpp` を新設し、ctest に `sa_coupled_mms_verification_quick`（16²/32²）を登録した。
- 多項式製造解（$[0,1]^2$、無次元ガス $\gamma=1.4, R=1.0, Pr=0.72, \mu_{\mathrm{mol}}=0.004$、$\psi = 0.15(x^3+y^3) + 0.12 x^2 y^2 - 0.25(x+y)$ により $\nabla\cdot\mathbf{u}=0$ かつ $u,v$ 符号反転、$\rho, T$ は 2 次多項式、$\tilde\nu$ は段階 1 同形）で $\mu_t/\mu_{\mathrm{mol}} \in [24, 50]$ とし、$\mu_t/\kappa_t$ のフィードバックを強く効かせた。
- 解析源項は有限差分と照合し `analytic_source_fd_err = 2.99286e-10`（機械精度水準）を確認。境界はテスト局所 `MmsDirichletBc` と `ShiftDirichletBc`（製品コード不変）。進行は製品経路 `Solver` + `make_time_integrator("newton")` + `ScalarTransport` + `CoupledSolver`。

### 3 格子実測（`results/S6/mms_coupled.json`・`verdict = "report_only"`）

| 格子 | 外側 | mean_res（初→終） | turb_res（初→終） | clip | $E_{L2}(\rho)$ | $E_{L2}(u)$ | $E_{L2}(v)$ | $E_{L2}(T)$ | $E_{L2}(\tilde\nu)$ |
|---|---|---|---|---|---|---|---|---|---|
| 32² | 8 | 24.54 → 5.68e-10 | 5.85e-2 → 1.98e-11 | 0 | 1.926e-3 | 7.392e-4 | 3.076e-4 | 3.325e-5 | 1.740e-4 |
| 64² | 10 | 67.12 → 1.24e-12 | 6.08e-2 → 3.88e-14 | 0 | 8.226e-4 | 2.629e-4 | 1.115e-4 | 1.141e-5 | 8.976e-5 |
| 128² | 10 | 186.6 → 1.33e-08 | 6.53e-2 → 6.63e-10 | 0 | 3.553e-4 | 9.961e-5 | 4.537e-5 | 4.989e-6 | 4.590e-5 |

- 観測収束次数 $p_{\mathrm{obs}}$（全セル $L_2$ / 内部 2 層除外 $L_{2,\mathrm{int}}$）:
  - 32→64: $\rho = 1.227 / 0.972$, $u = 1.492 / 1.507$, $v = 1.464 / 1.405$, $T = 1.542 / 1.328$, $\tilde\nu = 0.955 / 0.749$
  - 64→128: $\rho = 1.211 / 0.869$, $u = 1.400 / 1.415$, $v = 1.297 / 1.282$, $T = 1.194 / 1.112$, $\tilde\nu = 0.968 / 0.860$
- 自己検証（$\mu_t = 0$ `LaminarModel` 比較・32²）: $E_{L2}(u) = 0.0568$（連成 $7.39\times10^{-4}$ の 77 倍）、$E_{L2}(T) = 0.0911$（連成 $3.32\times10^{-5}$ の 2740 倍）で $\mu_t/\kappa_t$ 経路の有効性を確認。反復感度（32² 2 倍反復）は `3.59e-9 <= 0.01`。
- 次数低下の要因切り分け（設計 §7 に沿う記録）:
  1. `ScalarTransport::prepare` は境界面で `neighbour = owner` のため、`rho_f, u_f, v_f` が面中心ではなくオーナーセル中心（境界から $h/2$ 内側）で評価される。段階 1 では $\rho$ 一定・$u=u(y)$・$v=v(x)$ で境界法線速度が面と一致していたため顕在化しなかったが、連成 MMS の空間変動 $(\rho, u, v)$ で $O(h)$ の境界質量流束誤差が現れ $p_{\mathrm{obs}}(\tilde\nu) \approx 0.97$ となる。
  2. 平均流 `MmsDirichletBc::apply_inviscid` の左側状態がセル中心値 `states[own]` のため境界面リーマン散逸に $O(h)$ 誤差が生じ、平均流 4 変数の次数を 1.2〜1.5 へ引き下げている。

---

## 6 章・7.1 $k$-$\omega$ SST 実装と `s6_sst_gate`（2026-12-08）

### 実装構成（Menter 1994 / TMR 命名 SSTm・`temp1sst.tex` Eq.(1)〜(39)）
- **`SstModel`**（`programs/include/rans/turb/sst_model.hpp`, `programs/src/turb/sst_model.cpp`）: `TurbulenceModel` と `MultiTransportSource` の両方を実装。
  - 定数: $\sigma_{k1}=0.85, \sigma_{\omega 1}=0.5, \beta_1=0.075, \sigma_{k2}=1.0, \sigma_{\omega 2}=0.856, \beta_2=0.0828, \beta^*=0.09, \kappa=0.41, a_1=0.31, Pr_t=0.90$、$\gamma_i = \beta_i/\beta^* - \sigma_{\omega i}\kappa^2/\sqrt{\beta^*}$、生成項リミッタ係数 20、$\mathrm{CD}_{k\omega}$ 下限 $10^{-20}$。
  - 閉包: $\mu_t = \rho a_1 k / \max(a_1\omega, \Omega F_2)$、$\kappa_t = c_p \mu_t / Pr_t$。壁距離 `WallDistanceField` を構築時に全定義検査して $F_1/F_2$ へ接続。
  - 生成項: TMR SSTm 規約に従い粘性せん断生成 $P = \mu_t[2 S_{ij}S_{ij} - \frac{2}{3}(\nabla\cdot\mathbf{u})^2]$ を 20 倍リミッタ $\tilde P_k = \min(P, 20\beta^*\rho\omega k)$ で制限し、$\omega$ 生成 $(\gamma/\nu_t)\tilde P_k = \gamma\rho\min(2 S_{ij}S_{ij}-\frac{2}{3}(\nabla\cdot\mathbf{u})^2,\; p_{\mathrm{cap}}/\mu_t)$ とすることで、圧縮域（$\nabla\cdot\mathbf{u}<0$）や微小 $\mu_t$ での $1/\mu_t$ 発散を防止。
  - 陰線形化: $k$ 破壊 $\Lambda_k = \beta^*\rho\omega$、$\omega$ 破壊＋負の交差拡散 $\Lambda_\omega = \beta\rho\omega + \max(-\mathrm{CD}, 0)/\omega$。増分量 LU-SGS の対角へは $\omega$ 破壊の厳密ヤコビアン $\partial(\beta\rho\omega^2)/\partial\omega = 2\beta\rho\omega$ に合わせて $2V\Lambda$ を加え、不動点 $R=0$ を変えずに過渡負値オーバーシュートを抑制。
  - 下限クリップ（1 種のみ）: $k \ge 0$、$\omega \ge \omega_{\mathrm{floor}}$（既定 `kMinOmega = 1e-10`、実スケール平板では $0.01\omega_\infty$ を指定して $1/\omega$ 交差拡散発散を防止）。
- **2 変数輸送拡張**（`scalar_transport.{hpp,cpp}`, `turb_bc.{hpp,cpp}`, `coupled_solver.cpp`）:
  - `MultiTransportSource` と `set_multi_source` / `set_bc(scalar_idx, bc)` を追加。既存の 1 変数 SA 経路は一切変更せずビット一致を維持。
  - `TurbInletFixedBc(value)` と `TurbWallOmegaBc(beta1)`（$\omega_{\mathrm{wall}} = 60\nu/(\beta_1 d_1^2)$、`temp1sst.tex` Eq.(36)）を追加。
  - `CoupledSolver` は 2 変数時に $k, \omega$ 残差のユークリッド合成を `transport_l2` に記録（1 変数 SA は `current[0]` とビット一致）。
- **入口条件の SA との対応（Task 6.4）**:
  - `flat_plate_main --turb sst` では TMR Eq.(23)-(24) に従い $\omega_\infty = 5 U_\infty / L$ とし、SA の入口渦粘性比 $\mu_{t,\infty}/\mu_\infty = \chi_\infty f_{v1}(\chi_\infty)$ に一致するよう $k_\infty = (\mu_{t,\infty}/\mu_\infty)\nu_\infty\omega_\infty$ と定義。
- **統合 Gate `s6_sst_gate`**（`programs/tests/gates/s6_sst_gate.cpp`・ctest 登録済）:
  - 7 ケース ALL PASS（Golden 定数・$F_1/F_2$/Bradshaw 制限、不正入力・未定義壁距離拒否、均一流適合性と閉包、生成項 20 倍リミッタと交差拡散符号別陰化、下限クリップと BC、$k\cdot\omega$ 両式の保存則収支の機械精度一致、NS+SST 連成スモーク）。
  - `flat_plate_main --turb sst --nx 32 --ny 24 --steps 20 --outer-iters 5` 実機スモーク: exit 0、`transport_l2=96.29`、全場有限（$k\in[8.20\times10^{-7}, 2.66\times10^{-3}]$、$\omega\in[426.2, 2.93\times10^5]$、$\mu_t/\mu_{\max}=0.212$）。

---

## 5b.2 ZPG 平板での収束 SA 連成壁則検証（2026-12-09）

### 実行条件と収束状況
- 再現コマンド:
  ```bash
  ./build/flat_plate_main --nx 48 --ny 240 --turb sa --mean-solver newton \
    --steps 80 --outer-iters 15 --transport-steps 40 --turb-inlet-ratio 30 \
    --wall-law-out results/S6/wall_law_5b2/sa48x240_r30_o15.csv \
    --out results/S6/wall_law_5b2/sa48x240_r30_o15.json
  ```
- 収束結果（`results/S6/wall_law_5b2/sa48x240_r30_o15.json`）:
  - 平均流残差: `nk_warm_res = 46708.3` → `mean_final_res = 0.04867`（約 6 桁低下）
  - 輸送残差: `0.1458` → `0.01921`（外側 15 反復で準定常域へ到達、`converged=false` は `transport_rel_tol=1e-3` 基準）
  - $\mu_t/\mu_{\max} = 44.92$（全場有限）

### 流れ方向の発達（48×240・全断面で $y^+_{\min} \le 1$）

| $x$ [m] | $y^+_{\min}$ | $u_\tau$ [m/s] | $C_f$ | $\mu_t/\mu_{\max}$ | $\chi_{\max}$ |
|---|---|---|---|---|---|
| 0.0201 | 0.880 | 2.222 | 6.309e-3 | 29.44 | 29.84 |
| 0.1163 | 0.749 | 1.892 | 4.573e-3 | 31.95 | 32.29 |
| 0.2126 | 0.695 | 1.754 | 3.928e-3 | 37.75 | 38.00 |
| 0.2928 | 0.668 | 1.686 | 3.629e-3 | 44.12 | 44.30 |
| 0.3008 | 0.665 | 1.679 | 3.599e-3 | 44.80 | 44.98 |

- 未収束 LUSGS で観察された「流れ方向の発達が起きない」現象は解消し、下流に向けて $\mu_t/\mu_{\max}$ が $29.4 \to 44.8$ へ単調成長し、$C_f$ は $6.31\times 10^{-3} \to 3.60\times 10^{-3}$ へ低下している。
- $x = 0.2928$（$Re_x = 7.57\times 10^5$）での $C_f = 3.629\times 10^{-3}$ は乱流経験式（Schlichting $3.950\times 10^{-3}$、White $3.957\times 10^{-3}$）と約 8 % 差で一致し、層流 Blasius（$7.634\times 10^{-4}$）の約 4.8 倍となった。

### $u^+$–$y^+$・$\tilde\nu$ 分布（$x = 0.2928$, `results/S6/wall_law_5b2/summary.json`）

| $y^+$ | $u^+$ | $\ln(y^+)/0.41+5$ | 差 | $\chi = \tilde\nu/\nu$ | $\mu_t/\mu$ | $\tilde\nu/(u_\tau d)$ |
|---|---|---|---|---|---|---|
| 0.67 | 0.668 | — | — | 0.27 | 0.00 | 0.4089 |
| 4.67 | 4.640 | — | — | 1.90 | 0.04 | 0.4062 |
| 10.02 | 8.926 | 10.620 | −1.694 | 3.97 | 0.59 | 0.3960 |
| 15.36 | 11.089 | 11.663 | −0.573 | 6.11 | 2.38 | 0.3978 |
| 30.06 | 13.342 | 13.300 | **+0.042** | 11.69 | 9.55 | 0.3888 |
| 59.46 | 15.133 | 14.964 | **+0.168** | 20.93 | 20.14 | 0.3520 |
| 119.63 | 17.142 | 16.669 | **+0.473** | 30.20 | 29.81 | 0.2524 |
| 297.24 | 20.776 | 18.889 | +1.886 | 42.70 | 42.51 | 0.1437 |
| 812.00 | 23.734 | 21.340 | +2.394 | 23.54 | 22.91 | 0.0290 |

- **粘性底層（$y^+ \le 5$）**: 最大相対誤差 $|u^+/y^+ - 1| = 0.0072$（0.72 % 以内で $u^+ = y^+$ に一致）。
- **対数層（$30 \le y^+ \le 150$、90 点）**: $y^+ = 30.1, 59.5, 119.6$ で $\ln(y^+)/0.41 + 5.0$ に対し $+0.042, +0.168, +0.473$、見かけの $\kappa = 0.3531$、最大偏差 $0.715$、平均偏差 $+0.327$。5.19.8（outer 6）で内側に見られた $-2.4$ の落ち込みは完全に解消した。
- **伴流域（$y^+ > 200$）**: 低 $Re_x \approx 7.6\times 10^5$ のため $y^+ \approx 200$ 以上で Coles の伴流が立ち上がり、$30 \le y^+ \le 300$（165 点）に広げると見かけの $\kappa = 0.3060$・最大偏差 $1.886$ となる。
- **$\tilde\nu$ 分布**: 粘性底層〜内対数層で $\tilde\nu/(u_\tau d) = 0.4089 \to 0.3888$ と SA 解析解 $\tilde\nu = \kappa u_\tau d$（$\kappa = 0.41$）に一致。
- **入口比 $\tilde\nu/\nu = 3$ vs $30$ の判断整理**:
  - SA（$f_{t2}$ 込み）は自然遷移を予測しないため、$Re_L = 7.88\times 10^5$ の低 Re 平板では入口比 3（`--turb-inlet-ratio 3.0`）だと細格子で層流枝に留まり（5.19.7）、比 30 で乱流枝へ遷移して定性一致する（5b.2）。
  - 既定値 `3.0`（TMR 標準の遠方値 $\tilde\nu_\infty/\nu_\infty = 3$〜$5$、ただし TMR VERIF/2DZP は $Re_L = 5\times 10^6$・SA-noft2 相当で高 Re）はそのまま維持し、本低 Re ケース（$Re_L = 7.88\times 10^5$）の 5b.2 検証条件として `--turb-inlet-ratio 30` を明記する。今後の TMR 2DZP 基準比較（8 章）では TMR 条件（$Re = 5\times 10^6$）に揃えることで入口比 3〜5 のまま乱流解が得られる見込み。

---

## 7.2 NS + $k$ + $\omega$（SST）連成 MMS 3 格子検証（2026-12-09）

### 実装概要
- `programs/tests/verification/sst_coupled_mms_verification.cpp` を新設し、`ctest` に `sst_coupled_mms_verification_quick`（16²/32²）を登録した。
- 多項式製造解（5b.1 と同一の $\psi, \rho, T, d$ に加え $k = 0.80 + 0.20x + 0.15y + 0.08(x^2+y^2)$、$\omega = 8.0 + 1.0x + 0.8y + 0.3(x^2+y^2)$）により全域で $a_1\omega > \Omega$（$\mu_t = \rho k/\omega$ が $C^\infty$ 滑らか、$\mu_t/\mu_{\mathrm{mol}}\in[25, 45]$）を満たす。
- 源項の有限差分照合は `analytic_source_fd_err = 2.77773e-10`。

### 3 格子実測（`results/S6/mms_sst_coupled.json`・`verdict = "report_only"`）

| 格子 | mean_res（初→終） | turb_res（初→終） | clip | $E_{L2}(\rho)$ | $E_{L2}(u)$ | $E_{L2}(v)$ | $E_{L2}(T)$ | $E_{L2}(k)$ | $E_{L2}(\omega)$ |
|---|---|---|---|---|---|---|---|---|---|
| 32² | 20.26 → 3.95e-6 | 0.539 → 2.10e-6 | 0 | 1.900e-3 | 8.006e-4 | 3.302e-4 | 8.425e-5 | 3.128e-3 | 4.661e-2 |
| 64² | 55.35 → 3.17e-6 | 0.444 → 1.08e-6 | 0 | 8.188e-4 | 2.894e-4 | 1.170e-4 | 4.108e-5 | 1.644e-3 | 2.511e-2 |
| 128² | 153.8 → 5.39e-5 | 0.382 → 2.39e-5 | 0 | 3.539e-4 | 1.103e-4 | 4.505e-5 | 2.019e-5 | 8.429e-4 | 1.313e-2 |

- **観測収束次数 $p_{\mathrm{obs}}$（全セル $L_2$ / 内部 2 層除外 $L_{2,\mathrm{int}}$）**:
  - 32→64: $\rho = 1.214/1.014,\; u = 1.468/1.483,\; v = 1.496/1.451,\; T = 1.036/1.071,\; k = 0.928/0.726,\; \omega = 0.892/0.695$
  - 64→128: $\rho = 1.210/0.936,\; u = 1.392/1.405,\; v = 1.377/1.364,\; T = 1.025/1.057,\; k = 0.964/0.857,\; \omega = 0.935/0.834$
- **自己検証**: $\mu_t=0$（`LaminarModel`）との比較（32²）で $E_{L2}(u)$ が 54 倍、$E_{L2}(T)$ が 1186 倍へ拡大。反復感度（32² の 2 倍反復）は `max_rel_change = 6.59e-4 <= 0.01`。次数傾向は 5b.1（SA 連成 MMS）と完全に一致しており、境界面 `mdot`・`MmsDirichletBc` のセル中心評価による $O(h)$ 境界誤差が支配的。
- 再現コマンド:
  ```bash
  ./build/sst_coupled_mms_verification --json results/S6/mms_sst_coupled.json
  ```

---

## 7.3・7.4 ZPG 平板での SST 連成壁則検証（2026-12-09）

### 実行条件（5b.2 SA と同一 48×240 格子・同一条件）
- 再現コマンド:
  ```bash
  ./build/flat_plate_main --nx 48 --ny 240 --turb sst --mean-solver newton \
    --steps 80 --outer-iters 15 --transport-steps 40 --turb-inlet-ratio 30 \
    --wall-law-out results/S6/wall_law_7_3/sst48x240_r30_o15.csv \
    --out results/S6/wall_law_7_3/sst48x240_r30_o15.json
  ```

### 実測結果と SA（5b.2）との比較（$x = 0.2928$, $Re_x = 7.57\times 10^5$）

| 項目 | SA（5b.2） | $k$-$\omega$ SST（7.3） | 備考 |
|---|---|---|---|
| 平均流残差（warm→final） | 46708.3 → **0.04867**（約 6 桁低下） | 46708.3 → **1457.93**（約 1.5 桁低下で停滞） | SST は $\omega$ 壁近傍剛性で未収束 |
| 輸送残差 `transport_l2` | `0.01921` | `6.117e5`（`3.09e5`〜`6.12e5` で振動） | `clip_total = 3` |
| $y^+_{\min}$ | `0.668`（全断面 $\le 1$） | `0.399`（平板部 $\le 1$） | 粘性底層分解能は充足 |
| $C_f$ | `3.629e-3`（Schlichting 差 8 %） | `1.296e-3`（層流 `7.634e-4` と SA の中間） | 境界層発達途中 |
| $\mu_t/\mu_{\max}$ | `44.12` | `29.13`（場全体 `29.82`） | 全場有限 |
| 粘性底層 $|u^+/y^+ - 1|$（$y^+ \le 5$） | `0.0072` | `0.0318` | 粘性底層は線形一致 |
| 内対数層（$30 \le y^+ \le 150$）見かけの $\kappa$ / 最大偏差 | `0.3531` / `0.715` | `0.0674` / `22.11` | 対数則未到達（収束不足） |

- **原因分析**: 壁面 $\omega_{\mathrm{wall}} = 60\nu/(\beta_1 d_1^2) \approx 2.86\times 10^7\text{ s}^{-1}$（$y^+\approx 0.4$）の強剛性に対し、1-sweep スカラー LU-SGS（`cfl=5.0`, 40 step/outer）では 15 外側反復内に $\omega$ 境界層が定常化せず、$\mu_t$ が反復ごとに変動して平均流 Newton を `1457.9` で停滞させた。

---

## 8 章 2D 交差検証・分離連成収束性評価・受入判定（2026-12-09）

### 8.1 確定 2D 形状・格子・公式参照基準
1. **VERIF/2DZP 平板（flatplate2d）**: 自作 48×240 構造格子（5b.2 SA vs 7.3 SST）。
2. **VERIF/2DB bump-in-channel（bump2d）**: TMR 最粗格子 `bump2d_4levdn.rmesh`（3,520 セル、PLOT3D + `.nmf` → `.rmesh` 変換）。`datasets/benchmarks/nasa_tmr/bump2d/SA/cfl3d_typical.inp` より公式参照面積・代表長は **`SREF = 1.5`, `CREF = 1.5`, `BREF = 1.0`**、$M=0.2, Re=3.0\times 10^6, L_{\mathrm{ref}}=1.0, T_\infty=300.0\text{ K}$ を確認。参照解は `force_convergence.dat`（SA）・`force_convergence_sst.dat`（SST）の `N=3520` 行。
3. **2DBFS backward facing step（backstep2d）**: TMR 最粗格子 `backstep2d_4levdn.rmesh`（4,992 セル）。$M=0.128, Re_H=36000, L_{\mathrm{ref}}=1.0, S_{\mathrm{ref}}=1.0$。参照は Driver & Seegmiller 実測再付着点 $x/H = 6.26 \pm 0.10$、CFL3D 参照 SA `6.066` / SST `6.543`。

### 8.2 同一格子・同一条件での SA vs SST 比較実測（`results/S6/cross_validation_2d.json`）

汎用 `.rmesh` ドライバ `programs/main/rmesh_rans_main.cpp` と集計スクリプト `programs/tools/scripts/s6_cross_validation.py` を新設し、同一条件（`--mean-solver newton --nk-warm 200 --steps 20 --outer-iters 5 --transport-steps 40`）で実行した。

#### bump2d（3,520 セル・$S_{\mathrm{ref}}=1.5$）

| ケース | $C_L$ | $C_D$ | $C_{Dp}$ | $C_{Dv}$ | $y^+_{\mathrm{avg}}$ | $\mu_t/\mu_{\max}$ | `mean_res` |
|---|---|---|---|---|---|---|---|
| **当方 SA** | **0.023857** | 0.020100 | 0.002717 | 0.017383 | 1.068 | 41.76 | `0 -> 0`（line-search 停止） |
| TMR SA CFL3D (`N=3520`) | 0.023497 | 0.004698 | 0.001485 | 0.003214 | — | — | 参照 |
| TMR SA FUN3D (`N=3520`) | 0.024155 | 0.004213 | 0.001102 | 0.003110 | — | — | 参照 |
| **当方 SST** | **0.024430** | 0.017568 | 0.002452 | 0.015116 | 0.950 | 53.28 | `54516.8 -> 41307.2` |
| TMR SST CFL3D (`N=3520`) | 0.023519 | 0.004562 | 0.001479 | 0.003083 | — | — | 参照 |
| TMR SST FUN3D (`N=3520`) | 0.025143 | 0.004056 | 0.001102 | 0.002954 | — | — | 参照 |

- **SA ⇔ SST モデル差**: $\Delta C_L = 2.40\%$、$\Delta C_D = 12.59\%$、$\Delta C_{Dp} = 9.73\%$、$\Delta C_{Dv} = 13.04\%$。
- 圧力支配の $C_L$ は SA・SST ともに TMR の CFL3D と FUN3D の**中間値**（SA: CFL3D 比 +1.5% / FUN3D 比 −1.2%、SST: CFL3D 比 +3.9% / FUN3D 比 −2.8%）に収まった。一方、粘性抗力 $C_{Dv}$ は非構造 Block-Jacobi 前処理の収束停滞により境界層が未発達のため TMR 比約 5 倍に留まる（SA 15 外側反復 `bump2d_sa_o15_s80.json` でも $C_L=0.023845, C_D=0.020066$ で同一水準）。

#### backstep2d（4,992 セル・$Re_H=36000$）

| ケース | $C_L$ | $C_D$ | $C_{Dp}$ | $C_{Dv}$ | $y^+_{\mathrm{avg}}$ | $\mu_t/\mu_{\max}$ | 再付着点 $x/H$ | `mean_res` |
|---|---|---|---|---|---|---|---|---|
| **当方 SA** | −0.2497 | 3.5956 | 0.6193 | 2.9763 | 2.810 | 1721.9 | `null`（未形成） | `8637.6 -> 8571.4` |
| **当方 SST** | −0.1733 | 3.6562 | 0.4511 | 3.2051 | 3.039 | 259.4 | `null`（未形成） | `5991.0 -> 5986.8` |
| 参照（Driver & Seegmiller / CFL3D） | — | — | — | — | — | — | 実測 `6.26±0.10` / SA `6.066` / SST `6.543` | 参照 |

- 非構造 Block-Jacobi 前処理での平均流収束不足により、段差後方の剥離再循環渦・符号反転 $C_f$ は未形成のまま停滞した。

### 8.3 分離連成の収束性評価と Escalate 方針の決定
- **3 ケース実測の総括**:
  1. **構造格子 + SA（48×240 平板）**: 構造 Line-SGS 前処理により約 6 桁低下（`46708 → 0.0487`）し、対数則・$C_f$・$\tilde\nu$ とも定性一致。
  2. **構造格子 + SST（48×240 平板）**: $\omega_{\mathrm{wall}} \sim 2.9\times 10^7$ の壁法線剛性に対しスカラー 1-sweep LU-SGS が追従できず `1457.9` で停滞。
  3. **非構造 `.rmesh`（bump2d / backstep2d）+ SA・SST**: `Mesh::structured == false` のため平均流 Newton が Block-Jacobi へフォールバックし、1〜1.5 桁低下で停滞（はく離未形成・$C_{Dv}$ 過大）。
- **決定した Escalate 方針（`陰処理範囲拡大 → 交差ヤコビアン → 6×6 化` の第 1 段階を採用）**:
  - 停滞の支配因は平均流⇔乱流の交差結合ではなく、**高アスペクト比壁法線方向の陰前処理不足**（非構造 Block-Jacobi フォールバックと $\omega$ スカラー 1-sweep LU-SGS）である。
  - したがって 6×6 / 7×7 一体化へ先走りせず、次段で **(1) 非構造格子対応 v2（壁法線鎖ベース Line-SGS・設計 §7.5）** と **(2) スカラー輸送の壁法線三重対角陰緩和（SST $\omega$ 対策）**、および高速化を優先実装する。

### 8.5 機械判定（`results/S6/acceptance.json`）と再現コマンド
- `python3 programs/tools/scripts/s6_cross_validation.py` により `results/S6/acceptance.json` を生成:
  - **6 PASS / 0 FAIL / 5 SKIP**（`all_required_pass = false`, `s6_pass_claimable = false`）。
  - PASS: `S6-WD-01`, `S6-WD-02`, `S6-WD-03`, `S6-MMS-01`, `S6-GATE-SA`, `S6-GATE-SST`。
  - SKIP（未達・未承認を正直に維持）: `S6-MMS-02`, `S6-MMS-03`（criteria 未設定 `report_only`）、`S6-FP-01`, `S6-BUMP-01`, `S6-BS-01`（単一粗格子・非構造前処理未収束・`reattach_vs_same_model_ref_abs_tol` 未承認のため `[comparison_protocol]` 未達）。
- 再現コマンド:
  ```bash
  bash programs/tools/scripts/build.sh
  uvx --from cmake ctest --test-dir build --output-on-failure  # 21/21 PASS
  ./build/rmesh_rans_main --mesh results/S6/mesh/bump2d_4levdn.rmesh --turb sa \
    --mean-solver newton --nk-warm 200 --steps 20 --outer-iters 5 --transport-steps 40 \
    --mach 0.2 --re 3e6 --lref 1.0 --sref 1.5 --tinf 300.0 \
    --out results/S6/cross_val/bump2d_sa.json --wall-csv results/S6/cross_val/bump2d_sa_wall.csv
  ./build/rmesh_rans_main --mesh results/S6/mesh/bump2d_4levdn.rmesh --turb sst \
    --mean-solver newton --nk-warm 200 --steps 20 --outer-iters 5 --transport-steps 40 \
    --mach 0.2 --re 3e6 --lref 1.0 --sref 1.5 --tinf 300.0 \
    --out results/S6/cross_val/bump2d_sst.json --wall-csv results/S6/cross_val/bump2d_sst_wall.csv
  ./build/rmesh_rans_main --mesh results/S6/mesh/backstep2d_4levdn.rmesh --turb sa \
    --mean-solver newton --nk-warm 200 --steps 20 --outer-iters 5 --transport-steps 40 \
    --mach 0.128 --re 36000 --lref 1.0 --sref 1.0 --tinf 300.0 \
    --out results/S6/cross_val/backstep2d_sa.json --wall-csv results/S6/cross_val/backstep2d_sa_wall.csv
  ./build/rmesh_rans_main --mesh results/S6/mesh/backstep2d_4levdn.rmesh --turb sst \
    --mean-solver newton --nk-warm 200 --steps 20 --outer-iters 5 --transport-steps 40 \
    --mach 0.128 --re 36000 --lref 1.0 --sref 1.0 --tinf 300.0 \
    --out results/S6/cross_val/backstep2d_sst.json --wall-csv results/S6/cross_val/backstep2d_sst_wall.csv
  python3 programs/tools/scripts/s6_cross_validation.py
  ```

---

## 8.6 非構造格子対応 v2（壁法線鎖 Line-SGS ＋ スカラー壁法線三重対角陰緩和）と再測定（2026-12-09）

### 実装概要（設計書 `2026-11-26-unstructured-mesh-support-design.md` §6.5 / §7.5）
1. **平均流 `LineSgsPreconditioner` v2**（`line_sgs_preconditioner.{hpp,cpp}`）:
   - `ensure_line_cache()` を非周期内面の壁法線面（$|n_y|>|n_x|, |n_y|\ge |n_z|$）からの単純鎖抽出へ置き換え、可変長列も扱える CSR（`col_offsets_`, `col_cells_`, `cell_col_`, `cell_y_slot_`）へ移行。
   - 構造格子（x-fast 矩形）は `uniform_x_fast_` 経路で既存 S5/Blasius 演算順とビット一致を維持し、曲壁（`bump2d`）・段差マルチブロック（`backstep2d`）の非構造 `.rmesh` で壁法線 Block-Thomas + 主流 Line-SGS を自動適用。分岐・閉鎖ループ（O グリッド等）は `block_jacobi_fallback` を維持。
2. **スカラー輸送 `ScalarLineSgs::solve_line`**（`scalar_line_sgs.{hpp,cpp}`, `scalar_transport.{hpp,cpp}`）:
   - 同一の壁法線鎖から各列の厳密なスカラー三重対角系を Thomas 直接法＋列対称 Gauss-Seidel（増分量形、残差零ならビット一致不動点）で解く `solve_line` を追加。既存の点ベース `solve` は不変。
   - `ScalarTransportSpec::line_implicit`（既定 `false`）を追加し、`flat_plate_main --turb sst`（`cfl=50.0`）および `rmesh_rans_main` で有効化。
3. **統合 Gate 拡張**: `s6_unstructured_recon_gate` に `line_sgs_v2_curved_unstructured` と `scalar_line_sgs_stiff_tridiagonal_exact`（剛性 $10^8$ の三重対角 1-sweep 誤差 $<10^{-12}$・残差零不動点）を追加し **13/13 ALL PASS**、`ctest` **21/21 PASS**（40.44 秒）。

### v1 → v2 再測定の比較（`results/S6/cross_validation_2d.json`）

#### 1) ZPG 平板 SST（48×240・`results/S6/wall_law_7_3/sst48x240_r30_o15_v2.{csv,json}`）

| 指標（$x=0.2928$, $Re_x=7.57\times 10^5$） | v1 SST（点 LU-SGS） | **v2 SST（壁法線ライン陰解法）** | SA（5b.2 基準） |
|---|---|---|---|
| `transport_l2` | `6.117e5`（振動） | **`2.330e3`**（単調減衰・**260 倍低下**） | `0.01921` |
| `mean_final_res` | `1457.9` | **`387.6`**（約 3.8 倍低下） | `0.04867` |
| $y^+_{\min}$ / 粘性底層誤差 | `0.399` / `0.0318` | **`0.685` / `0.0107`** | `0.668` / `0.0072` |
| $C_f$ | `1.296e-3`（SA 差 64.3%） | **`3.818e-3`**（Schlichting 差 **3.3%**・SA 差 **5.2%**） | `3.629e-3` |
| 対数層（$30\le y^+\le 300$）平均偏差 / 最大偏差 | `+17.21` / `22.11` | **`+0.022` / `2.556`**（$y^+=120$ で $u^+=17.04$ vs 対数則 $16.68$） | `+0.733` / `1.886` |
| $\mu_t/\mu_{\max}$ | `29.13`（停滞） | **`37.96`**（下流へ単調成長 `29.29 → 38.53`） | `44.12` |

#### 2) `bump2d`（3,520 セル・`results/S6/cross_val_v2/bump2d_{sa,sst}.json`）

| ケース | $C_L$ | $C_D$ | $C_{Dp}$ | $C_{Dv}$ | $y^+_{\mathrm{avg}}$ | $\mu_t/\mu_{\max}$ |
|---|---|---|---|---|---|---|
| v1 SA（Block-Jacobi） | 0.023857 | 0.020100 | 0.002717 | 0.017383 | 1.068 | 41.76 |
| **v2 SA（Line-SGS）** | **0.024592** | **0.014502**（−28%） | **0.002117** | **0.012385**（−29%） | **0.768** | **90.05** |
| v1 SST（Block-Jacobi） | 0.024430 | 0.017568 | 0.002452 | 0.015116 | 0.950 | 53.28 |
| **v2 SST（Line-SGS）** | **0.024462** | **0.014120**（−20%） | **0.002136** | **0.011984**（−21%） | **0.720** | **67.36** |
| TMR 参照（CFL3D / FUN3D SA） | 0.02350 / 0.02416 | 0.00470 / 0.00421 | 0.00148 / 0.00110 | 0.00321 / 0.00311 | — | — |

- v2 で SA ⇔ SST モデル差は $\Delta C_L=0.53\%, \Delta C_D=2.64\%, \Delta C_{Dp}=0.86\%, \Delta C_{Dv}=3.23\%$ へ収束（v1 は $\Delta C_D=12.6\%$）。

#### 3) `backstep2d`（4,992 セル・`results/S6/cross_val_v2/backstep2d_{sa,sst}.json`）

| ケース | `mean_res` | $C_D$ | $y^+_{\mathrm{avg}}$ | 再付着点 $x/H$ |
|---|---|---|---|---|
| v1 SA（Block-Jacobi） | `8637.6 → 8571.4` | 3.5956 | 2.810 | `null`（未形成） |
| **v2 SA（Line-SGS, turb-cfl=5）** | **`624.3 → 442.9`**（約 2.1 桁低下） | **1.9437** | **2.159** | **`2.652`**（はく離再付着を初検出） |
| v1 SST（Block-Jacobi） | `5991.0 → 5986.8` | 3.6562 | 3.039 | `null`（未形成） |
| **v2 SST（Line-SGS, turb-cfl=50）** | **`1380.0 → 1264.3`** | **2.3525** | **2.080** | **`2.684`**（SST > SA の定性傾向一致） |

- 注記: `backstep2d` SA は `--turb-cfl 50.0` で対角非正例外となるため `--turb-cfl 5.0` で安定実行した。また、単一最粗格子（3,520 / 4,992 セル）かつ 3 段階細格子プロトコル未実施のため、`results/S6/acceptance.json` のベンチマーク 3 件は引き続き正直に `skip`（**6 PASS / 0 FAIL / 5 SKIP**）を維持している。
