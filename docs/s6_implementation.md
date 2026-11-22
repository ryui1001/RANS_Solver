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
uvx --from cmake ctest --test-dir build        # 10/10
./build/s6_wall_distance_gate --json results/S6/wall_distance_gate.json
bash programs/tools/scripts/test_python.sh -q  # 49 passed / 3 failed(既知の 3 件のみ)
```
