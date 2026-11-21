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
