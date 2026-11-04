# NASA TMR — 3D Periodic Bump (bump3d)

## 1. 正式名称・ID
Turbulence Model Resource (TMR) 検証ケース「3D Periodic Hill / Bump」。
Rumsey, N.A., "Overview of the Turbulence Model Resource" および
Rumsey & Vatsa, "Turbulence Model Resource — URLs and Status Report" (J. Fluids Eng., 2024) のケース。

## 2. 出典 URL
- 一次元周期マウンド(旧 TMR ページ): https://turbmodels.grc.nasa.gov/val_2.html
  (2026 時点 grc.nasa.gov は消滅。ミラー: https://tmbwg.github.io/turbmodels/val_2.html)
- 3D ケース紹介: https://tmbwg.github.io/turbmodels/3d_bump_overview.html
- 参照解ファイル群: https://tmbwg.github.io/turbmodels/3d_bump_ref_solutions.html
  実データは nasa.gov wp-content の zip へリンク(2026/01 時点の URL を取得済み)
- GitHub ミラー: https://github.com/TMBWG/turbmodels

## 3. ライセンス
NASA 公開データ(米国連邦政府資料 / 公開ドメイン扱い)。再配布可。
出典明記を推奨。**巨大な zip 群・座標データは Git 管理しない**(このフォルダに生データ保存)。

## 4. 内容記述
周期山(2D Periodic Hill をスパン方向に伸ばした 3D マウンド)上の遷音速剥離流れ。
M=0.2、Re=3×10⁶(基準長 1)。座標系: x 流れ方向、**y スパン方向(9 周期)**、z 高さ。
剥離泡(山直下に約 1 周期長の剥離)を持つ。CFL3D・FUN3D による SA / NBA / SST
乱流モデル参照解が公式に提供される。

## 5. メッシュ情報
- 形式: `.nmf`(Plot3D グリッドマップ+メタ)、`bump_5levelsdown_45x21.p2dfmt`
- **グリッド座標実体は未取得**(nmf はマップ/メタのみ取得済み。座標ファイルは
  nasa.gov 側 zip の要追加調査 / 人間取得候補)
- 取得済みメッシュ関連: `bump_multiblock_{cfl3d,fun3d}_{cfl2,sa,nba,sst}{1,2}.nmf`

## 6. 参照データ(取得済み・検証済み)
- 参照解 zip 8 本(unzip -l で中身確認済み):
  `cp-surface-{sa,nba,sst}-{cfl3d,fun3d}.zip`(圧力係数分布)、
  `cd-surface-{...}.zip`(抗力)、`mut-*.zip`(渦度粘性係数)、`tauw`(壁面せん断)
  — 出典: https://www.nasa.gov/wp-content/uploads/2026/01/ 配下
- 収束履歴: `bump3d_{cfl3d,fun3d}_{sa,nba,sst}.dat`
- 設定例: `cfl3d_typical.inp`、`fun3d.nml_typical`
- ケース定義公式抜粋: `case_description_official.txt`

## 7. 必要ソルバー機能
3D 圧縮 RANS、密度Based 隐ソルバー、SA(主)/NBA・SST(比較)、
はがれ壁 no-slip + 断熱、スパン方向周期 BC、流れ方向周期 BC、遠方場 BC。

## 8. 比較方法
山上下壁面の Cp(x)、壁面せん断 τw(x)(y=0 断面)、質量流・抗力係数、
mut フィールドの剥離泡形態。参照解と同じ y=0 断面・同じ定義の Cp で比較。

## 9. 受入基準(暫定 — 参照解のモデル間ばらきを検討後、人間承認で確定)
暫定案: 壁面 Cp について剥離〜再付着領域 RMS ≤ 0.005(≒SA/NBA/SST ばらき内)、
再付着位置 ≤ 5% 周期長。根拠資料: datasets/knowledge/papers/011(検証tolerance論拠)。

## 10. 取得状況
**mesh: PENDING(座標実体)/ reference solution: ACQUIRED(8 zip + 収束履歴)**

## 11. 引用情報
Rumsey, N.A. and Vatsa, V.N., "Turbulence Model Resource—URLs and Status
Report," ASME J. Fluids Eng., 2024. (datasets/knowledge/papers/ に PDF 保管)

## 12. 更新日・検証コマンド
2026-11-02 取得・内容検証。検証: `cd bump3d && for z in *.zip; do unzip -l "$z" | tail -1; done`

## 13. 既知問題
- tmbwg GitHub リポジトリの `.dat.gz` は Git LFS ポインタ(14B)で実体なし。
  実体は tmbwg.github.io 静的配信か nasa.gov wp-content zip から取得すること。
- `cp-surface-*-dat.zip` と `...-dat-1.zip` は内容同じ(ミラー二重掲載)。
- メッシュ座標の公式取得経路が 2026 時点で不明瞭(人間 actions 候補)。
