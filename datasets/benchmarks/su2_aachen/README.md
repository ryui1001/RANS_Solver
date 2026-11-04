# SU2 Aachen — 1.5 段軸流タービン(mixing-plane 多ゾーン)

## 1. 正式名称・ID
SU2 turbomachinery チュー토리アルケース "Aachen Turbine"。
1.5 段(ノズルリング 41 翼 + 回転子 41 翼 + 出口翼 41 翼)軸流タービン。
実験出典: Gallus, Zeschky & Hah, "Endwall and unsteady flow phenomena in an axial
turbine stage", 94-GT-143(雑誌版 *J. Turbomachinery* 117(4), 1995,
doi:10.1115/1.2836568)。※2026-11-02 記録では本 DOI を Kacker & Okapen として
いたが誤り(2026-11-04 に OSTI・PDF 本文で実測訂正。PDF は knowledge 023 保管)。

## 2. 出典 URL
- チュートリアル: https://su2code.github.io/tutorials/Aachen_Turbine/
- 設定実体(取得元): https://github.com/su2code/SU2/tree/master/TestCases/turbomachinery/Aachen_turbine
- 注意: チュートリアルが指す `su2code/Tutorials/compressible_flow/Aachen_Turbine/`
  は **リポジトリ実体に存在せず(リンク切れ・git 履歴にも無し)**、
  SU2 本体 TestCases の同名ケースが実体である(commit 履歴で確認)。

## 3. ライセンス
SU2 リポジトリ = **LGPL-2.1-only**(ファイル冒頭 SPDX ヘッダ)。cfg の研究利用・
再配布は条件付きで可。メッシュ(取得時は SU2 配布物)も同ライセンス前提。

## 4. 内容記述
寸法系(dimensional)RANS+SA、多ゾーン MULTIZONE=YES、ステータ1→回転子→
ステータ2 の 3 ゾーン連結。**ミキシングプレーン(MIXEDOUT 平均)界面**で
非対線領域を結合する定常近似。周方向は 1 翼周期(8.7804878°)。
入口全圧 158,245 Pa / 全温 308.26 K、出口静圧 110,051 Pa、回転子
ROTATING_FRAME・-366.52 rad/s( tip M≈0.35)。壁は断熱+standard wall function。

## 5. メッシュ情報
- `Aachen_3D_41_blade_coarse.su2` / `MESH_FORMAT= SU2` — **未取得(PENDING)**
- 公式配布経路(Tutorials repo / appmedia-su2 S3 バケット)は 2026 時点で消滅。
  原典グリッド提供元 Netlab(Ruhr-Uni Bochum)もオフライン。
  人間アクション候補: SU2 Slack/フォーラムで coarse mesh を入手、または
  Gallus et al.(knowledge 023)の翼形状から独自メッシュ生成。
- 1 ゾーンあたり 41 翼→1 翼周期メッシュ。SU2 ネイティブ .su2(HEX/TET)。

## 6. 参照データ
- 同梱の実験数値は cfg 内なし。Gallus et al.(94-GT-143/1995)の性能曲線
  (等エントロピー Mach、効率 vs 圧力比)が本来の比較対象。会議版スキャンは
  knowledge 023 として入手済み(2026-11-04)。
- SU2 チュートリアルに期待収束挙動(質量流・効率の運転点スキャン)の記述あり。
- **reference solution: PENDING(公式 CFD 再現実行が現実的な一次基準)**

## 7. 必要ソルバー機能(cfg から抽出した本プロジェクト中核要件)
- 多ゾーン RANS + **mixing-plane 界面(MIXEDOUT ピッチwise 平均、線形内挿)**
- 回転座標系(GRID_MOVEMENT=ROTATING_FRAME)- 遠心/コリオリ項
- 翼周期 BC(MARKER_PERIODIC、線形 8.78°)、Giles 型流入全圧全温/流出静圧+
  MIXING_IN/MIXING_OUT 断面 BC
- 翼/ハブ/シュラウド断熱 no-slip + wall function、Sutherland 粘性
- 多段ゾーン逐次連成と性能計算(段効率・質量流)

## 8. 比較方法
まず SU2 自体を同一 cfg で再現実行し golden run 化(メッシュ入手後)。
ソルバー比較は zone 界面の混合後量(全圧・全温・気流角 1D 分布)、段効率、
質量流。最終的に Aachen 実験(Gallus et al.、knowledge 023)の 3 設計点对比。

## 9. 受入基準(暫定 — 人間承認で確定)
暫定案: SU2 golden run に対し質量流 ≤1%、段効率 ≤0.5pt、界面 1D 分布
形状一致(混合後全圧 RMS ≤ 0.5%)。実験対比は効率 ≤3pt(実験不確かさ要精読)。

## 10. 取得状況
**mesh: PENDING / config: ACQUIRED(実体 4 ファイル検証済) /
reference solution: PENDING(SU2 再現実行に依存)**

## 11. 引用情報
- Ecoffe, F. et al.(2023) 混相 turbomachinery SU2 論文 doi:10.2514/1.B37685(チュートリアル引用)
- Gallus, H.E., Zeschky, J., Hah, C., 94-GT-143 (1994)。雑誌版 *J. Turbomachinery*
  117(4) (1995) doi:10.1115/1.2836568 — 実験原典。PDF 保管: knowledge 023
- Kacker, S.C. & Okapen, U., ASME J. Eng. Power 103, 1981(性能特性化の別文献)。
- Economon et al., SU2 (AIAA J. 2016)。arXiv 版無料(unfetched・AI 取得は人間保留中)。

## 12. 更新日・検証コマンド
2026-11-02 cfg 4 点取得(SU2 master)。検証:
`grep -E 'MARKER_TURBOMACHINERY|MESH_FILENAME' *.cfg` と
`curl -sI https://raw.githubusercontent.com/su2code/SU2/master/TestCases/turbomachinery/Aachen_turbine/aachen_3D_MP_restart.cfg`

## 13. 既知問題
- チュートリアルのリンクは全滅(404)。実体は SU2 本体にある点に注意。
- coarse メッシュ欠落(上記)。Mesh 無しでは golden run 不可 → ブロッカー候補。
- `Aachen_Turbine.cfg`(旧名)は 2024-03 commit a0a7fc6463 で削除済み。
