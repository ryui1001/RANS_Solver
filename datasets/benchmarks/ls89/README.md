# LS89 — VKI 高速タービン翼列 (BO3B)

## 1. 正式名称・ID
VKI LS89 transonic turbine cascade(AGARD-AR-288 Test Case 1、BO3B 翼型、
Dunham & Came 実験)。リポジトリ: Pavanakumar, "LS89 — Test case mesh and
experimental data for VKI LS89 Turbine cascade"。

## 2. 出典 URL
- https://github.com/pavanakumar/LS89 (2026-11-02 に tarball 取得)
- 一次実験: Dunham & Came (1970), IMechE;とりまとめ: Eckold, "Unsteady
  Phenomena in Turbomachines" AGARD-AR-288, 1991(Test Case 1)

## 3. ライセンス
**リポジトリに LICENSE ファイルなし** → 出典明示・研究利用の範囲に留め、
再配布はしない。実体は European Commission/AGARD 公開の研究データ。

## 4. 内容記述
高速低荷重タービン翼列の 2D(1 翼周回)トランソニック流れ。
設計点近傍 M_exit≈0.5 と、high-speed 点 LS89 A/B/C(等エントロピー表面マッハ
0.68/0.88/0.95)で翼面衝撃波〜剥離の強い干渉が起こる代表的検証ケース。
`repo/` はリポジトリ内容の展開済みコピー(OpenFOAM 駆動用スクリプト類を含む)。

## 5. メッシュ情報
- 形式: Plot3D(`LS89.p3d`, 8.2 MB, 1 passage 2D)+ `LS89.nmf`
- `p3d2gmsh.py` で Gmsh .msh へ変換する公式スクリプトあり(改変してよいか要確認)
- 取得状態: **ACQUIRED**

## 6. 参照データ
- `data/mur43`〜`mur49`(7 運転点)各: `FST.dat`(自由流条件)、
  `pressureDistribution.dat`(翼面圧力分布 / 等エントロピーマッハ)
- 翼面 Cp(等エントロピー Mach)分布のみ。**公式 CFD 参照解は同梱されない**
- 取得状態: **ACQUIRED**

## 7. 必要ソルバー機能
2D 圧縮 RANS、SA/SST、no-slip 断熱壁、**周期 BC(翼周期)**、遷音速衝撃波捕捉、
遠方場/亚音速流入流出 BC。回転・MRP は不要(静止翼列)。
→ 本プロジェクトの回転座標・MRP 検証は SU2 Aachen / SPLEEN が担当するため、
LS89 は「翼列 + 周期 + 乱流モデル」段階の最初の検証に使う。

## 8. 比較方法
各 mur 点で翼面前縁〜後縁の等エントロピー Mach 分布(実験 tap 位置へ線形補間)を
比較。衝撃波位置(圧力急上昇点)と剥離領域の再付着位置を目視+RMS で評価。

## 9. 受入基準(暫定 — 人間承認で確定)
暫定案: 翼面等エントロピー Mach RMS ≤ 0.04、衝撃波位置誤差 ≤ 2% 弦長
(実験のタップ間隔・取扱い不確かさを検討して緩めることあり)。

## 10. 取得状況
**mesh: ACQUIRED / reference data(実験): ACQUIRED / 公式 CFD 参照解: なし(存在しない)**

## 11. 引用情報
- Pavanakumar, https://github.com/pavanakumar/LS89
- Eckold, A., AGARD-AR-288, 1991. Van den Braembussche (ed.)
- Hewitson & Langhals(1972, LS89 翼型特性)

## 12. 更新日・検証コマンド
2026-11-02 取得。検証: `ls repo/data/mur4[3-9]/ && head -3 repo/data/mur43/FST.dat &&
python3 -c "import struct;print('p3d ok')"` と `repo/LS89.p3d` の size 確認。

## 13. 既知問題
- ライセンス未設定(上記)。`system/` 等は OpenFOAM 専用のため本ソルバーでは
  参照のみ。メッシュは 1 passage のみ(全翼列ではない)。
- 実数据の単位・基準(全圧/静圧どちらの M か)は mur 点ごとに FST.dat を精読すること。
