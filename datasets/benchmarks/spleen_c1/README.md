# SPLEEN C1 — 高速タービン翼列データベース (v5)

## 1. 正式名称・ID
SPLEEN: "High-Speed Turbine Cascade Database"(Darmstadt / Cambridge / Bath /
Saarland / ONERA / PSM による EU プロジェクト)。レコード: Zenodo
doi:10.5281/zenodo.13712768、v5。翼列: 高負荷高速翼列 C1。

## 2. 出典 URL
- https://zenodo.org/records/13712768(唯一の 796,668,032B zip)
- プロジェクト: https://www.spleen-h2020.eu / https://zenodo.org/communities/spleen

## 3. ライセンス
**CC-BY-4.0**(Zenodo レコードメタデータで確認)。再利用・改変可、出典明記必須。
zip 内 Disclaimer/Acknowledgements PDF を引用前に読むこと。

## 4. 内容記述
高速(出口 M≈0.95 級、Re≈70 万〜120 万)タービン翼列の体系実験。
3 構成: ①NC_WGOFF(ノミナルクリアランス・ウィングレット無し)、
②NC_WGON、③CAR_WGON(cutback ラジアルクリアランス)。
運転点は M0.70/0.90/0.95 × Re70/120 等の組合せ(各 CSV ファイル名に埋蔵、
`SPLEENC1_TestConditions_v2.xlsx` に一覧)。

## 5. メッシュ情報
**なし(CFD グリッドは同梱されない)**。Test_Case_Setup に翼型・試験部の
CAD(IGES/STEP/Parasolid)と寸法制御表があり、メッシュ生成は各自実施。
→ 本ソルバーのメッシュ生成パイプライン検証に最適。

## 6. 参照データ(zip 内、実測のみ)
- `Experimental_DataBase/<構成>/PL01..PL06(w)`: 5 ホールプローブ/traverse の
  面平均・位相ロック分布(位置・M・流れ角・損失係数)
- `Blade/`: 翼面静圧tap分布、`Endwall/`: 端壁静圧、`AVDR/`: アドミッション値
- 非定常翼面圧(動翼無い翼列なので位相付き静圧)、`SPLEENC1_PhaseShift_v1.xlsx`
- 抽出ファイル一覧を `file_list.txt` に保存済み(4,839+179 エントリ)

## 7. 必要ソルバー機能
2D/3D 圧縮 RANS、SST/SA、遷音速、翼周期 BC、端壁+翼面 no-slip、
ティップクリアランス溝(3D 時)、非定常圧力比較は定常近似から着手。

## 8. 比較方法
一次元化: PL06(出口)traverse の周方向平均損失係数・気流角、AVDR、
翼面 isentropic Mach 分布、端壁圧力。設計点 NC_WGOFF M0.90/Re120 から。

## 9. 受入基準(暫定 — 人間承認で確定)
暫定案: 翼面 isentropic Mach RMS ≤ 0.05、出口周方向平均损失係数 ≤ 10% 相対、
AVDR ±0.02。実測不確かさ(xlsx の不確かさ表)精読後に緩めることあり。

## 10. 取得状況
**mesh: なし(CAD のみ)/ reference solution: ACQUIRED(実測、zip 完全性 CRC 検証済)**
zip は未展開(生データ保存原則。展開は検証時)。

## 11. 引用情報
SPLEEN consortium, Zenodo record 13712768 (v5, 2024-09). Cite the Zenodo DOI
and the acknowledgements PDF listed inside the archive.

## 12. 更新日・検証コマンド
2026-11-02 取得・検証。検証:
`stat -c%s SPLEEN_HighSpeedTurbineCascade_Database_v5.zip`(= 796668032)、
`unzip -t ... && echo CRC_OK`、`unzip -l ... > file_list.txt`

## 13. 既知問題
- 797MB のため Git 管理対象外(`.gitignore` で除外済み)。
- Excel(xlsx)が多数。読取に openpyxl が必要(venv 導入済み)。
- 一部ファイル名にスペース/ハイフン混在 → スクリプトから読む際クォート注意。
