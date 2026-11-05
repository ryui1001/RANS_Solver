---
name: cfd-mesh-io
description: 非構造メッシュ(Gmsh .msh / P3D .p3d / NFF など)の読み込み・品質検査・境界タグ対応付けの手順。メッシュ変換の不具合(体積負、接続欠け、タグ誤対応)の調査、および datasets の生メッシュを内部形式へ変換する作業で使う。
metadata:
  author: RANS_Solver project
---

# メッシュ I/O と品質検査

## 読み込みの実装原則
- パーサは 1 ファイル形式 1 クラス、`programs/tools/processing/reader.py` に一元化
  (python-style.md)。C++ ソルバー側は内部バイナリ形式のみ読み、
  テキスト形式変換は Python 側で行う
- 生データ(datasets/)は入力専用に読み、出力は results/ か build/ に
- 頂点順(左手系/右手系)と指数基準(0 始まり/1 始まり)をパーサ入口で
  正規化。P3D は 1 始まり・Fortran 順に注意(LS89 の p3d2gmsh.py が実例)

## 品質検査(ロード後に必ず通す gate)
1. 体積: 全要素正。負・ゼロ体積は即エラー(許容しない)
2. 接続: 内部面の隣接が 1 対 1、境界面が 1 回だけ出現
3. 境界タグ: face tag → BC 名の対応表をファイルで持つ。
   不明タグがあっても黙殺せず列挙して失敗させる
4. 統計: 最小/最大体積比・非直交角・y+ 想定の壁面第一層高さ。
   閾値超は警告として CSV に書き、計算側で判定可能にする
5. 対称性検査(可能な場合): 鏡映メッシュで要素数・体積和が一致

## デバッグの手がかり
- 計算が発散: まず最小体積要素と最大非直交角の位置を出す
- 境界付近のみ残差が高い: タグ誤対応で別 BC が当たっている疑い
- 対称流が対称でない: メッシュ対称性の不一致が最頻(数値のせいではない)

## 既存実資産
- `datasets/benchmarks/ls89/repo/p3d2gmsh.py`(p3d→msh 変換の参照実装)
- `datasets/benchmarks/nasa_tmr/bump3d/` の体積格子 CGNS(ADF バイナリ)受け入れ済み(2026-11-04)。
  hex 4 レベル + tet(hex 1 胞体→6 tet、nc 厳密 6 倍)。顶点配置は `idx = iy·(nx·nz) + ix·nz + iz`
  (1 始まり・最速軸=鉛直 z)。BC family: 6662/6663=Symmetry、7011=Inflow、5051=Outflow、4000=Wall
  (対応表は `*_all_vol.mapbc`)。finest 65x705x321 は公式入手不能のため 4 レベルで運用。
- ADF 形式の仕様は CGNS-4.5.0 `src/adf/ADF_internals.c`(ノードヘッダ 246B、ポインタ 12 文字
  =ブロック 8 桁+オフセット 4 桁の 16 進、DISK_BLOCK_SIZE=4096、bump3d ファイルはリトルエンディアン)。
  ソルバー用正式パーサは未実装(openspec 仕様先行が必要)
- `datasets/benchmarks/su2_aachen/Aachen_3D_41_blade_coarse.su2` 受け入れ済み(2026-11-05)。
  SU2 ASCII 形式: `NZONE→IZONE→NDIME→NELEM(要素行=VTK型+ノード列+要素番号)→NPOIN(座標+节点番号)
  →NMARK(MARKER_TAG/MARKER_ELEMS+quad 行)`。**全インデックス 0 始まり**。VTK 型 12=HEXAHEDRON、9=QUAD。
  restart の `solution_flow_<zone>.dat` は Tecplot バイナリ FE(ノード順はメッシュと一致、
  x y z + Density/Momentum/Energy/Nu_Tilde/Grid_Velocity の float64 インターリーブ)
