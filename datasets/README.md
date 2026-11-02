# ベンチマークデータセット カタログ

本ソルバーの検証に使う公開ベンチマーク。各フォルダの README に
13 項目カタログ(出典・ライセンス・メッシュ/参照解の取得状況・必要ソルバー機能・
受入基準暫定案)を書く。**生データは改変しない。大容量・再配布制限データは Git に入れない。**

| データセット | 用途 | mesh | 参照解 |
|---|---|---|---|
| [nasa_tmr/](nasa_tmr/README.md) | 3D 剥離乱流・乱流モデル比較の基礎検証 | PENDING(座標) | ACQUIRED(公式 CFD 参照解) |
| [ls89/](ls89/README.md) | 翼列遷音速・周期 BC・乱流モデル | ACQUIRED(Plot3D) | ACQUIRED(実験 Cp のみ) |
| [spleen_c1/](spleen_c1/README.md) | 高速翼列・メッシュ生成~性能検証(CC-BY) | なし(CAD のみ) | ACQUIRED(実測) |
| [su2_aachen/](su2_aachen/README.md) | **回転 1.5 段・mixing-plane 多ゾーン(中核)** | PENDING(配布消滅) | PENDING(SU2 golden run 要実施) |
| [gpps_dturbine/](gpps_dturbine/README.md) | 段効率タービン(人間が申請中) | PENDING | PENDING |

検証段階との対応(詳細: `docs/benchmarks.md`):
1. TMR bump3d — 3D RANS+SA+周期/剥離
2. LS89 — 翼列・遷音速・周期
3. SPLEEN C1 — メッシュ生成~実測対比
4. Aachen — 回転+MRP+多ゾーン性能
5. GPPS D-Turbine — 独立検証(受領後)
