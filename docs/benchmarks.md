# ベンチマーク検証計画

データ台帳の正は `datasets/benchmarks/README.md`(13 項目カタログ)と各
`datasets/benchmarks/<id>/README.md`。本文書は**検証の順序・各本が検証する
ソルバー機能・比較方法**の計画を立てる。合否は criteria と
`results/validation/` の証跡でのみ主張する(cfd-validation-protocol)。

## 検証の梯子(難易度順・左から着手)

```
LS89 → SPLEEN C1 → TMR bump3d(座標入手後) → Aachen 1.5 段 → GPPS D-Turbine(受領後)
静的翼列+周期     実測対比・メッシュ自建      3D 剥離+参照CFD対比   回転+mixing-plane    独立検証
```

TMR は元来 1 段目だったがグリッド座標が取得不可(H4)。LS89 は
メッシュ・参照データが揃っており 2 次元翼列から始められるため順序を入替。

## 各ベンチマークが立証するもの

| ID | ソルバー機能 | 比較量と方法 | データ状況(2026-11-02) | criteria |
|---|---|---|---|---|
| **ls89** (Loehr-Werle 遷音速ロータ) | 遷音速対流・周期 BC・SA 乱流・回転座標(MRF)単段 | mur43–49 各点の FST.dat 条件で計算し、翼面等エントロピー Mach 分布を実験 tap 位置へ再サンプリング比較。翼先クリアランス無し条件から開始 | メッシュ(p3d)+参照データ ACQUIRED。変換参照実装 p3d2gmsh.py あり | draft(閾値空) |
| **spleen_c1** (高速翼列実験) | メッシュ自建(品質 gate 通過)→ 翼列性能・衝撃波/境界層干渉の実測対比 | 実測(797MB・CRC 検証済)の測線へ再サンプリング。CAD からメッシュ生成は cfd-mesh-io の品質検査を全通過させてから | 実測 ACQUIRED。**メッシュなし=自建**(ソルバーフェーズ作業) | 未作成(着手時) |
| **nasa_tmr_bump3d** (3D bump-in-channel) | 3D 剥離乱流・乱流モデル比較(TMR 手順 010/011 遵守)・対称面 BC | 対称面 Cp・入口/出口全圧損失を公式 CFD 参照解 8 件と比較。网格収束(GCI)後判定 | 参照解 ACQUIRED。**グリッド座標 PENDING(H4)** | draft(閾値空) |
| **su2_aachen** (1.5 段タービン) | 多ゾーン回転(ROTATING_FRAME -366.52 rad/s)+ mixing-plane+性能係数 | 設計点の段圧力比・効率・子午面分布。SU2 自体での golden run 再現を先に置く(ソルバー差と実装バグの分離) | cfg 4 枚 ACQUIRED。**メッシュ PENDING(H3)**。golden run 未実施 | 未作成(着手時) |
| **gpps_dturbine** (段効率タービン+上流 NGV) | 独立検証(開発と無関係な系での性能係数)、非対称上流の定常化限界の記録 | 段効率・静圧分布(受領データ次第)。mixing-plane で何を捨てるかの注記必須 | **PENDING(H1 人間申請)** | 未作成 |

## 共通プロトコル(全ベンチマーク)

1. `cfd-grid-convergence` スキルで网格収束 → GCI
2. 比較は分布量(平均絶対+最大誤差)と積分値を併記
3. 実験/参照との差が GCI より明確に大きいときのみ「モデル差」と主張
4. 合否判定は criteria `approved` のみ。draft なら**skip と報告**
5. 完了の定義 = devlog + readiness 表更新 + results/ 証跡(コミットしない)

## 参照解「取得」と「検証合格」の違いに注意

- ACQUIRED = 生データが disk 上にあり CHECKSUMS で照合できること
- PASS = criteria approved 基準で比較テストが合格したこと
- 現時点で PASS のベンチマークは 0 本(基準 draft・ソルバー未実装)
