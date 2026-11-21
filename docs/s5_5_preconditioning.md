# S5.5 前処理強化 実験議事録

Stage S5.5（OpenSpec change: `s5-5-preconditioning`）の前処理感度スキャン・
スイープ数・赤黒 Gauss-Seidel の実測記録。判定基準 C1〜C4（2026-11-21 人間承認）は
`openspec/changes/s5-5-preconditioning/proposal.md` に固定済みで、本ファイルは動かない。

- 基準線（C2 の分母・C4 の一致対象）: `results/S5/shus_slau/blasius_slau_r120_pol2.json`
  （既定 restart 120・強化 polish・3 格子合計 wall 1679.5 s・e_max_cf 2.2685/1.1001/0.7102%）
- 測定環境: RANS_THREADS=6。性能比較（wall 系）はローカル LLM 等が停まった静穏環境で実施する。
  probe 実行中に並走があった点は matvec 統計のみ可信、秒/デケードは参考値

## 測定系の位置づけ（誤用防止）

- **probe** = `perf_bench --mode newton --warm 50`（LUSGS 50 近似起動・256×96・tol 1e-8・120 steps 上限）。
  格子連続シードを使わない近似起動のため、絶対値は本番と系統差がある。**順位付け専用**。
- **採用判定は常に `blasius_verification --acceptance`（格子連続・tol 1e-8・polish 込み・3 格子）のみ**。
  probe で良くて受入で割った構成は不採用（restart スキャン round 1 の教訓と同じ系列）。
- 主指標は **matvec/step**（GMRES に払う原価。matvecs_total / steps_done）と **消化率**
  （matvecs_max_step / restart。1 に張れば前処理がほぼ利いていない証拠）。
  補助として秒/デケード（Newton phase の wall / log10 低下量）。

## P1: 既存ノブ（omega・diag_mult・low_mach）感度スキャン — 2026-11-21 実施

### 結果表（probe 256×96・warm 50・120 steps 上限）

| 構成 | steps | matvec/step | 消化率 | final ratio | 秒/デケード |
| --- | ---: | ---: | ---: | ---: | ---: |
| om1.0 lm0 dm1.0 | 120 | 117.8 | 1.01 | 1.15e-05 | 38.27 |
| om1.0 lm0 dm1.1 | 120 | 117.1 | 1.01 | 3.40e-05 | 39.04 |
| om1.0 lm1 dm1.0（既定系） | 120 | 118.4 | 1.01 | 1.24e-05 | 39.54 |
| om1.0 lm1 dm1.1 | 120 | 118.9 | 1.01 | 1.78e-05 | 42.96 |
| om1.2・om1.4 の 8 点 | 0〜3 | — | — | 発散 | 判定不能 |

- JSON: `results/S5/precond/probe_om*.json`（ログ同名 .log）
- omega 1.2/1.4 の 8 点は全組合せが Newton 初期 step 付近で
  "line search found no decreasing admissible step" で中断（steps_done 0〜3）。
  probe 起動のぜい弱性を差し引いても、8 起動全滅は方向品質の悪化として一貫しており、
  本番ラダーを費やす価値なしと判断（採用候補から除外）。omega は上げる方向に伸びなし。
  逆方向（omega 0.8）を追加測定点として用意（下記 scan2）。

### 結論（Task 2.3）

**既存ノブに matvec/step の伸びなし**。成功 4 点の matvec/step は 117.1〜118.9（差 1%）、
消化率はいずれも 1.01（max 121 = restart 120+1）で、GMRES はどの設定でも毎 step 予算を
使い切っている。low_mach on/off・diag_mult 1.1 の影響は秒/デケードに ±6% 程度現れるが
（最小 lm0 dm1.0 38.27 → 最大 lm1 dm1.1 42.96）、matvec 原価が変わらない以上は
ノブでは前処理の質自体は上がっていない。
→ **P2（主流スイープ数）・P3（赤黒 GS）で品質そのものを上げるのが本命**と確定。
ノブは既定（omega 1.0・diag_mult 1.0・low_mach on）維持のまま P2/P3 と交差させる。

## P2: 主流スイープ数 nsweeps — 実施中

- 実装: `PrecondOptions.nsweeps`（既定 1＝従来高速経路のみでビット一致、
  >1 は元ブロック保持の完全残差 SGS 反復。`line_sgs_preconditioner.cpp`）
- probe 点: nsw1chk（既定一致確認）・nsw2/nsw3（lm0）・nsw2（lm1）・omega 0.8 追加 2 点
- 結果表:（走行後に記入）

| 構成 | steps | matvec/step | 消化率 | final ratio | 秒/デケード | precond_apply 割合 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| （走行後） | | | | | | |

## P3: 主流方向 赤黒 Gauss-Seidel（TCPGS-RBGS 系）— 未着手

## 再現コマンド

```
bash /tmp/opencode/run_precond_scan.sh    # P1 12 点（結果は results/S5/precond に固定）
bash /tmp/opencode/run_precond_scan2.sh   # P1 追加 omega0.8 + P2 nsweeps probe
python3 /tmp/opencode/analyze_probe.py results/S5/precond   # 順位表再生成
```

probe の再現は perf_bench の同一バイナリが必要（git の該当コミットでビルドし直す）。
本番受入の再現は `docs/s5_implementation.md` の再現コマンドと同じ。
