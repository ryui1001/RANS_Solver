# S5.5 前処理強化 実験議事録

Stage S5.5（OpenSpec change: `s5-5-preconditioning`）の前処理感度スキャン・
スイープ数・赤黒 Gauss-Seidel の実測記録。判定基準 C1〜C4（2026-11-21 人間承認）は
`openspec/changes/s5-5-preconditioning/proposal.md` に固定済みで、本ファイルは動かない。

- 基準線（C2 の分母・C4 の一致対象）: `results/S5/shus_slau/blasius_slau_r120_pol2.json`
  （既定 restart 120・強化 polish・3 格子合計 wall 1679.5 s・e_max_cf 2.2685/1.1001/0.7102%）
- 測定環境: RANS_THREADS=6。性能比較（wall 系）はローカル LLM 等が停まった静穏環境で実施する。
  probe 実行中に並走があった点は matvec 統計のみ可信、秒/デケードは参考値

**最終判定（2026-11-21）: 採用候補 rb lm0 nsw2 + restart 80 は C1/C3 不成立 → 現既定維持**
（restart 120・SymmetricLineGS・low_mach on・nsweeps 1。詳細は文末「採用判定」節）。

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

### 追加測定点（omega 逆方向・scan2）

| 構成 | steps | matvec/step | 消化率 | final ratio | 秒/デケード |
| --- | ---: | ---: | ---: | ---: | ---: |
| om0.8 lm0 dm1.0 | 120 | 117.6 | 1.01 | 3.33e-03 | 52.16 |
| om0.8 lm1 dm1.0 | 120 | 120.2 | 1.01 | 3.78e-03 | 55.29 |

omega を下げても matvec/step は下がらず（117〜120）、秒/デケードは悪化（52〜55 vs 38〜40）。
**omega=1.0 は両方向に対して局所最適**と確認。P1 のノブ地図はこれで完了。

### 結論（Task 2.3）

**既存ノブに matvec/step の伸びなし**。成功 4 点の matvec/step は 117.1〜118.9（差 1%）、
消化率はいずれも 1.01（max 121 = restart 120+1）で、GMRES はどの設定でも毎 step 予算を
使い切っている。low_mach on/off・diag_mult 1.1 の影響は秒/デケードに ±6% 程度現れるが
（最小 lm0 dm1.0 38.27 → 最大 lm1 dm1.1 42.96）、matvec 原価が変わらない以上は
ノブでは前処理の質自体は上がっていない。
→ **P2（主流スイープ数）・P3（赤黒 GS）で品質そのものを上げるのが本命**と確定。
ノブは既定（omega 1.0・diag_mult 1.0・low_mach on）維持のまま P2/P3 と交差させる。

## P2: 主流スイープ数 nsweeps — 2026-11-21 実施

- 実装: `PrecondOptions.nsweeps`（既定 1＝既存高速経路のみ実行でビット一致。
  >1 は元ブロック（bdiag・line_U_・新設 line_Ly_）から完全残差 A·x を組む
  Gauss-Seidel 反復 `gs_col_full` へ一般化。line_Ly_ は nsweeps>1 のときのみ確保）
- 一致確認（Task 3.2）: ctest 8/8。既定実行の probe ビット一致点 nsw1chk が
  コード導入前バイナリの om1.0_lm1_dm1.0 と steps・matvecs_total/max・state/residual
  checksum・residual_l2 まで完全一致。本番受入のビット一致は Task 5.x の最終受入で再確認
- probe 結果（P1 勝者系 om1.0 dm1.0）:

| 構成 | steps | matvec/step | 消化率 | final ratio | 秒/デケード | apply 割合 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| lm0 nsw1（基準） | 120 | 117.8 | 1.01 | 1.15e-05 | 38.27 | 17% |
| lm0 nsw2 | 120 | 117.9 | 1.01 | 1.46e-05 | 50.34 | 41% |
| lm0 nsw3 | 120 | 117.9 | 1.01 | 1.60e-05 | 64.45 | 53% |
| lm1 nsw1（現既定系） | 120 | 118.4 | 1.01 | 1.24e-05 | 39.54 | 18% |
| lm1 nsw2 | 120 | 118.3 | 1.01 | 1.44e-05 | 50.67 | 42% |

### 結論（Task 3.3）: 品質頭打ちの機序を記録

**スイープ増加は matvec/step を一切下げない**（117.8→117.9）のに apply 原価だけ
線形増（17%→41%→53%）し、秒/デケードは悪化の一途。設計文書で予告した
「3 でも matvec/step が 60% 以下にならないなら品質頭打ち」の判定に該当。
機序の解釈: x 方向 GS の追スイープが解ける誤差は x 伝播の遅れだけで、GMRES が
毎 step 予算（120）を使い切る主原因は**前処理行列自体が真のヤコビアンと異なる**
こと（面項が流束のスペクトル半径系近似で、Upwind4 再構成依存・SLAU 係数・
低-Re 壁セル領域を反映しない）。スイープの反復では埋まらない誤差源。
→ nsweeps は既定 1 を維持。改善余地は方式（P3）・ヤコビアン忠実度（P4・対象外）・
解析的 J·v（別変更）側の話と確定。

## P3: 主流方向 赤黒 Gauss-Seidel（TCPGS-RBGS 系）— 2026-11-21 実施

- 実装（Task 4.1）: `PrecondOptions.scheme = {SymmetricLineGS, RedBlackGS}`（既定 sym＝現行）。
  RBGS の列求解は SGS と同一の `gs_col_full`（完全残差 GS 更新）を使い、違いは走査順のみ:
  `i ≡ color (mod 2)` の列だけ更新する phase を赤→黒の順で実行する。同一 phase 中の
  隣接列（i±1）は不変なので同色列が互いに独立 → phase 内は `parallel_for_heavy` で列並列。
  build で line_Ly_ を確保（RBGS は残差評価を毎回使うため常に必要）。
  scheme 選択は apply_raw 冒頭の分岐（ループ外・部品選択はループ外原則に従う）
- 決定性確認: 32×24 probe を RANS_THREADS=1 と 6 で実行し、state/residual checksum・
  matvecs・scheme 表記（line_sgs_blockthomas_rbgs）まで完全一致（列並列の決定論性を確認）
- フォールバック確認（Task 4.2）: ctest 8/8（非構造メッシュの Gate を含む）。
  非構造では選択方式によらず Block Jacobi（scheme 表記 block_jacobi_fallback）・エラーなし
- probe 結果（Task 4.3・2026-11-21 実施）:

| 構成 | steps | matvec/step | 消化率 | final ratio | 秒/デケード | apply 割合 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| xgs lm0 nsw1（比較基準） | 120 | 117.8 | 1.01 | 1.15e-05 | 38.27 | 17% |
| rb lm0 nsw1 | 120 | 119.4 | 1.01 | 4.21e-05 | 36.05 | 8% |
| rb lm0 nsw2 | 120 | 118.9 | 1.01 | 4.82e-05 | **33.96** | 10% |
| xgs lm0 nsw2（P2 参考） | 120 | 117.9 | 1.01 | 1.46e-05 | 50.34 | 41% |

### 結論（Task 4.3）

RBGS は品質（matvec/step・ratio）で xgs にわずかに劣る（119 台・final ratio 4.2e-5）が、
**列並列化で apply の step 時間占比が 17%→10% に下がり**、実時間指標 s/dec で最良
（33.96 = xgs 基準比 −11%）。P2 の nsweeps と違い rb の nsw2 は原価が軽く（apply 10%）、
品質と原価の掛け合わせでは xgs 系をわずかに上回る。ただし消化率 1.01 は全構成で同じで、
**GMRES が毎 step 予算を使い切る状況は P1〜P3 のどこでも改善していない**（線形解の
品質限界はヤコビアン忠実度側の問題のまま）。実時間 −11% は C2（壁時間 −20%）に
足りるかが本番測定で最大の焦点。

### Task 4.4: 上位 2 構成の本番系単独走行（256×96・uniform 起動・2026-11-21 実施）

probe 系差の確認目的（`blasius_verification --nx 256 --ny 96 --steps 300 --no-field`）。
**uniform 起動は本番ラダー（格子連続シード）より過酷な条件で、判定対象外・順位再現の確認のみ**。

| 構成（--low-mach 0） | steps | ratio(final) | e_max_cf | wall (s) | 備考 |
| --- | ---: | ---: | ---: | ---: | --- |
| rb nsw2（勝者候補） | 300（上限） | 1.96e-05 | **0.7102%** | 878.8 | 300 で打ち切りだが低下継続・cf は基準線 0.7102% と一致＝物理解は正しい |
| xgs nsw1 | 300（上限） | 9.48e-03 | 45.98% | 1178.3 | step ≈90 で res 72.4 に**滞空**（200 steps で 0.02% しか進まず）物理未収束 |

- 再現: `bash /tmp/opencode/run_sgl44.sh`（JSON: `results/S5/precond/sgl_*.json`）
- **probe の順位（rb > xgs・同条件）が本番系でも方向として再現**した。xgs lm0 の
  uniform 起動滞空は Newton line search が微小 step しか許可しない停滞で、低マッハ
  補正 off と荒い起動の組合せで方向品質が足りないことの現れ。rb nsw2 は同条件で
  連続低下を維持（列並列 GS の最新値参照が初期過渡で効いている）
- 単独走行（非 `--acceptance`）の JSON は旧来のフラット出力で観測キー
  （matvecs/boundary_account/precond）を持たない。照合は既存フィールド＋ログで行う
  （受入 JSON への観測記録は Task 1.2 の範囲で済み）
- **フルラダー候補を rb lm0 nsw2 ＋ restart 80（C3 対象）に確定**。
  注意: ラダーの先頭格子 64×48 は uniform 起動のため、xgs lm0 と同種の滞空が rb 構成で
  出ないかが本番受入での唯一のぜい弱性候補。出た場合は ① 不成立として機械判定に現れ、
  low_mach on と交差して再評価する

## 採用判定（Task 5.1〜5.3）— 2026-11-21 実施・**不成立（現既定維持）**

### 実行内容と結果

勝者構成 `--scheme rb --nsweeps 2 --low-mach 0 --gmres-restart 80` でフル受入
1 点を実行（`results/S5/precond/accept_rb_lm0_nsw2_r80.json`）。判定は
`programs/tools/judge_s55.py`（機械判定・結果 JSON `accept_rb_lm0_nsw2_r80_judge.json`）。
restart ラダー {60, 40} は**不実行**（80 で既に 64×48 が 300 steps 内未収束で、
restart を下げるほど step あたり線形予算が減り単調に悪化するため。事前宣言の
「C3 で 80 が割れば 60/40 は実行せず機序記録」に沿う）。

| 基準 | 判定 | 実測 |
| --- | --- | --- |
| C1（①〜④全格子） | **不成立** | ① 全格子 FAIL（64×48 が 300 steps で 3.01e-05・上限打ち切り。128×64 2.78e-08・256×96 4.31e-08 も 1e-8 未達）。② ①の帰結で全格子 FAIL（bc_max 1.10e-07/2.34e-09/1.97e-09 > 5e-11）。③④は全格子 PASS |
| C2（合計 wall ≤ 1344 s） | 数値充足だが**無効** | 1008.9 s だが**未収束 300 steps 打ち切りの wall**（収束 wall でない）ため採否の根拠にしない |
| C3（採用 restart ≤ 80 かつ 64×48 が 300 steps 内収束） | **不成立** | restart 80 で 64×48 が step 300 まで低下継続のまま未収束 |
| C4（e_max_cf 一致・事前宣言差 ≤ 0.1pt） | 成立 | 2.2685/1.1001/0.7102% が基準線と全格子一致（桁落ちなし） |

### 不成立機序（基準は動かさない）

1. **線形解の品質限界がそのまま効いた**。`matvecs_max_step = 81 = restart 80+1` が
   全格子・ほぼ全 step で、GMRES は予算を使い切り続けている（消化率 1.01・P1〜P3 の
   どの構成でも不変）。step あたりの ratio 低下量は線形収束度で決まり、
   rb の実時間利点（apply 17%→10%）は「step 自体が速くなる」だけで「1 step の低下量」は
   増えない。64×48 の低下は step 60→300 で 1.7e-2 → 3.0e-5（60 steps で約 2 倍低下＝
   約 0.25 dec/step×60）で、1e-8 まで残り約 3.5 dec → 概算 +900 steps 相当。300 steps は構造的に足りない。
2. **restart 低減は Newton 進行を直接削る**。基準線 r120 の 64×48 は 282 steps で
   9.77e-9 に到達している。step あたり matvec 予算 120→80 で基底が浅くなり
   step あたり低下量が減るため、300 steps 収束は r120 でも余裕が小さかった 64×48 から
   最初に破れる（round 2 restart スキャンで xgs 系 r80 が同じ破れ方をしたのと同一機序）。
3. **rb の step あたり品質は xgs よりわずかに劣る**（probe final ratio 4.8e-5 vs 1.15e-5）。
   実時間 s/dec では勝っても「300 steps 以内収束」という**ステップ数基準**では不利で、
   C3（80）と rb（実時間最適化）は要求が相反していた。
4. 低マッハ補正 off（lm0）の寄与は今回の破れに対しては確認できず（probe では lm0 が
   わずかに良。破れは restart 80 側の支配要因）。単独 256×96 uniform 起動で xgs lm0 が
   見せた滞空はラダー（格子連続シード）では未発生（rb・xgs とも低下継続）。

### 結論（Task 5.3）

**既定は現行のまま維持**（`GmresConfig.restart = 120`・`SymmetricLineGS`・
low_mach on・nsweeps 1・omega 1.0）。変更は行わない（既定化の条件「全充足」に
届かなかったため）。RedBlackGS・nsweeps は**選択可能部品として維持**（既定不変・
`--scheme rb --nsweeps N` で利用可・JSON に実効値記録）。C3 の restart 80 は
「前処理の品質改善が matvec 消化率 1.01 を破る（＝ヤコビアン忠実度の改善）」ことが
前提で、それは本 change の対象外とした P4（ヤコビアン忠実度）・解析的 J·v の領野。
次の着手は人間判断事項とする。

## 再現コマンド

```
bash /tmp/opencode/run_precond_scan.sh    # P1 12 点（結果は results/S5/precond に固定）
bash /tmp/opencode/run_precond_scan2.sh   # P1 追加 omega0.8 + P2 nsweeps probe
bash /tmp/opencode/run_precond_scan3.sh   # P3 RedBlackGS probe
python3 /tmp/opencode/analyze_probe.py results/S5/precond   # 順位表再生成

# 採用判定（Task 5.1/5.2・フル受入 1 点 + 機械判定）
/usr/bin/time -v env RANS_THREADS=6 ./build/blasius_verification --acceptance --no-field \
  --steps 300 --scheme rb --nsweeps 2 --low-mach 0 --gmres-restart 80 \
  --out results/S5/precond/accept_rb_lm0_nsw2_r80.json \
  > results/S5/precond/accept_rb_lm0_nsw2_r80.log 2>&1
python3 programs/tools/judge_s55.py results/S5/precond/accept_rb_lm0_nsw2_r80.json 80 \
  --json results/S5/precond/accept_rb_lm0_nsw2_r80_judge.json   # 終了コード: 0=全充足 1=不成立
```

probe の再現は perf_bench の同一バイナリが必要（git の該当コミットでビルドし直す）。
本番受入の再現は `docs/s5_implementation.md` の再現コマンドと同じ。
