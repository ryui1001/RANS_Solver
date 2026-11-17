# STATUS — GitHub復元後（2026-11-06）

最新状態は末尾の段階承認状況（正本）テーブルを参照。

GitHub https://github.com/ryui1001/RANS_Solver.git からcb01781を復元。
これは事故前の最新状態ではなく、鍵・loopctl廃止前の古い時点。
運転停止中。承認/起動状態を事故前から継承したとは扱わない。
復元コード・モデル・Ralph・テストは今回実行していない。

救出済みデータはdatasets/に保全。内容と不足一覧はRECOVERY_STATUS.mdを参照。
コードとGit履歴はリモート分を復元。docs/等Git不入りの文書はリモートから戻らない。
救出DB・ログ・復元候補はrecovery_20261106/。原本や救出証拠を削除・上書きしない。
クラウド送信調査は停止したまま。Strataの操作なし。

## 環境再整備（2026-11-07）

新経路: ../local_llm/rans_autonomy/。単一ローカルQwen、standalone実ツール隔離、外部通信遮断。
作業コピーのみRW、原本と救出証拠は非共有。旧loopctl入口は無効化。Ralph/鍵は運転に使わない。
モデル応答・C++生成/実行/ローカルコミット・停止を実測。整備結果は同環境のREADINESS.md参照。
datasetsには今回アクセスせず、文献や原本の取得も未実施。ソルバー実装は未開始。
mesh_ioは事故前のreadログから承認済みR1〜R10版を復元。本文ハッシュf31877ef63ba…と完全一致。新規承認・基準変更なし。

## 文献ライブラリ再取得（2026-11-07）

datasets/knowledge/papers/ に公開PDF16件を再取得。PDF読取・表紙書誌・SHA-256およびコピー一致を確認。
旧001〜024のうち15件と、新規025(tapered bump実験報告)1件。未取得の原著7件・limiter原典候補1件・書籍1件はknowledge/MISSING.mdにリンク。
旧索引の著者・タイトル誤記を訂正。AGARD-AR-288/Eckoldは書誌未確認。AIAA-93-0858は番号の誤記で、limiter文献はAIAA-93-880（= JCP 1995版、knowledge 027）。
全数式・全ページの精読や数値検証は未実施。PDFはGit登録せず、GPPS等のベンチマーク原本は変更していない。

### 手動取得PDFの反映

追加7件を照合し、knowledgeの登録は計23件。PDFの改名・上書きなし。残件は主にAIAAのMenter 1994。
Gallusは1994年会議版を所蔵。Blazekは2001年版で、2015年第3版とは区別。索引・チェックサム・未取得一覧を更新。
Venkatakrishnanのlimiter原典は、同一内容の査読版（JCP 1995）を2026-11-11に027として取得した。

### S4原典の追加（2026-11-11）

S4（MUSCL・勾配・limiter）の原典4件をユーザー提供PDFから登録し、命名規則 `NNN_AuthorYear_short.pdf` に合わせて改名した。
改名はファイル名のみでPDF本体は変更していない。ハッシュは knowledge/CHECKSUMS.sha256、書誌・用途は knowledge/README.md。

- 027 Venkatakrishnan 1995, JCP 118(1):120-130（limiter原典。AIAA-93-880の査読版）
- 028 Sweby 1984, SIAM J. Numer. Anal. 21(5):995-1011（TVD flux limiter）
- 029 Michalak & Ollivier-Gooch 2009, JCP 228:8693-8711（精度保持limiter）
- 030 Aftosmis, Gaitonde, Tavares 1994, WL-TR-94-3023（線形再構成の比較。Barth & Jespersen 1989の代替）

これでS4の文献準備は完了。残るS4開始条件は criteria 承認（勾配法・MMSケース・格子系列・ノルム・`tol_p`・limiter有界性の判定方法）。S4実装は未着手。

### S4 criteria 承認（2026-11-11）

人間が `docs/s4_criteria_proposal.md` を承認した（承認方式は S3 と同じ文書ハッシュ）。
- 文書ハッシュ: `6046762344e545fbb9f1416c8af545d05f54bd2efc3071b5b3f035f778bc6ee7`
- `numerical_verification.toml` は draft/未編集のまま（S3-P-03 と同じ運用）。
- 採用した 12 決定: 1C（MUSCL2 を selectable 追加）、2B（least squares）、3A（Venkatakrishnan limiter）、4B（face normal のみ）、5A（次数低下 = fail）、6A（S3 MMS 流用）、7A（等間隔 nested のみ）、8A（L2）、9A（tol_p [1.9,2.1]）、10A（scalar max principle）、11A（initial-state-only センサ維持）、12B（本番 default 保留）。
- 主要閾値: S4-A-01/02 `p_obs >= 1.9`、S4-A-03 `p_obs >= 1.8`、S4-A-04 `e_N/e_2N >= 1.05`、S4-A-05 `9.5 <= ratio <= 10.5`、S4-E-01 `D_s <= 5e-2`、S4-C-01 有界性 `1 ± 1e-12`。
- S4 実装は**未着手**。実装・テスト・検証・コミットは別エージェントが担当する。本セッションでは criteria 承認の記録のみを行った。

## 公開ベンチマーク再取得（2026-11-07）

LS89: 固定コミット48ae7e7fb13fd143a65d2557fa0d7ba47fdf2308の原本ZIPと展開コピーを保存。P3D/NMF、mur43〜49の条件/圧力分布を確認。
SPLEEN C1: Zenodo13712768 v5、796668032 bytesの原本ZIPを保存。配布元MD5一致・全ZIP CRC合格。全体展開は未実施。
TMR: 3D bump-in-channel SAの参照ZIP8件、収束DAT2件、入力/補足4件をreference_saへ保存。CRC・コピー後SHA-256合格。
各README/acquisition.json/CHECKSUMS.sha256とbenchmarks/recovery_acquisition_20261107.md参照。
取得・破損確認のみで、数値比較・メッシュ品質・不確かさ精査の合格ではない。既存格子とGPPS原本は変更なし。Aachen再取得とGPPSの検査/解凍は別件。

## Aachen公式TestCasesからの再取得（2026-11-07）

su2code/TestCases/turbomachinery/Aachen_turbineからcoarseメッシュ（26,378,999B）とsolution_flow_0〜2.dat等を再取得。対応SU2設定4件も取得。
固定コミット・サイズ・Git blob SHA・保存先SHA-256一致。NZONE=3/NDIME=3を確認。
「公式配布消滅」は不正確だった。配布solutionの収束・参照解としての適格性は未検証。GPPSの検査/解凍は引き続き未実施。
保存先 datasets/benchmarks/su2_aachen/README.md。計算未実行・原本変更なし・データGit登録なし。

## バックアップ方針の適用（2026-11-07）

STATUS.md・docs/をGit追跡対象へ変更。datasets/・results/は引き続きGit除外。
保存先 /home/inui/ドキュメント/RANS_Solver_Backup/。初回datasetsバックアップ199ファイル、論理サイズ22690040114 bytes、コピーSHA-256照合済み。
datasetsは一般ユーザーのrans-datasets-backup.serviceで15秒間隔監視し、保存後の安定確認で自動反映。取得処理から同期実行も可能。過去版の自動削除なし。
resultsはS1/S2等の段階完了時に保存する専用フックを用意。Ralphの新しい段階制御は未整備なので接続は今後。worker/会話終了での自動保存ではない。
旧版復元・破損検出・監視反映・pending段階拒否を含む5試験pass。詳細 docs/backup.md。GitHubへのpushは未実施。

## Ralph移行・push方針（2026-11-07）

- 合意: Ralph最大3並列。既存Qwen＋指定DeepSeek/GLMのfree low、無料制限時Qwen直列。S10前停止。
- 実測: Ralph mock 3並列/マージ成功。実Qwenの専用sandbox内C++20生成/ビルド/実行成功、DBモデル監査一致。
- 無料側: 独立した空設定では両方HTTP429。既存Desktopのアカウント残量は未調査。
- 未完了: 3モデル振分け、fallback、数値ゲートとマージ、段階終了フックの本番統合。
- 合意: 各S段階の検証・resultsバックアップ・文書/コードcommit後に自動push。途中はローカルのみ。
- 今回は環境試験だけ。本番allow_real_run=false、ソルバー未着手、GitHub未push。

## 当面の直列方針（2026-11-07 最新指示）

Ralph＋既存Strata/Qwenのみ、1 workerで進める。無料DeepSeek/GLMは設定を保持して無効化し、
自動呼出し・再試行・並列復帰をしない。無料枠の回復待ちは直列経路整備の停止理由にしない。
直列の段階検証・バックアップ/pushフック接続を優先。ソルバー実装開始許可は今回変更していない。

## 直列接続の確認完了（2026-11-07）

実Ralph＋既存Qwenで2つの模擬段階を実行し、独立検証→バックアップ→ローカルbare remoteへのpush→次タスクを確認。検証FAIL/PENDING・backup失敗・push失敗・worker timeoutでは次段階を起動しない。13単体試験pass。
証拠と適用範囲はdocs/serial_check_report.md。これは環境試験で、S1メッシュ実装・数値合格ではない。
本番S1開始時は実タスク・承認済み基準に対応するゲート・入力を設定して同じフックを適用する。今回はrun.toml=false維持、S1本体未着手、GitHub未push、実データ未参照。

## S1開始許可（2026-11-07 最新チャット）

人間がR1-R10を採用し、S1を既存ローカルQwenに実施させることを明示承認。
Ralph直列・最大20反復/5時間、PLAN→IMPLEMENT→REVIEW。公開TMRと文献/CGNSソースのみRO共有。
S1完了後停止。実装・数値テスト・レビューはQwenが担当し、Codexは起動と少量の状態確認のみ。
本番状態は隣接 local_llm/rans_autonomy/state/s1-production/status.json に記録する。

## S1 local-model result
R1-R10 automated acceptance passed; see results/S1 and docs/s1_review.md.

## S2 formal acceptance（2026-11-11）
人間指示によりS2を正式PASSとして承認。S2のソース・公開API・信頼済みテストは
以降のS3作業で変更していない。`ctest -L s2`は7/7 pass。詳細は
`results/S2/`とS3の受入記録を参照。

## S3 Euler production verification（2026-11-11）
人間がS3数値流束の勝者をRoeと承認。数値ゲートはRoeのみに適用し、Rusanovは
同じ公開APIで選択可能なまま保持する（PASS要求の対象外）。本番デフォルトは
未設定で`production_default = pending_human_decision`。
Roeは承認済み必須項目をすべてPASSし、`acceptance.py`は
`ACCEPTANCE PASS`（`failed_required_ids = []`）。RusanovはC-02/C-03の
contact drift（2.0/2.4 cells）を記録するが、ゲート対象外。
`ctest -L s3`は10/10 pass・skipなし。`s3_verification_full`は268.16秒
（最適化前の新コードは>4000秒、親コミットの1次精度構成は595.33秒）。
残差アセンブラのステンシル/法線/境界表キャッシュ、
allocation-freeな`stable_dt`、primitive/fluxカーネル共有による最適化で、
dt列とV6 N=32の`steps=1449`/`l2rho=0.00434741`は不変。
S3-A-04は承認済みV5格子の最も粗いN=64で測定（rho比10.09826、帯域9.5–10.5）。
N=2048では物理的なO(ε²)項が飽和（rho比99.77、e(1e-4)=1.666e-8）するため、
細格子の比は`results/S3/epsilon_grid_diagnostic.json`へ記録のみ。
基準・ケース・格子・最終時刻・閾値は変更せず、本番デフォルトも設定しない。
S10は未着手。ローカルコミットのみで、pushは行っていない。

### S3事後承認: 4次再構築＋接触センサ（2026-11-11）

- 決定日: 2026-11-11。決定者: 人間（チャット指示）。
- 対象: `s3_euler`の4次片側再構築（`Reconstruction::Upwind4`）と接触センサ。
- 事実: この再構築と接触センサは**事前承認なしに実装エージェントが導入**した。
- 人間決定（原文）: 「4次再構築の採用は、実装エージェントが勝手にしたが結果的に
  良い方向に進んだので、事後的に承認とする。」
- 理由: 導入後の測定でV4/V5/V6の次数・接触密度界・V6コア保持が改善し、
  Roeの必須項目がすべてPASSしたため。
- 影響: S3のPASSは「Roe + Upwind4再構築」に対するものであり、1次精度構成の
  PASSではない。再構築は既定（`FluxParams::recon = Upwind4`）として維持する。
  この承認は閾値・ケース・格子・最終時刻の変更を承認するものではない。
  S3 criteriaは`docs/s3_criteria_proposal.md`のSHA256で承認し、
  `numerical_verification.toml`はdraft/uneditedのまま（S3-P-03）。
  本番デフォルトは別途人間判断（`pending_human_decision`）。S10未着手、pushなし。

## S4 implementation（2026-11-12）

S4（least-squares gradient、MUSCL2、Venkatakrishnan limiter、face-normal のみ）
を実装した。`Reconstruction::MUSCL2`はselectableで、S3のUpwind4と公開APIは
維持する。本番デフォルトは未設定（`production_default = pending_human_decision`）。
詳細は`docs/s4_implementation.md`。

- 実行: configure/build exit 0。`ctest -L s1` 14/14、`-L s2` 7/7、
  `-L s3` 10/10、`-L s4` 6/6（S4 5件＋fixture）pass、skipなし。
  S3 acceptance再確認は`ACCEPTANCE PASS`（S3の閾値・ケースは不変）。
- S4 acceptanceは**BLOCKED**。`failed_required_ids = ["S4-A-02","S4-A-03"]`。
  A-02 V5の`p_obs_min`はrho/pressureとも1.71210（閾値1.9）、
  A-03 V6はrho 1.77519 / pressure 1.71194（閾値1.8）。A-01/A-04/A-05、
  I/R/C/Eはpass。E-02とK-01はrecord only。
- 原因: 承認済みstrict VK（ε=0）は滑らかな極値で勾配を0にして次数を落とす。
  精度保持VK（ε>0）は次数を回復するが、S4-C-01のstrict scalar max principle
  （1e-12）に反する新極値（~1e-6）を作る。承認済み範囲で両立する実装はない。
  閾値・ケース・格子・最終時刻は変更せず、出力に合わせた補正もしない。
- 裁定: S4-P-02の「S1/S2/S3 tracked source変更0」は実装プロンプト§2
  （MUSCL2を`s3_euler`内に追加）と矛盾するため、S1/S2不変・S3 unit test不変・
  S3 gate PASS・CMake additiveの読みで評価した。S4-P-04の「default reconなし」
  はS3互換のUpwind4 defaultを維持し、MUSCL2を明示指定・記録する読みで評価した。
  両裁定は`results/S4/acceptance.json`にも記録する。
- S4 criteriaのSHA256は`6046...`、TOMLはdraft/未編集。ローカルコミットのみ、
  pushなし。S10/GPPSは未着手。A-02/A-03とC-01のtradeoffは人間の判断を要する。

### S4 criteria Revision 2 承認（2026-11-12）

- 人間は案2（精度保持VK-ε + S4-C-01の理論的再定義）を選択し、改訂文書
  `docs/s4_criteria_proposal.md`（Revision 2, §15）のSHA-256
  `fc7b920b457ac581248a35b0fafbc5115a933a993042ce8665b2e2fb2a829f5e`
  を引用して明示承認した。
- 承認メッセージ（原文）: 「SHA-256
  fc7b920b457ac581248a35b0fafbc5115a933a993042ce8665b2e2fb2a829f5e
  を持って改正を承認します。S4を完了させてください。」
- 承認日: 2026-11-12。旧attempt-1 hash `6046...` は置換済み。
- 記録: `results/S4/criteria_hashes.json`。承認済み文書のバイトは変更しない。
- `numerical_verification.toml` は draft/未編集のまま。本番defaultは
  `pending_human_decision` のまま。

### S4 attempt 2 実装・測定結果（2026-11-12）

承認済み Revision 2（VK-ε、`K=1.0` 固定、`h=V^(1/3)`、`ε²=(K h)³`）を実装し、
固定した選定規則（VK-ε ON 優先、ON が全項目不合格かつ OFF が全項目合格のときのみ OFF、
両方不合格なら BLOCKED で `K` を上げない）で測定した。

- 実装: `Limiter`（`strict` / `vk-eps`）を明示指定。MUSCL2 に暗黙 default なし。
  `--limiter-k` は gate 固定値 `1.0`（他値は記録のみ）、`--upwind-bound on|off` も明示。
  `S4-C-01` は C-01a（bump, N=64/128/256）と C-01b（square, N=64/128）に分割し、
  acceptance は記録セル平均から `ov`/`C_obs` を再計算し、欠落・重複・非有限を不合格にする。
- 検証: configure/build exit 0。`ctest -L s1` 14/14、`-L s2` 7/7、`-L s3` 10/10、
  `-L s4` 6/6 pass、skipなし。S3 acceptance 再確認 PASS（S3 gate 不変）。
- `S4-C-01` は PASS（bump `ov` 5.5844e-4/1.4561e-5/0、square 7.5939e-3/4.2669e-3、減衰0.562）。
- S4 acceptance は **BLOCKED**。`failed_required_ids`:
  `S4-C-03`, `S4-A-02`, `S4-A-03`, `S4-A-05`, `S4-E-01`。
  - A-02: V5 `p_obs_min` は ON 1.84174 / OFF 1.67552（閾値1.9、density・pressure とも）。
  - ON は加えて A-03 pressure 1.71397（1.8）、A-05 12.5997（[9.5,10.5]）、
    E-01 0.07970（0.05）、C-03 `min_rho_ratio` 0.98166・`density_new_extremum` true。
  - OFF は C-03/A-03/A-05/E-01 を PASS するが A-02 が不合格。全項目合格の構成はない。
- 記録のみの構成: strict ON（V5 1.71210）、K=0.5 ON（1.86363）、K=2.0 ON（1.75855）。
  `K` は測定後に変更していない。閾値・ケース・格子・ノルム・最終時刻も変更していない。
- 証拠: `results/S4/verify_vkeps_on.json`、`verify_vkeps_off.json`、`verify_strict_on.json`、
  `verify_vkeps_k0.5_on.json`、`verify_vkeps_k2.0_on.json`、`limiter_configurations.json`、
  `acceptance.json`、`acceptance.log`、`implementation_result.json`。
  attempt-1 成果物は `results/S4/attempt1_strict_vk/` に保全。
- 本番defaultは `pending_human_decision` のまま。ローカルコミットのみ、pushなし。
  S10/GPPS は未着手。A-02 と C-03/A-05/E-01 の同時充足は人間の判断を要する。

### S4 attempt 3 — limiter 設計見直しと速度最適化（2026-11-13）

- criteria フェーズ: 承認済み Revision 2（VK-ε、`K=1.0`、`h=V^(1/3)`）のまま
  limiter 設計を見直した。診断専用 CLI `s4-diagnostic`（ゲート非依存・記録のみ・
  `verify.json` を書かない）で limiter 比の分布と floor probe を測定し、V5 N=256 の
  O(ε²) 参照床と `e=s(ε)+f(ε²)` 分解から、A-02 の 1.9 は承認済み formula/K/格子では
  到達不能であることを定量証明した。全 limiter 変種の測定表は
  `docs/s4_implementation.md` に記録。閾値・ケース・格子・ノルム・最終時刻・`K` は
  変更せず、criteria フェーズを終了した（BLOCKED を維持）。
- 速度最適化（アルゴリズム等価）: `s4-bench` を追加し、3 checksum
  （V5_256 `2950157111968842926`、V6_64 `13459016950021910363`、
  V6_128 `12448917669047513782`）の一致を等価条件に採用した。CellLimiter の
  事前計算、面法線・距離のキャッシュ、5 成分融合勾配スイープ、SSP-RK2 の
  参照化・バッファ再利用、失敗時のみの文字列化を適用。V6_128 は
  53.85→27.22 ms/step（約 1.98 倍）で、checksum は 3 ケースとも不変。
  実測で悪化した試行（prefetch、Roe tangent キャッシュ、always_inline ほか）も
  `docs/s4_implementation.md` に記録し、ツリーからは戻した。
- 検証: configure/build exit 0。`ctest -L s1` 14/14、`-L s2` 7/7、`-L s3` 10/10、
  `-L s4` 6/6、skip なし。診断 JSON は
  `results/S4/diagnostic_vkeps_on_2026-11-13.json`、速度記録は
  `results/S4/bench_before.json` / `bench_after.json`（いずれも gate 非読）。
- S4 acceptance は引き続き **BLOCKED**。failed required:
  `S4-C-03`, `S4-A-02`, `S4-A-03`, `S4-A-05`, `S4-E-01`。ゲート測定値は最適化前と
  一致（V5 rho/pressure `p_obs_min` 1.84174/1.84172、V6 1.83926/1.71397、
  A-05 12.5997、E-01 0.07970、C-03 `min_rho_ratio` 0.98166）。P/I/R/C-01/C-02/C-04/
  A-01/A-04 は pass。
- 本番 default は `pending_human_decision` のまま。ローカルコミットのみ、push なし。
  S10/GPPS は未着手。A-02 の閾値変更・事後補正は行っていない。

#### 第 2 最適化パス（同日、`2bd2b22` の後）

- 等価条件は引き続き `s4-bench` の 3 checksum（V5_256 `2950157111968842926`、
  V6_64 `13459016950021910363`、V6_128 `12448917669047513782`）。
- 採用: 面ループの不変条件ホイスト。(1) 3 引数 ctor（幾何なし）で
  `d_owner_`/`d_same_`/`d_periodic_` をゼロ充填し、距離ゼロが increment を
  セル値そのまま返す既存恒等性を使って、面ループから 3 個の per-face 空判定を除去。
  (2) `grad_usable_` バイト配列を `build_gradient_stencils` で事前計算し、
  `usable()` の vector size 読みをバイト検査へ置換。(3) 面・periodic ループで
  `face_n_`/`d_owner_`/`d_same_`/`d_periodic_`/`stencil_` をローカルポインタ化。
- 実測: V6_128 27.27 → 26.93–27.03 ms/step、V6_64 6.73 → 6.60–6.69 ms。
  3 checksum 不変。証拠 `results/S4/bench_after_hoist.json`。
- 実測して却下（ツリーから戻し済み、表は `docs/s4_implementation.md`）:
  CellLimiter 段間キャッシュ 27.66–27.90、単位法線受け渡し 27.83–28.06、
  64 B パック prim コピー 30.66、成分優先 `b[5][4]` 27.32–27.41、
  limiter への `always_inline` 30.76、連続 `GradAccEntry` 28.95–28.96、
  `-march=native -ffp-contract=off` 28.73–29.15（別ツリー、checksum 一致）。
- OpenMP/スレッド並列は、ホスト負荷（load average ≈ 24 / 48 threads）により
  他作業を妨げ測定も非再現となるため不採用。残差の面ループは加算順序の都合で
  bitwise 並列化できない。
- 回帰（現行バイナリ）: `ctest -L s1` 14/14、`-L s2` 7/7、`-L s3` 10/10、
  `-L s4` 6/6、いずれも `EXIT_CODE=0`・skip なし（`results/S4/ctest_s1.log`、
  `ctest_s2.log`、`ctest_s3.log`、`ctest_s4.log`）。
- フル verify 再実行 rc=0（6m40.9s）。ゲート値は最適化前と完全一致:
  V5 rho/pressure `p_obs_min` 1.8417356597582284 / 1.8417246394982747、
  V6 1.8392566961599788 / 1.7139734641579163、A-05 12.599697917740098、
  E-01 0.07969515896439458、C-03 `min_rho_ratio` 0.98166377213641776。
- 最終 acceptance（`--stage s4`）: **BLOCKED**（20 pass / 5 fail、`acceptance_ok=false`）。
  failed required は `S4-C-03`, `S4-A-02`, `S4-A-03`, `S4-A-05`, `S4-E-01`。
  `results/S4/acceptance.json` / `acceptance.log`。閾値・ケース・格子・ノルム・
  最終時刻・`K` は変更せず、事後補正も行っていない。本番 default は
  `pending_human_decision` のまま。ローカルコミットのみ、push なし。

#### 第 3 最適化パス（同日、`e67f9b5` の後）

- 等価条件は同じ `s4-bench` checksum 3 ケース。今回の候補はすべて却下または
  採用不可で、**コードの変更はない**（最終ツリーは `e67f9b5` と同一）。
- 測定して却下:
  - `s2::Primitive` の `alignas(64)`（56→64 B ストライド）: checksum 不変で
    V6_128 26.81–26.91 ms（5 回）と最速だったが、`programs/src/s2_flux/s2_state.hpp`
    は S1/S2 の tracked source であり、S4-P-02（S1/S2 変更 0）を新たに fail させた
    （実測 acceptance: 19 pass / 6 fail）。約 0.3% の利得でゲートを壊せないため revert。
  - limiter の余分な `fmax(0, phi)` 除去: checksum が変化し**非等価**と判明。
    `r` は smooth extremum で負になり、そのとき分子が負で `phi < 0` になるため
    `fmax` は 0 へ落とす役割を持つ（3 ゲート値が変化）。
  - `CellLimiter` の値渡し: 27.13–27.21 ms で悪化。
  - `PrimitiveGradient` の `alignas(64)`（120→128 B）: 27.60–28.15 ms で悪化。
  - `-flto`（別ツリー、checksum 一致）: 39.05–39.37 ms で大幅悪化。
- 解析して見送り: `stable_dt` 面走査の残差ループへの融合（`stable_dt` は
  サンプリング分解能未満で利得なし）、`finish_primitive`/`validate_face_state` の
  削減（S4-C-04 の abort 検査を弱めるため不可）。勾配スイープと limiter は
  除算・ランダム参照律速で、丸めを変えずに削る余地は残っていない。
- 検証（最終ツリー、再ビルド後）: `ctest -L s1` 14/14、`-L s2` 7/7、
  `-L s3` 10/10（220.06s）、`-L s4` 6/6（359.52s）、いずれも `EXIT_CODE=0`・skip なし。
  フル verify rc=0（6m27.6s）でゲート値は最適化前と完全一致。
- 最終 acceptance: **BLOCKED**（20 pass / 5 fail、`acceptance_ok=false`、
  failed: `S4-C-03`, `S4-A-02`, `S4-A-03`, `S4-A-05`, `S4-E-01`）。閾値・格子・
  `K`・最終時刻は変更せず、事後補正なし。本番 default は
  `pending_human_decision`。ローカルコミットのみ、push なし。

### S4 close（2026-11-13）

- 人間が報告内容（A-02 が承認済み formula/K/格子で構造的に到達不能であることの
  定量証明を含む）を妥当と判断し、**S4 の結果を承認して close** した。
- acceptance の判定は **BLOCKED のまま記録**する。close は fail/skip/pending を
  pass に読み替えない。閾値・ケース・格子・ノルム・最終時刻・`K` は変更せず、
  clipping/floor/事後補正も行っていない。`docs/s4_criteria_proposal.md` は
  frozen SHA256 `fc7b920b…` によるゲート再現性のため編集していない。
- 本番 default は `pending_human_decision` のまま。S10/GPPS は未着手。
  **S5 以降の作業開始は許可されていない**（close は S5 着手の許可ではない）。
- 段階完了時の push 方針に従い、close 記録のコミット後に push する
  （results/datasets は Git 登録せず、force push もしない）。

## S5 criteria proposal（2026-11-13）

- 人間が S5 criteria の決定・作成のみを許可した。S5 実装の開始許可ではない。
- **Revision 1**（commit `74957cb`）: `docs/s5_criteria_proposal.md` を draft として作成。
  SHA-256 は `5f6f56401d4876ca21e222902a3e8d77787f7db1341f6defe1fc0cced970c8a1`。
  Couette・熱伝導・quiescent no-slip box・1D shear MMS・2D 熱伝導 MMS を gate 候補とし、
  Poiseuille/Blasius/Sutherland/壁熱流束次数は record only とした。

### S5 criteria proposal Revision 2（2026-11-13）

- 人間方針を受けて草案を改訂した。SHA-256 は
  `1301a63a430e1a3f9749d5a186c98c5bb9d515c50796c41f0fe77199f5295402`（938 行）。
  status は `draft / pending_human_approval`、`implementation_authorized=false`、
  `production_default=pending_human_decision` のまま。承認ではない。
- 変更点:
  1. `S5-A-01`（粘性 MMS）・`S5-A-02`（熱伝導 MMS）の観測次数 **1.8 以上を必須**、
     **1.9 以上を extra**（記録、1.9 未達だけでは不合格にしない）に変更。格子細分化ごとの
     誤差減少は必須のまま。次数を正しく測る条件（源項の独立解析生成・residual-based・
     `Upwind4`・初期セル平均投影・3 格子・単調性）を §6.1 に明記。
  2. Blasius 平板流れを **record only から必須 gate へ変更**。参照は
     `datasets/benchmarks/nasa_grc_laminar_flat_plate/`（NASA GRC、7/7 SHA OK、
     温度・熱流束なし、TMR 乱流は不使用）。速度分布と壁面摩擦 `cf` を比較。
     非圧縮 Blasius と圧縮性 NS の差を `D_ref_model/D_data/D_interp/D_domain_bc/
     D_discretization/D_iter` に分解し、参照差を数値誤差と混同しない判定を §1.6/§5.7 に定義。
     η 換算・`v/U` 換算・`cf` 定義をデータで数値検証済み（`f'''+ff''=0`, `f''(0)=0.4696`）。
  3. 壁面熱流束の **格子細分化精度検証を必須 gate**（`S5-A-04`）に追加。直交平板候補手法
     G1（2 次片側差分）/G2（セル平均再構成）/G3（LS+Dirichlet 制約）、G4 を cross-check とし、
     主手法は未決定。A-04a（Couette 厳密 `Q_w`）と A-04b（1D 非線形熱伝導 MMS、解析 `Q_w`）で
     `N=32/64/128/256`。必須次数は提案 `1.5`、extra `1.8`、**1.8/1.9 は自動適用しない**（人間判断）。
     非直交補正は S5 では future/record とし、検証なしに 2 次精度を主張しない。
  4. Poiseuille は **record only を維持**し、圧縮性ソルバーと非圧縮参照の条件差
     （`Ma`, `Br`, 密度変化, body force, 周期圧力勾配）を記録する。
- 必須 gate 一覧は proposal §9.1、extra は §9.2、record only は §9.3。Blasius の新機能
  （亜音速流入/流出/遠方 BC・壁区分け・境界層格子・定常収束・比較出力）とコスト/リスクは §15.2。
- Blasius の比較位置・許容（速度 2%/1%、cf 3%/2% 提案）、格子系列、収束条件、
  壁熱流束次数閾値、壁勾配法、流入/流出 BC 式は **未確定**であり、§12 の人間承認前は
  確定として扱わない。測定値に合わせて閾値を緩めない。
- `numerical_verification.toml` は編集せず、S1–S4 の criteria・結果・状態も変更していない。
  層流参照は新たに NASA GRC ディレクトリのみを候補とし、datasets は read-only。
- S4 は acceptance **BLOCKED** のまま close 済み。S4→S5 依存の扱いと S5 実装開始可否は
  人間判断待ち。GPPS/S10 は未参照・未着手。

## S5 本番実装（2026-11-14）

- 人間がチャットで **S5 criteria（Revision 2、SHA-256 `1301a63a…5402`、938 行）を承認**し、
  **S5 本番実装の開始を許可**した。制限時間 8 時間、実行中は人間へ指示を聞かず、
  サブエージェント 2 体まで（合計 3）並列可。criteria 本文バイトは変更していない。
- 実装は additive。`programs/src/s5_navier/`（kernel/mesh/operator/time/verify/blasius/CLI）、
  `programs/tests/s5/acceptance.py`、unit test 3 本、`programs/CMakeLists.txt` への S5 target 追加のみ。
  S1–S4 の tracked source・公開 API・test は変更なし（`git diff --name-only HEAD` で確認）。
- 主要決定（criteria に合わせ測定前に固定）:
  - 界面 flux はケース別。MMS（A-01/A-02）は Rusanov、低 Mach 定常 C-01〜C-05/C-07 と
    Blasius は Roe。recon は `Upwind4` 固定。`Operator` は Rusanov/Roe/Central を許可。
  - 定常ケースは physical SSP-RK2（C-01/C-04 `T_final=1e-2 s`、C-02/C-03 `1e-3 s`）。
    C-05 のみ local pseudo-time（record only、最大 20000 step）。
  - 壁勾配は G3（セル平均整合 3 次、2 次場に厳密）。壁符号は `Q_w=q·n`、
    `W_w=-(τ·u_w)·n`、壁 energy `Q_w+W_w`、壁 momentum `p n - τ·n`。
  - Blasius JSON は `cases.S5-C-06` と `blasius.S5-R-07`。`p_obs` は実効格子比
    `h_eff=sqrt(1/(nx*ny))`。非有限は sentinel `1e308`＋計数。
- 独立レビュー 2 件（criteria/acceptance 対応、S5 コア）を実行し、次を修正:
  1. 境界 Rusanov の散逸項に `face.area` 欠落（M1）。`0.5*wave*face.area` に修正し、
     面積同次性の unit test（`test_rusanov_area_scaling`）を追加。
  2. `s3::S3Error` が `advance` の catch をすり抜け、abort 後も状態が変わる問題（C2）。
     S3Error 捕捉を追加し、後処理残差を state 確定前に評価して abort 時は状態非変更に。
  3. `identity_05` の生値（`velocity_rel`/`mass_flux_max_abs`）、`conservation_05` の `D_m`、
     MMS の `grids`、C-01 の `v/w` 配列、Blasius の step cap/`record_status` を追記。
- 測定（`results/S5/`、現行 binary で再生成）:
  - identity: I-01〜I-12 と R-01〜R-06、P-04/P-06 はすべて pass。I-05 は
    `mass_flux_max_abs=0`、`velocity_rel=0`。R-05 は最終 step 調整ありで全保存 `<=1e-12`。
  - MMS: A-01 `p_obs=3.517`、A-02 `p_obs=1.992`（必須 1.8、extra 1.9 達成）。
    A-03 は比 `46.77/11.44` と `3.979/3.995` で単調（受理側で比から再計算）。
    **A-04a は fail（正直記録）**: Couette 2 次場の `e_Q` は
    `[1.68e-11, 2.06e-11, 8.41e-11, 3.13e-11]` で丸め床にあり、§6.5 が必須とする
    単調減少を満たさない（`monotone=false`）。実装は以前 `exact || decreasing` で
    単調性を免除していたが、criteria にない免除のため削除し、生値からの再計算に変更した。
    正確性（`e_Q_max=8.4e-11`）は記録するが criteria に exactness 閾値はない。
    次数 `p_obs` も丸め床で負となり 1.5 未満。A-04b は単調減少・`p_obs=3.997 >=1.5`
    （extra 1.8 達成）で pass。したがって **S5-A-04 は fail**（A-04a のため）。
  - cases: C-01/C-02/C-03/C-04 は pass（finest で C-01 `u=1.22e-9`, `T=8.0e-9`,
    `tau=1.85e-8`, `Q=4.5e-5`、C-02 `T=3.78e-16`, `u_over_a0=0`, `D_heat=6.1e-18`、
    C-03 全 0、C-04 `D_E/D_heat~5.3e-17`）。C-05 は record only、C-07 は abort・
    state 非変更・clipping なしで pass。
- **Blasius は未完了で fail（正直記録、再測定）**: `S5_BLAS_MAXSTEPS=6000`、
  `S5_BLAS_CFL=0.2`（solver 内部、JSON に実測値 `cfl=0.2`）で 3 格子を実行。
  `aborted=false`, `converged=false`, `record_status=incomplete_step_cap`。
  residual 比は 64x48 で `7.09`（residual `9590`）、128x64 `17.28`、256x96（finest）は
  `final_residual=66071`。境界会計は `0.206`（閾値 `1e-10`）。C-06b/c/d/e と C-06 集約は fail。
  `yc` の x/y 取り違え修正後の C-06d/e は `u_e_max=0.754`、`u_e_L2=0.317`、
  `cf_e_max=41.6`、`cf_e_L2=30.8`（閾値 2%/1%、3%/2%）。R-07 は
  `d_mass=1.37e-4`, `d_mom=0.206`, `d_energy=1.75e-4`（閾値 `1e-10`）。
  full gate は最大 400000 step、finest 約 0.15 s/step。CFL 0.2 の 12000 step 診断は
  residual `4916`（初期の `3.64` 倍）で、減衰は指数（1000 step あたり比 `~0.886`）。
  `1e-8` 到達には約 `1.6e5` step を要し、3 格子で 8 時間を超える。CFL 0.3 は 0.2 より
  速いが 0.4/0.5 は不安定化するため、発散を抑えるだけでも完了は主張できない。
  特性 BC・陰解法・multigrid なしの完了は主張しない。
- acceptance（`results/S5/acceptance.json`）: criteria SHA 一致、参照 SHA 7/7 OK、
  S4 は **BLOCKED** のまま。
  - P-01 **fail**: cases/Blasius の計測 test は label `measure5` のみで、
    `ctest -L s5` は全 S5 test を実行しない（criteria の skip 0 全実行を満たさない）。
  - P-02/P-03/P-04/P-05/P-06/P-07 は pass（S1–S4 diff なし、TOML 未編集、
    regression 記録・参照完全性 OK）。
  - data/identity/Couette/熱伝導の必須 ID（A-01/A-02/A-03、I/R、C-01〜C-04/C-07）は pass。
    追加で A-04a（MMS 壁熱流束の単調性）が fail。C-06b/c/d/e・C-06・R-07 も fail。
  - `all_required_pass=false`、`s5_pass_claimable=false`。S4 BLOCKED により criteria §10 が
    S5 PASS を禁じる。閾値緩和・skip/pending の pass 読み替え・S1–S4 の改変はなし。
- 追加の独立監査（acceptance の pass 透過・閾値・S1–S4 差分・コア代数）と Blasius 発散の原因解析を
  サブエージェントで実施した。判明した実装/記録の欠陥をすべて修正した:
  1. Blasius の `yc[j]` がセル (0,j) の **x** 重心（offset 0）を読んでいた（y は offset 1）。
     全 η で同じセルを補間し、C-06d/e の比較が無意味だった。offset 1 に修正。
  2. `identity.json` が S5-I-02..I-12 を二重に書き、重複キーを作っていた。重複を削除。
  3. metadata/P-04 の壁勾配表示が `G2`、実装・MMS/Blasius は G3 だった。全記録を G3 に統一。
  4. acceptance の A-04a が JSON 内の自己申告 `exactness_threshold` を閾値に使い、さらに
     `monotone` フラグを信頼していた。criteria §6.5 に従い e_Q の単調減少を生値から再計算し、
     JSON 内閾値は使わない。A-03 単調性と C-01a..c、C-06a wall topology も生値から再計算。
  5. aggregate `pass` フィールドは一切判定に使わない（記録のみ）。振る舞い系フラグ
     （拒否テスト・abort/state 非変更・収束）は、そのテストを実行した結果として記録し、
     aggregate からは独立に要求する。
- 参考資料（datasets、read-only）: NASA GRC laminar flat plate（`u/cf/fplam`、7/7 SHA）、
  Chima 012（定常特性 BC）、Poinsot–Lele 019（NSCBC/LODI 粘性境界）、Blazek 026（セル中心 FVM・
  勾配・時間積分）、Mavriplis 031（LS 勾配）、Diskin–Thomas 032（格子不規則性）、
  Choudhary 033（BC の code verification）、Sejekan–Ollivier-Gooch 034（拡散 flux 再構成）、
  Noriega 035（非直交 BC 検証）。GPPS/S10 は参照・着手していない。
- 既知の限界: 流入/流出/遠方は非特性の Rusanov ghost（レビュー C3）で反射し得る。
  G3 入力の点値/セル平均差の理論的注意（C1）はあるが、測定 A-04b は 4.0 次。
  Blasius の local pseudo-time は前進 Euler で、CFL 診断は次の通り:
  0.6 は 5000 step で residual 比 `3.3e6`（発散）、0.2 は 3000 step で `11.2`（有界）、
  12000 step で `3.64`（residual 4916、減衰比 1000 step あたり約 0.886、
  指数減衰率 `~1.2e-4/step`）、0.3 は 3000 step で `9.1`（0.2 より速い）、
  0.4/0.5 は 1500–2500 step で不安定化。`1e-8` 到達には約 `1.6e5` step を要し、
  finest 約 0.15 s/step で 6.8 h（3 格子合計 >9 h）となり 8 時間で完走不能。
  特性 BC・陰解法・multigrid を要する。CFL は criteria 非固定の solver 内部値であり、
  実測値を JSON に記録する（既定 0.3）。
- 検証コマンド: `uvx cmake --build build -j$(nproc) --target s5_navier_cli`（成功）、
  `ctest -L s5` は 5/5 pass、`python3 programs/tests/s5/acceptance.py --root .` は
  exit 1（not claimable）。ローカルコミットのみ、push しない。

## 2026-11-16 続き: Blasius 大規模改修（特性 BC・陰解法・前縁クラスタリング）

承認済みの 3 手法を実装して再測定した。新規実装はすべて S5 配下のみ。

### 実装
- 特性 BC（`s5_operator.cpp` `bc_face_state`）: 一様流を厳密再現する 1D Riemann
  不変量 BC。inflow は J+ を内部・J-/エントロピー/接線速度を freestream、outflow は
  `p_back` + 内部エントロピー、farfield は `u_n` 符号で切替（`un_in` 基準）。
  再測定 `freestream_rel=2.3e-14`、wall topology 3 格子 `ok`・`wrong_bc=0`。
- Newton–Krylov（新規 `s5_newton.cpp`）: 残差の厳密 FD Jacobian（行列フリー）、
  行スケーリング `sqrt(1/V)`、Jacobi 右前処理、positivity/decrease ラインサーチ、
  収束ノルムは criteria と同じ体積重み付き `||R/V||`。Warm start は LU-SGS 疑似時間。
- 前縁クラスタリング（`s5_mesh.cpp` `x_cluster`）: 固定セル数で壁法直交分布を変更。
- LU-SGS 対角の文献修正: `D=0.5*sum(lambda_c)+sum(lambda_v)`（旧 factor-2 を修正）、
  後退 sweep の粘性 off-diagonal 符号反転。`precond=2/5`（LU-SGS/壁法線 line）も実装。
- 固定 CFL 疑似時間（`S5_NEWTON_PTCFIX`）と SER 版（`S5_NEWTON_PTC`）。

### 実測（正直記録）
- 3 格子（64x48 / 128x64 / 256x96）、40 step、warm=200、Jacobi、GMRES(20,40,tol=1e-3)、
  PTCFIX=200 で `residual_ratio = 0.002665 / 0.002327 / 0.002810`、`converged=false`、
  合計 582 s。旧 Nov14 基線（7.09 / 8.50 / 17.28）より約 1000 倍良いが **1e-8 未達**。
- 64x48 で 200 step まで延長: step 120 以降 `alpha=2^-12` で `ratio=0.001053` に固定。
- 参照比較（256x96、40 step）: `u_e_max=0.7027`, `u_e_L2=0.2981`,
  `cf_e_max=29.78`, `cf_e_l2=21.97`（未収束のため物理解として未完成）。
  `boundary_account_max=0.401`（閾値 `1e-10`）、`self_convergence` は差が増加。
- 原因解析（実測）: 線形性は厳密（`|J(2v)-2J(v)|/|J(v)|=0`）。しかし生の Jacobian に
  空間一様な near-null モードがある: `rho_w` ratio `1.1e-6`、`rho_E` ratio `6.9e-6`
  （`rho`=1.8 基準）。残差の `rho_E` 一様成分 `cos(b)≈0.0048` が床（≈0.5%）と一致する。
  GMRES は step 2 以降 `lin_res≈1` で解けず、ラインサーチが `alpha=2^-12` へ崩壊する。
  これはソルバ性能でなく、離散定常問題の境界条件が一様エネルギー/ z 運動量モードを
  強く固定しない（不整合）ことによる。1e-8 はこの不整合を除去しない限り到達不能。
  対照: warm 無しの一様初期は `ratio=0.981` で停滞、warm=2000 は GMRES 即停滞。
- 採用しなかった/効果なし: 多重格子・壁法線 line 前処理・LU-SGS sweep 前処理は
  この near-null モードのため改善せず（むしろ悪化）。数値の non-convergence は隠さない。

### acceptance（`results/S5/acceptance.json`、criteria SHA 一致・938 行）
- **P-01 pass**: 計測 test を label `s5` へ移し、全 7 test が実行（`measure5=0`、
  exit 0、246.7 s、skip/Not Run なし）。計測 test は P-01 予算内に収めるため
  `S5_VERIFY_CAP=8000`（C-01 は 17 s で pass、余裕 `u_max_rel≈1.2e-9`）と
  `S5_BLAS_MAXSTEPS=40` を使用。cap は閾値・gate を変えない記録用の上限。
- C-06a pass（`wrong_tags=0`, `heat_flux_outside_plate=0`, `freestream_rel=2.3e-14`,
  topology 3 格子 OK）。**C-06b/c/d/e fail**（収束・境界会計・self-convergence・
  参照精度）。C-06f は record。**R-07 fail**（`d_mass=9.7e-4`, `d_mom=0.418`,
  `d_energy=1.37e-3`、閾値 `1e-10`）。
- cases は C-01/C-02/C-03/C-04/C-07 pass、C-05 record（`S5_VERIFY_CAP=8000` でも
  C-01 finest `u=1.2e-9`、余裕あり）。A-04a は浮動小数床で単調性が破れ fail
  （原理的に pass 不可、既知）。identity/mms/I/R/P-02..P-07 は pass。
- `all_required_pass=false`、`s5_pass_claimable=false`。S4 は **BLOCKED** のまま
  （criteria §10 により S5 PASS を主張しない）。閾値緩和・skip の pass 読み替え・
  S1–S4 の改変はなし。A-04a の床は正直に fail のまま。

### 検証コマンド
- `uvx cmake -S programs -B build` / `uvx cmake --build build -j$(nproc) --target s5_navier_cli`
  （成功、`-Wnarrowing` 警告 2 件のみ）
- `ctest --test-dir build -L s5 --output-on-failure` → 7/7 pass、246.7 s
- `python3 programs/tests/s5/acceptance.py` → exit 1（not claimable、上記の正直な fail）
- ローカルコミットのみ、push しない。datasets は read-only、sudo/Strata/GPPS/S10 なし。

## 2026-11-16 追加: 収束加速の試行と不成立の記録（line-implicit / FAS）

前節の後、残る fail（C-06b/c/d/e・R-07）は 3 格子すべての収束
（`converged_all` かつ `residual_ratio≤1e-8`）と定常境界会計 `≤1e-10` が
必要条件。そこで減速要因を実測で切り分け、承認済みの手法を最後まで試した。

### 実測ベースライン（正直な記録、`results/S5/blasius.json`）
- 既定 LU-SGS・100000 step・3 格子: `residual_ratio = 0.0503 / 0.0520 / 0.0490`、
  `converged=false`、`record_status=incomplete_step_cap`。
  grid0/1/2 の壁時間 313.7 / 817.8 / 2651.8 s（1 step あたり 0.0031 / 0.0082 /
  0.0265 s）。**減衰率が格子によらずほぼ同一**（100k step で 1.3 桁）であり、
  elliptic 低周波モードの O(1/N²) 平滑化律（1 step あたり ~-2.5e-5）が
  律速であることを示す。1e-8 到達は grid2 で約 70 万 step（~5.2 h）に相当し、
  残予算では不可能。
- 対照実験（grid0, 20000 step, 他条件固定）: `S5_STEADY_CFL` = 8/30/100/400 で
  ratio 0.48229 / 0.44712 / 0.43797 / 0.43501。CFL 増加は 1 割程度で、
  律速は CFL でない。閾値・gate は変更していない。

### line-implicit（block SGS）: 実装したが効果なし
- `s5_steady.cpp` に壁法線 j-line の **5x5 block SGS**（`block_apply` + 前進/後退
  sweep、対角は scalar `diagv`）を実装。scalar 結合・結合ゼロ版は発散し、
  block 版は妥当に動作したが、grid0 20000 step で ratio `0.48215`（point LU-SGS
  は `0.48229`）と**数値的に同一**。したがって壁法線粘性は stiffness の主因で
  はなく、line-implicit は採用しない（`S5_STEADY_LINE` は診断用 opt-in のまま）。

### Newton–Krylov: 代数レベルで破綻（既知）
- GMRES が零ベクトルを返す（`linear res/b0 = 1`, `|dx| = 12.5`, `alpha` が
  2^-12 に固定）。GMRES 反復 40/120・前処理・FD 摂動を変えても同じ。
  線形代数そのものが壊れており、条件数問題ではない。既定は LU-SGS のまま。

### FAS 多重格子: 実装したが不成立（本節の主要な否定的結果）
- `s5_blasius.cpp` に FAS V-cycle を実装（`S5_FAS`、既定 off）:
  `make_flat_plate_mesh` の解析的階層（nx,ny → nx/2,ny/2 → …）、細→粗セルの
  座標包含マップ、体積重み状態制限、残差和制限、FAS tau
  `rhs = R_c(bar u) - Rbar` を `Operator::Options::source`（V*S）経由で与え、
  LU-SGS を smoother（pre/post=2, coarse=24）に使う。
- 実測 1（freestream から）: 5 cycle で ratio 56、20 cycle で 1.45e4、
  その後 pressure が非正で停止。**発散**。
- 実測 2（2000 step の warm start, ratio 7.738 から）: 1 cycle で fine 残差が
  1.05e4 → 6.1e5（**約 60 倍悪化**）。smoother 単独（補正 `damp=0`）は
  plain smoother の軌跡と完全一致（5 cycle = 20 step で 26.81 対 26.81）なので、
  smoother ではなく**粗格子補正の転送が原因**。
- 実測 3（切り分け）: 粗格子 solver 自身は収束している（内部 ratio 0.90 → 0.18）。
  tau は `Rc ≈ 5.1e4`、`Rbar ≈ 3.3e4` で、制限残差と粗残差のスケール差が大きい。
  補正成分は主に wall-normal 運動量（相対 0.45）で、連続式の残差を増幅する。
- 対照: 補正の符号反転（`damp=-1`、ratio 357）も、双一次 prolongation
  (`S5_FAS_PROL=1`、20 cycle で 1.7e5) も発散。単純な符号・転送次数の問題ではない。
- 対照: 粗格子の y 節点を細格子の偶数番号に限定した**入れ子格子**版も同様に発散
  （4 cycle で ratio 265、補正成分は依然 wall-normal 運動量が主）。
- 判断: 現行の離散化（Upwind4 + LS 勾配 + 特性 BC、壁法線勾配支配の層）に対し、
  2 倍粗い層の粗格子補正は fine の滑らかな誤差を近似できていない。FAS は
  **opt-in の未成立機能**として残し、既定経路には使わない。閾値・gate・
  criteria・`acceptance.py` は変更せず、非収束を隠さない。

### 最終状態（2026-11-15 時点・S4 解消前）
- 既定は LU-SGS 疑似時間。`results/S5/blasius.json` は上記の正直な 100k step
  ベースラインのまま（`converged=false`）。C-06/R-07 は fail のまま、
  A-04a は浮動小数床で原理的に fail、S4 は **BLOCKED**（§10 により S5 PASS を
  主張しない）。
- 変更は S5 配下のみ（`s5_blasius.cpp`, `s5_steady.cpp`, `s5_newton.cpp`,
  `s5_mesh.cpp`, `s5_operator.cpp`, `s5_navier.hpp`, `CMakeLists.txt`, STATUS）。
  S1–S4・datasets・criteria・acceptance.py は未変更。ローカルコミットのみ、push しない。

## S4: `upwind_bound` の位置づけと OFF 構成の採用判断（2026-11-16）

人間がチャットで「C-03 / A-03 / A-05 / E-01 は `upwind_bound off` で PASS ならよい」と承認した。
A-02 は本記録の対象外で、未着手・未変更。criteria・閾値・`acceptance.py` は変更していない。

### `upwind_bound` とは（出典: 過去の文書とコード）
- 実装: `programs/src/s3_euler/s3_reconstruct.hpp` の `muscl2_component_lim`。
  ON のとき、limiter に渡す勾配比 `r = (q_n - q_c)/Δ_-` を
  `min(r, (q_c - q_up)/Δ_-)` に制限する（上流側の差分でも有界化）。
  `Δ_- = (g·n) d` は非制限の界面増分。既定は ON（`s3_euler.hpp`: `muscl2_upwind_bound = true`）。
- 導入: コミット 7192624（VK-ε limiter 導入時）。docs/s4_implementation.md の選択規則
  （測定前に固定）は「ON を優先。ON が失敗し OFF が全基準を通す場合のみ OFF を使う。
  両方失敗なら BLOCKED」。
- 目的: 上流側と下流側の勾配が食い違う箇所で、再構成が新しい極値を作らない（TVD 的な
  局所有界性）ようにする。限定的に有効なのは不連続・急峻な勾配（V2/V3 接触面、
  スカラー移流 S4-C-01 の方形波）や、VK-ε で `r<=0` も評価するときの過大な増分の抑制。
- 副作用: 滑らかな極値付近では上流差分が界面増分と逆符号になり、スロープが 0 に落ちて
  1 次精度化する（docs/s4_implementation.md §3）。この精度低下が A-03/A-05/E-01 の
  失敗要因。C-03 の `density_new_extremum` も ON で true だった。

### 測定結果（既存、再測定なし。docs/s4_implementation.md の 5 構成表）
| 構成 | A-03 p | A-05 | E-01 | C-03 | A-02 |
|---|---|---|---|---|---|
| VK-ε ON K=1 | 1.71397 (fail) | 12.5997 (fail) | 0.07970 (fail) | fail | 1.84174 (fail) |
| VK-ε OFF K=1 | 1.97425 (pass) | 9.7054 (pass) | 0.03314 (pass) | pass | 1.67552 (fail) |

### 判断と制約
- 上記4件は OFF で基準どおり PASS（閾値・ケース・格子・K は無変更）。人間が承認済み。
  OFF は事前の選択規則に反しない（ON 失敗かつ OFF が当該4件を通す）。
- 凍結 gate は `S4-P-03` で scalar 段の `upwind_bound is True` を要求し、
  S5-P-05 は `results/S4/acceptance.json` の SHA と BLOCKED を要求する。
  そのため S4 gate の再実行・`results/S4` の差替えは行っていない（S4 は BLOCKED のまま）。
  OFF を本番既定にする変更も未実施（`pending_human_decision` のまま）。
- 残課題: S4-A-02（未着手）。S5-P-05 と `s5_pass_claimable` の矛盾も未解決。

### S4 本番既定の方針: `upwind_bound = OFF`（文書上の規定、2026-11-16）

人間がチャットで「文書で OFF 規定に変更する」と指示した。**文書のみの変更**。
コード・既定値（`muscl2_upwind_bound = true`）・`acceptance.py`・`results/S4`・
`docs/s4_criteria_proposal.md`（frozen SHA `fc7b920b…`）は変更していない。
S4 の gate 判定は BLOCKED のまま（A-02 未解決、`S4-P-03` が ON を要求する点も未改訂）。
A-02 は本件の対象外で未着手。

規定: S4 の MUSCL2 + VK-ε（K=1.0）の本番既定は `upwind_bound = OFF`。

理由（測定前の選択規則「ON 優先、ON 失敗かつ OFF が通る場合のみ OFF」に沿う）:
- 導入目的（ac9ef24）: 局所極値のスロープを 0 にして scalar 最大値原理を守る。
  これは strict な旧 S4-C-01 に対応していた。criteria §15 で C-01 は C-01a/b（`C_obs<=1`、
  `ov` の減衰）に改訂され、厳密な最大値原理は要件でなくなった。
- 副作用: 滑らかな極値で 1 次精度化し、A-03/A-05/E-01/C-03 が fail（ON）。
- OFF の結果: C-03/A-03/A-05/E-01 が pass（docs/s4_implementation.md の測定）。
  C-02（V2/V3、`verify_vkeps_off.json` を gate の判定式で再評価）は pass（ON と同一値）。
  C-01a/b（`upwind_bound` を OFF にした作業用コピーで測定、gate の判定式を適用）は pass:
  bump ov 5.42e-4/1.46e-5/0、C_obs 0.032/0.0034/0。方形波 ov 8.20e-3/4.64e-3（減衰比 0.57 <= 0.75）、
  C_obs 0.52/0.59。原本ソースは未変更で、結果は gate の記録には入れていない。

制約・注意:
- OFF は改訂後 C-01 が許す範囲の overshoot を許す（方形波 ov は ON 比で約 8% 大）。
  厳密な単調性が必要な用途（衝撃波・強い不連続、後続段階の安定性）では ON を再検討する。
  S4 の検証範囲にはそうした流れは含まれない。
- OFF でも A-02 は fail（V5 `p_obs` 1.676 vs 1.9）。
- 実コード既定の変更、gate の OFF 構成での再実行、`S4-P-03` / S5-P-05 の整合は、
  別途 criteria・gate 改訂の人間承認が必要（未実施）。

### S4 gate を OFF 構成で再実行（2026-11-16）
人間承認（チャット）: コード既定を `upwind_bound = OFF` に変更、`S4-P-03` の ON 要求を OFF 要求へ修正、
OFF 構成で gate 再実行。A-02 は未着手のまま。
- 変更（コミット済み、ローカルのみ）: `s3_euler.hpp`（既定 false）、`s3_identity.cpp`
  （S4 identity / scalar の固定値を false）、`programs/CMakeLists.txt`（`s4_verification_full` を
  `--upwind-bound off`）、`acceptance.py` の `S4-P-03`（scalar と verify の `upwind_bound` が False であること）。
  criteria 文書（frozen SHA `fc7b920b…`）・閾値・S5 の `acceptance.py` は無変更。
- 検証: `ctest -L "s3|s4"` 15/15 pass。`verify --recon MUSCL2 --limiter vk-eps --upwind-bound off` で
  `results/S4/verify.json` を再生成し、`acceptance.py --stage s4` を実行。
- 結果: **BLOCKED**（`acceptance_ok=false`）。fail は **S4-A-02 のみ**（V5 `p_obs_min` 1.67552 vs 1.9）。
  C-01/C-02/C-03/A-03/A-05/E-01/P-03 を含む他の必須 ID は pass。
- 旧結果（ON 構成）は作業領域の scratch に退避。S5 gate の S4_EXPECTED_SHA は旧 ON 結果の
  SHA を指すため、S5-P-05 は fail する見込み（S5 側 gate は未変更・未再実行）。

### S4: `V5_nonlinear` 導入と Revision 3 改訂により ACCEPTANCE PASS（2026-11-16）
人間承認（2026-11-16 チャット）に基づき、S4-A-02 の参照を線形化 Euler 解から非線形等エントロピー単純波（`V5_nonlinear`）へ改訂し、S4 gate を再実行した。
- コミット（ローカルのみ、push なし）:
  - `b48b018`: `s3_euler.hpp` / `s3_verify.cpp` に `V5_nonlinear`（特性曲線 Newton 法）を追加。既存 `V5` / `V5_pressure` / `epsilon_scaling` は無変更。単体テスト `s4_v5_nonlinear_tests` を追加。
  - 今回: `docs/s4_criteria_proposal.md` に §16（Revision 3, SHA-256 `2127b2211a40e25ca2a9e75670ec49b49f0a9ff1e44f03a3f38c5cd8aa3f4588`）を追記し、`programs/tests/s3/acceptance.py` の `S4_FROZEN_SHA256` と `S4-A-02` 参照先（`V5_nonlinear` / `V5_nonlinear_pressure`）を更新。
- 閾値（`S4-A-02 >= 1.9` 等）・格子（`64/128/256`）・振幅（`ε=1e-4`）・norm・K=1.0 は不変。
- 検証結果:
  - `ctest --test-dir build -L s4 -E s4_verification_full`: 5/5 PASS（`s4_v5_nonlinear_tests` 含む）。
  - `S4-A-02`（Roe, `upwind_bound off`）: density `p_obs_min = 1.96818`（`[1.96818, 1.99462]`）、pressure `p_obs_min = 1.96818`（`[1.96818, 1.99462]`）、`monotone = true`。
  - `acceptance.py --stage s4`: **ACCEPTANCE PASS**（exit 0、`acceptance_ok = true`、`required_criteria_met = true`、23/23 必須 ID pass、`failed_required_ids = []`）。
  - `results/S4/acceptance.json` SHA-256: `46a737874c92402a55b122db7197b32fb9ae19ac8e0d08eca449204536416cea`。
- 残課題: `programs/tests/s5/acceptance.py` の `S5-P-05` は旧 S4 BLOCKED 結果の SHA と `blocked == true` を要求しているため、S4 PASS との整合改訂が必要。

### S5-P-05 と S4 PASS の整合改訂（2026-11-16）
人間承認（2026-11-16 チャット）に基づき、`programs/tests/s5/acceptance.py` を改訂した。
- `S4_EXPECTED_SHA` を最新の S4 ACCEPTANCE PASS 記録の SHA-256（`46a737874c92402a55b122db7197b32fb9ae19ac8e0d08eca449204536416cea`）へ更新。
- `S5-P-05` 内の「S4 が BLOCKED でなくなったら失敗させる判定」を削除。S4 の結果ファイルが期待通りの SHA で維持されていることのみを検証し、`s5_pass_claimable`（`not s4_blocked` を要求）との自己矛盾を解消した。
- S5 gate の再実行確認は人間指示によりスキップ。ローカルコミットのみ。

### S5 gate の許可系統単純化（2026-11-16）
人間指示に基づき、`programs/tests/s5/acceptance.py` から過剰な SHA-256 / 行数ハードコード固定を除去した。
- `S4_EXPECTED_SHA` による S4 `acceptance.json` の SHA 一致要求を削除（`status_known` のみ確認し、SHA は参考記録）。
- `CRITERIA_SHA256` / `CRITERIA_LINES` による `docs/s5_criteria_proposal.md` のバイト完全一致要求および計測 JSON 内の `criteria_sha256` 厳密一致要求を削除（存在・非空のみ確認）。
- 数値閾値・保存則・物理基準は変更していない。ローカルコミットのみ。


## S5 作業: P-01 のテスト実行漏れ検出（2026-11-16）

- 既存 gate は `ctest -L s5` が0件でも終了コード0なら P-01 を PASS とする欠陥があった。空登録・必須テスト欠落で再現。
- P-01 で必須7件の登録、登録済み S5 全件の起動、listing の終了コード、skip を確認。`measure5` との両ラベルは許容し、`measure5` のみのテストは FAIL。数値基準は変更していない。
- 新規 `programs/tests/s5/test_p01_gate.py` の6ケースを GPPS 非共有・ネットワーク遮断の bwrap 内で実行し 6/6 PASS。修正前の4ケースの失敗も同じ隔離下で確認。コマンド: `python3 programs/tests/s5/test_p01_gate.py`（隔離内で対象ディレクトリと CTest を読取専用共有）。
- 別途隔離コピーのビルドで `ctest --test-dir /build -R '^s5_(kernel|mesh|operator)_tests$' --output-on-failure` は 3/3 PASS、`ctest --test-dir /build -R '^s5_mms_cli$' --output-on-failure` は 1/1 PASS。MMS記録の A-04 は引き続き FAIL。S5全体の受入判定は未再実行。



## S5 作業: Newton 線形残差診断（2026-11-16）

- 既存の Newton 線形残差表示は、GMRES の行列に含む PTC 対角項を省いていた。行スケール済み PTC 作用素を matvec と診断で共有し、診断対象を一致させた。反復の停止条件・数値基準は変更しない。
- 独立の密行列テストは旧式で RED（相対残差 0.14598268）、修正後 GREEN。非一様な行重み・対角と PTC=0 を検証。
- GPPS 非共有・ネットワーク遮断の一時ビルドで `ctest --test-dir /build -L s5 --output-on-failure` は 8/8 PASS。更新後ライブラリで再リンクした既存 kernel/mesh/operator テストは別途 3/3 PASS。初回 build は CMake 再構成前のため対象未登録で失敗、再構成後に成功。既存 narrowing 警告2件あり。
- これは線形残差表示の修正であり、Newton の収束改善・S5 PASS を意味しない。Blasius smoke は40 step。共有 results と S5 全体の正式判定は更新していない。


## S5 作業: Blasius の壁面せん断（2026-11-16）

- C-06 の摩擦係数は壁面の粘性せん断を要求するが、従来は法線成分を含む全粘性 traction の大きさを使用していた。既存 `tau_n` の意味は保持し、接線 traction `tau_t` を追加して Blasius の Cf と摩擦速度に使用。物理 flux・criteria・閾値は変更していない。
- 射影、解析的な混合応力を持つ壁面、Cf 補間の独立テストを追加。不正な壁面番号・座標不足を明示的に拒否。旧式で RED、修正後 GREEN を確認。
- GPPS 非共有・ネットワーク遮断の一時ビルドで `ctest --test-dir /build -L s5 --output-on-failure` 8/8 PASS。実Blasiusの収束・参照比較は未再計測、共有 results の旧記録は更新していない。
- 追加調査: 実格子の流入端は `-0.25490196 L`、criteria記載の `-0.25 L` と約1.49 mm 異なる。固定Nx・等間隔・前縁を格子線に置く整数条件の両立可否と、この差の影響は未解決。


## S5 追加調査: A-04a と Newton 収束（2026-11-16）

- A-04a の二次 Couette 温度場を、現行の壁温＋3セル平均からの三次再構成に入力すると、厳密算術では全格子で壁熱流束誤差がゼロとなり、単調減少の次数は定義できない。binary64 の独立診断で既存誤差列を約 3e-17 以内で再現し、温度復元だけでなく再構成係数・平均値演算にも丸め誤差を確認。`float_floor_kappa_dT_over_h` は独立な床予測ではなく実測最大誤差のコピー。A-04a は承認済み現行基準では引き続き FAIL。
- criteria §5.1.2 の定義では現行の壁温＋セル平均の多項式再構成は G2 に相当し、従来記録の G3（LS 面法線勾配＋Dirichlet）表記と不一致。過去の手法選択記録との整合は未解決。
- Newton の隔離診断: 64x48、warm=200、PTCFIX=200、GMRES restart/max=120/120、tol=1e-3。5 step の preconditioner 0〜6 比較では、既定1が残差比0.500520、0が0.686240、6が0.643037。これは短時間診断で PASS を意味しない。
- 同条件40 step では preconditioner 1 が step8 の残差比0.292856後に停滞、0 は0.350508まで単調減少。0 の延長は step150=0.0971225、step198=0.0904795で線形残差0.836・alpha=0.000244と停滞したため SIGINT（exit 130、200 step未完了）。ログ出力間隔から約112秒。非正値・非有限・abort の記録なし。既定の変更や S5 PASS の主張なし。
- 診断は bwrap `--unshare-all` でGPPS・ネットワーク不可視、出力は `/tmp/rans-s5-comparison/out/`。例: `S5_BLAS_GRID=0 S5_BLAS_MAXSTEPS=200 S5_BLAS_NEWTON=1 S5_BLAS_WARM=200 S5_NEWTON_PTCFIX=200 S5_NEWTON_GMRES=120 S5_NEWTON_GMRES_MAX=120 S5_NEWTON_GMRES_TOL=1e-3 S5_NEWTON_PRECOND=0 s5_navier_cli blasius --out /out/newton.json --dataset /out/empty-dataset`。共有 results は変更していない。


## S5 作業: Newton 前処理の尺度整合（2026-11-16）

- GMRES は行・列スケールされた系を解くが、LU-SGS 系（mode 2–4）と壁法線 line（mode 5）の右前処理にはその逆変換が欠けていた。生空間の近似逆の前後に行・列スケールの逆変換を適用。mode 0/1/6 の既存動作と既定値は保持し、criteria は無変更。
- 独立した既知行列によるdispatch・変換テストを追加。旧raw mapは期待と誤差0.903396で RED、修正後は GREEN。NaN/Inf 拒否とmode 0/1/6の旧式一致も確認。
- 64x48、warm=200、PTC=200、GMRES=120/120、tol=1e-3の mode 2 診断は修正後200 stepで残差比0.00398021、線形残差0.00165、全step alpha=1、非abort・非有限なし、約67.8秒。step capで未収束（基準1e-8）。mode 5 は短時間比較で改善せず。正式結果や既定値は更新していない。
- GPPS 非共有・ネットワーク遮断の一時ビルドで `ctest --test-dir /build -L s5 --output-on-failure` は 9/9 PASS（Blasius は40-step smoke）。既存narrowing警告2件あり。

## 段階承認の正本と許可系統の単純化（2026-11-16）

人間指示に基づき、段階間の手戻りを防ぐため許可系統を以下の 3 点に単純化した。

1. **前段階の SHA 固定・`BLOCKED` 結合の廃止**:
   後続段階（S5〜S9）の `acceptance.py` は前段階 `results/S*/acceptance.json` の SHA-256 を比較しない。前段階は「`acceptance_ok == true` または `STATUS.md` に人間の stage close 承認があること」のみを確認し、過去の `BLOCKED` 状態で後続を止めない。
2. **提案書 Markdown の SHA 凍結と実装オプション固定の廃止**:
   `S4_FROZEN_SHA256` や `CRITERIA_SHA256` / `CRITERIA_LINES` によるバイト単位一致チェックを廃止し、`upwind_bound` 等の個別実装オプション強制も外した（`programs/tests/s3/acceptance.py`, `programs/tests/s5/acceptance.py`）。数値閾値・保存則・物理基準の不変性は差分レビューと `AGENTS.md` で担保する。
3. **承認記録先の一本化（正本 = `STATUS.md`）**:
   人間がチャットで「Sx 終了、Sy へ進め」と承認した場合、AI は以下の表および `STATUS.md` に承認内容と日付を 1 回記録するだけで完了とする。

### 段階承認状況（正本）
| Stage | Status | 承認日 | 備考 |
|---|---|---|---|
| S1 | approved | 2026-11-08 | PASS |
| S2 | approved | 2026-11-09 | PASS |
| S3 | approved | 2026-11-11 | PASS（`c20759f`） |
| S4 | approved | 2026-11-16 | ACCEPTANCE PASS（Revision 3 / `V5_nonlinear` / `upwind_bound=OFF`） |
| S5 | in_progress | — | 2026-11-16 許可系統整理済み |


## S4 ホットパス性能調査（`perf/s4-headroom`、未マージ・試験ブランチ）
- 目的: 等価なまま S4（MUSCL2 + VK-eps、`upwind_bound=OFF`）のホットパスを高速化する。
  合格条件は `s4-bench` の checksum 3 値（`17401812440039887604` / `17602710160185226089` /
  `7448963167973079309`）一致。閾値・基準・S1/S2 の tracked source は変更していない。
- 採用: 2パス面ループ並列（`S3_THREADS`、既定1）。パス1で各面流束を独立計算し、パス2で
  セルごとに直列と同一順（面 index 昇順 → periodic exchange 昇順）で加算する。CSR リンクで
  bitwise 一致を保証。スレッドコードは `s3_parallel.cpp`（`-fopenmp` はこのファイルのみ）に
  分離し、直列 TU は OpenMP 無しでビルドする。
- 実測 V6_128 中央値（8 rep 交互計測、最終バイナリ）: 25.74（基準）→ 25.69（1）/ 14.42（2）/
  8.25（4）/ 5.10（8） ms。V6_64 は 6.32 → 6.32 / 3.57 / 2.09 / 1.31 ms。**既定直列は
  退行なし**（0.998、別系列でも 1.000〜1.004）。4 スレッドで 3.1 倍、8 で 5.1 倍。
  1/2/4/8 スレッドすべて checksum 3 値が基準と一致。
- ゲート（最終ソース、`ctest -L s1..s4`）: 直列・`S3_THREADS=4` の両方で
  s1 14/14, s2 7/7, s3 10/10, s4 7/7 pass（skip 0）。
- 不採用（実測記録）: PGO +5.6%、limiter SLP +30%（GCC は FP 除算をベクトル化しない）、
  `-mavx2`/`-march=znver2`/`-funroll-loops` は悪化、`alignas(64)` と検証削減は
  S1/S2・S4-C-04 のため不可（効果も ±1% 未満）、勾配無効・limiter bypass は非等価。
- 詳細と全計測表: `docs/s4_implementation.md`「Attempt 4」。

