# GPPS D-Turbine — ETH Zurich LEC 1.5 段軸流タービン(受領済み・未読)

**注意: データは disk 上に受領済み(`datasets/benchmarks/ETH Data Set 2_1.5-Stage
Turbine/`、Git 除外)。中身は人間指示により未読のまま。開く・解析するのは人間の明示指示後。**

## 1. 正式名称・ID
GPPS Data Set「ETH Zurich: D-Turbine — 1.5 stage high work axial turbine」。
ETH Zurich Laboratory for Energy Conversion (LEC) の 1.5 段、アンシュラウド
(翼先クリアランスあり)軸流タービン。NGV + 回転子 + 2 段目ステータ。

## 2. 出典 URL
- GPPS データセット一覧: https://gpps.global/data-sets/
- 契約書 PDF(`Agreement-governing-data-sets_ETH.pdf`)は **不使用のため削除済み
  (2026-11-04)**。実際の受領は契約書記入方式ではなくフォーム回答で行われた。
  再取得: https://gpps.global/wp-content/uploads/2021/03/Agreement-governing-data-sets_ETH.pdf

## 3. ライセンス(公開契約書 PDF の要点の記録。PDF 自体は削除済み・実受領はフォーム回答方式)
- データは LEC の所有物。**個人利用のみ**(企業利用不可)、第三者再配布は
  LEC の書面許可が必要
- 公開リリースまでの間、データおよびその解析結果の出版は、受領登録者本人が
  著者である場合に限り可能
- 無償・as-is。ETH に免責。準拠法はスイス法(チューリッヒ市裁判所専属管轄)
- **引用必須**: Behr T., Kalfas A.I., Abhari R.S., 2007, "Unsteady Flow Physics
  and Performance of a One-and-1/2-Stage Unshrouded Axial Turbine",
  ASME J. Turbomachinery 129(2) (GT2006-90959)

## 4. 内容記述(公式ページ記載のまま)
- 翼列全体の 3D 翼形状(NGB、回転子、2 段目ステータ)が提供対象
- 測定位置: NGV 入口 / 回転子入口 / 回転子出口 / 2 段目ステータ出口
- 計測: 2 センサ FRAP 非定常(時間平均・位相ロック平均)、4 センサ FRAP
  (+完全非定常、プロード径 3/4/5mm)、FENT 非定常エントロピー probes。
  いずれも 1 翼周期あたり 1500〜2000 点級、通常 2 運転点
- FRAP: 全圧・静圧・速度・全温(定常)・各種流れ角の局所非定常。
  FENT: 全圧・全温の局所非定常
- 高速高仕事量タービンであり、翼先クリアランス漏れとロータ/ステータ
  干渉が主要論点(引用論文 Behr et al. 2007 参照)

## 5. メッシュ情報
受領済みフォルダに CAD(igs/stl/stp、ファイル名から確認した範囲)が同梱。
実データの開封・精読は未実施(人間指示)。開封時に本項を実データで更新すること。

## 6. 参照データ
**受領済み・未読**。実際の受領プロセス(2026-11-04 人間の説明):
1. 人間がフォーム回答で受領者登録(個人)
2. 契約書への記入・提出は行われなかった(フォーム回答が実際の方式)
3. データ受領 → `datasets/benchmarks/ETH Data Set 2_1.5-Stage Turbine/` に保存。
   `.gitignore` でフォルダごと Git 除外(追跡絶対不可・人間指示)
**人間の明示指示があるまで中身を開かず、検証コード・パーサも書かない。**

## 7. 必要ソルバー機能(推測でなくデータ特徴から必然なもののみ)
3D 圧縮 RANS、回転座標 or 多段連成(回転子あり)、翼先クリアランスを持つ
3D 翼列、非定常または mixing-plane 定常近似。プロード面での全圧・全温・
流れ角比較にはポストプロセスでの等時間面サンプリングが必要。

## 8. 比較方法(受領後に確定)
時間平均/位相ロック平均のプロードデータに対し、対応する定常(mixing-plane)
または非定常計算から同一断面・同一周方向分解の量を比較。
1 段目/回転子の性能(压力比・効率)は 0D/1D 整理で比較。

## 9. 受入基準
**PENDING(データ未受領のため設定不可)**。受領後、実験不確かさと
プロード補正(探針較正・三次元効果)を検討してから人間承認で設定。

## 10. 取得状況
**mesh: 受領済み(CAD 同梱・未読) / reference solution: 受領済み・未読**
(実体は Git 除外。ハッシュ台帳への登録は読解時の作業として未着手)

## 11. 引用情報
- Behr, Kalfas, Abhari (2007), ASME J. Turbomachinery 129(2)(データセット説明による
  必須引用。契約書方式は不使用)
  → PDF 保管済み(datasets/knowledge/papers/022、doi:10.1115/1.2447707。2026-11-04)
- GPPS Data Sets page (accessed 2026-11-02)

## 12. 更新日・検証コマンド
2026-11-02 公開文書取得。2026-11-04 データ受領・契約書 PDF 削除。検証:
`git ls-files | grep "ETH Data Set"` が 0 件(Git 不入り)、
`git check-ignore -v "datasets/benchmarks/ETH Data Set 2_1.5-Stage Turbine"` が
マッチすること。契約書 PDF はこのリポジトリでは追跡しない(§2 元 URL から再取得可)。

## 13. 既知問題
- データは到着済みだが**未読**。読解・パース仕様化は人間の明示指示待ち(A6 以降)
- 検証順序の設計上、Aachen で
  MRP/多段機能の検証を先行させる(datasets/benchmarks/su2_aachen/README.md 参照)
