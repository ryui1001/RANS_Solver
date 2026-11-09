# mesh-io — spec delta

## ADDED Requirements

### Requirement: CGNS ADF メッシュを破損なく読み、対称に書き戻す
`lib/s1_mesh` は CGNS 4.5.0 ADF を読み、座標ビットパターン・接続・要素型・ゾーン階層の
タグ(zone 名、要素セクション範囲、BC の名前/型/点集合/範囲、Family 関連、GridLocation)を
変換しない。書き戻しは読み取りと対称で、`roundtrip` は比較した float64 成分数と不一致件数を
報告する。**roundtrip だけでは不十分**で、ライブラリが書いていないメッシュ
(外部ビルダが `.msh` から生成した CGNS)に対する読み取りも検証する。

#### Scenario: 極端な倍精度値も保存する
- NaN・denormal・±0・2^±1020 を含む fixture を roundtrip する
- THEN 座標はビット一致で、`nan_preserved` は true であり、絶対値や 0 置換による修復が行われないことを `mismatching_components` が空であることで示す

#### Scenario: 自前往復だけでは合格にしない
- 読み取りを実装したが外部作成メッシュで count が合わない実装に対して
- THEN `R1/not_roundtrip_only` は失敗し、どの `.msh` で nodes/cells が食い違ったかが evidence に残る

### Requirement: 幾何量は文書化された順序と補償精度で計算する
符号つき体積は文書化された CGNS ノード順序から導き、負値を `abs()` で修復しない。
vector area は `S_f = ½Σ p_i × p_{i+1}` を**補償二重精度**で計算し、面キーは世界座標の
ビット一致と頂点インデックスの整列集合で定める。閉包度 η_c と内部面一致性 η_f は
全 cell・全内部 face に対し、分母は有限正、閾値は承認済み criteria
(`closure_rel`/`face_rel`)からのみ読む。

#### Scenario: abs() 修復を検出する
- geometry が符号つき合計と絶対値合計の両方を報告し、いずれかの cell で符号が反転している
- THEN 両合計の相対差が 0 でないことが evidence に現れ、`R2/no_abs_repair` は失敗する

#### Scenario: 素朴な kernel を sliver で落とす
- 体積が厳密に 5e-13 の sliver 四面体に対し、素朴 binary64 と同じ結果(0 または 2.2e-12 の η_f)を返す
- THEN `neg_sliver_cells` / `R7/compensated_kernel` は失敗する(0 を「小さい値」として通さない)

### Requirement: 面 census と多領域同一性を保つ拒否条件を持つ
面は cell 接続から作り、境界面は 1 回、内部面は 2 回所有する。重複 cell、同一 cell 内の
頂点反復、非多様体面、実在しない face を指す境界宣言は構造化エラーで拒否し、外部面は
1 回だけ数える。多ゾーンおよび GridConnectivity 入力ではゾーンとインタフェースの
同一性(名前・donor・型・点数)を維持し、1 つの census に融合しない。

#### Scenario: ループ順で面キーを作った誤りを検出する
- tetgrid9x89x41 で頂点ループ順をキーにすると境界面が 18212 と数えられる(設計時実測)
- THEN 整列世界頂点キーで 18176 を返さない実装は `R3/sorted_vertex_keys` で失敗する

#### Scenario: インタフェース点列を失わない
- 2 ゾーン + GridConnectivity の fixture を読ませ、`interfaces[].npnts` が 0 または欠落する
- THEN `R3/multizone_identity` は失敗し、ゾーン数も 2 でない場合は別途報告される

### Requirement: 物理 BC 対応は設定のみが正本で、推測しない
CGNS の BC_t/Family_t/点集合/GridLocation を保持し、(base, zone, boundary-or-family) を
明示的なユーザ設定へ写す。優先順は `bc_name > family > bc_type`、複数のルールが同じ対象に
合意することは許容し、**異なる対象を主張した場合のみ** `BcAmbiguousMapping`。
必須 BC が無ければ `BcUnmapped`、使われなかったルールがあれば `BcUnusedConfigEntry`、
範囲が継続インデックス空間(`ncell + n_boundary_faces`)を超えれば `BcRangeOutOfBounds`。
数値 ID から物理型を推測せず、AFLR3 の mapbc ファイルを要求しない。

#### Scenario: 多数のタグが 1 つの物理型を共有できる
- 異なる BC 名と BC 型が同一 physical へ向かう設定を与える
- THEN エラーとならず、physical 別の面数が凍結記録と一致する

#### Scenario: 使われないルールを黙殺しない
- どの BC にも当たらないルールを 1 本含む設定を与える
- THEN exit 1 かつ `errors[0].code == "BcUnusedConfigEntry"` が返り、context に file/base/zone/section/bc 番号が入る

### Requirement: 宣言値・実配列・構造化ゾーンを区別して検証する
件数は Zone_t の宣言、要素セクション範囲、実配列長と突き合わせる。構造化ゾーンは
宣言次元を使い、非構造化ゾーンは宣言された頂点/cell 数を使う。`.nmf` は任意の補強材料であり、
CGNS ヘッダの代替にはしない。

#### Scenario: NMF と食い違っても CGNS を正とする
- `.nmf` が無い、または実測と異なるファイルに対して
- THEN 読み取りは成功し、`R5/nmf_corroboration_only` は補強結果(一致/不一致/不存在)だけを報告する

### Requirement: 出所が確立したときだけ細密化・分割の対応を主張する
各ファイルは固有のメタデータと SHA256 で検証する。細密化の入れ子関係と 6 tet per hex の
対応は、節点対応の全数照合と分割セルの完全一致が成立した場合に限り主張し、
ファイル名・要素数比・stride からの推測は使わない。対応が不明なペアは
「主張しない」として evidence に記録する。

#### Scenario: 体積の一致を対応の証拠にしない
- 粗い側と細かい側の体積合計が 257.48322844920295 と 257.48312665302234 で約 4e-7 相対差しかない
- THEN 体積比較を nesting の根拠として使った実装・報告は却下し、`R8/nesting_not_assumed` は節点対応の出所だけを証拠とする

### Requirement: 不正入力は構造化エラーで終え、極小の正の体積は品質情報とする
非対応の要素型・次数、範囲外インデックス、非有限値、頂点反復、退化要素、切り詰め入力は、
`errors[]`(code/message/context/cause)を 1 つの JSON envelope として出力し非 0 で終える。
極小だが正の体積は機械 epsilon との比較で拒否せず、品質情報として報告する。

#### Scenario: 期待したエラーが出ないケースを許さない
- 期待コードを要求する negative ケースで CLI が exit 0 した
- THEN driver は exit 3 の意味(期待エラー未検出)として該当ケースを失敗として記録する

#### Scenario: ADF が検出しない破損を要求しない
- 稀疏化による末尾延長と特定オフセットの patch は open/read が成功する(設計時実測)
- THEN これらは `negative.json:known_limits` と §15 に記録し、検出できた破損だけを合格条件にする

### Requirement: 解析 fixture による独立検証と、検証装置自身の健全性を凍結する
単位/平移/拡大縮小/歪み立方体・直角四面体・warped face・sliver・内部 pair などの fixture に
対し、厳密有理で導出した期待値と `analytical_rel` 以内で一致させる。誤差は
`L_ref`(cell の頂点間最大距離、正)で正規化する。受け入れ駆動 `acceptance.py` は
(イ) criteria の本文ハッシュを検証し、(ロ) 閾値を criteria 以外から読まず、
(ハ) 実行された check が宣言 evidence を記録していなければ失敗とし、
(ロ') 空の比較集合を合格とみなさず、check 状態は pass/fail/pending のみを用いる。
**skip も not_applicable も存在しない。**

#### Scenario: 実装が無い段階で緑にしない
- `s1_mesh_cli` が PATH/S1_BUILD_DIR のどちらにも存在しない
- THEN 全 check は `pending` と報告され exit 5(成功扱いしない)。`--collect-only` は exit 0 で R1〜R10 を列挙する

#### Scenario: 何も報告しない実装を合格させない
- サブコマンドが `measured` の必須フィールドを欠いた応答を返す
- THEN その応答を使った check はすべて失敗し、欠落フィールド名が `cli_contract_gaps` に残る

#### Scenario: driver 自身の異常を pass にしない
- check を実行中に driver が例外を投げた
- THEN `{R}/driver` として失敗記録が残る。全体 status は fail、exit は 1
