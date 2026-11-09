> 保存時の運用注記（Codex）：以下はローカルDeepSeekが作成した未承認の計画案です。本文中の `programs/tools/autonomy/stages.toml` は過去資料であり、現行の実行制御ではありません。旧経路は復活させず、現行の `../local_llm/rans_autonomy/` を使用します。中央流束の採用・数値閾値は提案であり、承認済み事項ではありません。内部APIの選択など通常の実装判断に、新たな手動承認手続きは追加しません。今回の許可は計画作成までです。

# S2 実装計画（草案・人間レビュー用）

## 0. 前提と権限

- 対象は S2「保存量・状態方程式・数値流束」のみ。S1 は c752369 で独立検証済み（R1–R10 46/46、CTest 16/16）として再検証しない。
- S1 の公開インターフェース・挙動・既存テストは変更しない。S2 は追加のみ。
- これは計画であり、実装・テスト作成/実行・基準承認・S2 ループ実行・commit/push は行わない。
- `/work` は読み取り専用として扱い、変更は本ファイルだけ。旧 loopctl・人間鍵・GPPS・ベンチマークデータは使わない。
- `docs/roadmap.md` は現存しない。S2 の権威ある範囲は `openspec/changes/autonomous-loop-core/specs/stage-roadmap/spec.md` と `programs/tools/autonomy/stages.toml` の記述だけとし、本計画の設計判断は「提案」と明記する。

## 1. 目的とスコープ

### 1.1 既存合意（権威ある範囲）

- `stage-roadmap/spec.md`: S2 = 保存量・状態方程式・数値流束。S3 = Euler 基本検証。
- `stages.toml`: S2 の題名は「保存量・状態方程式・数値流束（0次精度・対称/中心）」、依存は S1。
- したがって S2 は、セル中心の保存量と理想気体 EOS、面法線方向の 0 次精度・対称/中心流束、およびその保存則会計までとする。

### 1.2 S2 に入れるもの（提案）

- 3D 保存量 `U = [rho, rho*u, rho*v, rho*w, rho*E]`（単位体積あたり）。
- 原始量 `W = [rho, u, v, w, p]` との相互変換、理想気体 EOS、音速・温度の診断量。
- S1 メッシュのセル接続から内部面の owner/neighbour・外向き面積ベクトル・面積を作る読み取り専用ビュー。
- 面法線物理流束と、面積を掛けた数値流束（0 次精度の中央/対称平均）。
- セルごとの流束残差（体積で割らない）と、有限性・正値性・不正状態の構造化診断。クリップなし。
- 小規模な解析・一様流・対称性・向き・保存則・面積スケール・不正状態のテスト。

### 1.3 S2 から除外するもの（提案）

- S3 の Euler 時間進行・定常反復・境界条件を含む完全ソルバー。S2 に明示要求はないので行わない。
- S4 の勾配・MUSCL・limiter・精度検証。S4 の文献 017 は使わない。
- S5 の粘性流束・壁面境界・Sutherland（015）。S6 の SA。S7/S9 の周期・mixing-plane・多領域。S8 の回転源項。S10/GPPS。
- 境界ゴースト状態の物理的決定、衝撃波捕獲、エントロピー生成、並列化、完全 CFD 実行、格子生成。
- 保存量の任意クリップ、床値、人工的な上限・下限。S2 は不正を診断して失敗させる。

## 2. 提案する最小 C++ 構成

既存ツリーの `programs/src/s1_mesh/` と `programs/tests/unit/`、`programs/CMakeLists.txt` の流儀に合わせ、`programs/src/s2_flux/` を追加する。汎用フレームワークや新しい制御層は作らない。

- `s2_state.hpp/.cpp`: `IdealGas`、`Conservative`、`Primitive`、状態変換、EOS 診断、`S2Error`/`Diagnostics`。
- `s2_flux.hpp/.cpp`: `FaceGeometry`、`Flux`、物理流束、中央流束、残差の加算。
- `s2_mesh_view.hpp/.cpp`: `s1::MeshModel` から内部面ビューを作るアダプタ。S1 ファイルは変更しない。
- `programs/tests/unit/s2_*`: ライブラリ直リンクの小さな CTest。CLI や独自 acceptance フレームワークは追加しない。
- `programs/CMakeLists.txt`: `s2_flux` 静的ライブラリと `-L s2` のテスト登録だけを追加。

提案インターフェース（シグネチャ案。実装時に確定）:

```cpp
namespace s2 {
struct IdealGas { double gamma, R; };
struct Conservative { double rho, rho_u, rho_v, rho_w, rho_E; };
struct Primitive { double rho, u, v, w, p; };
struct FaceGeometry { int owner, neighbour; double s[3], area; }; // s は owner 外向き
struct Flux { double mass, mx, my, mz, energy; };                 // 面積込み
void primitive_to_conservative(const Primitive&, const IdealGas&, Conservative&, Diagnostics&);
void conservative_to_primitive(const Conservative&, const IdealGas&, Primitive&, Diagnostics&);
Flux physical_flux(const Conservative&, const double n[3], double area, const IdealGas&, Diagnostics&);
Flux central_flux(const Conservative& L, const Conservative& R, const FaceGeometry&, const IdealGas&, Diagnostics&);
}
```

- すべて値型・明示引数とし、隠れた状態やシングルトンを持たない。
- S2 の面ビューは S1 の内部ヘッダ `s1_geom_internal.hpp` の `LightCensus`（owner、local slot）を読み取り専用で再利用する案を第一候補とする。S1 の公開 API には面 owner の完全なビューがないため。S1 のソース・公開挙動は変えない。
- 内部ヘッダ依存が許容されない場合の代替案は、S2 内で S1 の文書化された CGNS 節点順序から面表を作り、S1 の `GeometryOut` の総体積・総面積・face census と照合する。どちらでも S1 は不変。実装開始時に人間が選ぶ。
- `FaceGeometry::s` は owner の外向き面積ベクトル `S_f`、`area = ||S_f||`。境界面は `neighbour = -1` とし、S2 では流束を評価しない（ゴースト・BC は S3/S5 以降）。

## 3. 保存量・原始量・EOS の約束

- 座標は m、密度 kg/m3、速度 m/s、圧力 Pa、`rho*E` は J/m3（内部エネルギー＋運動エネルギー）、面積 m2。面積込み流束は kg/s、N、W。S2 では無次元化しない。S1 の単位立方体 fixture は代数テスト用で、物理スケールを主張しない。
- `gamma` と `R` は呼び出し側が明示する。既定候補は乾燥空気の `gamma = 1.4`、`R = 287.05 J/(kg K)` だが、これはテスト・利用時の提案値であり、基準ではない。`gamma > 1`、`R > 0` かつ有限を要求する。
- 理想気体:
  - `p = (gamma - 1) * (rho*E - 0.5*rho*(u^2 + v^2 + w^2))`
  - `T = p / (rho*R)`
  - `a = sqrt(gamma*p/rho)`
  - `E = p / ((gamma - 1)*rho) + 0.5*(u^2 + v^2 + w^2)`
- `rho > 0` かつ有限、`p > 0` かつ有限を必須とする。非常に小さい正値は有効とし、次元量を機械 epsilon と比較して捨てない（S1 R9 の方針に合わせる）。
- `rhoE` は総エネルギーであり、内部エネルギーや全エンタルピーと混同しない。エントロピー・音速を使う検証は S3 の範囲。S2 では音速・温度は診断用に留める。
- `primitive_to_conservative` と `conservative_to_primitive` は同じ EOS 定義を使い、往復で定義がずれないようにする。
- `S2Error` はコード・面/セル番号・成分・原因を保持する。`Diagnostics` は非有限数、非正密度/圧力、不正気体、面トポロジ不整合の件数と最小値を記録する。失敗時もクリップせず、最初の位置を特定して返す。

## 4. 面法線流束・面積・符号

- 面 `f` の owner は平坦セル番号の小さい側、neighbour は大きい側と定義する（提案。S1 census の最初の 2 owner をそのまま使い、順序をテストで固定）。
- `S_f` は owner から見た外向き面積ベクトル。neighbour の外向きは `-S_f`。`n = S_f / area`、`area = ||S_f||`。
- owner 外向き法線 `n` に対する物理流束（面積込み）:
  - mass: `rho * v_n * area`
  - momentum: `(rho*u_i*v_n + p*n_i) * area`（`i = x,y,z`）
  - energy: `(rho*E + p) * v_n * area`
  - ここで `v_n = u*n_x + v*n_y + w*n_z`。
- 面積込みにする理由: 非構造面の面積差をセル残差へ正しく反映し、境界/内部で同じ会計にするため。`S_f` を直接使い `p*S_i` とすれば面積・法線の再構成を避けられる。
- 0 次精度の中央/対称流束（提案する最初の数値流束）:
  - `F_f = 0.5 * (F(U_L, n) + F(U_R, n))`。`U_L/U_R` はセル一定値。`n` は owner 外向きで統一する。
  - owner の残差へ `+F_f`、neighbour へ `-F_f`。セル残差 `R_c = sum_f sign_cf * F_f`。S2 では `R_c / V_c` も時間積分もしない。
- 中央流束は既存の「対称/中心」という S2 題名に最も素直に一致し、一様流の物理流束と厳密に整合する。一方で非散逸・非正値保証・衝撃波捕獲なしという限界を明記する。S2 の合格を安定性の主張に使わない。
- fallback（提案であり、S2 の合意範囲ではない）: S3 の時間進行で正値性・安定性が問題になった場合に Rusanov（local Lax–Friedrichs）を S3 の比較候補とする。Roe（016）は S3/S4 の候補であり S2 では実装しない。fallback の採用は S2 の scope/基準変更として人間承認を要する。
- 境界面: S2 は面表に境界面を列挙するが、流束は評価しない。境界値・ゴースト・壁・周期は S3/S5/S7。閉領域の保存則テストはテスト側が周期対を作る合成面で行い、S2 に BC を発明しない。
- 保存則の会計: 内部面の owner/neighbour 寄与は同一 `F_f` の加算と減算なので各成分で相殺する。大域和は浮動小数の丸めを含むため、後述のとおり「厳密な不変量」と「浮動小数の許容誤差」を分ける。

## 5. 文献と式・モジュールの対応（提案）

| S2 の要素 | 利用する登録文献（ID） | 使い方と限界 |
|---|---|---|
| 保存形 Euler・有限体積の会計 | 008（CFD 講義ノート）、026（Blazek 2001） | 方法の参照。実装開始時に PDF を精読し、節・式番号を `docs/s2_design.md` に記録する。 |
| 面法線物理流束・中央平均 | 008、026。005/009 は実装慣例の傍証 | 005 は FUN3D、009 は CFL3D で、後者は構造格子。非構造へ直接転用しない。 |
| Roe/近似 Riemann の fallback | 016（Roe 1981） | S2 では実装しない。S3/S4 の判断材料。 |
| 理想気体 EOS・温度・音速 | 008、026 | 標準熱力学の定義。ページ・式番号は未監査なので現時点で引用しない。 |
| 正値性・診断 | 008/026 の概念のみ | 閾値を文献から捏造しない。S2 の診断は有限性と厳密な正値性だけ。 |
| 除外 | 017 は S4、015 は S5、019 は S5/S7、001/002/007 は S6、022/023 は S7/S9 | S2 の根拠に混ぜない。 |

- 文献カタログの `keyword_pdf_pages` は機械抽出の検索入口であり、式番号・導出節の保証ではない。計画ではページ番号を断定せず、実装開始時の原 PDF 確認後にのみ式・節を記録する。
- 利用可能な一次資料（008/016/026 と 005/009）を優先し、検索・追加取得は行わない。GPPS や非公開データは参照しない。

## 6. 依存順の実装タスク（実装開始後）

1. `openspec/changes/s2-conservative-flux/` の proposal/design/tasks を作り、本計画の「提案」と既存合意を分離して記載する。`docs/s2_design.md` の骨子も作る。S1 は触らない。
2. `s2_state`/EOS を実装し、変換・EOS・診断の独立テストを先に通す（メッシュ不要）。
3. `s2_flux` の物理流束と中央流束を実装し、単一合成面で一様流・対称性・向き・面積スケールをテストする。
4. `s2_mesh_view` を実装し、既存の小さな S1 fixture（`interior_pair_hexes` 等）で owner/neighbour、`S_f`、面積、S1 総量との整合をテストする。
5. 残差加算と閉領域（テスト側の周期対）の保存則、owner/neighbour の符号、配列順序のテストを追加する。
6. 不正状態（負密度、零/負圧力、NaN/Inf、不正気体）で構造化エラーになり、クリップされないことをテストする。
7. CMake に `s2_flux` と `-L s2` を登録し、最後にだけ build と `run_validation.sh` を通す。ドキュメントと criteria 草案を更新するが、criteria の承認・ハッシュ確定は別作業とする。

## 7. テスト計画と効率

- 先に「状態/EOS の純代数テスト」（メッシュなし）→「単一面の流束」→「S1 小 fixture の面ビュー」→「残差・保存則」の順に進める。各段階は独立した小さな fixture を使い、失敗の局所化を優先する。
- 一様静止流の質量流束は厳密に 0、エネルギー流束も 0。運動量流束は `p*S_i` で、面積・法線の再構成誤差を混ぜない。
- 中央流束の L/R 交換は同じ値（IEEE の加算可換の範囲で厳密）。法線反転は各成分の符号反転。owner/neighbour の 1 面寄与は `a + (-a)` で厳密に相殺。
- 面積を 2 のべき倍に変えた場合の流束スケール、`n` の不変性を確認する。非 2 乗倍は浮動小数比較に回す。
- 保存則は、テスト側で周期対にした 4 セル程度の閉領域で、各保存成分の総残差を「総流束絶対値」で正規化して評価する。単面の相殺（厳密）と大域和（浮動）を混同しない。
- S1 fixture との統合では、面数・owner/neighbour 数・境界面数を厳密に、面積・体積・閉曲面 `sum S_f ≈ 0` を浮動小数で比較する。
- 有効な微小正値（密度・圧力）が受理され、零・負・非有限が拒否されることを確認する。任意のクリップ・床値がないことも確認する。
- 効率: 最初は対象テストだけを実行し、最終合格時に 1 回だけ `programs/tools/scripts/build.sh build` と `programs/tools/scripts/run_validation.sh`（内部の CTest が `-L s2` を含む）を通す。全面再試験は EOS・流束・面符号・S1 アダプタの変更後、または失敗時だけ。文書だけの変更で全面再実行しない。

## 8. 受入基準の提案（未承認）

### 8.1 厳密不変量（許容誤差で緩めない）

- S2 の対象テストがすべて実行され、skip を合格に数えない。ビルドと診断コードの網羅。
- 内部面は owner/neighbour の 2 セル、境界面は 1 セル。owner < neighbour の順序、面の一意性、S1 census との件数一致。
- `v = 0` の一様静止流で質量流束・エネルギー流束がちょうど 0。運動量流束が `p*S_i`。
- L/R 交換で中央流束が同一、法線反転で各成分が符号反転、1 面の owner/neighbour 残差寄与が厳密に相殺。
- 不正状態は成功値に変換されず、構造化エラーになる。クリップ・修復がない。

### 8.2 浮動小数を伴う提案（全て人間承認が必要）

- 原始量↔保存量の往復相対誤差 `roundtrip_rel`（案: `1e-14`）。
- 一様流の中央流束と物理流束の相対誤差 `uniform_rel`（案: `1e-14`）。
- 閉領域の正規化保存残差 `conservation_rel`（案: `1e-12`。面数・総和順序に依存するため実測後に確定）。
- S1 総体積・総面積・閉曲面整合との相対誤差 `mesh_geom_rel`（案: `1e-12`。S1 の承認値とは独立に S2 用として承認する）。
- これらは機械 epsilon の定理ではなく工学案である。`numerical_verification.toml` は現在 draft・閾値空であり、S2 実装の初測後も人間が値を確定するまで合否に使わない。criteria の変更は実装コミットと分離し、`content_sha256` は人間承認後にのみ確定する。
- criteria が draft の間、S2 はテストが緑でも段階 gate を通過できない（blocked）。「全テスト pass」や「パイプライン overall=pass」だけで S2 合格を主張しない。

## 9. 実装開始時に更新する既存ファイル・草案

- 新規 `openspec/changes/s2-conservative-flux/`（proposal/design/tasks）と `docs/s2_design.md`。既存の権威記述をコピーし、提案は「提案」と明示する。
- `programs/tools/autonomy/stages.toml` の S2 `change` を新変更 ID に設定（制御ファイルは実装開始時の人間許可後）。
- `programs/CMakeLists.txt`、`programs/src/s2_flux/`、`programs/tests/unit/` の S2 テスト。S1 配下は変更しない。
- `programs/tests/criteria/numerical_verification.toml` へ S2 の要件・測定量を draft として追記する案。ただし criteria は実装と同じコミットで変えず、人間承認の別手順とする。
- `docs/roadmap.md` は現存しないため、S2 実装開始時に `stage-roadmap/spec.md` と `stages.toml` の合意範囲だけから再作成する案を出す。本計画では作らず、記憶や推定で埋めない。
- `PROGRESS.md`/`STATUS.md` の更新は実装・検証後の報告時。今回の S2 計画段階では触らない。

## 10. リスク・阻塞質問・次の指示

### リスク

- 中央流束は非散逸で、S3 の時間進行で負の密度・圧力を起こし得る。S2 は正値性を保証せず、診断だけを行う。Rusanov fallback の採用は S2 の範囲変更であり、人間判断が必要。
- S1 の面 owner ビューが内部ヘッダ依存になる。S1 を変更しない代替案（S2 ローカル面表）は重複実装・照合のリスクがある。
- S1 メッシュの座標に物理単位が付かない。S2 は呼び出し側の一貫した単位を前提とし、無次元値と SI 値を混ぜない。
- `docs/roadmap.md` 不在により、S2 の「0次精度・対称/中心」の解釈は stages.toml の題名に依存する。境界流束を含むと解釈すると scope が膨らむ。
- criteria draft のため、実装が完了しても S2 gate は blocked のまま。criteria 承認を実装で代替しない。

### 真に阻塞する質問（人間判断）

1. S2 の数値流束を「セル一定値の中央/対称平均」と確定し、境界面の流束評価を S3 以降へ延期してよいか。Rusanov は S3 の提案として扱うことでよいか。
2. S1 の内部ヘッダを S2 から読み取り専用で再利用してよいか。不可なら S2 ローカル面表との照合案を選ぶ。
3. S2 の criteria と上記の浮動小数許容値（案）を、実装とは分離して人間承認できるか。承認までは gate を blocked とする。

### 推奨する次の指示

- 上記 1〜3 を決定したうえで「S2 実装開始」を明示し、`s2-conservative-flux` の change 作成とタスク 2 以降を許可する。S1 の再検証・変更、S3 の時間進行、GPPS、旧 loopctl/鍵は対象外のままとする。

S2_PLAN_ONLY_DONE
