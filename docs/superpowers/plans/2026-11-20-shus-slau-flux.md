# SHUS + SLAU 数値流束（ShusFlux / SlauFlux）実装計画

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** 立石（2015 博士論文）第 4 章の SHUS とその派生 SLAU を、相互に実装を共有しない独立 2 クラスの数値流束部品として実体化し、Gate 全項目合格と Blasius 本番 3 格子の採用テスト（合否付き）まで完了させる。

**Architecture:** 新部品は `shus_flux.hpp/cpp` と `slau_flux.hpp/cpp` の 1対1ペア 2 組（**実装を共有しない**。β± 等の小片段は意図的複製）。`compute_faces` は `roe/ausm_flux.cpp` と同一の 2-pass 並列形状。Gate は新規ファイルを作らず `s2_s3_euler_gate.cpp` に SHUS ブロック・SLAU ブロックとして追加する。`inviscid_flux.hpp/cpp` の `ShusFlux` 未実装スタブは削除し、宣言を新ヘッダへ移す。本番既定（l2roe）は変更しない。

**Tech Stack:** C++20、OpenMP（`rans/core/parallel_for.hpp` 経由）、CMake / CTest、テストは `GATE_CHECK` マクロ（GoogleTest 不使用）。

**Spec:** `docs/superpowers/specs/2026-11-20-shus-slau-flux-design.md`（式・Gate 項目・基準 ①〜④・決め打ちはすべてここに確定済み。この計画はそこから逸脱しない）

## Global Constraints

- Batch-Loop polymorphism: 面・セルループ内に仮想呼び出しと `if` 分岐を作らない（部品選択はループ外 1 回）
- `include/rans/<module>/<name>.hpp` と `src/<module>/<name>.cpp` は 1対1・1 ファイル 400〜500 行以内・冒頭に ①役割 ②公開 API・数式 ③設計書対応 の 3 項目ヘッダコメント
- **両流束は質量流束・圧力流束の実装を共有しない**（β±・`validate` は各ファイルに複製。コメントで「式一致は検証対象・変更時は両方を確認」と相互参照する）
- SHUS の決め打ち（spec「実装の決め打ち」）: `M± = Vn±/c̄`（界面平均音速）、`φ` は `sign(m)` 風上。SLAU は SU2 コピー式準拠（`/tmp/opencode/ausmref/su2_ausm.cpp` L742-782。消失時は spec 式で再取得）
- 数値 PASS 優先（2026-11-19 方針）: ビット一致は要求しない。判定は Gate の相対許容差
- 依存ライブラリ追加禁止。本番既定変更禁止。`datasets/`・`results/` は Git 登録しない
- `git commit -m` の引用符内にバックティックを使わない（シェル展開で消える）
- cmake / ctest 実行前に必ず `export PATH=/home/inui/.cache/uv/archive-v0/3VmYCotJrdoJu7qt/lib/python3.12/site-packages/cmake/data/bin:$PATH`
- 検証コマンド: ビルド `cmake --build build -j"$(nproc)"`、対象 Gate `ctest --test-dir build -R s2_s3_euler_gate`、全 suite `ctest --test-dir build`
- 設計書・コードコメント・コミットメッセージは日本語（中国語混入なしで書く）

## Review Focus

仕様が暗黙に要求するが各タスクの主テストが直接は叩かない境界条件。各行は後続タスクのステップに検査を紐付ける。

1. **負密度・負圧・非有限状態** → Roe と同じ `SolverError(ErrCode::NonPositiveState)` を送出し、スレッド内は `exception_ptr` 退避 → ループ後再送出（Task 1・Task 3 の §1 一覧追加で既存検査が両流束に走る）
2. **完全静止（v=0・Δp=0）の除算安全** → SHUS は `c̄=√(γ(p⁺+p⁻)/(ρ⁺+ρ⁻))>0` ガード、SLAU は `aF>0` ガードで、いずれも質量流束 0・圧力流束のみ（Task 1・Task 3）
3. **静止接触は「圧力拡散型で非ゼロ」が期待挙動**（AUSM の連成項とは別物）→ SHUS 質量流束 == −Δp/c̄·S、SLAU == −(χ/aF)Δp·S、面圧とも (p_L+p_R)/2 に 1e-12（Task 2・Task 4）。**2026-11-21 B案改訂注記**: SLAU の期待値は −χ/(2aF)Δp·S（開発者式係数・spec 同時改訂済み）
4. **音速・極限一致** → SHUS: `|M±|` 超音速で β± が厳密 (1,0)/(0,1)・`|M̄±1|` 形が音速跨ぎで連続。SLAU: `M̄o≥1` で `χ` 厳密 0（Δp 散逸項が機械ゼロの乗算で消える）（Task 1・Task 3）
5. **独立 2 実装の相互突合** → 同一一様入力で両流束 == 物理流束（機械精度。spec 相互突合 (i)）。滑らか場の面流束差は規格化 RMS 参考出力（Task 1/3 の §1 一覧 + Task 4）

---

### Task 1: ShusFlux 部品実装 + Gate 基本ケース（スタブ除去・逆対称・静止安全・自由流保存・相互突合(i)）

**Files:**
- Create: `programs/include/rans/flux/shus_flux.hpp`
- Create: `programs/src/flux/shus_flux.cpp`
- Modify: `programs/include/rans/flux/inviscid_flux.hpp`（`ShusFlux` 宣言 L47-60 削除・ヘッダコメント②修正）
- Modify: `programs/src/flux/inviscid_flux.cpp`（`ShusFlux` 未実装定義 L41-51 削除・コメント②修正）
- Modify: `programs/CMakeLists.txt`（`src/flux/ausm_flux.cpp` の次へ `src/flux/shus_flux.cpp` 追加）
- Modify: `programs/tests/gates/s2_s3_euler_gate.cpp`（§1 流束一覧 ~L91・自由流 § の scheme 分岐 ~L171・§1 反復対称・負状態の一覧）
- Test: 同上 gate ファイル（`ctest -R s2_s3_euler_gate`）

**Interfaces:**
- Consumes: `InviscidFlux`（`compute_faces` / `evaluate_single` の既存純虚）、`physical_inviscid_flux`、`face_convective_spec_rad`、`validate_primitive`、`check_finite_flux`、`ResidualWorkspace::accumulate_interior_to_cells`
- Produces: `class rans::ShusFlux final : public InviscidFlux { public: ShusFlux() = default; void compute_faces(const Mesh&, const IdealGas&, std::span<const Conservative>, std::span<const Conservative>, std::span<const Primitive>, std::span<const Primitive>, ResidualWorkspace&) const override; Flux5 evaluate_single(const IdealGas&, const Conservative&, const Conservative&, const double n[3], double area, double* spec_rad_out = nullptr) const override; };`（引数なし構築・パラメータなし）— Task 2 の Gate 追加と Task 5 の配線がこれを使う

- [ ] **Step 1: Gate に SHUS 基本ケースを追加して失敗を確認する**

`s2_s3_euler_gate.cpp` の §1 流束一覧（`AusmFlux ausm;` とポインタ初期化リストがある箇所）に `ShusFlux shus;` を追加し、一覧へ `&shus` を加える。自由流厳密保存 § の scheme 選択に scheme「shus」（周期 box。AUSM と同様に `periodic_axes` を使う）を追加する。`#include "rans/flux/shus_flux.hpp"` を追加。

この時点で `cmake --build build` が **ビルド失敗（shus_flux.hpp 未取得）** することを確認:

Run: `cmake --build build -j"$(nproc)" 2>&1 | grep -m2 "fatal error\|shus_flux"`
Expected: shus_flux.hpp が無い旨のエラー（実装前テスト失敗の状態）

- [ ] **Step 2: `shus_flux.hpp` を作る**

3 項目ヘッダコメントに論文 Eq. 4.12〜4.19 の数式を転記した上で、上記 Produces のクラス宣言のみ置く（`AusmParams` 相当なし。`final`）。Design Reference に `docs/superpowers/specs/2026-11-20-shus-slau-flux-design.md` と博士論文 Eq. 4.12-4.19、`M±=Vn±/c̄`・`φ=sign(m)` 決め打ちへの注記。

- [ ] **Step 3: `shus_flux.cpp` を作る**

`ausm_flux.cpp` の骨格（無名名前空間 kernel + 2-pass `compute_faces` + `evaluate_single`）を流用し、kernel を論文式に差し替える。kernel が決まれば残りは AUSM と同一機械（ファイル名・メッセージ語のみ）。kernel の式（spec と同一。ループ内分岐なし）:

```
vn±, v2±, H± は ausm_flux.cpp と同式。
cbar = sqrt(gamma*(pL+pR)/(rhoL+rhoR)); cbar が有限かつ >0 でなければ NonPositiveState。
M± = vn±/cbar
beta_plus(M):  |M|<1 → 0.25*(2.0-M)*(M+1.0)^2 ; M>1 → 1.0 ; M<-1 → 0.0
beta_minus(M): |M|<1 → 0.25*(2.0+M)*(M-1.0)^2 ; M>1 → 0.0 ; M<-1 → 1.0
p_half = beta_plus(M+)*pL + beta_minus(M-)*pR
Vbar=(vnL+vnR)/2; Mbar=Vbar/cbar; rhobar=(rhoL+rhoR)/2; Δq=qR-qL（論文の +− は R−L に対応）
m = 0.5*(rhoL*vnL+rhoR*vnR) - fabs(Vbar)*(rhoR-rhoL)
    - 0.5*(fabs(Mbar+1.0)-fabs(Mbar-1.0))*rhobar*(vnR-vnL)
    - 0.5*(fabs(Mbar+1.0)+fabs(Mbar-1.0)-2.0*fabs(Mbar))*(pR-pL)/cbar
mass = m*area; H_up = (m>0 ? HL : HR); 速度成分も sign(m) 風上（φ 決め打ち）
F = (mass, mass*u_up + p_half*ax, ..., mass*H_up); ax=normal[0]*area
spec_rad_out は face_convective_spec_rad(wL,wR,normal,area)
validate_primitive(wL/wR) 先頭・check_finite_flux(f) 末尾
```

- [ ] **Step 4: `inviscid_flux.hpp/cpp` のスタブを削除・CMake 登録・ビルド**

`ShusFlux` 宣言（hpp L47-60）と定義（cpp L41-51）を削除し、両ファイル冒頭②の「ShusFlux（将来拡張枠…）」記述を「SHUS/SLAU は rans/flux/shus_flux.hpp・slau_flux.hpp へ（2026-11-20 実体化）」に更新。`CMakeLists.txt` へ `src/flux/shus_flux.cpp` を追加。

Run: `cmake --build build -j"$(nproc)" && ctest --test-dir build -R s2_s3_euler_gate`
Expected: PASS（§1 一覧追加により「一様==物理流束・逆対称・負状態例外」が SHUS でも走る。自由流 scheme の周期 box `||R||∞==0.0` も PASS）

- [ ] **Step 5: 超音速 β± 厳密切替と音速跨ぎ連続の検査を Gate に追加して実行**

Gate の SHUS 節（AUSM の超音速極限検査の隣）に: (a) `M+=1.5, M-=−1.5`（亜音速相当の ρ,p・法線速度で構成）で面圧が完全風上 `pL / pR` のいずれかと 1e-14、(b) `M̄` を 0.99/1.00/1.01 で走らせた質量流束が有限で隣接差が O(ΔM)（`GATE_CHECK(std::isfinite(...))` と実測値の print）を追加。

Run: `cmake --build build -j"$(nproc)" && ctest --test-dir build -R s2_s3_euler_gate`
Expected: PASS（不合格なら kernel と論文式 4.15/4.16・4.17 の写しを照合してから修正。判定値の緩和は禁止）

- [ ] **Step 6: ctest 全体 + コミット**

```bash
ctest --test-dir build   # 100% 確認
git add programs/include/rans/flux/shus_flux.hpp programs/src/flux/shus_flux.cpp \
        programs/include/rans/flux/inviscid_flux.hpp programs/src/flux/inviscid_flux.cpp \
        programs/CMakeLists.txt programs/tests/gates/s2_s3_euler_gate.cpp
git commit -m "feat(flux): ShusFlux 実装（立石博士論文 Eq.4.12-4.19・SHUS 本体）と Gate 基本ケース"
```

---

### Task 2: SHUS Gate 残項目（静止接触閉形式・Sod 保存・2 次精度・低マッハ健全性）

**Files:**
- Modify: `programs/tests/gates/s2_s3_euler_gate.cpp`
- Test: 同上

**Interfaces:**
- Consumes: Task 1 の `ShusFlux`（引数なし構築）
- Produces: （なし・検査のみ。数値は Task 6 の docs 記録へ転記する値を gate 出力に残す）

- [ ] **Step 1: 静止接触の閉形式検査を追加**

`v=0・pR>pL・ρL≠ρR` の面入力で: 質量流束 == `−(pR−pL)/c̄ · area`（1e-12・符号は高圧→低圧）、面圧 == `(pL+pR)/2`（1e-12。β±(0)=½ による）。既存 AUSM 検査 (2c) の隣に「SHUS 静止接触」として追加し、**AUSM の連成閉形式とは別式**である旨をコメントに明記。

Run: `ctest --test-dir build -R s2_s3_euler_gate` / Expected: PASS

- [ ] **Step 2: 既存ハーネスの SHUS 走化（Sod 保存・2 次精度・低マッハ）**

Sod 10-step 保存率 1e-13 の §、滑らか波 p_obs≥1.9 の § と (6b) §、M=1e-3 低マッハ 100 step §（521 付近）の流束scheme一覧に AUSM が並ぶ箇所へ SHUS を追加（dt 包絡は AUSM の既定値をそのまま使用。発散時は `GATE_FAIL` を出さず実測 print → 数値は Task 6 で docs に記録するが、**合格基準そのものは spec Gate 7 の「非中止・振幅 ≤ 2×」**）。

Run: `ctest --test-dir build -R s2_s3_euler_gate` / Expected: PASS

- [ ] **Step 3: 接触線解像度（参考出力・合否なし）**

Sod 接触の ρ プロフィール厚さを Roe と並べて print（AUSM 10 項目の前例と同じ書式）。

- [ ] **Step 4: ctest 全体 + コミット**

```bash
ctest --test-dir build   # 100% 確認
git add programs/tests/gates/s2_s3_euler_gate.cpp
git commit -m "test(gates): SHUS の静止接触閉形式・Sod 保存・2 次精度・低マッハ健全性を検査化"
```

---

### Task 3: SlauFlux 部品実装 + Gate 基本ケース（χ 極限・補正項ゼロ・逆対称・自由流保存）

**Files:**
- Create: `programs/include/rans/flux/slau_flux.hpp`
- Create: `programs/src/flux/slau_flux.cpp`
- Modify: `programs/CMakeLists.txt`
- Modify: `programs/tests/gates/s2_s3_euler_gate.cpp`
- Test: 同上

**Interfaces:**
- Consumes: Task 1 と同一の共通ヘルパ群（**ただし β± は slau_flux.cpp 側に複製**。コメントで shus_flux.cpp と相互参照）
- Produces: `class rans::SlauFlux final : public InviscidFlux`（`ShusFlux` と同一シグネチャ・引数なし構築）

- [ ] **Step 1: Gate に SLAU 基本ケースを追加してビルド失敗を確認する**

SHUS と同様に §1 一覧・自由流 scheme へ SLAU を追加。ビルド失敗（ヘッダなし）を確認。

Run: `cmake --build build -j"$(nproc)" 2>&1 | grep -m2 slau_flux` / Expected: 未取得エラー

- [ ] **Step 2: `slau_flux.hpp` / `slau_flux.cpp` を作る**

kernel（SU2 コピー L742-782 の写し。spec の式と対応）。SHUS との**共有禁止**を冒頭②に明記:

```
cL=sqrt(gamma*pL/rhoL); cR 同様; aF=0.5*(cL+cR); 有限>0 でなければ NonPositiveState
mL=vnL/aF; mR=vnR/aF
Mo = min(1.0, sqrt(0.5*(v2L+v2R))/aF);  chi=(1.0-Mo)*(1.0-Mo)
f_rho = -max(min(mL,0.0),-1.0)*min(max(mR,0.0),1.0)
VnMag = (rhoL*fabs(vnL)+rhoR*fabs(vnR))/(rhoL+rhoR)
VnL_h = (1.0-f_rho)*VnMag + f_rho*fabs(vnL)   // VnR_h は f_rho をそのまま使い右状態で対称に
mdot = 0.5*(rhoL*(vnL+VnL_h)+rhoR*(vnR-VnR_h)) - (chi/aF)*(pR-pL)   # 2026-11-21 B案改訂: 現行 kernel は末尾項が - 0.5*(chi/aF)*(pR-pL)（開発者式 χ/2aF）。この行を写さないこと
beta_plus(m):  |m|<1 → 0.25*(2.0-m)*(m+1.0)^2 ; m>=1 → 1.0 ; m<=-1 → 0.0
beta_minus(m): |m|<1 → 0.25*(2.0+m)*(m-1.0)^2 ; m>=1 → 0.0 ; m<=-1 → 1.0
p_face = 0.5*(pL+pR) + 0.5*(beta_plus(mL)-beta_minus(mR))*(pL-pR)
         + (1.0-chi)*(beta_plus(mL)+beta_minus(mR)-1.0)*0.5*(pL+pR)
mass = mdot*area; H_up と速度成分は sign(mdot) 風上; F 組み立て・spec_rad・検証は SHUS と同じ手順
```

- [ ] **Step 3: CMake 登録・ビルド・基本 Gate PASS**

`ctest --test-dir build -R s2_s3_euler_gate` → PASS（§1 の「一様==物理流束」= **相互突合 (i)** が両流束に走る。逆対称・負状態・周期 box 自由流も）

- [ ] **Step 4: χ 極限と補正項ゼロの検査を追加**

(a) 局所全速度を音速以上にした入力で `χ==0`（Δp 散逸項の寄与が機械ゼロ: 同一入力の `χ` 手算値と mdot から復元して 1e-16）、(b) 完全静止入力で `β⁺+β⁻−1==0` が厳密成立し補正項が 0（面圧 == (pL+pR)/2。Gate 10 項目相当）、(c) SHUS と SLAU の `beta_plus/minus` が同一入力 10 点（−2〜2）でビット一致する検査を Gate に追加（**2 実装の式一致の検査**・関数は gate 側で複製せず、それぞれ面圧検査を通じて間接確認する形でも可 — 実装時に選び、コメントに書く）。

Run: `ctest --test-dir build -R s2_s3_euler_gate` / Expected: PASS

- [ ] **Step 5: ctest 全体 + コミット**

```bash
git add programs/include/rans/flux/slau_flux.hpp programs/src/flux/slau_flux.cpp \
        programs/CMakeLists.txt programs/tests/gates/s2_s3_euler_gate.cpp
git commit -m "feat(flux): SlauFlux 実装（Shima-Kitamura 2009・SU2 ausm_slau 準拠）と Gate 基本ケース"
```

---

### Task 4: SLAU Gate 残項目 + 相互突合 (ii)

**Files:**
- Modify: `programs/tests/gates/s2_s3_euler_gate.cpp`
- Test: 同上

**Interfaces:**
- Consumes: Task 1 の `ShusFlux`、Task 3 の `SlauFlux`
- Produces: 相互突合 (ii) の規格化 RMS 参考出力（数値は Task 6 docs に転記）

- [ ] **Step 1: SLAU 静止接触閉形式を追加**

`v=0・pR>pL`: mdot == `−½(χ/aF)(pR−pL)·area` で `χ=1`（静止 Mo=0）→ `−(pR−pL)/(2aF)·area`（1e-12）、面圧 == `(pL+pR)/2`（補正項ゼロ経由）。**2026-11-21 B案改訂注記**: 当初実施は係数 χ/aF（½ 外側）で実行済み。開発者式 χ/2aF への切替で期待値・kernel を同時変更（spec 参照）。

Run: `ctest --test-dir build -R s2_s3_euler_gate` / Expected: PASS

- [ ] **Step 2: 既存ハーネスの SLAU 走化 + 滑らか音波の 2 流束差（相互突合 ii）**

Sod 保存・p_obs・(6b)・低マッハの各 scheme 一覧へ SLAU を追加。加えて (6b) の音響場最終面状態で、同一再構成入力に対し `ShusFlux` と `SlauFlux` の面流束差を `ρ̄ c̄ ΔM` スケールで規格化した RMS を print（**参考・合否なし**。AUSM 参考出力の書式に倣う）。

Run: `ctest --test-dir build -R s2_s3_euler_gate` / Expected: PASS

- [ ] **Step 3: ctest 全体 + コミット**

```bash
git add programs/tests/gates/s2_s3_euler_gate.cpp
git commit -m "test(gates): SLAU 静止接触・既存ハーネス走化・SHUS/SLAU 面流束差（参考）を追加"
```

---

### Task 5: ファクトリ配線（flat_plate_main / perf_bench / blasius_verification）

**Files:**
- Modify: `programs/main/flat_plate_main.cpp`（factory ~L118-130・usage 文字列 L72・include）
- Modify: `programs/tests/verification/perf_bench.cpp`（`make_flux` L153・include）
- Modify: `programs/tests/verification/blasius_verification.cpp`（`make_flux` L54-73・include）
- Test: 既存 ctest + 各プログラムの quick スモーク

**Interfaces:**
- Consumes: `ShusFlux` / `SlauFlux`（引数なし構築）
- Produces: CLI 文字列 `--flux shus` / `--flux slau`（3 プログラム共通の識別子。Task 6 のコマンドがこれを使う）

- [ ] **Step 1: 3 ファクトリに文字列分岐を追加**

既存 `ausm` 分岐の直後に同じ形で `shus` / `slau` を追加（診断オプションは今回作らない。パラメータがないため）。usage/help 文字列の flux 一覧へ `|shus|slau` を追記。

- [ ] **Step 2: ビルド + ctest + スモーク**

```bash
cmake --build build -j"$(nproc)" && ctest --test-dir build          # 100%
./build/blasius_verification --quick --flux shus --out /tmp/opencode/shus_smoke.json && echo OK
./build/blasius_verification --quick --flux slau --out /tmp/opencode/slau_smoke.json && echo OK
```
Expected: ctest 100%・両スモーク exit 0・JSON に `"flux":"shus"` / `"flux":"slau"`・全有限

- [ ] **Step 3: コミット**

```bash
git add programs/main/flat_plate_main.cpp programs/tests/verification/perf_bench.cpp \
        programs/tests/verification/blasius_verification.cpp
git commit -m "feat(wiring): --flux shus|slau を flat_plate_main / perf_bench / blasius_verification に配線"
```

---

### Task 6: 採用テスト（Blasius 3 格子 × 2 流束・合否）+ docs 記録

**Files:**
- Create: `results/S5/shus_slau/`（JSON 出力。Git 登録しない）
- Modify: `docs/s5_implementation.md`（新節「2026-11-20: ShusFlux / SlauFlux」追記）
- Modify: `STATUS.md`（部品棚の `ShusFlux`（未実装例外）を実体へ更新・`SlauFlux` 追加）

**Interfaces:**
- Consumes: Task 5 の `--flux shus|slau`、`--acceptance`（3 格子連続・`series[3][2] = {{64,48},{128,64},{256,96}}`）
- Produces: 採用判定（①〜④ の合否・2 流束それぞれ）と docs 記録。**l2roe からの切替は行わない**（判断は人間）

- [ ] **Step 1: 採用テスト 6 本を実行（長時間・背景実行可）**

```bash
cd /home/inui/.local/share/opencode/worktree/775ca8/s5-dev
./build/blasius_verification --acceptance --flux shus --out results/S5/shus_slau/blasius_shus.json
./build/blasius_verification --acceptance --flux slau --out results/S5/shus_slau/blasius_slau.json
```

各格子の `steps / walltime / residual_ratio / aborted / bc_max / e_max_cf` を抽出し、l2roe 参考（cf 2.13/1.08/0.661%、364/462/1361 s）と表にする。判定:
① 全格子 `!aborted && residual_ratio ≤ 1e-8` ② `bc_max ≤ 5e-11` ③ 各格子 `e_max_cf ≤ l2roe 値 + 0.5pt` ④ `walltime ≤ 1.5× l2roe`

**不合格・中止が出た場合は基準を変えずに事実として記録**し、AUSM 機序診断の型（`--mach-scale` 相当の対照が SHUS/SLAU にあるか。ない場合は運転点 1 本の追加計測）で切り分けコメントを添える。

- [ ] **Step 2: 相互突合 (iii) を docs に並べ、新節を書き、STATUS を更新**

採用テスト JSON から cf プロフィールを 2 流束並べて記録（既存 `docs/s5_implementation.md` の AUSM 節の表式に倣う）。Gate・採用テスト・相互突合の実測値、再現コマンド、**合否の結論**を新節に記述。STATUS 部品棚: `ShusFlux`（立石論文 Eq.4.12-4.19・Gate 全 PASS・採用判定 <結果>）/ `SlauFlux`（SU2 準拠・…）へ更新。

- [ ] **Step 3: docs 混合語スキャン + ctest + コミット + push**

```bash
# 混合語スキャン: AGENTS.md「日本語出力の徹底」の禁止語表と同じ語で docs を grep（実行コマンドは 2026-11-20 会话のものを流用。禁止語をファイルに書かない）
ctest --test-dir build   # 100%
git add docs/s5_implementation.md STATUS.md
git commit -m "docs(s5): ShusFlux/SlauFlux 採用テスト実測と Gate 記録（<合否サマリ>）"
git push -q origin s5-dev && echo pushed
```

---

## 自己レビュー結果（本書作成時に実施）

- spec 網羅: 式→Task 1/3 kernel、Gate 10+1×2→Task 1〜4（項目 1,2,4,5,6,7→Task 1〜4 の既存ハーネス走化/3→Task 2/4/8→Task 1 Step 5・Task 3 Step 4/9→§1 一覧/10→Task 3 Step 4/11→Task 2 Step 3）、相互突合 (i)(ii)(iii)→Task 1/3・Task 4・Task 6、配線→Task 5、基準 ①〜④→Task 6、非目標（既定変更なし）→Task 6 Step 1 注記
- 型整合: `ShusFlux` / `SlauFlux` とも引数なし構築・同一 override シグネチャ（Task 3 が Task 1 のクラスを模す旨明記）
- 比例: 式は spec に一本化し本計画は kernel 疑似コードと検査値のみ（写経化を避けた）
