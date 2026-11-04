# 検証結果レコード スキーマ v2

`programs/tools/scripts/validation_runner.py` が `results/validation/<run_id>/` に生成する。
`run_id` は UTC 開始時刻 `YYYYMMDDTHHMMSSZ`。

## run.json

```json
{
  "schema_version": 2,
  "run_id": "20261103T035759Z",
  "started_utc": "2026-11-03T03:57:59Z",
  "finished_utc": "2026-11-03T03:58:01Z",
  "git": {"commit": "<40桁SHA>", "dirty": true},
  "criteria_change_range": "HEAD",
  "steps": [
    {"name": "build", "status": "pass", "exit_code": 0, "duration_s": 1.2,
     "log": "results/validation/<run_id>/logs/build.log", "detail": ""},
    {"name": "test_cpp", "status": "skip", "exit_code": null, "duration_s": 0.0,
     "log": "", "detail": "依存ステップが pass でないため未実行: build"}
  ],
  "checks": [
    {"id": "criteria:nasa_tmr_bump3d", "file": "programs/tests/criteria/nasa_tmr_bump3d.toml",
     "status": "skip", "detail": "status=draft(人間承認前)。合格判定には使わない"}
  ],
  "overall": "pass | pass_with_skips | fail"
}
```

### ステータスの意味(誤解が事故につながるため厳密に)

| status | 条件 | readiness での扱い |
|---|---|---|
| `pass` | exit 0 | 検証済みとして数える |
| `fail` | 非ゼロ終了 / 実行不能 / タイムアウト / `SKIP:` マーカー無し exit 2 / criteria 検査不合格 | ブロック |
| `skip` | 出力に `SKIP:` マーカー付き exit 2、または requires 依存が pass でなく未実行(**理由を detail に必須**) | **未検証**。PASS と報告してはならない |

終了コード 2 は「対象なし」の**明示がある時だけ** skip。マーカー無し・
実行不能(exit code 無し)・タイムアウトはすべて fail とする
(手順書 A2。古い build/ の CTest を成功証拠にしないため、
test_cpp は build が pass の時だけ実行される)。

`overall` は steps と checks **両方**の status から計算する(fail が 1 つでもあれば fail)。

`steps` はパイプライン工程(build/test_cpp/format/static_analysis/test_python/criteria_change)。
`checks` は合否基準そのもの(現状は criteria 構文・承認状態検査。
数値照合 check は実装フェーズで `{"id","criterion_file","value","limit",
"comparison","status"}` へ拡張する。拡張時は schema_version を上げる)。

## steps.csv / checks.csv

run.json の steps / checks を 1 行 1 項目に平坦化したもの(時系列集約用)。

## summary.md

人間が読む要約。overall、commit、step 一覧表、criteria 一覧表のみ。
**run.json が正、summary.md は表示専用**とみなす。

## 数値比較 check の追加ルール

- 値の読み出しは `programs/tools/processing/reader.py` 経由(パーサ一元化・python-style.md)
- 閾値は必ず `programs/tests/criteria/*.toml` から読む
- 図・中間 CSV は results/ 配下に書き、リポジトリに置かない
