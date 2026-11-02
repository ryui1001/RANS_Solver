# 検証結果レコード スキーマ v1

`scripts/validation_runner.py` が `results/validation/<run_id>/` に生成する。
`run_id` は UTC 開始時刻 `YYYYMMDDTHHMMSSZ`。

## run.json

```json
{
  "schema_version": 1,
  "run_id": "20261102T190000Z",
  "started_utc": "2026-11-02T19:00:00Z",
  "finished_utc": "2026-11-02T19:00:42Z",
  "git": {"commit": "<40桁SHA>", "dirty": true},
  "steps": [
    {"name": "build", "status": "pass", "exit_code": 0,
     "duration_s": 1.2, "log": "results/validation/<run_id>/logs/build.log"}
  ],
  "checks": [
    {"id": "criteria:nasa_tmr_bump3d", "file": "validation/criteria/nasa_tmr_bump3d.toml",
     "status": "skip", "detail": "status=draft(人間承認前)。合格判定には使わない"}
  ],
  "overall": "pass | pass_with_skips | fail"
}
```

### ステータスの意味(誤解が事故につながるため厳密に)

| status | 条件 | readiness での扱い |
|---|---|---|
| `pass` | exit 0 | 検証済みとして数える |
| `fail` | exit 1(または 0/2 以外) | ブロック |
| `skip` | exit 2 / 対象無し | **未検証**。PASS と報告してはならない |

`steps` はパイプライン工程(build/test_cpp/format/static_analysis/test_python)。
`checks` は合否基準そのもの(現状は criteria 構文・承認状態検査。
数値照合 check は実装フェーズで `{"id","criterion_file","value","limit",
"comparison","status"}` へ拡張する。拡張時は schema_version を上げる)。

## steps.csv / checks.csv

run.json の steps / checks を 1 行 1 項目に平坦化したもの(時系列集約用)。

## summary.md

人間が読む要約。overall、commit、step 一覧表、criteria 一覧表のみ。
**run.json が正、summary.md は表示専用**とみなす。

## 数値比較 check の追加ルール

- 値の読み出しは `py/processing/reader.py` 経由(パーサ一元化・python-style.md)
- 閾値は必ず `validation/criteria/*.toml` から読む
- 図・中間 CSV は results/ 配下に書き、リポジトリに置かない
