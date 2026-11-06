"""検証ランナー本体(run_step / compute_overall)の回帰テスト。

手順書 A2 / OpenSpec change phase2-prep-completion(validation-harness)。
契約:
- 終了コード2は「SKIP: マーカー付き」のみ skip。マーカーなしの2は実行エラーとして fail。
- 実行不能(ファイル不在等)は fail。タイムアウトは fail で理由を保存。
- requires 依存が pass でないステップはコマンドを実行せず skip+理由として記録する
  (古い build/ の CTest を成功証拠にしないため)。
- 全体判定は steps と checks の両方の status から計算する。
"""

import json
from pathlib import Path

import validation_runner as vr


def test_exit2_without_marker_is_fail(tmp_path: Path) -> None:
    """マーカーなし exit 2 は「対象なし」ではなく実行エラー → fail。"""
    step = vr.Step(name="e2", cmd=["bash", "-c", "exit 2"], timeout_s=15)
    rec = vr.run_step(step, {}, tmp_path)
    assert rec["status"] == "fail"
    assert rec["exit_code"] == 2


def test_exit2_with_skip_marker_is_skip(tmp_path: Path) -> None:
    step = vr.Step(name="sk", cmd=["bash", "-c", "echo 'SKIP: 対象が無い' >&2; exit 2"],
                   timeout_s=15)
    rec = vr.run_step(step, {}, tmp_path)
    assert rec["status"] == "skip"
    assert "対象が無い" in rec["detail"]
    # 生の出力がログに保存されている
    assert "対象が無い" in Path(rec["log"]).read_text(encoding="utf-8")


def test_nonzero_exit_is_fail(tmp_path: Path) -> None:
    step = vr.Step(name="bad", cmd=["bash", "-c", "echo boom >&2; exit 1"], timeout_s=15)
    rec = vr.run_step(step, {}, tmp_path)
    assert rec["status"] == "fail"
    assert rec["exit_code"] == 1


def test_unrunnable_command_is_fail(tmp_path: Path) -> None:
    """実行不能は fail(exit code 無し)。古い成果を証拠にしない。"""
    step = vr.Step(name="gone", cmd=["/nonexistent/definitely-missing.sh"], timeout_s=15)
    rec = vr.run_step(step, {}, tmp_path)
    assert rec["status"] == "fail"
    assert rec["exit_code"] is None
    assert "実行不能" in rec["detail"]


def test_timeout_is_fail_with_reason(tmp_path: Path) -> None:
    step = vr.Step(name="slow", cmd=["bash", "-c", "sleep 30"], timeout_s=1)
    rec = vr.run_step(step, {}, tmp_path)
    assert rec["status"] == "fail"
    assert "タイムアウト" in rec["detail"]


def test_dependency_not_pass_skips_without_running(tmp_path: Path) -> None:
    """requires が pass でないステップはコマンド自体を実行しない(古い build 証拠の防止)。"""
    marker = tmp_path / "should-not-exist"
    step = vr.Step(name="cpp_tests", cmd=["bash", "-c", f"touch {marker}"],
                   requires=("build",), timeout_s=15)
    done = {"build": {"name": "build", "status": "fail"}}
    rec = vr.run_step(step, done, tmp_path)
    assert rec["status"] == "skip"
    assert "build" in rec["detail"]
    assert not marker.exists()


def test_dependency_pass_runs(tmp_path: Path) -> None:
    marker = tmp_path / "ran"
    step = vr.Step(name="cpp_tests", cmd=["bash", "-c", f"touch {marker}"],
                   requires=("build",), timeout_s=15)
    done = {"build": {"name": "build", "status": "pass"}}
    rec = vr.run_step(step, done, tmp_path)
    assert rec["status"] == "pass"
    assert marker.exists()


def test_compute_overall_includes_checks() -> None:
    """overall は steps+checks 両方の status から計算する(手順書 A2 の中心)。"""
    assert vr.compute_overall(["pass", "pass"]) == "pass"
    assert vr.compute_overall(["pass", "skip"]) == "pass_with_skips"
    assert vr.compute_overall(["pass", "fail"]) == "fail"
    # steps が全部 pass でも checks が fail なら overall は fail
    assert vr.compute_overall(["pass", "pass", "fail"]) == "fail"


def test_run_json_shape(tmp_path: Path, monkeypatch) -> None:
    """run.json に steps と checks が両方、理由つきで保存される(少数ステップのスモーク)。"""
    monkeypatch.setattr(vr, "pipeline_steps", lambda rng: [
        vr.Step(name="passing", cmd=["bash", "-c", "true"], timeout_s=15),
        vr.Step(name="drafty", cmd=["bash", "-c", "echo 'SKIP: 対象なし' >&2; exit 2"],
                timeout_s=15),
    ])
    rc = vr.main(argv=["--results-dir", str(tmp_path)])
    assert rc == 0  # fail なし(skip あり)→ pass_with_skips で 0
    run_dir = next(p for p in tmp_path.iterdir() if p.is_dir())
    run_json = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))
    assert run_json["overall"] == "pass_with_skips"
    assert {s["name"] for s in run_json["steps"]} == {"passing", "drafty"}
    step_by = {s["name"]: s for s in run_json["steps"]}
    assert "対象なし" in step_by["drafty"]["detail"]
    # 基準の承認状態に依存せず、実際のlint結果が欠落なく反映されることを確認する。
    expected = vr.criteria_lint(vr.ROOT / "programs" / "tests" / "criteria")
    assert {c["id"]: c["status"] for c in run_json["checks"]} == {
        c["id"]: c["status"] for c in expected
    }
    assert all(c["status"] in ("pass", "skip") for c in run_json["checks"])
    assert (run_dir / "steps.csv").exists() and (run_dir / "checks.csv").exists()
