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
import sys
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


# ---------------------------------------------------------------------------
# ケースマニフェストモード(--cases)
# ---------------------------------------------------------------------------


def _toml_str(value: object) -> str:
    text = str(value).replace("\\", "\\\\").replace('"', '\\"').replace("\n", "\\n")
    return '"' + text + '"'


def _toml_list(items: list[str]) -> str:
    return "[" + ", ".join(_toml_str(i) for i in items) + "]"


def _case_manifest(tmp_path: Path, case_name: str, stem: Path, *, kind: str = "flow",
                   cmd: list[str] | None = None, plot_cmd: list[str] | None = None,
                   inputs: list[str] | None = None,
                   references: dict[str, str] | None = None,
                   include_cmd: bool = True) -> Path:
    """最小の cases TOML を書き出す(cmd は疑似計算、plot_cmd は図生成差し込み用)。

    inputs / references は宣言済み外部入力として skip 判定に使う。TOML の
    テーブル分割に注意し、inputs は `[case.references]` より前に置く。
    """
    lines = ["schema_version = 1", "[[case]]", f"name = {_toml_str(case_name)}",
             f'kind = "{kind}"', f"stem = {_toml_str(stem)}",
             f"criteria = {_toml_str(vr.ROOT / 'programs' / 'tests' / 'criteria' / 'turbulence_2d.toml')}"]
    if include_cmd:
        lines.append(f"cmd = {_toml_list(cmd or ['true'])}")
    lines.append("timeout_s = 5")
    if inputs:
        lines.append(f"inputs = {_toml_list(inputs)}")
    if plot_cmd is not None:
        lines.append(f"plot_cmd = {_toml_list(plot_cmd)}")
    if references:
        lines.append("[case.references]")
        lines += [f"{key} = {_toml_str(value)}" for key, value in references.items()]
    manifest = tmp_path / "cases.toml"
    manifest.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return manifest


def _fig_generator(base: Path, all_paths: list[str], omit: str | None) -> list[str]:
    """base 配下に図を生成する python -c コマンド(omit のファイルは生成しない)。"""
    body = ["from pathlib import Path", f"base = Path({str(base)!r})",
            "base.mkdir(parents=True, exist_ok=True)"]
    for rel in all_paths:
        if omit is not None and rel == omit:
            continue
        body.append(f"(base / {rel!r}).parent.mkdir(parents=True, exist_ok=True)")
        body.append(f"(base / {rel!r}).write_bytes(b'png')")
    return [sys.executable, "-c", "\n".join(body)]


def _rewrite_manifest(manifest: Path, plot_cmd: list[str]) -> None:
    """書き出し済みマニフェスト末尾に plot_cmd を追記する(アペンドは有効なテーブル)。"""
    manifest.write_text(manifest.read_text(encoding="utf-8")
                        + f"plot_cmd = {_toml_list(plot_cmd)}\n", encoding="utf-8")


def test_missing_figures_is_fail_not_skip(tmp_path: Path) -> None:
    """ケースが exit 0 でも、期待図が揃わなければ figures_case1 は fail(Review Focus #1 の担保)。"""
    import plot_case
    stem = tmp_path / "case1" / "field"
    stem.parent.mkdir()
    Path(f"{stem}.rsfld").touch()
    manifest = _case_manifest(tmp_path, "case1", stem)
    expected = plot_case.planned("case1", manifest)
    omit = min(p for p in expected if p.endswith(".png"))
    _rewrite_manifest(manifest, _fig_generator(tmp_path / "run" / "case1", expected, omit))
    out = tmp_path / "run"
    out.mkdir()
    steps, checks = vr.run_cases(manifest, out, out / "logs")
    fig_check = next(c for c in checks if c["id"] == "figures_case1")
    step = next(s for s in steps if s["name"] == "steps/case1")
    assert fig_check["status"] == "fail"
    assert omit in fig_check["detail"]
    assert step["status"] == "pass"


def test_case_exit_nonzero_still_checks_figures(tmp_path: Path) -> None:
    """計算が失敗しても plot_cmd は走り、図欠落は fail として判定する。"""
    import plot_case
    stem = tmp_path / "case2" / "field"
    stem.parent.mkdir()
    Path(f"{stem}.rsfld").touch()
    manifest = _case_manifest(tmp_path, "case2", stem, cmd=["bash", "-c", "exit 3"])
    expected = plot_case.planned("case2", manifest)
    _rewrite_manifest(manifest, _fig_generator(tmp_path / "run" / "case2", expected, None))
    out = tmp_path / "run"
    out.mkdir()
    steps, checks = vr.run_cases(manifest, out, out / "logs")
    fig_check = next(c for c in checks if c["id"] == "figures_case2")
    step = next(s for s in steps if s["name"] == "steps/case2")
    assert step["status"] == "fail"
    assert fig_check["status"] == "pass"


def test_manifest_case_skip_makes_no_figures(tmp_path: Path) -> None:
    """宣言済み inputs が無ければ case は skip で figures_case3 も skip(図を作らない)。

    生成物の有無では skip しないことを両側から pin する。ここでは stem 生成物を
    先に置いても宣言済み入力の欠如なら skip する。逆に生成物が実行前になくても
    cmd が作れば skip しないことは
    test_manifest_stem_product_created_by_cmd_is_not_skipped で固定する。
    """
    stem = tmp_path / "case3" / "field"
    stem.parent.mkdir()
    Path(f"{stem}.rsfld").write_text("既存の生成物(あっても skip は解消しない)",
                                     encoding="utf-8")
    missing_input = tmp_path / "declared-input.bin"
    marker = tmp_path / "plot-ran"
    plot_cmd = [sys.executable, "-c",
                f"from pathlib import Path\nPath({str(marker)!r}).touch()"]
    manifest = _case_manifest(tmp_path, "case3", stem, plot_cmd=plot_cmd,
                              inputs=[str(missing_input)])
    out = tmp_path / "run"
    out.mkdir()
    steps, checks = vr.run_cases(manifest, out, out / "logs")
    step = next(s for s in steps if s["name"] == "steps/case3")
    fig_check = next(c for c in checks if c["id"] == "figures_case3")
    assert step["status"] == "skip"
    assert fig_check["status"] == "skip"
    assert str(missing_input) in step["detail"]
    assert str(missing_input) in fig_check["detail"]
    assert "入力不在のため skip" in fig_check["detail"]
    assert not marker.exists()
    assert not (out / "case3").exists()


def test_manifest_stem_product_created_by_cmd_is_not_skipped(tmp_path: Path) -> None:
    """クリーンチェックアウト経路: 生成物が実行前に無くても cmd が作れば図検査へ進む。"""
    import plot_case
    stem = tmp_path / "case5" / "field"
    stem.parent.mkdir()
    product = Path(f"{stem}.rsfld")
    source = tmp_path / "synthetic.rsfld"
    source.write_text("synthetic dump", encoding="utf-8")
    ran = tmp_path / "cmd-ran"
    script = (f"from pathlib import Path\n"
              f"Path({str(source)!r}).replace({str(product)!r})\n"
              f"Path({str(ran)!r}).touch()")
    cmd = [sys.executable, "-c", script]
    manifest = _case_manifest(tmp_path, "case5", stem, cmd=cmd)
    assert not product.exists()  # 旧仕様ではこの時点で skip されていた
    expected = plot_case.planned("case5", manifest)
    _rewrite_manifest(manifest, _fig_generator(tmp_path / "run" / "case5", expected, None))
    out = tmp_path / "run"
    out.mkdir()
    steps, checks = vr.run_cases(manifest, out, out / "logs")
    step = next(s for s in steps if s["name"] == "steps/case5")
    fig_check = next(c for c in checks if c["id"] == "figures_case5")
    assert ran.exists()  # cmd が実際に走った
    assert product.is_file()  # cmd が生成物を作った
    assert step["status"] == "pass"
    assert fig_check["status"] == "pass"
    assert f"図 {len(expected)} 件" in fig_check["detail"]


def test_manifest_stem_product_missing_after_cmd_is_fail(tmp_path: Path) -> None:
    """cmd 実行後も生成物が無ければ figures_case6 は fail(skip でも pass でもない)。"""
    import plot_case
    stem = tmp_path / "case6" / "field"
    stem.parent.mkdir()
    manifest = _case_manifest(tmp_path, "case6", stem, cmd=["true"])
    expected = plot_case.planned("case6", manifest)
    _rewrite_manifest(manifest, _fig_generator(tmp_path / "run" / "case6", expected, None))
    out = tmp_path / "run"
    out.mkdir()
    steps, checks = vr.run_cases(manifest, out, out / "logs")
    step = next(s for s in steps if s["name"] == "steps/case6")
    fig_check = next(c for c in checks if c["id"] == "figures_case6")
    assert not Path(f"{stem}.rsfld").exists()
    assert step["status"] == "pass"
    assert fig_check["status"] == "fail"
    assert "計算コマンド実行後も解場生成物" in fig_check["detail"]
    assert str(Path(f"{stem}.rsfld")) in fig_check["detail"]


def test_manifest_no_cmd_no_stem_product_is_skip(tmp_path: Path) -> None:
    """cmd も生成物も無いケースは計算手段が無いので正直な skip(図も作らない)。"""
    stem = tmp_path / "case7" / "field"
    stem.parent.mkdir()
    marker = tmp_path / "plot-ran"
    plot_cmd = [sys.executable, "-c",
                f"from pathlib import Path\nPath({str(marker)!r}).touch()"]
    manifest = _case_manifest(tmp_path, "case7", stem, plot_cmd=plot_cmd,
                              include_cmd=False)
    out = tmp_path / "run"
    out.mkdir()
    steps, checks = vr.run_cases(manifest, out, out / "logs")
    step = next(s for s in steps if s["name"] == "steps/case7")
    fig_check = next(c for c in checks if c["id"] == "figures_case7")
    assert step["status"] == "skip"
    assert fig_check["status"] == "skip"
    assert "cmd" in fig_check["detail"]
    assert "解場生成物" in fig_check["detail"]
    assert not marker.exists()
    assert not (out / "case7").exists()


def test_summary_lists_figure_paths(tmp_path: Path) -> None:
    """summary.md に図への相対パスが並ぶ(既定 plot_cmd は runner の実行先へ書く)。"""
    import plot_case
    stem = tmp_path / "case4" / "field.csv"
    stem.parent.mkdir()
    stem.write_text("x,y,h,d,d_defined,n_wall_faces\n.5,.05,.1,.05,1,1\n",
                    encoding="utf-8")
    manifest = _case_manifest(tmp_path, "case4", stem, kind="mesh")
    expected = plot_case.planned("case4", manifest)
    rc = vr.main(argv=["--cases", str(manifest), "--results-dir", str(tmp_path)])
    assert rc == 0
    run_dir = next(p for p in tmp_path.iterdir() if p.is_dir()
                   and (p / "run.json").is_file())
    summary = (run_dir / "summary.md").read_text(encoding="utf-8")
    expected_rels = [f"case4/{p}" for p in expected if p.endswith(".png")]
    assert expected_rels
    assert all(rel in summary for rel in expected_rels)
