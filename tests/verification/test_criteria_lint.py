"""criteria_lint 検査の回帰テスト(意図的に壊した入力で必ず失敗する)。

手順書 A2 / OpenSpec change phase2-prep-completion(criteria-protection)。
契約:
- status=draft → skip(理由つき)。合格判定には使わない。
- status=approved → [approval] の approved_by/approved_utc/basis/content_sha256 が必須。
  content_sha256 は「content_sha256 行を除いたファイル本文」の sha256。不一致・欠落は fail。
- 未知の status・TOML 構文エラーは fail。基準ファイル不在は skip+理由。
"""

import hashlib

import pytest

import validation_runner as vr


@pytest.fixture
def criteria_dir(tmp_path):
    d = tmp_path / "criteria"
    d.mkdir()
    (d / "README.md").write_text("# criteria(テスト用)\n", encoding="utf-8")
    return d


def approved_body() -> str:
    return ("schema_version = 1\nstatus = 'approved'\ndataset = 'bench_w'\n"
            "[approval]\napproved_by = 'human:inui'\napproved_utc = '2026-11-03'\n"
            "basis = 'datasets/knowledge/README.md#001'\n")


def test_draft_is_skip_with_reason(criteria_dir) -> None:
    """draft は skip+理由。合否判定に使わない旨が detail にある。"""
    (criteria_dir / "bench_x.toml").write_text(
        "schema_version = 1\nstatus = 'draft'\ndataset = 'bench_x'\n", encoding="utf-8")
    checks = vr.criteria_lint(criteria_dir)
    assert checks[0]["status"] == "skip"
    assert "承認" in checks[0]["detail"]


def test_approved_without_metadata_fails(criteria_dir) -> None:
    """A2: approved という文字列だけでは承認済みとしない → fail。"""
    (criteria_dir / "bench_y.toml").write_text(
        "schema_version = 1\nstatus = 'approved'\ndataset = 'bench_y'\n", encoding="utf-8")
    checks = vr.criteria_lint(criteria_dir)
    assert checks[0]["status"] == "fail"
    assert "承認" in checks[0]["detail"]


def test_hash_mismatch_fails(criteria_dir) -> None:
    """承認メタデータが揃っていても内容ハッシュ不一致なら fail。"""
    body = approved_body()
    p = criteria_dir / "bench_w.toml"
    p.write_text(body + "content_sha256 = '" + "0" * 64 + "'\n", encoding="utf-8")
    checks = vr.criteria_lint(criteria_dir)
    assert checks[0]["status"] == "fail"
    assert "sha256" in checks[0]["detail"]


def test_selfhash_flow_passes(criteria_dir) -> None:
    """content_sha256 行を除いた本文の実ハッシュを載せれば pass。"""
    body = approved_body()
    digest = hashlib.sha256(body.encode()).hexdigest()
    (criteria_dir / "bench_w.toml").write_text(
        body + f"content_sha256 = '{digest}'\n", encoding="utf-8")
    checks = vr.criteria_lint(criteria_dir)
    assert checks[0]["status"] == "pass", checks
    # ラインナップ: ハッシュ対象定義(行除外)を関数が守っている
    assert vr.criteria_content_hash(criteria_dir / "bench_w.toml") == digest


def test_toml_syntax_error_fails(criteria_dir) -> None:
    (criteria_dir / "broken.toml").write_text("this = is = broken", encoding="utf-8")
    checks = vr.criteria_lint(criteria_dir)
    assert any(c["status"] == "fail" for c in checks)


def test_unknown_status_fails(criteria_dir) -> None:
    (criteria_dir / "bench_u.toml").write_text(
        "schema_version = 1\nstatus = 'self-approved'\ndataset = 'bench_u'\n", encoding="utf-8")
    checks = vr.criteria_lint(criteria_dir)
    assert checks[0]["status"] == "fail"


def test_no_criteria_file_is_skip_with_reason(criteria_dir) -> None:
    """基準ファイル不在を黙って pass にしない(skip+理由)。"""
    checks = vr.criteria_lint(criteria_dir)
    assert checks and all(c["status"] == "skip" for c in checks)
    assert any("基準" in c["detail"] or "無い" in c["detail"] for c in checks)
