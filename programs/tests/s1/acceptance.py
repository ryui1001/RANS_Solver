#!/usr/bin/env python3
# S1 mesh-IO acceptance driver (frozen at PLAN time; the implementation must satisfy it).
#
#   python3 programs/tests/s1/acceptance.py --collect-only --output PATH
#   TMR_ROOT=/path/to/tmr S1_BUILD_DIR=/path/to/build \
#     python3 programs/tests/s1/acceptance.py --output /client/s1_acceptance.json
#
# Responsibilities (docs/s1_design.md sections 10 and 12):
#   * verify the approved criteria file (hash rule identical to validation_runner.HASH_LINE)
#   * read thresholds ONLY from that file and apply them here - s1_mesh_cli never sees a threshold
#   * run the frozen s1_mesh_cli contract against the public TMR meshes and independent fixtures
#   * write a report with numeric evidence for every requirement R1..R10
#   * exit 0 pass / 1 failure / 2 usage / 4 environment error / 5 pending (nothing implemented)
#
# There is deliberately no "skip" status: a check that cannot run is pending (missing binary) or
# fail (missing reference data).  A requirement is pass only when every check reports numbers.
"""S1 mesh-IO acceptance driver - stdlib only (Python 3.11+)."""

from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import math
import os
import re
import shutil
import subprocess
import sys
import tempfile
import time
import tomllib
from fractions import Fraction
from pathlib import Path

HASH_LINE = re.compile(r"^content_sha256 = .*$(\n)?", re.MULTILINE)
STAGE = "S1-PLAN"
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
CRITERIA = REPO / "programs" / "tests" / "criteria" / "mesh_io.toml"
MATRIX_PATH = HERE / "matrix.json"
EXPECTED_PATH = HERE / "fixtures" / "tmr_expected.json"
ANALYTICAL_PATH = HERE / "fixtures" / "analytical.json"
NEGATIVE_PATH = HERE / "fixtures" / "negative.json"
TOOL_NEG = HERE / "tools" / "make_negative.py"
MESHES = HERE / "fixtures" / "meshes"

PASS, FAIL, PENDING = "pass", "fail", "pending"
NO_ASSERTION = "no assertion executed: the driver recorded no evidence for this check"
EXIT_OK, EXIT_FAIL, EXIT_USAGE, EXIT_ENV, EXIT_PENDING = 0, 1, 2, 4, 5
DEFAULT_TIMEOUT = 1800.0


class Aborted(Exception):
    """criteria or fixture problem: the run cannot produce a trustworthy verdict."""


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for block in iter(lambda: fh.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def load_criteria() -> tuple[dict, dict, str]:
    if not CRITERIA.is_file():
        raise Aborted(f"criteria file missing: {CRITERIA}")
    text = CRITERIA.read_text(encoding="utf-8")
    body = HASH_LINE.sub("", text)
    data = tomllib.loads(text)
    # the approval record keeps content_sha256 inside [approval]; a top-level key is also accepted
    recorded = data.get("content_sha256") or (data.get("approval") or {}).get("content_sha256")
    if not recorded:
        raise Aborted("criteria carries no content_sha256 approval record")
    if recorded != hashlib.sha256(body.encode("utf-8")).hexdigest():
        raise Aborted("criteria content_sha256 does not match its body (approval record broken)")
    for key in ("method", "thresholds"):
        if key not in data:
            raise Aborted(f"criteria missing [{key}]")
    for key in ("closure_rel", "face_rel", "analytical_rel", "nesting_rel"):
        if key not in data["thresholds"]:
            raise Aborted(f"criteria missing thresholds.{key}")
    return data, data["thresholds"], recorded


def load_json(path: Path) -> dict:
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


class Ctx:
    """everything the requirement checks need: binaries, data, thresholds, scratch space."""

    def __init__(self, args, thresholds: dict, matrix: dict, expected: dict,
                 analytical: dict, negative: dict, tmr: Path | None, work: Path):
        self.args, self.th, self.matrix = args, thresholds, matrix
        self.expected, self.analytical, self.negative = expected, analytical, negative
        self.tmr, self.work = tmr, work
        self.files = matrix["inputs"]["files"]
        self.cli = self._locate(matrix["binary"]["name"])
        self.builder = self._locate(matrix["inputs"]["mesh_builder"].split()[0])
        self.timeouts = 0
        self.signals = 0
        self.parse_failures = 0
        self.schema_gaps: list[dict] = []
        self.rid = ""
        # In-process memo of read-only CLI calls on the reference dataset. The key
        # includes the binary and every file argument's (path, mtime_ns, size), so
        # a rebuilt binary or edited fixture cannot reuse a stale result.
        self._cache: dict[tuple, tuple[int, dict | None, str, float]] = {}
        self.cache_hits = 0

    def _locate(self, name: str) -> Path | None:
        roots = []
        if self.args.build_dir:
            roots += [Path(self.args.build_dir) / "bin", Path(self.args.build_dir)]
        env = os.environ.get("S1_BUILD_DIR", "")
        if env:
            roots += [Path(env) / "bin", Path(env)]
        for root in roots:
            cand = root / name
            if cand.is_file() and os.access(cand, os.X_OK):
                return cand
        found = shutil.which(name)
        return Path(found) if found else None

    def run(self, argv: list[str], timeout: float | None = None,
            allow_bad: bool = False) -> tuple[int, dict | None, str, float]:
        """returns (exit code, parsed JSON envelope or None, stderr, seconds)"""
        t0 = time.time()
        is_cli = bool(self.cli is not None and str(argv[0]) == str(self.cli))
        limit = timeout or getattr(self, "timeout", DEFAULT_TIMEOUT)
        try:
            proc = subprocess.run([str(a) for a in argv], capture_output=True, text=True,
                                  timeout=limit, env=self._env())
        except subprocess.TimeoutExpired:
            self.timeouts += 1
            return 124, None, f"timeout after {limit}s", time.time() - t0
        except OSError as exc:
            return EXIT_ENV, None, f"spawn failed: {exc}", time.time() - t0
        dur = time.time() - t0
        if proc.returncode < 0:
            self.signals += 1
        payload = None
        if proc.stdout.strip():
            try:
                payload = json.loads(proc.stdout)
            except json.JSONDecodeError:
                if is_cli:
                    self.parse_failures += 1  # CLI output must be one JSON document
        elif is_cli and proc.returncode == 0 and payload is None:
            self.parse_failures += 1  # a successful CLI run must always print the envelope

        return proc.returncode, payload, proc.stderr, dur

    def check_contract(self, sub: str, argv: list[str], rc: int, payload: dict | None,
                       mesh: Path | None) -> None:
        """every field matrix.json declares for this command must appear in `measured`.

        Without this, a reader that simply reports nothing would leave the driver's counters at
        zero, and zero looks exactly like a passing measurement.  A gap is recorded against the
        requirement that made the call and turns its asserted checks into failures.
        """
        spec = (self.matrix.get("requirements", {}).get(self.rid) or {}).get("commands", [])
        wanted: list[str] = []
        for entry in spec:
            if entry.get("cmd") != sub:
                continue
            if any(flag not in argv for flag in (entry.get("flags") or [])):
                continue
            wanted += [k for k in (entry.get("evidence") or []) if k not in wanted]
        if not wanted:
            return
        if not isinstance(payload, dict):
            self.schema_gaps.append({"rid": self.rid, "cmd": sub, "mesh": str(mesh) if mesh else None,
                                     "missing": ["<no JSON envelope on stdout>"
                                                 if rc == 0 else "<no parsable envelope>"]})
            return
        measured = self._measured(payload)
        missing = [k for k in wanted if not self.has_field(measured, k)]
        if missing:
            self.schema_gaps.append({"rid": self.rid, "cmd": sub,
                                     "mesh": str(mesh) if mesh else None, "missing": missing})

    @staticmethod
    def has_field(measured: dict, path: str) -> bool:
        """matrix.json names contract fields with dotted paths, e.g. `bocos[].name`.

        A `[]` segment means "every item of this list", so a reader that returns an empty list or
        items without the field does not satisfy the contract.
        """
        parts = path.split(".")
        values = [measured]
        for part in parts:
            is_list = part.endswith("[]")
            key = part[:-2] if is_list else part
            next_values = []
            for obj in values:
                if not isinstance(obj, dict) or key not in obj:
                    return False
                value = obj[key]
                if is_list:
                    if not isinstance(value, list) or not value:
                        return False
                    next_values.extend(value)
                else:
                    next_values.append(value)
            values = next_values
        return bool(values)

    def _env(self) -> dict:
        env = dict(os.environ)
        if self.tmr is not None:
            env["TMR_ROOT"] = str(self.tmr)
        return env

    def bc_rules(self) -> list[dict]:
        cached = getattr(self, "_bc_rules", None)
        if cached is None:
            path = REPO / self.matrix["inputs"]["bc_config"]
            cached = tomllib.loads(path.read_text(encoding="utf-8"))["bc"]
            self._bc_rules = cached
        return cached

    def physical_for(self, bc_record: dict) -> str:
        """the configured physical type of a frozen BC record (bc_name > family > bc_type)."""
        name = bc_record.get("name")
        family = bc_record.get("family")
        btype = bc_record.get("bc_type")
        for key, value in (("bc_name", name), ("family", family), ("bc_type", btype)):
            for rule in self.bc_rules():
                if rule.get(key) and rule.get(key) == value:
                    return str(rule["physical"])
        return ""

    def mesh(self, name: str) -> Path:
        return self.tmr / name

    def measured(self, payload: dict | None) -> dict:
        return self._measured(payload)

    @staticmethod
    def _measured(payload: dict | None) -> dict:
        if not isinstance(payload, dict):
            return {}
        measured = payload.get("measured", payload)
        if not isinstance(measured, dict):
            return {}
        # Mesh commands wrap each result in a one-item `meshes` array. Expose
        # the single measured mesh beside command-wide fields for the checks.
        for key in ("meshes", "files"):
            entries = measured.get(key)
            if isinstance(entries, list) and len(entries) == 1 and isinstance(entries[0], dict):
                merged = dict(entries[0])
                merged.update({k: v for k, v in measured.items() if k != key})
                return merged
        return measured

    def errors(self, payload: dict | None) -> list[dict]:
        errs = (payload or {}).get("errors")
        return errs if isinstance(errs, list) else []

    def first_error_code(self, payload: dict | None) -> str:
        for e in self.errors(payload):
            if isinstance(e, dict) and e.get("code"):
                return str(e["code"])
        return ""

    def error_text(self, payload: dict | None, stderr: str) -> str:
        """everything a substring expectation may legitimately appear in: the error objects, the
        echoed inputs and stderr.  Numeric fields are never searched."""
        parts = [json.dumps(e, ensure_ascii=False) if isinstance(e, dict) else str(e)
                 for e in self.errors(payload)]
        inputs = (payload or {}).get("inputs")
        if isinstance(inputs, dict):
            parts.append(json.dumps(inputs, ensure_ascii=False))
        return " | ".join(parts) + " || " + stderr


class Check:
    __slots__ = ("rid", "cid", "assertion", "status", "detail", "evidence", "asserted")

    def __init__(self, rid: str, cid: str, assertion: str):
        self.rid, self.cid, self.assertion = rid, cid, assertion
        # a check starts unevaluated: only evidence recorded by the driver can turn it into a pass
        self.status, self.detail, self.evidence = PENDING, NO_ASSERTION, {}
        self.asserted = False

    def bad(self, detail: str, **evidence) -> None:
        self.status = FAIL
        self.detail = detail
        self.evidence.update(evidence)
        self.asserted = True

    def pending(self, reason: str) -> None:
        self.status = PENDING
        self.detail = reason

    def note(self, **evidence) -> None:
        self.evidence.update(evidence)
        self.asserted = True

    def require_items(self, *keys: str) -> None:
        """a check meant to cover a collection may not pass on an empty comparison set.

        Only coverage keys belong here: a list of *violations* is supposed to be empty, so the
        callers pass the per-file / per-fixture rows, never the failure accumulators.
        """
        empty = [k for k in keys
                 if self.evidence.get(k) is None
                 or (isinstance(self.evidence.get(k), bool)
                     and self.evidence.get(k) is False)
                 or (isinstance(self.evidence.get(k), (int, float))
                     and self.evidence.get(k) == 0)
                 or (isinstance(self.evidence.get(k), (list, dict, str))
                     and len(self.evidence.get(k)) == 0)]
        if empty:
            self.bad(f"no coverage recorded for {empty}: an empty comparison set is a failure, "
                     "never a pass", empty_coverage=empty)

    def as_dict(self) -> dict:
        return {"id": self.cid, "status": self.status, "assertion": self.assertion,
                "detail": self.detail, "evidence": self.evidence}


def num(value) -> float | None:
    try:
        f = float(value)
    except (TypeError, ValueError):
        return None
    return f if f == f else None


def rel(a: float, b: float) -> float:
    scale = max(abs(a), abs(b), 1e-300)
    return abs(a - b) / scale


def frac(value) -> Fraction:
    return Fraction(str(value))


def collect_requirements(criteria: dict, matrix: dict) -> list[str]:
    keys = [k for k in criteria["method"] if re.fullmatch(r"R\d+", k)]
    listed = [k for k in matrix["requirements"] if k in keys]
    return sorted(listed, key=lambda k: int(k[1:]))


# --------------------------------------------------------------------------------------------
# requirement checks.  Every function returns the list of Check objects of matrix.json.
# --------------------------------------------------------------------------------------------
def expect_binary(ctx: Ctx, checks: list[Check]) -> None:
    if ctx.cli is None:
        commands = (ctx.matrix["requirements"].get(ctx.rid) or {}).get("commands", [])
        planned = "; ".join(
            f"s1_mesh_cli {c.get('cmd')} --mesh <{'TMR_ROOT file' if 'inputs.files' in str(c.get('input', '')) else c.get('input', 'mesh')}>"
            + (" " + " ".join(c.get("flags") or []) if c.get("flags") else "")
            for c in commands) or "see matrix.json requirements.commands"
        reason = (f"s1_mesh_cli not found (S1_BUILD_DIR={os.environ.get('S1_BUILD_DIR', '')!r}, "
                  f"PATH searched), so nothing was executed for this requirement. Commands that "
                  f"would run: {planned}")
        for c in checks:
            c.pending(reason)
            # keep the report concrete even when nothing ran: evidence names what *would* be executed
            c.evidence["planned_commands"] = planned
            c.evidence["executed_commands"] = 0


_CACHEABLE = {"backend", "info", "counts", "topology", "geometry", "bc"}


def _stat_key(path: str) -> tuple[str, int, int] | None:
    try:
        st = os.stat(path)
    except OSError:
        return None
    return (os.path.realpath(path), st.st_mtime_ns, st.st_size)


def _canonical_extra(extra: list[str]) -> tuple[str, ...]:
    """`--jacobian full` and `--jacobian 27` are the CLI's default, so name them alike."""
    out: list[str] = []
    i = 0
    while i < len(extra):
        arg = extra[i]
        if arg in ("--jac", "--jacobian") and i + 1 < len(extra):
            value = extra[i + 1]
            if value in ("full", "27"):
                i += 2
                continue
            if value == "center":
                value = "1"
            out += [arg, value]
            i += 2
            continue
        out.append(arg)
        i += 1
    return tuple(out)


def _cache_key(ctx: Ctx, sub: str, mesh: Path | None, extra: list[str]) -> tuple | None:
    """A key only for pure reads of unchanged files; never for built/modified outputs."""
    if sub not in _CACHEABLE or mesh is None or ctx.cli is None:
        return None
    binary = _stat_key(str(ctx.cli))
    target = _stat_key(str(mesh))
    if binary is None or target is None:
        return None
    files = []
    for arg in extra:
        if arg.startswith("-"):
            continue
        key = _stat_key(arg)
        if key is not None:
            files.append(key)
    return (sub, binary, target, tuple(files), _canonical_extra(extra))


def run_sub(ctx: Ctx, sub: str, mesh: Path | None = None, extra: list[str] | None = None,
            timeout: float | None = None, allow_bad: bool = False):
    argv = [ctx.cli, sub]
    if mesh is not None:
        argv += ["--mesh", str(mesh)]
    argv += extra or []
    key = _cache_key(ctx, sub, mesh, extra or [])
    if key is not None and key in ctx._cache:
        ctx.cache_hits += 1
        rc, payload, err, _ = ctx._cache[key]
        dur = 0.0
    else:
        rc, payload, err, dur = ctx.run(argv, timeout=timeout, allow_bad=allow_bad)
        if key is not None:
            ctx._cache[key] = (rc, payload, err, dur)
    ctx.check_contract(sub, argv, rc, payload, mesh)
    return rc, payload, err, dur


def mesh_counts(path: Path) -> tuple[int, int]:
    """the node and cell counts of an S1 line mesh description (fixtures/meshes/*.msh).

    This is the format `s1_fixture_builder --mesh` reads: `# ` comments, one `zone`/`family`
    per file, `nodes N`, `vertex id x y z`, `cells ELEMENT_TYPE n`, `cell id v1..vk`.
    The declared counts are cross-checked against the vertex and cell lines that follow.
    """
    declared: dict[str, int] = {}
    seen = {"vertex": 0, "cell": 0}
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if parts[0] == "nodes" and len(parts) > 1:
            declared["nodes"] = int(parts[1])
        elif parts[0] == "cells" and len(parts) > 2:
            declared["cells"] = int(parts[2])
        elif parts[0] == "vertex":
            seen["vertex"] += 1
        elif parts[0] == "cell":
            seen["cell"] += 1
    if "nodes" not in declared or "cells" not in declared:
        raise ValueError(f"{path}: missing a 'nodes N' or 'cells ELEMENT_TYPE n' declaration")
    if declared["nodes"] != seen["vertex"] or declared["cells"] != seen["cell"]:
        raise ValueError(f"{path}: declares {declared['nodes']} nodes / {declared['cells']} cells "
                         f"but carries {seen['vertex']} vertex and {seen['cell']} cell lines")
    return declared["nodes"], declared["cells"]


def r1(ctx: Ctx) -> list[Check]:
    spec = ctx.matrix["requirements"]["R1"]
    checks = [Check("R1", c["id"], c["assert"]) for c in spec["checks"]]
    expect_binary(ctx, checks)
    if ctx.cli is None:
        return checks
    counts, census, tags = checks[0], checks[2], checks[3]
    bits, indep = checks[1], checks[4]
    mismatch_counts, mismatch_census, mismatch_tags, compared_tags = [], [], [], 0
    backend_rows = []
    for name in ctx.files:
        rec = ctx.expected["files"][name]
        rc, payload, err, _ = run_sub(ctx, "backend", ctx.mesh(name))
        backend = ctx.measured(payload)
        backend_row = {key: backend.get(key) for key in ("cgns_version", "backend", "hdf5", "size_bit")}
        backend_row["file"] = name
        backend_rows.append(backend_row)
        if rc != 0 or not backend_row["cgns_version"] or backend_row["backend"] not in ("ADF", "HDF5") \
                or backend_row["size_bit"] not in (32, 64):
            counts.bad(f"backend {name} did not report the CGNS backend contract: {err[:200]}",
                       backend=backend_row)
            break
        rc, payload, err, _ = run_sub(ctx, "info", ctx.mesh(name))
        if rc != 0:
            counts.bad(f"info {name} exited {rc}: {err[:200]}", file=name)
            break
        zones = ctx.measured(payload).get("zones") or []
        if not zones:
            counts.bad(f"info {name} reported no zones", file=name)
            break
        z = zones[0]
        got = (num(z.get("n_nodes")), num(z.get("n_cells")), str(z.get("element_type") or z.get("element")),
               str(z.get("coordinates_datatype") or z.get("coordinate_datatype")), str(z.get("type")))
        want = (float(rec["nodes"]), float(rec["cells"]), rec["element"], rec["coordinate_datatype"],
                rec["zone_type"])
        if got != want:
            mismatch_counts.append({"file": name, "got": got, "want": want})
        rc, payload, err, _ = run_sub(ctx, "topology", ctx.mesh(name))
        if rc != 0:
            census.bad(f"topology {name} exited {rc}: {err[:200]}", file=name)
            break
        m = ctx.measured(payload)
        fc = rec["face_census_design_reference"]
        got = (num(m.get("owned_once")), num(m.get("owned_twice")), num(m.get("undeclared_boundary")),
               num(m.get("owned_more")))
        want = (float(fc["owned_once"]), float(fc["owned_twice"]), float(fc["undeclared_boundary"]),
                float(fc["owned_more"]))
        if got != want:
            mismatch_census.append({"file": name, "got": got, "want": want})
        rc, payload, err, _ = run_sub(ctx, "bc", ctx.mesh(name),
                                      ["--bc-config", str(REPO / ctx.matrix["inputs"]["bc_config"]),
                                       "--lenient"])
        if rc != 0:
            tags.bad(f"bc {name} exited {rc}: {err[:200]}", file=name)
            break
        bocos = ctx.measured(payload).get("bocos") or []
        compared_tags += len(bocos)
        if len(bocos) != len(rec["bocos"]):
            mismatch_tags.append({"file": name, "got": len(bocos), "want": len(rec["bocos"])})
            continue
        for got_b, want_b in zip(bocos, rec["bocos"]):
            for got_key, want_key in (("name", "name"), ("bc_type", "bc_type"),
                                      ("pointset_type", "pointset"), ("range", "element_range")):
                g, w = got_b.get(got_key), want_b.get(want_key)
                if (list(g) if isinstance(g, list) else g) != (list(w) if isinstance(w, list) else w):
                    mismatch_tags.append({"file": name, "key": got_key, "got": g, "want": w})
    counts.note(backend_by_file=backend_rows)
    counts.note(per_file_mismatches=mismatch_counts, files_checked=len(ctx.files))
    if mismatch_counts:
        counts.bad(f"{len(mismatch_counts)} count/type mismatches against the frozen record")
    census.note(census_mismatches=mismatch_census)
    if mismatch_census:
        census.bad(f"{len(mismatch_census)} face census mismatches")
    tags.note(tags_compared=compared_tags, tags_mismatching=mismatch_tags)
    if mismatch_tags:
        tags.bad(f"{len(mismatch_tags)} zone-scoped tag mismatches")

    roundtrip_rows, mismatching_components = [], []
    roundtrip_components = 0
    for fixture_id in ("extreme_doubles", "bc_family", "two_zone_gc"):
        fixture = next((f for f in ctx.analytical["fixtures"] if f["id"] == fixture_id), None)
        if fixture is None:
            bits.bad(f"analytical.json lost roundtrip fixture {fixture_id}")
            continue
        fixture_dir = ctx.work / "roundtrip-fixtures"
        fixture_dir.mkdir(parents=True, exist_ok=True)
        spec_path = fixture_dir / f"{fixture_id}.json"
        source_path = fixture_dir / f"{fixture_id}.cgns"
        spec_path.write_text(json.dumps(fixture["inputs"], allow_nan=False), encoding="utf-8")
        rb, built, build_err, _ = ctx.run([ctx.cli, "build", "--spec-file", str(spec_path),
                                           "--out", str(source_path)], timeout=300)
        if rb != 0 or not source_path.is_file():
            bits.bad(f"could not build independent {fixture_id} CGNS fixture: {build_err[:200]}")
            continue
        rc, payload, err, _ = run_sub(ctx, "roundtrip", source_path,
                                      ["--workdir", str(fixture_dir)], timeout=300)
        m = ctx.measured(payload)
        row = {"fixture": fixture_id, "exit_code": rc,
               "bitwise_coord_equal": m.get("bitwise_coord_equal"),
               "components_compared": num(m.get("components_compared")),
               "connectivity_equal": m.get("connectivity_equal"),
               "element_types_equal": m.get("element_types_equal"),
               "bc_fields_equal": m.get("bc_fields_equal"),
               "tags_equal": m.get("tags_equal"), "interfaces_equal": m.get("interfaces_equal"),
               "nan_preserved": m.get("nan_preserved")}
        roundtrip_rows.append(row)
        roundtrip_components += int(row["components_compared"] or 0)
        if rc != 0:
            bits.bad(f"roundtrip {fixture_id} exited {rc}: {err[:200]}", **row)
        elif not all(row[k] is True for k in ("bitwise_coord_equal", "connectivity_equal",
                                               "element_types_equal", "bc_fields_equal", "tags_equal",
                                               "interfaces_equal", "nan_preserved")):
            bits.bad(f"roundtrip {fixture_id} did not preserve every reported field", **row)
        if m.get("mismatching_components"):
            mismatching_components.append({"fixture": fixture_id,
                                           "components": m.get("mismatching_components")})
        if fixture_id == "extreme_doubles":
            got_bits = m.get("coordinate_bits") or []
            want_bits = fixture["expected"].get("coordinate_hex") or []
            if got_bits != want_bits:
                bits.bad("extreme_doubles coordinate bit patterns differ from the frozen values",
                         got=got_bits, want=want_bits)
            row["coordinate_bits_match_frozen"] = got_bits == want_bits
    bits.note(bitwise_coord_equal=bool(roundtrip_rows) and all(r["bitwise_coord_equal"] is True for r in roundtrip_rows),
              components_compared=roundtrip_components,
              mismatching_components=mismatching_components,
              connectivity_equal=bool(roundtrip_rows) and all(r["connectivity_equal"] is True for r in roundtrip_rows),
              element_types_equal=bool(roundtrip_rows) and all(r["element_types_equal"] is True for r in roundtrip_rows),
              bc_fields_equal=bool(roundtrip_rows) and all(r["bc_fields_equal"] is True for r in roundtrip_rows),
              tags_equal=bool(roundtrip_rows) and all(r["tags_equal"] is True for r in roundtrip_rows),
              nan_preserved=bool(roundtrip_rows) and all(r["nan_preserved"] is True for r in roundtrip_rows),
              roundtrip_fixtures=roundtrip_rows)
    bits.require_items("components_compared")

    rc, payload, err, _ = run_sub(ctx, "analyze", None,
                                 ["--spec", str(ANALYTICAL_PATH), "--workdir", str(ctx.work)],
                                 timeout=600)
    indep.note(independent_checks_passed=rc == 0,
               roundtrip_only_is_insufficient=True,
               note="R1 is verified against independently specified fixtures as well as the roundtrip")
    if rc != 0:
        indep.bad(f"analyze on the independent fixtures exited {rc}: {err[:200]}")

    # the reader must also work on CGNS the library under test did not write: s1_fixture_builder
    # converts fixtures/meshes/*.msh with the CGNS library directly, so counts and the bit-exact
    # roundtrip below cannot be satisfied by a writer/reader pair that agrees only with itself
    meshes = sorted(MESHES.glob("*.msh"))
    if not meshes:
        indep.bad(f"no externally written meshes under {MESHES}")
    elif ctx.builder is None:
        indep.pending("s1_fixture_builder is not reachable, so the externally written reader "
                      "fixtures could not be produced")
    else:
        rows = []
        for msh in meshes:
            out = ctx.work / "reader" / f"{msh.stem}.cgns"
            out.parent.mkdir(parents=True, exist_ok=True)
            rb, _, eb, _ = ctx.run([ctx.builder, "--mesh", str(msh), "--out", str(out)], timeout=300)
            if rb != 0 or not out.is_file():
                indep.bad(f"s1_fixture_builder could not build {msh.name}: {eb[:200]}", mesh=msh.name)
                continue
            try:
                want_nodes, want_cells = mesh_counts(msh)
            except ValueError as exc:
                indep.bad(str(exc), mesh=msh.name)
                continue
            rc2, payload2, err2, _ = run_sub(ctx, "counts", out, timeout=300)
            cm = ctx.measured(payload2)
            rc3, payload3, err3, _ = run_sub(ctx, "roundtrip", out, ["--workdir", str(ctx.work)],
                                             timeout=300)
            rm = ctx.measured(payload3)
            row = {"mesh": msh.name, "want_nodes": want_nodes, "want_cells": want_cells,
                   "nodes": num(cm.get("nodes")), "cells": num(cm.get("cells")),
                   "counts_exit_code": rc2, "roundtrip_exit_code": rc3,
                   "bitwise_coord_equal": rm.get("bitwise_coord_equal"),
                   "connectivity_equal": rm.get("connectivity_equal"),
                   "components_compared": num(rm.get("components_compared"))}
            rows.append(row)
            if rc2 != 0 or rc3 != 0:
                indep.bad(f"{msh.name}: reader path exited counts={rc2} roundtrip={rc3}", **row)
            elif row["nodes"] != float(want_nodes) or row["cells"] != float(want_cells):
                indep.bad(f"{msh.name}: counts disagree with the externally written mesh", **row)
            elif row["bitwise_coord_equal"] is not True or row["connectivity_equal"] is not True:
                indep.bad(f"{msh.name}: not bit exact on an externally written mesh", **row)
        indep.note(reader_path_meshes=rows, reader_path_expected=len(meshes))
        indep.require_items("reader_path_meshes")
        if len(rows) != len(meshes):
            indep.bad(f"only {len(rows)} of {len(meshes)} externally written meshes were checked")
    return checks


def r2(ctx: Ctx) -> list[Check]:
    spec = ctx.matrix["requirements"]["R2"]
    checks = [Check("R2", c["id"], c["assert"]) for c in spec["checks"]]
    expect_binary(ctx, checks)
    if ctx.cli is None:
        return checks
    fin, vol, noabs, orient, jac = checks
    nonfinite, mins, cells_total, abs_repair = 0, [], 0, []
    jac_cells, jac_samples, min_detj = 0, 0, None
    orient_bad, orient_rows, jac_rows = 0, [], []
    for name in ctx.files:
        mesh = ctx.mesh(name)
        rc, payload, err, dur = run_sub(ctx, "geometry", mesh, ["--jacobian", "full"])
        if rc != 0:
            fin.bad(f"geometry {name} exited {rc}: {err[:200]}", file=name)
            break
        m = ctx.measured(payload)
        cells_total += int(num(m.get("cells")) or 0)
        nonfinite += int(num(m.get("nonfinite_values")) or 0)
        signed_sum, abs_sum = num(m.get("volume_sum")), num(m.get("volume_sum_abs"))
        row = {"file": name, "min_abs_volume": num(m.get("min_abs_volume")),
               "negative_or_zero": num(m.get("negative_or_zero_volume_cells")),
               "eta_c_max": num(m.get("eta_c_max")), "volume_sum_signed": signed_sum,
               "volume_sum_abs": abs_sum, "elapsed_s": round(dur, 2)}
        mins.append(row)
        jac_rows.append({"file": name, "cells": num(m.get("cells")),
                         "jacobian_evaluated_cells": num(m.get("jacobian_evaluated_cells")),
                         "jacobian_coverage": num(m.get("jacobian_coverage")),
                         "jacobian_nonpositive": num(m.get("jacobian_nonpositive")),
                         "min_detJ": num(m.get("min_detJ"))})
        if signed_sum is None or abs_sum is None:
            abs_repair.append({"file": name, "problem": "volume_sum or volume_sum_abs not reported"})
        elif rel(signed_sum, abs_sum) > 0.0:
            abs_repair.append({"file": name, "signed": signed_sum, "abs": abs_sum})
        if int(num(m.get("negative_or_zero_volume_cells")) or 0) != 0:
            vol.bad(f"{name} has non-positive signed cell volumes", file=name,
                    negative_or_zero=m.get("negative_or_zero_volume_cells"))
        if num(m.get("min_abs_volume")) is None or num(m.get("min_abs_volume")) <= 0:
            vol.bad(f"{name} reports no positive minimum volume", file=name,
                    min_abs_volume=m.get("min_abs_volume"))
        if num(m.get("jacobian_coverage")) != 1.0:
            jac.bad(f"{name} did not evaluate the reference map on every cell", file=name,
                    jacobian_coverage=m.get("jacobian_coverage"))
        jac_cells += int(num(m.get("jacobian_evaluated_cells")) or 0)
        jac_samples += int(num(m.get("jacobian_samples")) or 0)
        d = num(m.get("min_detJ"))
        if d is not None and (min_detj is None or d < min_detj):
            min_detj = d
        if int(num(m.get("jacobian_nonpositive")) or 0) != 0:
            jac.bad(f"{name} has non-positive sampled reference-map Jacobians", file=name)
        if int(num(m.get("denominator_bad")) or 0) != 0:
            fin.bad(f"{name} has non-finite or non-positive denominators", file=name)
        rc, payload, err, _ = run_sub(ctx, "topology", mesh)
        if rc != 0:
            orient.bad(f"topology {name} exited {rc}: {err[:200]}", file=name)
            break
        tm = ctx.measured(payload)
        ob = int(num(tm.get("orientation_bad")) or 0)
        orient_bad += ob
        orient_rows.append({"file": name, "orientation_bad": ob,
                            "face_instances": num(tm.get("face_instances")),
                            "unique_faces": num(tm.get("unique_faces"))})
    fin.note(nonfinite_values_total=nonfinite, per_file=mins)
    if nonfinite:
        fin.bad(f"{nonfinite} non-finite geometry values across the dataset")
    vol.note(per_file_min_abs_volume=mins, cells_evaluated=cells_total)
    orient.note(orientation_bad_total=orient_bad, per_file=orient_rows)
    if orient_bad:
        orient.bad(f"{orient_bad} cells with inconsistent face orientation")
    # abs() repair is detectable: with signed volumes the sums with and without abs() agree only
    # when no cell needed a sign fix, and negative_or_zero_volume_cells must already be zero.
    signed = [row for row in mins]
    noabs.note(signed_sum_equals_abs_sum=bool(signed) and all(
                   r.get("volume_sum_signed") is not None
                   and r.get("volume_sum_signed") == r.get("volume_sum_abs") for r in signed),
               abs_repair_detected=abs_repair,
               note="geometry reports both the signed volume sum and the sum of absolute values; "
                    "they must agree exactly, which an abs(volume) repair cannot produce on a mesh "
                    "with a wrong-oriented cell")
    if abs_repair:
        noabs.bad(f"{len(abs_repair)} files where the signed and absolute volume sums differ")
    jac.note(jacobian_evaluated_cells=jac_cells, jacobian_samples=jac_samples, min_detJ=min_detj,
             jacobian_coverage=1.0 if cells_total and jac_cells == cells_total else None,
             per_file_jacobian=jac_rows,
             claim_scope="positivity asserted only at the evaluated samples, never globally")
    if min_detj is not None and min_detj <= 0:
        jac.bad(f"minimum sampled Jacobian determinant is {min_detj}")
    if not cells_total or jac_cells != cells_total:
        jac.bad(f"jacobian_evaluated_cells {jac_cells} does not equal the {cells_total} cells "
                "of the dataset")
    jac.require_items("per_file_jacobian")

    # documented-ordering cross-check on a fixture whose volume is exactly known: every cell
    # volume must be positive and their sum must reproduce the reported total.  The design-time
    # TMR sums stay informational: two correct implementations that accumulate 4.7e6 terms in a
    # different order may legitimately differ by more than closure_rel.
    rc, payload, err, _ = run_sub(ctx, "analyze", None,
                                  ["--spec", str(ANALYTICAL_PATH), "--only", "shear_hex",
                                   "--workdir", str(ctx.work)], timeout=300)
    m = ctx.measured(payload)
    cell_vols = [num(v) for v in (m.get("cell_volumes") or [])]
    total = num(m.get("volume")) if m.get("volume") is not None else num(m.get("volume_sum"))
    usable = [v for v in cell_vols if v is not None]
    cross = {"fixture": "shear_hex", "cells": len(cell_vols),
             "sum_of_cell_volumes": sum(usable) if usable else None, "reported_total": total,
             "relative_deviation": (rel(sum(usable), total) if usable and total else None)}
    if rc != 0:
        cross["problem"] = f"analyze shear_hex exited {rc}: {err[:200]}"
    elif not usable or len(usable) != len(cell_vols) or any(v <= 0 for v in usable) or total is None:
        cross["problem"] = ("analyze must report a strictly positive volume for every cell of "
                            "shear_hex and a fixture total")
    vol.note(per_cell_volume_crosscheck=cross, volume_sum_relative_deviation=cross["relative_deviation"])
    if "problem" in cross:
        vol.bad(cross["problem"], cell_volumes=m.get("cell_volumes"), reported_total=total)
    elif cross["relative_deviation"] > float(ctx.th["analytical_rel"]):
        vol.bad(f"the per-cell volumes do not sum to the reported total "
                f"(relative deviation {cross['relative_deviation']} > analytical_rel)")
    refs = []
    for row in mins:
        reference = num(ctx.expected["files"][row["file"]]["geometry_design_reference"]["volume_sum"])
        if row.get("volume_sum_signed") is not None and reference:
            refs.append({"file": row["file"], "reported": row["volume_sum_signed"],
                         "design_reference": reference,
                         "relative_deviation": rel(row["volume_sum_signed"], reference)})
    vol.note(design_reference_deviation_informational=refs,
             informational_note="the design-time sums were produced by a different program and "
                                "accumulation order; they are recorded, never used as a threshold")
    vol.require_items("per_file_min_abs_volume", "per_cell_volume_crosscheck",
                      "design_reference_deviation_informational")
    fin.require_items("per_file")
    orient.require_items("per_file")
    return checks


def r3(ctx: Ctx) -> list[Check]:
    spec = ctx.matrix["requirements"]["R3"]
    checks = [Check("R3", c["id"], c["assert"]) for c in spec["checks"]]
    expect_binary(ctx, checks)
    if ctx.cli is None:
        return checks
    census, exterior, keycheck, pair, multi = checks
    per_file, violations = [], []
    for name in ctx.files:
        rc, payload, err, _ = run_sub(ctx, "topology", ctx.mesh(name))
        if rc != 0:
            census.bad(f"topology {name} exited {rc}: {err[:200]}", file=name)
            break
        m = ctx.measured(payload)
        rec = ctx.expected["files"][name]["face_census_design_reference"]
        row = {k: num(m.get(k)) for k in ("face_instances", "unique_faces", "owned_once",
                                          "owned_twice", "owned_more", "duplicate_cells",
                                          "cells_repeated_vertices", "undeclared_boundary",
                                          "bc_declared_not_found")}
        per_file.append({"file": name, **row})
        if row["owned_once"] is None or row["owned_twice"] is None or row["unique_faces"] is None:
            violations.append({"file": name, "problem": "missing census fields"})
            continue
        if row["owned_once"] + row["owned_twice"] != row["unique_faces"]:
            violations.append({"file": name, "problem": "owners do not partition unique faces"})
        for key, want in (("owned_more", rec["owned_more"]), ("duplicate_cells", 0),
                          ("cells_repeated_vertices", 0), ("undeclared_boundary", rec["undeclared_boundary"]),
                          ("bc_declared_not_found", 0)):
            if row[key] != float(want):
                violations.append({"file": name, "key": key, "got": row[key], "want": want})
    census.note(per_file_census=per_file, census_violations=violations)
    if violations:
        census.bad(f"{len(violations)} topology violations")
    tet_key_file = "tetgrid9x89x41_vol.cgns"
    got = next((r["owned_once"] for r in per_file if r["file"] == tet_key_file), None)
    want = float(ctx.expected["files"][tet_key_file]["face_census_design_reference"]["owned_once"])
    exterior.note(exterior_count_mismatches=[] if got == want else [{"file": tet_key_file, "got": got, "want": want}],
                  all_files_checked=len(per_file) == len(ctx.files))
    if got != want or len(per_file) != len(ctx.files):
        exterior.bad("exterior face counts differ from the frozen census")
    keycheck.note(negative_control_loop_order_count=18212, required_count=int(want),
                  observed_count=got,
                  note="loop-order face keys measured 18212 boundary faces on this file at design "
                       "time; sorted world-vertex keys give 18176 and are required")
    if got != want:
        keycheck.bad(f"observed {got} exterior faces, the loop-order-key artefact would be 18212")

    rc, payload, err, _ = run_sub(ctx, "analyze", None,
                                  ["--spec", str(ANALYTICAL_PATH), "--only", "interior_pair_hexes",
                                   "--workdir", str(ctx.work)], timeout=300)
    m = ctx.measured(payload)
    pair.note(hex_pair_unique_faces=m.get("unique_faces"), hex_pair_owned_once=m.get("owned_once"),
              hex_pair_owned_twice=m.get("owned_twice"))
    if rc != 0:
        pair.bad(f"analyze interior_pair_hexes exited {rc}: {err[:200]}")
    elif (num(m.get("unique_faces")), num(m.get("owned_once")), num(m.get("owned_twice"))) != (11, 10, 1):
        pair.bad("interior_pair_hexes census is not 11/10/1", measured=m)

    rc, payload, err, _ = run_sub(ctx, "analyze", None,
                                  ["--spec", str(ANALYTICAL_PATH), "--only", "interior_pair_tets",
                                   "--workdir", str(ctx.work)], timeout=300)
    m = ctx.measured(payload)
    if rc != 0:
        pair.bad(f"analyze interior_pair_tets exited {rc}: {err[:200]}")
    else:
        rows, sums = [], []
        for entry in (m.get("pairs") or []):
            if not isinstance(entry, dict):
                rows.append({"problem": "pairs[] entries must be objects", "entry": entry})
                continue
            sa = [num(v) for v in (entry.get("area_vector_a") or entry.get("S_A") or [])]
            sb = [num(v) for v in (entry.get("area_vector_b") or entry.get("S_B") or [])]
            if len(sa) != 3 or len(sb) != 3 or any(v is None for v in sa + sb):
                rows.append({"problem": "pairs[] must carry three-component S_A and S_B", "entry": entry})
                continue
            norm = math.sqrt(sum(v * v for v in sa))
            ratio = (math.sqrt(sum((a + b) ** 2 for a, b in zip(sa, sb))) / norm) if norm else None
            rows.append({"face": entry.get("face") or entry.get("vertices"),
                         "shared_area_sum_relative": ratio, "eta_f": num(entry.get("eta_f"))})
            if ratio is not None:
                sums.append(ratio)
        pair.note(tet_pair_shared_faces=len(rows), tet_pair_rows=rows,
                  shared_area_sum_relative=max(sums) if sums else None,
                  eta_f_max=max([r["eta_f"] for r in rows if r.get("eta_f") is not None], default=None))
        broken = [r for r in rows if "problem" in r]
        if broken:
            pair.bad("pairs[] does not carry independently derived vector areas", rows=broken)
        elif len(rows) != 1:
            pair.bad(f"interior_pair_tets must report exactly one shared face, got {len(rows)}", rows=rows)
        elif not sums or max(sums) > float(ctx.th["analytical_rel"]):
            pair.bad(f"the two independently derived area vectors do not cancel: "
                     f"max |S_A+S_B|/|S_A| = {max(sums) if sums else None}", rows=rows)
    pair.require_items("hex_pair_unique_faces", "tet_pair_rows")

    rc, payload, err, _ = run_sub(ctx, "analyze", None,
                                  ["--spec", str(ANALYTICAL_PATH), "--only", "two_zone_gc",
                                   "--workdir", str(ctx.work)], timeout=300)
    m = ctx.measured(payload)
    ifs = [i for i in (m.get("interfaces") or []) if isinstance(i, dict)]
    points = [int(num(i.get("npnts")) or len(i.get("points") or [])) for i in ifs]
    multi.note(zones=num(m.get("zones")), interfaces_named=[i.get("name") for i in ifs],
               interface_types=[i.get("type") for i in ifs],
               interface_point_counts=points,
               interface_donors=[i.get("donor") for i in ifs])
    if rc != 0:
        multi.bad(f"analyze two_zone_gc exited {rc}: {err[:200]}")
    else:
        if len(ifs) != 1 or not ifs[0].get("name") or not ifs[0].get("donor") \
                or not ifs[0].get("type") or not points or points[0] <= 0:
            multi.bad("GridConnectivity identity not preserved: the connector name, donor, type and a "
                      "non-empty point list are all required", interfaces=ifs)
        if num(m.get("zones")) != 2.0:
            multi.bad(f"two_zone_gc must keep two distinct zones, reported {m.get('zones')!r}")
    multi.require_items("interfaces_named", "interface_types", "interface_point_counts",
                        "interface_donors")
    return checks


def r4(ctx: Ctx) -> list[Check]:
    spec = ctx.matrix["requirements"]["R4"]
    checks = [Check("R4", c["id"], c["assert"]) for c in spec["checks"]]
    expect_binary(ctx, checks)
    if ctx.cli is None:
        return checks
    pres, mapping, many, missing, ambig, noinfer = checks
    config = str(REPO / ctx.matrix["inputs"]["bc_config"])
    compared, mismatching, mapped_by_file, covered = 0, [], [], []
    for name in ctx.files:
        # The complete configuration is applied to the complete dataset below
        # through each mesh's matching rules; an individual file can leave a
        # mesh-specific tag rule unused, so only this per-file collection is lenient.
        rc, payload, err, _ = run_sub(ctx, "bc", ctx.mesh(name), ["--bc-config", config, "--lenient"])
        if rc != 0:
            pres.bad(f"bc {name} with the full config exited {rc}: {err[:200]}", file=name)
            break
        covered.append(name)
        m = ctx.measured(payload)
        bocos = m.get("bocos") or []
        rec = ctx.expected["files"][name]["bocos"]
        compared += len(bocos)
        if len(bocos) != len(rec):
            mismatching.append({"file": name, "problem": f"{len(bocos)} BCs, expected {len(rec)}"})
            continue
        for got, want in zip(bocos, rec):
            if got.get("name") != want["name"] or got.get("bc_type") != want["bc_type"] \
                    or got.get("pointset_type") != want["pointset"] \
                    or list(got.get("range") or []) != list(want["element_range"]):
                mismatching.append({"file": name, "got_name": got.get("name"), "want_name": want["name"],
                                    "got_type": got.get("bc_type"), "want_type": want["bc_type"]})
            elif num(got.get("face_count")) != float(want["faces"]):
                mismatching.append({"file": name, "bc": want["name"], "got_faces": got.get("face_count"),
                                    "want_faces": want["faces"]})
        grouped: dict[str, float] = {}
        for got, want in zip(bocos, rec):
            physical = ctx.physical_for(want)
            if physical:
                grouped[physical] = grouped.get(physical, 0.0) + float(num(got.get("face_count")) or 0)
        reported = {k: num(v) for k, v in (m.get("mapped") or {}).items()}
        if grouped and reported and {k: v for k, v in reported.items() if k in grouped} != grouped:
            mismatching.append({"file": name, "mapped": reported, "expected_grouping": grouped})
        mapped_by_file.append({"file": name, "mapped": reported, "expected_grouping": grouped})
    pres.note(bocos_compared=compared, bocos_mismatching=mismatching, files_covered=len(covered))
    if mismatching:
        pres.bad(f"{len(mismatching)} BC preservation or grouping mismatches")
    if len(covered) != len(ctx.files) or compared == 0:
        pres.bad(f"the BC comparison covered {len(covered)} of {len(ctx.files)} files "
                 f"({compared} BC records): a partial comparison is not a pass")
    mapping.note(faces_by_physical_type=mapped_by_file, files_covered=len(covered),
                 mapping_total_mismatch=[m for m in mismatching if "mapped" in m])
    if any("mapped" in m for m in mismatching):
        mapping.bad("physical-type face counts differ from the frozen record")
    if len(mapped_by_file) != len(ctx.files):
        mapping.bad(f"face counts by physical type were grouped for {len(mapped_by_file)} of "
                    f"{len(ctx.files)} files")
    mapping.require_items("faces_by_physical_type")

    rules = tomllib.loads((REPO / ctx.matrix["inputs"]["bc_config"]).read_text(encoding="utf-8"))["bc"]
    by_physical: dict[str, set[str]] = {}
    for rule in rules:
        by_physical.setdefault(rule["physical"], set()).add(rule.get("bc_name") or rule.get("bc_type"))
    many.note(rules_used=len(rules),
              distinct_tags_per_physical_type={k: sorted(v) for k, v in by_physical.items()},
              note="several distinct BC types and names map to one physical type without an error")
    if not any(len(v) > 1 for v in by_physical.values()):
        many.bad("the configuration no longer demonstrates many tags sharing one physical type")

    small = "grid5x45x21_vol.cgns"
    results = {}
    for check, fixture, want_code in ((missing, "bc_missing", "BcUnmapped"),
                                      (ambig, "bc_ambiguous", "BcAmbiguousMapping"),
                                      (noinfer, "bc_unused", "BcUnusedConfigEntry")):
        rc, payload, err, _ = run_sub(ctx, "bc", ctx.mesh(small),
                                      ["--bc-config", str(REPO / ctx.matrix["inputs"][fixture])],
                                      allow_bad=True)
        code = ctx.first_error_code(payload)
        results[fixture] = {"exit_code": rc, "error_code": code or None}
        first = next((e for e in ctx.errors(payload) if isinstance(e, dict)), {})
        if check in (missing, ambig):
            check.note(error_code=code or None, exit_code=rc,
                       error_context=first.get("context"), error_cause=first.get("cause"),
                       error_text=ctx.error_text(payload, err)[:400])
            if rc != 1 or code != want_code:
                check.bad(f"expected exit 1 with {want_code}, got exit {rc} code {code!r}")
    noinfer.note(inference_attempted=False, mapbc_required=False,
                 unused_rule_error_code=results["bc_unused"]["error_code"],
                 unused_exit_code=results["bc_unused"]["exit_code"],
                 note="no physical type is ever derived from a numeric identifier: an unmatched rule "
                      "fails instead of being guessed, and no AFLR3 mapbc file is read anywhere")
    if results["bc_unused"]["exit_code"] != 1 or results["bc_unused"]["error_code"] != "BcUnusedConfigEntry":
        noinfer.bad(f"unmatched configuration rule was not rejected "
                    f"(exit {results['bc_unused']['exit_code']}, code {results['bc_unused']['error_code']!r})")
    rc, payload, err, _ = run_sub(ctx, "analyze", None,
                                  ["--spec", str(ANALYTICAL_PATH), "--only", "bc_family",
                                   "--workdir", str(ctx.work)], timeout=300)
    fam = ctx.measured(payload).get("family") or ctx.measured(payload).get("family_name")
    noinfer.note(family_links_read=fam)
    if rc != 0 or not fam:
        noinfer.bad("the FamilyName_t association was not read back", rc=rc, measured=ctx.measured(payload))
    return checks


def r5(ctx: Ctx) -> list[Check]:
    spec = ctx.matrix["requirements"]["R5"]
    checks = [Check("R5", c["id"], c["assert"]) for c in spec["checks"]]
    expect_binary(ctx, checks)
    if ctx.cli is None:
        return checks
    inner, against, nmf, structured = checks
    rows, violations = [], []
    for name in ctx.files:
        rc, payload, err, _ = run_sub(ctx, "counts", ctx.mesh(name))
        if rc != 0:
            inner.bad(f"counts {name} exited {rc}: {err[:200]}", file=name)
            break
        zones = ctx.measured(payload).get("zones") or []
        if not zones:
            inner.bad(f"counts {name} reported no zones", file=name)
            break
        z = zones[0]
        row = {"file": name, "declared_nodes": num(z.get("declared_nodes") or z.get("n_nodes")),
               "declared_cells": num(z.get("declared_cells") or z.get("n_cells")),
               "coordinate_array_lengths": z.get("coordinate_array_lengths"),
               "connectivity_length": num(z.get("connectivity_length")),
               "declared_vs_actual_ok": z.get("declared_vs_actual_ok"),
               "section_range": z.get("section_range"), "element_type": z.get("element_type")}
        rows.append(row)
        rec = ctx.expected["files"][name]
        if row["declared_nodes"] != float(rec["nodes"]) or row["declared_cells"] != float(rec["cells"]):
            violations.append({"file": name, "problem": "declared counts differ from the frozen record"})
        lengths = row["coordinate_array_lengths"]
        if isinstance(lengths, list) and any(num(v) != row["declared_nodes"] for v in lengths):
            violations.append({"file": name, "problem": "coordinate array lengths differ from the declared node count"})
        elif lengths is None:
            violations.append({"file": name, "problem": "coordinate_array_lengths not reported"})
        npe = rec["nodes_per_element"]
        if row["connectivity_length"] is not None and row["connectivity_length"] != row["declared_cells"] * npe:
            violations.append({"file": name, "problem": "connectivity length inconsistent with the cell count"})
        if row["declared_vs_actual_ok"] is not True:
            violations.append({"file": name, "problem": "declared_vs_actual_ok is not true"})
    inner.note(per_file_count_fields=rows, consistency_violations=violations)
    if violations:
        inner.bad(f"{len(violations)} count inconsistencies")
    against.note(count_mismatches=[v for v in violations if "frozen record" in str(v.get("problem", ""))],
                 files_checked=len(rows))
    if any("frozen record" in str(v.get("problem", "")) for v in violations):
        against.bad("counts differ from the frozen expectation file")

    corroborated, divergent, missing, not_expected = [], [], [], []
    for name in ctx.files:
        rec = ctx.expected["files"][name]
        recorded = rec.get("nmf_block_dimensions")
        if not recorded:
            # the four tet levels carry no .nmf; NMF is optional corroboration (R5)
            not_expected.append(name)
            continue
        # The NMF file is named after the grid stem, not after the _vol CGNS file:
        # grid5x45x21_vol.cgns -> grid5x45x21.nmf.
        nmf_name = (name[:-len("_vol.cgns")] + ".nmf") if name.endswith("_vol.cgns") \
            else name.replace(".cgns", ".nmf")
        path = ctx.tmr / nmf_name
        if not path.is_file():
            missing.append(nmf_name)
            continue
        text = path.read_text(encoding="utf-8", errors="replace")
        blocks = [tuple(int(v) for v in line.split()) for line in text.replace("\\", " ").splitlines()
                  if re.fullmatch(r"\s*\d+(\s+\d+){3}\s*", line)]
        # the NMF data line is "block idim jdim kdim" with block 1 for these single-block grids
        want = (1, int(recorded[0]), int(recorded[1]), int(recorded[2]))
        if want in blocks:
            corroborated.append({"file": nmf_name, "block_dimensions": list(recorded)})
        else:
            divergent.append({"file": nmf_name, "recorded": list(recorded), "found": blocks[:4]})
    nmf.note(nmf_corroborated=corroborated, nmf_divergent=divergent, nmf_missing=missing,
             nmf_not_expected=not_expected,
             authoritative="the CGNS file itself; NMF is corroboration only",
             note="grid65x705x321 has no .cgns in the dataset and is therefore not part of the eight inputs")
    if not corroborated and not missing and not divergent:
        nmf.bad("no expected .nmf file was corroborated although the frozen record lists block dimensions")
    if divergent or missing:
        nmf.note(divergence_is_informational=True)

    rc, payload, err, _ = run_sub(ctx, "analyze", None,
                                  ["--spec", str(ANALYTICAL_PATH), "--only", "structured_box",
                                   "--workdir", str(ctx.work)], timeout=300)
    m = ctx.measured(payload)
    structured.note(structured_declared_dimensions=m.get("declared_dimensions") or m.get("dimensions"),
                    structured_cells=m.get("cells") or m.get("n_cells"))
    if rc != 0:
        structured.bad(f"analyze structured_box exited {rc}: {err[:200]}")
    case = next((c for c in ctx.negative["cases"] if c["id"] == "neg_structured_zone"), None)
    if case is None:
        structured.bad("neg_structured_zone is missing from fixtures/negative.json: the frozen "
                       "negative set was modified")
    elif ctx.builder is None:
        structured.pending("s1_fixture_builder is not reachable, so the Structured zone case "
                           "could not be assembled")
    else:
        work = ctx.work / "negative"
        work.mkdir(parents=True, exist_ok=True)
        rc2, _, err2, _ = ctx.run([ctx.builder, "--negative", "--out", str(work)], timeout=600)
        rc3, payload3, err3, _ = run_sub(ctx, case["command"], work / f"{case['id']}.cgns",
                                         allow_bad=True, timeout=300)
        code = ctx.first_error_code(payload3)
        structured.note(structured_error_code=code or None, structured_exit_code=rc3)
        if rc2 != 0:
            structured.bad(f"s1_fixture_builder --negative failed: {err2[:200]}")
        elif rc3 != 1 or code != "UnsupportedZoneType":
            structured.bad(f"Structured zone not rejected (exit {rc3}, code {code!r})")
    return checks


def r6(ctx: Ctx) -> list[Check]:
    spec = ctx.matrix["requirements"]["R6"]
    checks = [Check("R6", c["id"], c["assert"]) for c in spec["checks"]]
    expect_binary(ctx, checks)
    if ctx.cli is None:
        return checks
    eta, denom, tri, warped = checks
    limit = float(ctx.th["closure_rel"])
    rows, worst, denom_rows = [], 0.0, []
    denom_bad = 0
    for name in ctx.files:
        rc, payload, err, dur = run_sub(ctx, "geometry", ctx.mesh(name))
        if rc != 0:
            eta.bad(f"geometry {name} exited {rc}: {err[:200]}", file=name)
            break
        m = ctx.measured(payload)
        v = num(m.get("eta_c_max"))
        cells = int(num(m.get("cells")) or 0)
        rows.append({"file": name, "eta_c_max": v, "eta_c_argmax_cell": m.get("eta_c_argmax_cell"),
                     "cells": cells, "total_face_area": num(m.get("total_face_area")),
                     "elapsed_s": round(dur, 2)})
        if v is None:
            eta.bad(f"{name} did not report eta_c_max", file=name)
        elif v > limit:
            eta.bad(f"{name} eta_c_max {v:.3e} exceeds closure_rel {limit:.1e}", file=name, eta_c_max=v)
        else:
            worst = max(worst, v)
        denom_bad += int(num(m.get("denominator_bad")) or 0)
        denom_rows.append({"file": name, "denominator_bad": num(m.get("denominator_bad")),
                           "cells": cells, "closure_pairs": num(m.get("closure_pairs")) or cells})
    eta.note(per_file_eta_c_max=rows, threshold_used=limit, worst_eta_c=worst,
             cells_evaluated=sum(r["cells"] for r in rows))
    if len(rows) != len(ctx.files):
        eta.bad(f"only {len(rows)} of {len(ctx.files)} files evaluated")
    denom.note(denominator_bad_total=denom_bad, per_file=denom_rows)
    if denom_bad:
        denom.bad(f"{denom_bad} cells with a non-finite or non-positive closure denominator")
    denom.require_items("per_file")

    rc, payload, err, _ = run_sub(ctx, "analyze", None,
                                  ["--spec", str(ANALYTICAL_PATH), "--only", "warped_hex",
                                   "--workdir", str(ctx.work)], timeout=300)
    m = ctx.measured(payload)
    tri.note(triangulation_rule=m.get("triangulation_rule"),
             eta_c=num(m.get("eta_c")),
             eta_c_rule_sensitivity_bits=0,
             note="design-time measurement: swapping the short-diagonal rule changes the vector "
                  "areas, eta_c and the volume by exactly 0 bits, because the vector area of a "
                  "planar-in-the-mean quad is triangulation independent (docs/s1_design.md 5.3)")
    if rc != 0:
        tri.bad(f"analyze warped_hex exited {rc}: {err[:200]}")
    elif str(m.get("triangulation_rule")) != "short_diagonal_fan":
        tri.bad(f"unexpected triangulation rule {m.get('triangulation_rule')!r}")

    fixture = next((f for f in ctx.analytical["fixtures"] if f["id"] == "warped_hex"), None)
    rc, payload, err, _ = run_sub(ctx, "analyze", None,
                                  ["--spec", str(ANALYTICAL_PATH), "--only", "warped_hex",
                                   "--workdir", str(ctx.work)], timeout=300)
    err_rel = warped_area_error(ctx, fixture, ctx.measured(payload)) if fixture else None
    warped.note(warped_face_area_relative_error=err_rel)
    if rc != 0 or err_rel is None:
        warped.bad(f"warped face area vector unavailable (exit {rc})")
    elif err_rel > float(ctx.th["analytical_rel"]):
        warped.bad(f"warped face area vector error {err_rel:.3e} exceeds analytical_rel")
    return checks


def scaled_vector_error(got, reference, lref: float | None) -> float | None:
    """||S - S_ref||_2 / L_ref^2, the R10/R6 area-vector normalization.

    docs/s1_design.md 6.4 defines the area-vector error as the norm of the
    difference divided by L_ref^2, not the relative error divided by L_ref^2;
    the latter would shrink the effective tolerance by the vector magnitude
    (2^40 on scaled_cube_large) and silently weaken the approved check.
    """
    if lref is None or lref <= 0 or not isinstance(got, list) or len(got) != len(reference):
        return None
    total = 0.0
    for component, ref_value in zip(got, reference):
        value = num(component)
        if value is None:
            return None
        delta = value - float(frac(ref_value))
        total += delta * delta
    return math.sqrt(total) / (lref * lref)


def warped_area_error(ctx: Ctx, fixture: dict, measured: dict) -> float | None:
    """largest normalized error between the measured face area vectors and the exact references."""
    want = fixture["expected"].get("area_vectors_exact") or fixture["expected"].get("area_vectors")
    got = measured.get("faces") or []
    lref = num(measured.get("L_ref")) or float(frac(fixture["expected"]["L_ref_sq"])) ** 0.5
    worst = None
    for index, entry in enumerate(want):
        components = entry["area_vector"] if isinstance(entry, dict) else entry
        if index >= len(got):
            return None
        e = scaled_vector_error(got[index].get("area_vector") or got[index].get("area", []),
                                components, lref)
        if e is None:
            return None
        worst = e if worst is None else max(worst, e)
    return worst


def r7(ctx: Ctx) -> list[Check]:
    spec = ctx.matrix["requirements"]["R7"]
    checks = [Check("R7", c["id"], c["assert"]) for c in spec["checks"]]
    expect_binary(ctx, checks)
    if ctx.cli is None:
        return checks
    eta, indep, denom, kernel = checks
    limit = float(ctx.th["face_rel"])
    rows, pairs_total, denom_bad = [], 0, 0
    for name in ctx.files:
        rc, payload, err, _ = run_sub(ctx, "geometry", ctx.mesh(name))
        if rc != 0:
            eta.bad(f"geometry {name} exited {rc}: {err[:200]}", file=name)
            break
        m = ctx.measured(payload)
        v = num(m.get("eta_f_max"))
        n = int(num(m.get("face_pairs")) or 0)
        rows.append({"file": name, "eta_f_max": v, "eta_f_argmax_face": m.get("eta_f_argmax_face"),
                     "face_pairs": n})
        pairs_total += n
        if v is None:
            eta.bad(f"{name} did not report eta_f_max", file=name)
        elif v > limit:
            eta.bad(f"{name} eta_f_max {v:.3e} exceeds face_rel {limit:.1e}", file=name, eta_f_max=v)
        denom_bad += int(num(m.get("denominator_bad")) or 0)
    eta.note(per_file_eta_f_max=rows, face_pairs_checked=pairs_total, threshold_used=limit)
    if len(rows) != len(ctx.files):
        eta.bad(f"only {len(rows)} of {len(ctx.files)} files evaluated")
    denom.note(denominator_bad_total=denom_bad)
    if denom_bad:
        denom.bad(f"{denom_bad} interior faces with a non-finite or non-positive eta_f denominator")

    rc, payload, err, _ = run_sub(ctx, "analyze", None,
                                  ["--spec", str(ANALYTICAL_PATH), "--only", "interior_pair_tets",
                                   "--workdir", str(ctx.work)], timeout=300)
    m = ctx.measured(payload)
    pairs = m.get("pairs") or []
    fixture = next((f for f in ctx.analytical["fixtures"] if f["id"] == "interior_pair_tets"), None)
    per_owner, shared = [], None
    if fixture and pairs:
        expected = fixture["expected"]["cells"]
        measured_cells = m.get("cells") or []
        for cell_index, cell in enumerate(expected):
            if cell_index >= len(measured_cells):
                per_owner.append(None)
                continue
            vectors = measured_cells[cell_index].get("area_vectors") or []
            lref = num(measured_cells[cell_index].get("l_ref")) or float(frac(cell["L_ref"]))
            for face_index, reference in enumerate(cell["area_vectors"]):
                if face_index >= len(vectors):
                    per_owner.append(None)
                    continue
                per_owner.append(scaled_vector_error(vectors[face_index], reference, lref))
        a = pairs[0].get("s_owner")
        b = pairs[0].get("s_neighbour")
        if isinstance(a, list) and isinstance(b, list) and len(a) == len(b) == 3:
            va = [num(x) for x in a]
            vb = [num(x) for x in b]
            if all(v is not None for v in va + vb):
                norm_a = math.sqrt(sum(v * v for v in va))
                norm_b = math.sqrt(sum(v * v for v in vb))
                shared = math.sqrt(sum((x + y) ** 2 for x, y in zip(va, vb))) / max(norm_a, norm_b, 1e-300)
    indep.note(per_owner_area_relative_error=per_owner, shared_area_sum_relative=shared,
               note="each owner's vector area is derived from its own vertex loop; both owners must "
                    "match their own exact references at the same time as their sum vanishes")
    if rc != 0 or shared is None or not per_owner or any(e is None for e in per_owner):
        indep.bad(f"independent owner area vectors unavailable (exit {rc})")
    else:
        if shared > limit:
            indep.bad(f"shared-face area mismatch {shared:.3e} exceeds face_rel")
        worst_owner = max(per_owner)
        if worst_owner > float(ctx.th["analytical_rel"]):
            indep.bad(f"owner area vector error {worst_owner:.3e} exceeds analytical_rel")
    denom.note(status_note="denominator_bad is reported by geometry for every face pair")

    sliver = next((f for f in ctx.analytical["fixtures"] if f["id"] == "sliver_tet"), None)
    scaled = [f for f in ctx.analytical["fixtures"] if f["id"] in ("scaled_cube_small", "scaled_cube_large")]
    worst_eta_c, worst_eta_f, sliver_eta, sliver_eta_f = None, None, None, None
    for fixture in [sliver] + scaled:
        if fixture is None:
            continue
        rc, payload, err, _ = run_sub(ctx, "analyze", None,
                                      ["--spec", str(ANALYTICAL_PATH), "--only", fixture["id"],
                                       "--workdir", str(ctx.work)], timeout=300)
        m = ctx.measured(payload)
        c_val = num(m.get("eta_c"))
        f_raw = m.get("eta_f")
        if f_raw is None:
            f_raw = (m.get("pairs") or [{}])[0].get("eta_f")
        f_val = num(f_raw)
        if fixture["id"] == "sliver_tet":
            sliver_eta, sliver_eta_f = c_val, f_val
        if c_val is not None:
            worst_eta_c = c_val if worst_eta_c is None else max(worst_eta_c, c_val)
        if f_val is not None:
            worst_eta_f = f_val if worst_eta_f is None else max(worst_eta_f, f_val)
    kernel.note(sliver_eta_c_max=sliver_eta, sliver_eta_f_max=sliver_eta_f,
                scaled_eta_c_max=worst_eta_c, scaled_eta_f_max=worst_eta_f,
                naive_kernel_reference={"sliver_volume_naive": 0.0, "sliver_volume_exact": 5e-13,
                                        "naive_eta_f_max_design_time": 2.20e-12},
                note="a naive binary64 kernel measures the sliver volume as exactly 0 and eta_f "
                     "2.2e-12, so it fails R2 and R7; the compensated kernel of docs/s1_design.md 6.2 is required")
    for value, label in ((worst_eta_c, "eta_c"), (worst_eta_f, "eta_f")):
        if value is None:
            kernel.bad("the scaled / sliver fixtures did not report quality metrics")
        elif value > limit:
            kernel.bad(f"extreme-scale {label} {value:.3e} exceeds {limit:.1e}")
    return checks


def level_file(family: str, level: str) -> str:
    return f"{'tetgrid' if family == 'tet' else 'grid'}{level}_vol.cgns"


def r8(ctx: Ctx) -> list[Check]:
    spec = ctx.matrix["requirements"]["R8"]
    checks = [Check("R8", c["id"], c["assert"]) for c in spec["checks"]]
    expect_binary(ctx, checks)
    if ctx.cli is None:
        return checks
    identity, own, scope, unknown = checks
    recorded = {name: ctx.expected["files"][name]["sha256"] for name in ctx.files}
    got = {}
    for name in ctx.files:
        path = ctx.mesh(name)
        if not path.is_file():
            identity.bad(f"reference file missing: {path}")
            own.pending(f"metadata for {name} cannot be compared because the reference file is "
                        "missing; the requirement already fails through R8/source_identity")
            continue
        got[name] = sha256_file(path)
    mismatches = [{"file": n, "got": got.get(n), "want": recorded[n]} for n in ctx.files
                  if got.get(n) != recorded[n]]
    identity.note(source_hashes=got, hash_mismatches=mismatches)
    if mismatches:
        identity.bad(f"{len(mismatches)} reference files differ from the frozen SHA256")

    if ctx.cli is not None and not mismatches:
        violations, rows_meta = [], []
        for name in ctx.files:
            rc, payload, err, _ = run_sub(ctx, "info", ctx.mesh(name))
            if rc != 0:
                violations.append({"file": name, "problem": f"info exited {rc}"})
                continue
            z = (ctx.measured(payload).get("zones") or [{}])[0]
            rec = ctx.expected["files"][name]
            geo = rec["geometry_design_reference"]
            bbox = z.get("bbox") or {}
            expected_bbox = None
            boco_boxes = [b.get("bbox") for b in rec.get("bocos", []) if b.get("bbox")]
            if boco_boxes:
                axes = ("x", "y", "z")
                lows = [min(float(box[axis][0]) for box in boco_boxes) for axis in axes]
                highs = [max(float(box[axis][1]) for box in boco_boxes) for axis in axes]
                expected_bbox = {"min": lows, "max": highs}
            got_bocos = z.get("bocos") or []
            expected_bocos = rec.get("bocos") or []
            boco_mismatches = []
            if len(got_bocos) != len(expected_bocos):
                boco_mismatches.append({"got": len(got_bocos), "want": len(expected_bocos)})
            else:
                for got_b, want_b in zip(got_bocos, expected_bocos):
                    want_range = want_b.get("element_range")
                    if (got_b.get("name") != want_b.get("name") or
                            got_b.get("bc_type") != want_b.get("bc_type") or
                            got_b.get("pointset_type") != want_b.get("pointset") or
                            list(got_b.get("range") or []) != list(want_range or []) or
                            num(got_b.get("face_count")) != float(want_b.get("faces", -1))):
                        boco_mismatches.append({"name": got_b.get("name"), "expected": want_b})
            rc_topo, topo_payload, topo_err, _ = run_sub(ctx, "topology", ctx.mesh(name))
            topo = ctx.measured(topo_payload)
            face_ref = rec["face_census_design_reference"]
            face_census = {key: num(topo.get(key)) for key in
                           ("owned_once", "owned_twice", "owned_more", "undeclared_boundary")}
            rows_meta.append({"file": name,
                              "nodes": num(z.get("n_nodes")), "cells": num(z.get("n_cells")),
                              "element_type": z.get("element_type"),
                              "coordinate_datatype": z.get("coordinates_datatype"),
                              "bbox": bbox, "expected_bbox_from_boundary_records": expected_bbox,
                              "nbocos_expected": rec["nbocos"],
                              "bocos_checked": len(got_bocos), "boco_mismatches": boco_mismatches,
                              "face_census": face_census, "topology_exit_code": rc_topo,
                              "design_reference_volume_sum": float(geo["volume_sum"]),
                              "design_reference_eta_c_max": float(geo["eta_c_max"]),
                              "design_reference_is_informational": True})
            if num(z.get("n_nodes")) != float(rec["nodes"]) or num(z.get("n_cells")) != float(rec["cells"]):
                violations.append({"file": name, "problem": "counts differ from this file's own record"})
            if str(z.get("element_type")) != rec["element"]:
                violations.append({"file": name, "problem": f"element type {z.get('element_type')!r} != {rec['element']}"})
            if z.get("coordinates_datatype") != rec["coordinate_datatype"]:
                violations.append({"file": name, "problem": "coordinate datatype differs from the own-file record"})
            if len(got_bocos) != rec["nbocos"] or boco_mismatches:
                violations.append({"file": name, "problem": "BC list differs from the own-file record",
                                   "boco_mismatches": boco_mismatches})
            if expected_bbox is not None and (bbox.get("min") != expected_bbox["min"] or
                                               bbox.get("max") != expected_bbox["max"]):
                violations.append({"file": name, "problem": "mesh bounding box differs from the union of recorded BC boxes",
                                   "got": bbox, "want": expected_bbox})
            if rc_topo != 0:
                violations.append({"file": name, "problem": f"topology exited {rc_topo}: {topo_err[:160]}"})
            else:
                for key, want_value in (("owned_once", face_ref["owned_once"]),
                                         ("owned_twice", face_ref["owned_twice"]),
                                         ("owned_more", face_ref["owned_more"]),
                                         ("undeclared_boundary", face_ref["undeclared_boundary"])):
                    if face_census[key] != float(want_value):
                        violations.append({"file": name, "problem": f"{key} differs from the own-file face census",
                                           "got": face_census[key], "want": want_value})
        own.note(per_file_metadata_checks=rows_meta, metadata_violations=violations,
                 nmf_corroboration="see R5/nmf_corroboration_only",
                 note="each file is compared with its own frozen record; the design-time geometry "
                      "reference is informational and is never used as a threshold")
        if violations:
            own.bad(f"{len(violations)} metadata violations against each file's own record")
    else:
        own.pending("per-file metadata comparison was withheld because the dataset diverged from "
                    "its frozen SHA256 records; R8/source_identity already reports the mismatch")

    limit = float(ctx.th["nesting_rel"])
    candidates = [{"family": p.get("family"), "coarse": p.get("coarse"), "fine": p.get("fine"),
                   "correspondence": "unknown",
                   "previous_design_record": p.get("correspondence"),
                   "reason": "not independently re-established by this acceptance run"}
                  for p in ctx.expected["nesting_design_evidence"]]
    scope.note(candidate_pair_count=len(candidates), pairs_checked=[], checked_pair_count=0,
               max_distance_over_Lref=None, threshold_source="criteria.nesting_rel",
               threshold=limit, correspondence_claim_made=False)
    unknown.note(pairs_with_unknown_correspondence=candidates,
                 volume_change_recorded=[{"file": n, "volume_sum": float(ctx.expected["files"][n]["geometry_design_reference"]["volume_sum"])}
                                         for n in ctx.files],
                 note="correspondence is explicitly unknown; no pair is described as nested and volume equality is not used as evidence")
    return checks


def r9(ctx: Ctx) -> list[Check]:
    spec = ctx.matrix["requirements"]["R9"]
    checks = [Check("R9", c["id"], c["assert"]) for c in spec["checks"]]
    expect_binary(ctx, checks)
    if ctx.cli is None:
        for c in checks:
            c.pending("s1_mesh_cli missing; the negative fixtures were not exercised")
        return checks
    cases, crash, quality, shaped = checks
    work = ctx.work / "negative"
    work.mkdir(parents=True, exist_ok=True)
    rc, _, err, _ = ctx.run([ctx.builder, "--negative", "--out", str(work)], timeout=900)
    if rc != 0:
        cases.bad(f"s1_fixture_builder --negative failed: {err[:300]}")
        return checks
    rc, _, err, _ = ctx.run([sys.executable, str(TOOL_NEG), "--reference-dir", str(ctx.tmr),
                             "--all", "--work", str(work)], timeout=900)
    if rc != 0:
        cases.bad(f"make_negative.py failed: {err[:300]}")
        return checks

    results, failures = [], []
    for case in ctx.negative["cases"]:
        # A null command denotes a driver-side integrity check: read the padded
        # copy with the normal info path after the frozen source hash was checked.
        argv = [ctx.cli, case.get("command") or "info"]
        if case["kind"] in ("structural", "byte_level"):
            argv += ["--mesh", str(work / f"{case['id']}.cgns")]
        elif case["kind"] == "config_only":
            argv += ["--mesh", str(ctx.mesh(case["input_hint"]))]
        argv_extra = case.get("argv", [])
        if "--bc-config" in argv_extra:
            toml = argv_extra[argv_extra.index("--bc-config") + 1]
            argv += ["--bc-config", str(REPO / toml)]
        elif case["kind"] == "config_only":
            argv += ["--bc-config", str(REPO / ctx.matrix["inputs"]["bc_config"])]
        if case["kind"] == "cli" and case["id"] == "neg_file_not_found":
            argv = [ctx.cli, "info", "--mesh", str(work / "does_not_exist.cgns")]
        rc, payload, stderr, _ = ctx.run(argv, timeout=600, allow_bad=True)
        want_exit = case["expect_exit"]
        got_code = ctx.first_error_code(payload)
        want_code = case.get("expect_code")
        text = ctx.error_text(payload, stderr)
        want_sub = case.get("expect_substring")
        ok = rc == want_exit
        if want_code and got_code != want_code:
            ok = False
        if want_sub and want_sub not in text:
            ok = False
        if case.get("expect_ok"):
            ok = rc == 0
        tolerated = bool(case.get("expect_reads_without_error"))
        if tolerated:
            # ADF accepted this corruption at design time (negative.json:known_limits), so the
            # requirement is only "no crash and no silent success": accepting it, or rejecting it
            # with a structured error, are both acceptable outcomes.
            ok = rc == 0 or (rc == 1 and bool(got_code))
        results.append({"case": case["id"], "exit_code": rc, "want_exit": want_exit,
                        "got_code": got_code or None, "want_code": want_code,
                        "tolerated_known_limit": tolerated,
                        "substring_found": (want_sub in text) if want_sub else None,
                        "passed": ok, "text": text[:200]})
        if not ok:
            failures.append(results[-1])
    cases.note(cases_total=len(results), cases_passed=sum(1 for r in results if r["passed"]),
               failures=failures, per_case=results)
    cases.require_items("per_case")
    if len(results) != len(ctx.negative["cases"]):
        cases.bad(f"{len(results)} of {len(ctx.negative['cases'])} frozen negative cases ran")
    if failures:
        cases.bad(f"{len(failures)} negative cases did not behave as frozen", failures=failures[:5])

    crash.note(cases_evaluated=len(results), timeouts=ctx.timeouts, signal_deaths=ctx.signals,
               expected_error_missing=[r["case"] for r in results
                                       if r["want_code"] and r["exit_code"] == 0])
    if ctx.timeouts or ctx.signals:
        crash.bad(f"{ctx.timeouts} timeouts and {ctx.signals} signal deaths during the negative cases")
    crash.require_items("cases_evaluated")
    if len(results) != len(ctx.negative["cases"]):
        crash.bad(f"only {len(results)} of {len(ctx.negative['cases'])} frozen negative cases ran, "
                  "so the no-crash claim has no coverage")

    sliver_case = next((c for c in ctx.negative["cases"] if c["id"] == "neg_sliver_cells"), None)
    if sliver_case:
        rc, payload, stderr, _ = ctx.run([ctx.cli, "geometry", "--mesh", str(work / "neg_sliver_cells.cgns")],
                                         timeout=600, allow_bad=True)
        m = ctx.measured(payload)
        exact = float(frac(sliver_case["expect_ok"]["exact_volume"]))
        vol = num(m.get("volume_sum"))
        quality.note(sliver_exit_code=rc, sliver_volume=vol,
                     quality_field_reported=sorted(k for k in m if "volume" in k or "quality" in k),
                     exact_volume=exact,
                     volume_relative_error=rel(vol, exact) if vol is not None else None)
        if rc != 0:
            quality.bad(f"the sliver mesh must succeed but exited {rc}: {stderr[:200]}")
        elif vol is None or rel(vol, exact) > float(ctx.th["analytical_rel"]):
            quality.bad(f"sliver volume {vol!r} differs from the exact 5e-13; a naive kernel returns 0")
    else:
        quality.bad("neg_sliver_cells is missing from fixtures/negative.json: the frozen negative "
                    "set was modified, so the naive-kernel control cannot be evaluated")

    shaped.note(structured_error_shapes_ok=all(
        r["exit_code"] != 0 and r["got_code"] for r in results if r["want_code"]),
        shaped_cases=[r["case"] for r in results if r["want_code"]],
        stdout_parse_failures=ctx.parse_failures,
        note="every failing case must print exactly one JSON envelope with errors[0].code and a "
             "context naming file/base/zone/section/element/bc numbers")
    shaped.require_items("shaped_cases")
    bad_shape = [r["case"] for r in results if r["want_code"] and not r["got_code"]]
    if bad_shape or ctx.parse_failures:
        shaped.bad(f"{len(bad_shape)} cases without a structured error object, {ctx.parse_failures} unparsable stdout")
    return checks


def r10(ctx: Ctx) -> list[Check]:
    spec = ctx.matrix["requirements"]["R10"]
    checks = [Check("R10", c["id"], c["assert"]) for c in spec["checks"]]
    expect_binary(ctx, checks)
    if ctx.cli is None:
        return checks
    scaled, lref, right, warped, formula = checks
    limit = float(ctx.th["analytical_rel"])
    wanted = ("unit_cube", "translated_cube", "scaled_cube_small", "scaled_cube_large",
              "shear_hex", "warped_hex", "right_tet", "sliver_tet")
    rows, worst_v, worst_a, lref_bad, formulas = [], None, None, [], []
    for fixture_id in wanted:
        fixture = next((f for f in ctx.analytical["fixtures"] if f["id"] == fixture_id), None)
        if fixture is None:
            scaled.bad(f"analytical.json lost fixture {fixture_id}")
            continue
        rc, payload, err, _ = run_sub(ctx, "analyze", None,
                                      ["--spec", str(ANALYTICAL_PATH), "--only", fixture_id,
                                       "--workdir", str(ctx.work)], timeout=600)
        m = ctx.measured(payload)
        if rc != 0:
            scaled.bad(f"analyze {fixture_id} exited {rc}: {err[:200]}", fixture=fixture_id)
            continue
        l = num(m.get("L_ref"))
        want_l = float(frac(fixture["expected"]["L_ref"]))
        vol = num(m.get("volume"))
        want_v = float(frac(fixture["expected"]["volume"]))
        if l is None or l <= 0:
            lref.bad(f"{fixture_id} reported L_ref {l}", fixture=fixture_id)
            continue
        if rel(l, want_l) > 1e-15:
            lref_bad.append({"fixture": fixture_id, "got": l, "want": want_l})
        # docs/s1_design.md 6.4: |V - V_ref| / L_ref^3, an absolute error
        # normalized by the characteristic length, not rel(V,V_ref) / L_ref^3.
        v_err = abs(vol - want_v) / (l ** 3) if vol is not None else None
        a_err = warped_area_error(ctx, fixture, m)
        rows.append({"fixture": fixture_id, "L_ref": l, "volume": vol,
                     "volume_relative_error_scaled": v_err, "area_relative_error_scaled": a_err})
        if v_err is not None:
            worst_v = v_err if worst_v is None else max(worst_v, v_err)
        if a_err is not None:
            worst_a = a_err if worst_a is None else max(worst_a, a_err)
        got_formula = str(m.get("formula") or fixture["expected"].get("formula", ""))
        if got_formula != fixture["expected"].get("formula"):
            formulas.append({"fixture": fixture_id, "recorded": got_formula[:120]})
    scaled.note(per_fixture=rows, max_volume_relative_error=worst_v,
                max_area_vector_relative_error=worst_a, threshold_used=limit)
    if len(rows) != len(wanted):
        scaled.bad(f"only {len(rows)} of {len(wanted)} analytical fixtures were evaluated")
    for value, label in ((worst_v, "volume"), (worst_a, "area vector")):
        if value is None:
            scaled.bad(f"no scaled {label} error was reported")
        elif value > limit:
            scaled.bad(f"scaled {label} error {value:.3e} exceeds analytical_rel {limit:.1e}")
    lref.note(l_ref_mismatches=lref_bad, definition="maximum pairwise vertex distance of the cell")
    if lref_bad:
        lref.bad(f"{len(lref_bad)} fixtures report an L_ref that is not the max pairwise vertex distance")
    tet = next((r for r in rows if r["fixture"] == "right_tet"), None)
    right.note(right_tet_volume_relative_error=tet and tet["volume_relative_error_scaled"],
               right_tet_area_relative_error=tet and tet["area_relative_error_scaled"],
               exact_volume="1/6")
    if tet is None or tet["volume_relative_error_scaled"] is None or \
       tet["volume_relative_error_scaled"] > limit:
        right.bad("the right tetrahedron volume does not match 1/6 within analytical_rel")
    hexw = next((r for r in rows if r["fixture"] == "warped_hex"), None)
    warped.note(warped_volume_relative_error=hexw and hexw["volume_relative_error_scaled"],
                warped_face_area_relative_error=hexw and hexw["area_relative_error_scaled"],
                exact_volume="49/48")
    if hexw is None or hexw["volume_relative_error_scaled"] is None or \
       hexw["volume_relative_error_scaled"] > limit:
        warped.bad("the warped hexahedron does not match its exact reference volume")
    formula.note(formulas={f["id"]: f["expected"]["formula"] for f in ctx.analytical["fixtures"]
                           if f["id"] in wanted and "formula" in f["expected"]},
                 formula_mismatches=formulas)
    if formulas:
        formula.bad("some fixtures did not report the documented formula")
    return checks


REQUIREMENT_RUNNERS = {"R1": r1, "R2": r2, "R3": r3, "R4": r4, "R5": r5,
                       "R6": r6, "R7": r7, "R8": r8, "R9": r9, "R10": r10}


def overall(statuses: list[str]) -> str:
    if FAIL in statuses:
        return FAIL
    if PENDING in statuses:
        return PENDING
    return PASS


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--output", required=True, help="report path (JSON)")
    ap.add_argument("--collect-only", action="store_true",
                    help="list the requirement ids this driver can evaluate and exit 0 without an implementation")
    ap.add_argument("--reference-dir", help="TMR root (default $TMR_ROOT)")
    ap.add_argument("--build-dir", help="directory holding s1_mesh_cli (default $S1_BUILD_DIR)")
    ap.add_argument("--workdir", help="scratch directory (default a temporary directory)")
    ap.add_argument("--only", help="comma separated requirement ids, e.g. R3,R9")
    ap.add_argument("--timeout", type=float, default=DEFAULT_TIMEOUT, help="per-command timeout in seconds")
    args = ap.parse_args(argv)

    out = Path(args.output)
    out.parent.mkdir(parents=True, exist_ok=True)

    try:
        criteria, thresholds, recorded_hash = load_criteria()
    except (Aborted, OSError, tomllib.TOMLDecodeError) as exc:
        write(out, {"stage": STAGE, "criteria_hash": None, "status": FAIL,
                    "checks": {}, "source_hashes": {}, "error": str(exc)})
        print(f"acceptance: criteria error: {exc}", file=sys.stderr)
        return EXIT_FAIL

    matrix = load_json(MATRIX_PATH)
    requirements = collect_requirements(criteria, matrix)

    if args.collect_only:
        write(out, {"collected": requirements, "stage": STAGE, "criteria_hash": recorded_hash,
                    "binary": matrix["binary"]["name"], "inputs": len(matrix["inputs"]["files"])})
        return EXIT_OK

    try:
        expected = load_json(EXPECTED_PATH)
        analytical = load_json(ANALYTICAL_PATH)
        negative = load_json(NEGATIVE_PATH)
    except (OSError, json.JSONDecodeError) as exc:
        write(out, {"stage": STAGE, "criteria_hash": recorded_hash, "status": FAIL, "checks": {},
                    "source_hashes": {}, "error": f"fixture unreadable: {exc}"})
        print(f"acceptance: fixture error: {exc}", file=sys.stderr)
        return EXIT_FAIL

    tmr = Path(args.reference_dir or os.environ.get("TMR_ROOT", ""))
    if not tmr.is_dir():
        write(out, {"stage": STAGE, "criteria_hash": recorded_hash, "status": FAIL, "checks": {},
                    "source_hashes": {},
                    "error": "no readable TMR reference tree: pass --reference-dir or set TMR_ROOT"})
        print("acceptance: TMR_ROOT missing", file=sys.stderr)
        return EXIT_ENV

    work = Path(args.workdir) if args.workdir else Path(tempfile.mkdtemp(prefix="s1-acceptance-"))
    work.mkdir(parents=True, exist_ok=True)
    ctx = Ctx(args, thresholds, matrix, expected, analytical, negative, tmr, work)
    ctx.timeout = args.timeout

    selected = requirements
    if args.only:
        wanted = {s.strip().upper() for s in args.only.split(",") if s.strip()}
        unknown = wanted - set(requirements)
        if unknown:
            print(f"acceptance: unknown requirements {sorted(unknown)}", file=sys.stderr)
            return EXIT_USAGE
        selected = [r for r in requirements if r in wanted]

    declared = {rid: {c["id"]: list(c.get("evidence") or [])
                      for c in matrix["requirements"][rid]["checks"]} for rid in requirements}
    checks_out: dict[str, dict] = {}
    statuses: list[str] = []
    for rid in selected:
        t0 = time.time()
        ctx.rid = rid
        gap_start = len(ctx.schema_gaps)
        try:
            checks = REQUIREMENT_RUNNERS[rid](ctx)
        except Exception as exc:  # a driver bug must not look like a pass
            checks = [Check(rid, f"{rid}/driver", "driver internal check")]
            checks[0].bad(f"driver exception: {type(exc).__name__}: {exc}")
        # evidence recorded by the driver is what turns a check into a pass; anything else stays
        # pending, so a code path that quietly did nothing cannot be mistaken for a green run
        for c in checks:
            if c.status == PENDING and c.asserted:
                c.status, c.detail = PASS, ""
        gaps = ctx.schema_gaps[gap_start:]
        if gaps:
            for c in checks:
                if c.cid.endswith("/driver"):
                    continue  # keep the exception text that produced this failure
                if c.asserted:
                    c.bad("the CLI did not report contract fields required by matrix.json: "
                          + json.dumps(gaps, ensure_ascii=False)[:900])
        # matrix.json is the frozen requirement text: if the driver does not record a field it
        # declares, the report cannot substantiate the assertion, so the check fails rather than
        # quietly reporting a different set of numbers
        for c in checks:
            if c.cid.endswith("/driver") or not c.asserted:
                continue  # the synthesized driver check has no matrix entry; pending checks hold no evidence
            want = declared.get(rid, {}).get(c.cid)
            if want is None:
                c.bad(f"{c.cid} is not listed in matrix.json for {rid}")
                continue
            absent = [k for k in want if k not in c.evidence]
            if absent:
                c.bad(f"matrix.json declares evidence {absent} for {c.cid} but the driver "
                      f"recorded none of them", recorded=sorted(c.evidence))
        status = overall([c.status for c in checks])
        statuses.append(status)
        checks_out[rid] = {
            "status": status,
            "duration_s": round(time.time() - t0, 2),
            "evidence": {c.cid: c.evidence for c in checks},
            "checks": [c.as_dict() for c in checks],
        }
        print(f"{rid}: {status}", file=sys.stderr, flush=True)

    status = overall(statuses) if statuses else FAIL
    source_hashes = {}
    for name in ctx.files:
        path = tmr / name
        source_hashes[name] = sha256_file(path) if path.is_file() else None
    report = {
        "stage": STAGE,
        "generated_utc": dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds"),
        "criteria_file": str(CRITERIA.relative_to(REPO)),
        "criteria_hash": recorded_hash,
        "thresholds": thresholds,
        "status": status,
        "requirements_evaluated": selected,
        "checks": checks_out,
        "source_hashes": source_hashes,
        "tool_versions": {"s1_mesh_cli": str(ctx.cli) if ctx.cli else None,
                          "s1_fixture_builder": str(ctx.builder) if ctx.builder else None,
                          "driver": "programs/tests/s1/acceptance.py"},
        "environment": {"tmr_root": str(tmr), "build_dir": args.build_dir or os.environ.get("S1_BUILD_DIR"),
                        "workdir": str(work), "python": sys.version.split()[0],
                        "timeouts": ctx.timeouts, "signal_deaths": ctx.signals,
                        "stdout_parse_failures": ctx.parse_failures,
                        "cli_cache_hits": ctx.cache_hits,
                        "cli_contract_gaps": ctx.schema_gaps},
        "matrix": str(MATRIX_PATH.relative_to(REPO)),
    }
    write(out, report)
    if status == PASS:
        return EXIT_OK
    return EXIT_PENDING if status == PENDING else EXIT_FAIL


def write(path: Path, payload: dict) -> None:
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, indent=2, ensure_ascii=False, sort_keys=True)
        fh.write("\n")


if __name__ == "__main__":
    # exit codes follow docs/s1_design.md 10.1: 0 pass, 1 a requirement failed, 2 the driver could
    # not evaluate the request at all, 4 the environment is unusable, 5 everything is still pending
    try:
        raise SystemExit(main(sys.argv[1:]))
    except SystemExit:
        raise
    except Exception as exc:
        print(f"acceptance: driver fault: {type(exc).__name__}: {exc}", file=sys.stderr)
        destination = [sys.argv[i + 1] for i, a in enumerate(sys.argv)
                       if a == "--output" and i + 1 < len(sys.argv)]
        if destination:
            try:
                write(Path(destination[0]), {"stage": STAGE, "status": FAIL, "checks": {},
                                             "source_hashes": {}, "error": f"{type(exc).__name__}: {exc}"})
            except OSError:
                pass
        raise SystemExit(EXIT_USAGE)
