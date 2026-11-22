"""Read and write the column-oriented binary solver field dump."""

from __future__ import annotations

import json
import math
import struct
from collections.abc import Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np

MAGIC: bytes = b"RSFLD001"
HEADER_FMT: str = "<8sIIqqqIIIQ"
NAME_BYTES = 32
CELL_COLUMNS: tuple[str, ...] = (
    "cell_id", "x", "y", "z", "volume", "h", "d", "d_defined", "n_wall_faces",
    "rho", "u", "v", "p", "T", "a", "mu_mol", "mu_t", "residual_density", "k", "omega",
)
WALL_COLUMNS: tuple[str, ...] = (
    "face_id", "cell_id", "x", "y", "z", "tau_w", "u_tau", "y_plus", "cf", "d",
)
FACE_COLUMNS: tuple[str, ...] = ("owner", "neighbour", "area_x", "area_y", "area_z")
_VERSION = 1
_FNV_OFFSET = 0xCBF29CE484222325
_FNV_PRIME = 0x100000001B3
_MASK64 = 0xFFFFFFFFFFFFFFFF
_EXACT_ID_LIMIT = 1 << 53


class FieldDumpError(RuntimeError):
    """Raised when a field dump violates its binary or metadata contract."""


@dataclass(frozen=True)
class FieldDump:
    """Decoded field values and their execution metadata."""

    meta: dict[str, Any]
    cells: dict[str, np.ndarray]
    wall: dict[str, np.ndarray]
    faces: dict[str, np.ndarray]

    @property
    def n_cells(self) -> int:
        return len(self.cells["cell_id"])


def fnv1a64(payload: bytes) -> int:
    """Return the 64-bit FNV-1a checksum of bytes."""
    value = _FNV_OFFSET
    for byte in payload:
        value = ((value ^ byte) * _FNV_PRIME) & _MASK64
    return value


def _reject_json_constant(value: str) -> None:
    raise ValueError(f"通常 JSON で無効な数値定数です: {value}")


def _read_names(payload: bytes, offset: int, columns: tuple[str, ...]) -> int:
    for name in columns:
        block = payload[offset : offset + NAME_BYTES]
        expected = name.encode("ascii")
        if len(block) != NAME_BYTES or block[: len(expected)] != expected or any(block[len(expected) :]):
            raise FieldDumpError(f"列名または列順が一致しません: {name}")
        offset += NAME_BYTES
    return offset


def _read_table(
    payload: bytes, offset: int, columns: tuple[str, ...], rows: int
) -> tuple[dict[str, np.ndarray], int]:
    table: dict[str, np.ndarray] = {}
    for name in columns:
        length = rows * np.dtype("<f8").itemsize
        end = offset + length
        table[name] = np.frombuffer(payload, dtype="<f8", count=rows, offset=offset).astype(
            np.float64, copy=True
        )
        offset = end
    return table, offset


def read_field_dump(stem: Path) -> FieldDump:
    """Read and strictly validate ``stem.rsfld`` and its JSON metadata."""
    stem = Path(stem)
    path = Path(f"{stem}.rsfld")
    try:
        data = path.read_bytes()
    except OSError as exc:
        raise FieldDumpError(f"二進ダンプを読み込めません: {path}: {exc}") from exc
    header_size = struct.calcsize(HEADER_FMT)
    if len(data) < header_size:
        raise FieldDumpError("ヘッダが途中で終了しました")
    magic, version, flags, n_cells, n_wall, n_faces, n_cell_cols, n_wall_cols, n_face_cols, checksum = (
        struct.unpack_from(HEADER_FMT, data)
    )
    if magic != MAGIC:
        raise FieldDumpError("magic が一致しません")
    if version != _VERSION:
        raise FieldDumpError(f"version が一致しません: {version}")
    rows = (n_cells, n_wall, n_faces)
    if any(count < 0 or count >= _EXACT_ID_LIMIT for count in rows):
        raise FieldDumpError(f"ヘッダ行数が範囲外です: {rows}")
    if (flags & 1) != int(n_wall > 0):
        raise FieldDumpError("flags と壁面行数が一致しません")
    if (n_cell_cols, n_wall_cols, n_face_cols) != (
        len(CELL_COLUMNS), len(WALL_COLUMNS), len(FACE_COLUMNS)
    ):
        raise FieldDumpError("ヘッダ列数が契約と一致しません")

    payload = data[header_size:]
    if fnv1a64(payload) != checksum:
        raise FieldDumpError("checksum が一致しません")
    name_bytes = NAME_BYTES * (len(CELL_COLUMNS) + len(WALL_COLUMNS) + len(FACE_COLUMNS))
    expected_size = name_bytes + 8 * sum(
        count * n_columns
        for count, n_columns in zip(rows, (len(CELL_COLUMNS), len(WALL_COLUMNS), len(FACE_COLUMNS)))
    )
    if len(payload) != expected_size:
        raise FieldDumpError(
            f"ヘッダ行数とデータ長が一致しません: expected={expected_size}, actual={len(payload)}"
        )

    offset = 0
    offset = _read_names(payload, offset, CELL_COLUMNS)
    offset = _read_names(payload, offset, WALL_COLUMNS)
    offset = _read_names(payload, offset, FACE_COLUMNS)
    cells, offset = _read_table(payload, offset, CELL_COLUMNS, n_cells)
    wall, offset = _read_table(payload, offset, WALL_COLUMNS, n_wall)
    faces, offset = _read_table(payload, offset, FACE_COLUMNS, n_faces)
    if offset != len(payload):
        raise FieldDumpError("末尾に余剰データがあります")

    meta_path = Path(f"{stem}.rsfld.meta.json")
    try:
        with meta_path.open("r", encoding="utf-8") as stream:
            meta = json.load(stream, parse_constant=_reject_json_constant)
    except (OSError, UnicodeError, ValueError) as exc:
        raise FieldDumpError(f"メタ JSON を読み込めません: {meta_path}: {exc}") from exc
    if not isinstance(meta, dict):
        raise FieldDumpError("メタ JSON の最上位はオブジェクトでなければなりません")
    return FieldDump(meta=meta, cells=cells, wall=wall, faces=faces)


def _json_safe(value: Any) -> Any:
    if isinstance(value, float) and not math.isfinite(value):
        return None
    if isinstance(value, dict):
        return {key: _json_safe(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_json_safe(item) for item in value]
    return value


def pack_field_dump(
    stem: Path,
    meta: dict[str, Any],
    cells: Mapping[str, np.ndarray],
    wall: Mapping[str, np.ndarray],
    faces: Mapping[str, np.ndarray],
) -> None:
    """Write the exact field-dump format for tests and diagnostics."""
    tables = ((cells, CELL_COLUMNS), (wall, WALL_COLUMNS), (faces, FACE_COLUMNS))
    arrays: list[list[np.ndarray]] = []
    row_counts: list[int] = []
    for table, columns in tables:
        if tuple(table) != columns:
            raise FieldDumpError(f"列名または列順が契約と一致しません: {columns}")
        converted = [np.asarray(table[name], dtype="<f8") for name in columns]
        if any(column.ndim != 1 for column in converted):
            raise FieldDumpError("各列は一次元配列でなければなりません")
        lengths = {column.size for column in converted}
        if len(lengths) != 1:
            raise FieldDumpError("同一表の列長が一致しません")
        row_count = int(converted[0].size)
        if row_count >= _EXACT_ID_LIMIT:
            raise FieldDumpError("行数が範囲外です")
        row_counts.append(row_count)
        arrays.append(converted)

    payload = bytearray()
    for _, columns in tables:
        for name in columns:
            encoded = name.encode("ascii")
            if len(encoded) > NAME_BYTES:
                raise FieldDumpError(f"列名が長すぎます: {name}")
            payload.extend(encoded + bytes(NAME_BYTES - len(encoded)))
    for column_table in arrays:
        for column in column_table:
            payload.extend(column.tobytes(order="C"))

    n_cells, n_wall, n_faces = row_counts
    header = struct.pack(
        HEADER_FMT,
        MAGIC,
        _VERSION,
        int(n_wall > 0),
        n_cells,
        n_wall,
        n_faces,
        len(CELL_COLUMNS),
        len(WALL_COLUMNS),
        len(FACE_COLUMNS),
        fnv1a64(bytes(payload)),
    )
    stem = Path(stem)
    Path(f"{stem}.rsfld").write_bytes(header + payload)
    Path(f"{stem}.rsfld.meta.json").write_text(
        json.dumps(_json_safe(meta), ensure_ascii=False, allow_nan=False) + "\n",
        encoding="utf-8",
    )
