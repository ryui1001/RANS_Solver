"""NASA TMR 2D 格子ファイルの形式 reader(Tecplot FE / PLOT3D / V2k .nmf)。

役割:
  TMR ベンチマーク(coflowingjet2d / bump2d / backstep2d / flatplate2d)に添付された
  2D 格子・壁距離ファイルを、幾何計算を含まない素朴な Python データ構造へ展開する。
  ここでの解析結果は `processing.rmesh`(2D→厚み 1 層 HEXA_8 化と内部形式書き出し)
  だけが消費する。C++ ソルバはこれらの形式を直接読まない(設計 A 案)。

主な公開クラス・関数:
  read_tecplot_fe_quad(path) -> list[TecplotZone]
      Tecplot ASCII FEQuadrilateral zone をノード座標 + 4 接続 + 従属変数(節点値)へ。
      DATAPACKING=BLOCK のみ。接続はファイルどおり 1 始まりのまま返す。
  read_plot3d_p2d(path) -> list[Plot3dBlock]
      PLOT3D 2D フォーマット(.p2dfmt)。ヘッダ = ブロック数 → (I, J) 並び →
      ブロック毎に x 配列 → y 配列(Fortran 順で i が速い)。.gz は透過展開。
  read_nmf(path) -> NmfFile
      V2k Neutral Map File。ブロック寸法表、境界面表、one-to-one 接続表を返す。
      行末の継続マーカーと '#' コメントを処理する。

対応する設計書セクション:
  docs/mesh_io_gap_20261121.md(A 案: Python で内部形式へ変換)
  openspec/changes/s6-turbulence-2d/design.md D5(検証 3 例の格子)
"""

from __future__ import annotations

import gzip
import re
from dataclasses import dataclass, field
from pathlib import Path

__all__ = [
    "NmfBlock",
    "NmfFace",
    "NmfFile",
    "NmfInterface",
    "Plot3dBlock",
    "TecplotZone",
    "read_nmf",
    "read_plot3d_p2d",
    "read_tecplot_fe_quad",
]


def _read_text(path: Path) -> str:
    """gzip(.gz)を透過展開してテキストで返す。TMR 配付は .gz 混在。"""
    if path.suffix == ".gz":
        with gzip.open(path, "rt", encoding="latin-1", newline="\n") as fh:
            return fh.read()
    return path.read_text(encoding="latin-1")


# --------------------------------------------------------------------------
# Tecplot ASCII FEQuadrilateral(mindist.dat など)
# --------------------------------------------------------------------------
@dataclass
class TecplotZone:
    """Tecplot zone 1 個。nodes は 0 始まり、conn はファイルどおり 1 始まり。"""

    name: str
    coords: dict[str, list[float]]  # 変数名 -> 節点値(節点順)
    conn: list[tuple[int, int, int, int]]

    @property
    def n_nodes(self) -> int:
        return min(len(v) for v in self.coords.values())

    @property
    def n_elems(self) -> int:
        return len(self.conn)


_ZONE_NODES = re.compile(r"nodes\s*=\s*(\d+)", re.IGNORECASE)
_ZONE_ELEMS = re.compile(r"elements\s*=\s*(\d+)", re.IGNORECASE)
_ZONE_TYPE = re.compile(r"zonetype\s*=\s*(\w+)", re.IGNORECASE)
_PACKING = re.compile(r"datapacking\s*=\s*(\w+)", re.IGNORECASE)
_ZONENAME = re.compile(r'T\s*=\s*"([^"]*)"')


def read_tecplot_fe_quad(path: Path) -> list[TecplotZone]:
    """Tecplot ASCII の FEQuadrilateral zone 群を読む(DATAPACKING=BLOCK 専用)。

    ファイル構成の実測(coflowingjet2d/mindist.dat):
      VARIABLES = "X" / "Y" / "MinDistancetoNearestWall" の連続行、
      ZONE T="..." の次行に Nodes=, Elements=, ZONETYPE=FEQuadrilateral、
      DATAPACKING=BLOCK、DT=(DOUBLE DOUBLE DOUBLE) を経て
      変数毎にノード数の実数列 → 要素毎に 4 個の整数列(1 始まり)。
    """
    lines = _read_text(path).splitlines()
    variables: list[str] = []
    zones: list[TecplotZone] = []
    i = 0
    while i < len(lines):
        head = lines[i].strip()
        upper = head.upper()
        if upper.startswith("VARIABLES"):
            variables = re.findall(r'"([^"]*)"', head)
            i += 1
            while i < len(lines) and not lines[i].strip().upper().startswith(("ZONE", "DATAPACKING")):
                variables += re.findall(r'"([^"]*)"', lines[i])
                i += 1
            continue
        if not upper.startswith("ZONE"):
            i += 1
            continue

        zname_m = _ZONENAME.search(head)
        meta = lines[i + 1] if i + 1 < len(lines) else ""
        if "nodes" not in meta.lower():  # ZONE 情報が同じ行に続く変種にも対応
            meta = head + " " + meta
        nodes_m, elems_m, type_m = _ZONE_NODES.search(meta), _ZONE_ELEMS.search(meta), _ZONE_TYPE.search(meta)
        if not (nodes_m and elems_m and type_m):
            raise ValueError(f"{path}: zone header lacks Nodes=/Elements=/ZONETYPE= (line {i + 1})")
        if type_m.group(1).upper() != "FEQUADRILATERAL":
            raise ValueError(f"{path}: unsupported ZONETYPE={type_m.group(1)}")
        n_nodes, n_elems = int(nodes_m.group(1)), int(elems_m.group(1))
        if not variables:
            raise ValueError(f"{path}: ZONE before VARIABLES")

        j = i + 2
        block = False
        while j < len(lines) and not _is_number_line(lines[j]):
            pk = _PACKING.search(lines[j])
            if pk:
                if pk.group(1).upper() != "BLOCK":
                    raise ValueError(f"{path}: only DATAPACKING=BLOCK is supported (got {pk.group(1)})")
                block = True
            j += 1
        if not block:
            raise ValueError(f"{path}: DATAPACKING=BLOCK not found for zone {zname_m.group(1) if zname_m else '?'}")

        def take(count: int, j: int, what: str) -> tuple[list[str], int]:
            out: list[str] = []
            while len(out) < count and j < len(lines):
                out += lines[j].split()
                j += 1
            if len(out) < count:
                raise ValueError(f"{path}: truncated {what} (want {count}, got {len(out)})")
            return out, j

        vals, j = take(n_nodes * len(variables), j, "coordinate/variable block")
        toks, j2 = take(n_elems * 4, j, "connectivity block")
        coords = {
            name: [float(t) for t in vals[k * n_nodes : (k + 1) * n_nodes]]
            for k, name in enumerate(variables)
        }
        conn = [
            (int(toks[4 * e]), int(toks[4 * e + 1]), int(toks[4 * e + 2]), int(toks[4 * e + 3]))
            for e in range(n_elems)
        ]
        for quad in conn:
            if min(quad) < 1 or max(quad) > n_nodes:
                raise ValueError(f"{path}: connectivity {quad} out of range 1..{n_nodes}")
        zones.append(TecplotZone(name=zname_m.group(1) if zname_m else f"zone{len(zones) + 1}",
                                coords=coords, conn=conn))
        i = j2  # 接続は同じ行の途中から次の zone ヘッダが来ることはない
    if not zones:
        raise ValueError(f"{path}: no ZONE found")
    return zones


def _is_number_line(line: str) -> bool:
    toks = line.split()
    if not toks:
        return False
    try:
        float(toks[0])
    except ValueError:
        return False
    return True


# --------------------------------------------------------------------------
# PLOT3D 2D フォーマット(.p2dfmt / .p2dfmt.gz)
# --------------------------------------------------------------------------
@dataclass
class Plot3dBlock:
    """PLOT3D 2D ブロック 1 個。i が速い添字(Fortran 順)で格納済み。"""

    index: int  # 1 始まり
    ni: int
    nj: int
    x: list[float]
    y: list[float]

    @property
    def n_nodes(self) -> int:
        return self.ni * self.nj


def read_plot3d_p2d(path: Path) -> list[Plot3dBlock]:
    """PLOT3D 2D ASCII(.p2dfmt)を読む。ヘッダ後の実数列を順序どおり分割する。

    実測仕様(coflowingjet2d/Grids/shear_3levelsdown.p2dfmt、2026-11-21 検証):
      1 行目 = ブロック数 n、次行以降に n 組の (I, J)。K は無い(2D 専用)。
      以降ブロック毎に x 配列(I*J 個)→ y 配列(I*J 個)。配列は i 速い順。
      総トークン数 = 1 + 2n + 2*sum(I*J) であることreads で検証する。
    """
    toks = _read_text(path).split()
    if len(toks) < 3:
        raise ValueError(f"{path}: file too short for a PLOT3D header")
    n_blocks = int(float(toks[0]))
    if n_blocks < 1:
        raise ValueError(f"{path}: non-positive block count {n_blocks}")
    need_hdr = 1 + 2 * n_blocks
    if len(toks) <= need_hdr:
        raise ValueError(f"{path}: header truncated")
    dims = [int(float(t)) for t in toks[1:need_hdr]]
    if any(d < 2 for d in dims):
        raise ValueError(f"{path}: degenerate block dimension in {dims}")
    rest = toks[need_hdr:]
    total = sum(dims[2 * b] * dims[2 * b + 1] for b in range(n_blocks))
    if len(rest) != 2 * total:
        raise ValueError(f"{path}: expected {2 * total} coordinate values, found {len(rest)}")
    blocks: list[Plot3dBlock] = []
    off = 0
    for b in range(n_blocks):
        ni, nj = dims[2 * b], dims[2 * b + 1]
        npts = ni * nj
        x = [float(t) for t in rest[off : off + npts]]
        y = [float(t) for t in rest[off + npts : off + 2 * npts]]
        blocks.append(Plot3dBlock(index=b + 1, ni=ni, nj=nj, x=x, y=y))
        off += 2 * npts
    return blocks


# --------------------------------------------------------------------------
# V2k Neutral Map File(.nmf)
# --------------------------------------------------------------------------
@dataclass
class NmfBlock:
    index: int
    dims: tuple[int, int, int]  # ファイルに書かれた (IDIM, JDIM, KDIM)


@dataclass
class NmfFace:
    """単独境界面 1 件。peer が無ければ外部境界。"""

    type_name: str
    block: int
    face: int
    s1: int
    e1: int
    s2: int
    e2: int
    peer_block: int = 0
    peer_face: int = 0
    peer_s1: int = 0
    peer_e1: int = 0
    peer_s2: int = 0
    peer_e2: int = 0
    swap: str = ""


@dataclass
class NmfInterface:
    """one-to-one 接続の対(表の 1 行を両方向から見たもの)。"""

    block_a: int
    face_a: int
    block_b: int
    face_b: int
    swap: str


@dataclass
class NmfFile:
    path: str
    blocks: list[NmfBlock] = field(default_factory=list)
    faces: list[NmfFace] = field(default_factory=list)
    interfaces: list[NmfInterface] = field(default_factory=list)
    # Block# 列を出現順へ振り直した場合、ファイルに書かれていた値が入る(報告用)。
    block_index_as_written: tuple[int, ...] | None = None

    def block(self, index: int) -> NmfBlock:
        for b in self.blocks:
            if b.index == index:
                return b
        raise KeyError(f"{self.path}: no block {index}")

    def external_faces(self, block: int | None = None) -> list[NmfFace]:
        return [f for f in self.faces if f.peer_block == 0 and (block is None or f.block == block)]


def _is_int(tok: str) -> bool:
    try:
        int(tok)
    except ValueError:
        return False
    return True


def _read_nmf_face(path: Path, toks: list[str], rec: str, nmf: NmfFile) -> None:
    """境界面 1 行を NmfFace へ。peer を持つ行は NmfInterface も追加する。"""
    if len(toks) not in (7, 14):
        raise ValueError(f"{path}: unexpected face record ({len(toks)} words): {rec}")
    face = NmfFace(
        type_name=toks[0].strip("'"),
        block=int(toks[1]),
        face=int(toks[2]),
        s1=int(toks[3]),
        e1=int(toks[4]),
        s2=int(toks[5]),
        e2=int(toks[6]),
    )
    if len(toks) == 14:
        face.peer_block, face.peer_face = int(toks[7]), int(toks[8])
        face.peer_s1, face.peer_e1 = int(toks[9]), int(toks[10])
        face.peer_s2, face.peer_e2 = int(toks[11]), int(toks[12])
        face.swap = toks[13]
        nmf.interfaces.append(
            NmfInterface(face.block, face.face, face.peer_block, face.peer_face, face.swap)
        )
    nmf.faces.append(face)


def _nmf_records(text: str) -> list[str]:
    """行末の継続マーカー(バックスラッシュ)を落として 1 行 1 レコードで返す。

    実測: TMR の .nmf は全行が行末にバックスラッシュを持つ(V2k の書き出し様式)うえ、
    1 行が完結したレコードになっている。継続マーカーを論理行の連結として
    解釈すると全テーブルが 1 レコードへ潰れるため、ここでは単なる飾りと扱う。
    """
    out: list[str] = []
    for raw in text.splitlines():
        line = raw.strip()
        if line.endswith("\\"):
            line = line[:-1].strip()
        if not line or line.startswith("#"):
            continue
        out.append(line)
    return out


def read_nmf(path: Path) -> NmfFile:
    """.nmf を読む。コメント化されたテーブルヘッダに依存せず、語の形で判別する。

    実測仕様(coflowingjet2d/Grids/shear_3levelsdown.nmf、2026-11-21 検証):
      ブロック寸法表 = `idx IDIM JDIM KDIM` の 4 語整数行(前に 1 語のブロック数行)。
      backstep2d の配付では idx 列が全行 1 なので、1..n の順列で無い場合のみ出現順で振替る。
      境界面表 = 先頭語が 'symmetry_y_strong' のようにシングルクォート付き。
      外部境界は 7 語(`type B F S1 E1 S2 E2`)、one-to-one は 14 語
      (`type B1 F1 S1 E1 S2 E2 B2 F2 S1 E1 S2 E2 Swap`)。
    """
    recs = _nmf_records(_read_text(path))
    nmf = NmfFile(path=str(path))
    block_rows: list[tuple[int, tuple[int, int, int]]] = []
    for rec in recs:
        toks = rec.split()
        numeric = all(_is_int(t) for t in toks)
        if numeric and len(toks) == 4:
            idx, a, b, c = (int(t) for t in toks)
            block_rows.append((idx, (a, b, c)))
        elif numeric:
            continue  # ブロック数行など、寸法以外の整数行は無視
        elif len(toks) in (7, 14):
            _read_nmf_face(path, toks, rec, nmf)  # 境界名は 'quoted' と bare 名(TMR/LS89)両方
        else:
            raise ValueError(f"{path}: unparsed .nmf record: {rec}")
    # Block# 列は配付により 1 固定で書かれることがある(backstep2d の .nmf で実測)。
    # 1..n の順列で無い場合だけ出現順で振り直し、振替元は NmfFile へ残す。
    written = tuple(idx for idx, _ in block_rows)
    if sorted(written) != list(range(1, len(block_rows) + 1)):
        nmf.block_index_as_written = written
        block_rows = [(pos + 1, dims) for pos, (_, dims) in enumerate(block_rows)]
    nmf.blocks = [NmfBlock(index=idx, dims=dims) for idx, dims in block_rows]
    if not nmf.blocks:
        raise ValueError(f"{path}: no block table entries")
    return nmf
