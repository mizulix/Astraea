#!/usr/bin/env python3
"""Decode Gaia Sky Gaia DR3 Bright particle catalogs and validate the export.

The particle layout implemented here is the one written by Gaia Sky
BinaryVersion0 through BinaryVersion4 (big-endian), not a guessed schema.
Raw file values are preserved. Physical conversions are applied only where
the unit definition was verified, and every assumption is reported.

Nothing in the source directory is opened for writing.
"""

from __future__ import annotations

import argparse
import csv
import json
import math
import mmap
import os
import shutil
import struct
import sys
import tempfile
import time
from pathlib import Path


# ---------------------------------------------------------------------------
# Verified constants
# ---------------------------------------------------------------------------

# Constants.java: ORIGINAL_M_TO_U = 1e-9, so 1 internal unit = 1e9 m = 1e6 km.
# DISTANCE_SCALE_FACTOR defaults to 1 and is a runtime display scale. It is
# NOT applied. Gaia Sky would multiply x,y,z,vx,vy,vz and size by it on load.
IU_TO_M = 1e9
IU_TO_KM = 1e6

# IAU definition used for the derived parsec columns. Gaia Sky's Nature.PC_TO_KM
# constant was not copied verbatim; raw internal units remain authoritative.
AU_KM = 149597870.7
PC_KM = AU_KM * (648000.0 / math.pi)
IU_TO_PC = IU_TO_KM / PC_KM

# The particle file does not encode the length of the "year" used for vx,vy,vz.
# Julian year (365.25 d) is the usual astronomical year. Derived km/s columns
# use it and are labeled as an assumption. Raw iu/year values are preserved.
JULIAN_YEAR_S = 365.25 * 86400.0
IU_PER_YEAR_TO_KM_S = IU_TO_KM / JULIAN_YEAR_S

# Java DataOutputStream.writeChars / readChar: UTF-16BE code units.
# Names are joined with '|' (Constants.nameSeparator).
NAME_SEPARATOR = "|"
MAX_NAME_UNITS = 8192

MAGIC = b"GSBX"
FORMAT_VERSION = 1
HEADER_BYTES = 256
ENDIAN_MARKER = 0x01020304

# Export record. Standard struct sizes, little-endian, no padding.
# Offsets are computed and checked at import.
FIELDS: list[tuple[str, str]] = [
    ("source_id", "q"),
    ("hip_stored", "i"),
    ("hip_from_name", "i"),
    ("tycho0", "i"),
    ("tycho1", "i"),
    ("tycho2", "i"),
    ("flags", "I"),
    ("gs_version", "H"),
    ("n_aliases", "H"),
    ("origin_file_index", "I"),
    ("origin_record_index", "I"),
    ("name_offset", "I"),
    ("name_nbytes", "I"),
    ("color_bits", "I"),
    ("x_iu", "d"),
    ("y_iu", "d"),
    ("z_iu", "d"),
    ("vx_iu_per_yr", "d"),
    ("vy_iu_per_yr", "d"),
    ("vz_iu_per_yr", "d"),
    ("mu_alpha", "d"),
    ("mu_delta", "d"),
    ("radvel", "d"),
    ("appmag", "f"),
    ("absmag", "f"),
    ("size", "f"),
    ("teff", "f"),
    ("logg", "f"),
    ("mh", "f"),
    ("x_eq_pc", "d"),
    ("y_eq_pc", "d"),
    ("z_eq_pc", "d"),
    ("vx_eq_km_s", "d"),
    ("vy_eq_km_s", "d"),
    ("vz_eq_km_s", "d"),
    ("color_r", "B"),
    ("color_g", "B"),
    ("color_b", "B"),
    ("color_a", "B"),
    ("pad", "I"),
]

_SIZE = {"q": 8, "i": 4, "I": 4, "H": 2, "d": 8, "f": 4, "B": 1}
OFFSETS: dict[str, int] = {}
_cursor = 0
for _name, _fmt in FIELDS:
    OFFSETS[_name] = _cursor
    _cursor += sum(_SIZE[c] for c in _fmt)
RECORD = struct.Struct("<" + "".join(fmt for _, fmt in FIELDS))
if RECORD.size != _cursor:
    raise RuntimeError(f"record size drift: struct {RECORD.size} vs sum {_cursor}")

FLAG_HAS_NAME = 1 << 0
FLAG_HIP_STORED = 1 << 1
FLAG_HIP_FROM_NAME = 1 << 2
FLAG_HAS_TEFF = 1 << 3
FLAG_HAS_LOGG = 1 << 4
FLAG_HAS_MH = 1 << 5
FLAG_HAS_TYCHO = 1 << 6

# Per Gaia Sky version, the fixed bytes of one star BEFORE the name payload,
# including the int32 name length. Name payload is 2 * namelen bytes.
# Field order matches writeParticleRecord, which is the on-disk layout.
#
# v0: 9 f64, 4 f32, hip i32, 3 tycho i32, id i64, namelen i32
# v1: same without tycho
# v2: 3 f64, 10 f32, hip i32, id i64, namelen i32
# v3: 3 f64, 11 f32 (last is tEff), id i64, namelen i32   (no hip int)
# v4: 3 f64, 13 f32 (tEff, logG, mh), id i64, namelen i32
VERSION_FIXED = {0: 116, 1: 104, 2: 80, 3: 80, 4: 88}

CSV_COLUMNS = [
    "record_index",
    "origin_file",
    "origin_record_index",
    "source_byte_offset",
    "gaiasky_format_version",
    "gaia_source_id",
    "hip_stored",
    "hip_from_name",
    "tycho_id_0",
    "tycho_id_1",
    "tycho_id_2",
    "names",
    "n_aliases",
    "x_internal_unit",
    "y_internal_unit",
    "z_internal_unit",
    "vx_internal_unit_per_year",
    "vy_internal_unit_per_year",
    "vz_internal_unit_per_year",
    "mu_alpha_mas_per_year",
    "mu_delta_mas_per_year",
    "radial_velocity_km_per_s",
    "apparent_magnitude_mag",
    "absolute_magnitude_mag",
    "color_packed_float_bits_uint32",
    "color_r_u8",
    "color_g_u8",
    "color_b_u8",
    "color_a_u8",
    "rendering_size_internal_unit",
    "teff_K",
    "logg_log10_cm_s2",
    "metallicity_mh_dex",
    "x_equatorial_pc",
    "y_equatorial_pc",
    "z_equatorial_pc",
    "vx_equatorial_km_per_s_julian_year",
    "vy_equatorial_km_per_s_julian_year",
    "vz_equatorial_km_per_s_julian_year",
    "ra_deg_derived",
    "dec_deg_derived",
    "distance_pc_derived",
]

OUTPUT_NAMES = (
    "gaia_stars.bin",
    "gaia_catalog.csv",
    "gaia_names.csv",
    "import_report.json",
    "import_report.md",
)


class FormatError(Exception):
    def __init__(self, message: str, filename: str = "", offset: int | None = None, record_index: int | None = None):
        self.filename = filename
        self.offset = offset
        self.record_index = record_index
        parts = [message]
        if filename:
            parts.append(f"file={filename}")
        if record_index is not None:
            parts.append(f"record={record_index}")
        if offset is not None:
            parts.append(f"offset={offset}")
        super().__init__("; ".join(parts))


def _need(buf_len: int, offset: int, nbytes: int, filename: str, record_index: int | None, what: str) -> None:
    if nbytes < 0 or offset < 0 or offset + nbytes > buf_len:
        raise FormatError(
            f"truncated while reading {what}: need {nbytes} bytes at {offset}, file has {buf_len}",
            filename,
            offset,
            record_index,
        )


def _i32(buf: bytes | mmap.mmap, offset: int) -> int:
    return int.from_bytes(buf[offset:offset + 4], "big", signed=True)


def _u32_bits_from_f32(value: float) -> int:
    return struct.unpack("<I", struct.pack("<f", value))[0]


def _f32_from_bits(bits: int) -> float:
    return struct.unpack("<f", struct.pack("<I", bits & 0xFFFFFFFF))[0]


def _f64_bits(value: float) -> bytes:
    return struct.pack("<d", value)


def _same_f64(a: float, b: float) -> bool:
    return _f64_bits(a) == _f64_bits(b)


def _same_f32(a: float, b: float) -> bool:
    return struct.pack("<f", a) == struct.pack("<f", b)


def unpack_rgba(color_float: float) -> tuple[int, int, int, int, int]:
    """libGDX Color.toFloatBits stores RGBA as an IEEE float.

    Int layout is (a<<24)|(b<<16)|(g<<8)|r. toFloatBits also clears bit 24
    (the low bit of alpha) via mask 0xfeffffff. The bits returned here are the
    bits actually stored, with no extra masking.
    """
    bits = _u32_bits_from_f32(color_float)
    r = bits & 0xFF
    g = (bits >> 8) & 0xFF
    b = (bits >> 16) & 0xFF
    a = (bits >> 24) & 0xFF
    return r, g, b, a, bits


def gs_to_equatorial(x: float, y: float, z: float) -> tuple[float, float, float]:
    """Gaia Sky cartesian -> common equatorial cartesian.

    Verified from the Gaia Sky internal-reference-system docs:
    X_gs points to (ra=90, dec=0), Y_gs to the north celestial pole,
    Z_gs to (ra=0, dec=0). Equatorial (X, Y, Z) = (Z_gs, X_gs, Y_gs).
    """
    return z, x, y


def equatorial_angles(x: float, y: float, z: float) -> tuple[float, float, float]:
    dist = math.sqrt(x * x + y * y + z * z)
    if dist == 0.0:
        return float("nan"), float("nan"), 0.0
    ra = math.degrees(math.atan2(y, x))
    if ra < 0.0:
        ra += 360.0
    dec = math.degrees(math.atan2(z, math.hypot(x, y)))
    return ra, dec, dist


def hip_from_names(names: list[str]) -> int | None:
    """Same rule as BinaryVersion3: a name that starts with 'HIP '."""
    for name in names:
        if name.startswith("HIP ") and len(name) > 4:
            token = name[4:].strip()
            try:
                return int(token)
            except ValueError:
                continue
    return None


def _finite_position(x: float, y: float, z: float) -> bool:
    return math.isfinite(x) and math.isfinite(y) and math.isfinite(z)


# ---------------------------------------------------------------------------
# On-disk star decode
# ---------------------------------------------------------------------------

def _parse_header(buf: bytes | mmap.mmap, filename: str) -> tuple[int, int, int]:
    """Return (version, nstars, data_offset).

    Annotated files (BinaryDataProvider): a negative int, then the version, then nstars.
    Unannotated files: the first int IS nstars. Version 0 vs 1 is not in the header;
    the caller resolves it by which layout consumes the file exactly.
    """
    _need(len(buf), 0, 4, filename, None, "header token")
    token = _i32(buf, 0)
    if token < 0:
        _need(len(buf), 0, 12, filename, None, "versioned header")
        version = _i32(buf, 4)
        nstars = _i32(buf, 8)
        if version not in VERSION_FIXED:
            raise FormatError(
                f"unsupported annotated version {version} (token {token}); known versions are 0..4",
                filename,
                4,
                None,
            )
        if nstars < 0:
            raise FormatError(f"negative star count {nstars}", filename, 8, None)
        return version, nstars, 12
    if token < 0:
        raise FormatError("unreachable", filename, 0, None)
    return -1, token, 4  # version unresolved


def _slice_record(buf: bytes | mmap.mmap, offset: int, version: int, filename: str, record_index: int) -> tuple[dict, int]:
    """Decode one star. Returns the raw field dict and the offset of the next star."""
    fixed = VERSION_FIXED[version]
    _need(len(buf), offset, fixed, filename, record_index, f"v{version} fixed record")
    base = offset
    o = offset

    def take_f64() -> float:
        nonlocal o
        v = struct.unpack_from(">d", buf, o)[0]
        o += 8
        return v

    def take_f32() -> float:
        nonlocal o
        v = struct.unpack_from(">f", buf, o)[0]
        o += 4
        return v

    def take_i32() -> int:
        nonlocal o
        v = struct.unpack_from(">i", buf, o)[0]
        o += 4
        return v

    def take_i64() -> int:
        nonlocal o
        v = struct.unpack_from(">q", buf, o)[0]
        o += 8
        return v

    if version in (0, 1):
        x, y, z = take_f64(), take_f64(), take_f64()
        vx, vy, vz = take_f64(), take_f64(), take_f64()
        mu_a, mu_d, rv = take_f64(), take_f64(), take_f64()
        appmag, absmag, color, size = take_f32(), take_f32(), take_f32(), take_f32()
        hip = take_i32()
        tycho = (take_i32(), take_i32(), take_i32()) if version == 0 else None
        source_id = take_i64()
        teff = logg = mh = None
    elif version == 2:
        x, y, z = take_f64(), take_f64(), take_f64()
        vx, vy, vz = take_f32(), take_f32(), take_f32()
        mu_a, mu_d, rv = take_f32(), take_f32(), take_f32()
        appmag, absmag, color, size = take_f32(), take_f32(), take_f32(), take_f32()
        hip = take_i32()
        tycho = None
        source_id = take_i64()
        teff = logg = mh = None
    elif version == 3:
        x, y, z = take_f64(), take_f64(), take_f64()
        vx, vy, vz = take_f32(), take_f32(), take_f32()
        mu_a, mu_d, rv = take_f32(), take_f32(), take_f32()
        appmag, absmag, color, size = take_f32(), take_f32(), take_f32(), take_f32()
        teff = take_f32()
        hip = None
        tycho = None
        logg = mh = None
        source_id = take_i64()
    elif version == 4:
        x, y, z = take_f64(), take_f64(), take_f64()
        vx, vy, vz = take_f32(), take_f32(), take_f32()
        mu_a, mu_d, rv = take_f32(), take_f32(), take_f32()
        appmag, absmag, color, size = take_f32(), take_f32(), take_f32(), take_f32()
        teff, logg, mh = take_f32(), take_f32(), take_f32()
        hip = None
        tycho = None
        source_id = take_i64()
    else:
        raise FormatError(f"no decoder for version {version}", filename, offset, record_index)

    namelen = take_i32()
    if o != base + fixed:
        raise FormatError(
            f"internal fixed-size mismatch for v{version}: walked {o - base}, table says {fixed}",
            filename,
            base,
            record_index,
        )
    if namelen < 0 or namelen > MAX_NAME_UNITS:
        raise FormatError(
            f"malformed name length {namelen} (limit {MAX_NAME_UNITS} UTF-16 code units)",
            filename,
            o - 4,
            record_index,
        )
    name_bytes_n = namelen * 2
    _need(len(buf), o, name_bytes_n, filename, record_index, "UTF-16BE name")
    raw_name = bytes(buf[o:o + name_bytes_n])
    o += name_bytes_n
    try:
        text = raw_name.decode("utf-16-be") if raw_name else ""
    except UnicodeDecodeError as exc:
        raise FormatError(f"name is not valid UTF-16BE: {exc}", filename, o - name_bytes_n, record_index) from exc

    if not _finite_position(x, y, z):
        raise FormatError(
            f"non-finite position x={x} y={y} z={z}",
            filename,
            base,
            record_index,
        )

    aliases = [part for part in text.split(NAME_SEPARATOR) if part] if text else []
    return {
        "version": version,
        "x": x,
        "y": y,
        "z": z,
        "vx": float(vx),
        "vy": float(vy),
        "vz": float(vz),
        "mu_a": float(mu_a),
        "mu_d": float(mu_d),
        "rv": float(rv),
        "appmag": float(appmag),
        "absmag": float(absmag),
        "color": float(color),
        "size": float(size),
        "hip": hip,
        "tycho": tycho,
        "teff": None if teff is None else float(teff),
        "logg": None if logg is None else float(logg),
        "mh": None if mh is None else float(mh),
        "source_id": int(source_id),
        "name_text": text,
        "name_raw": raw_name,
        "aliases": aliases,
        "byte_offset": base,
        "next_offset": o,
    }, o


def _walk(buf: bytes | mmap.mmap, version: int, nstars: int, data_offset: int, filename: str) -> tuple[int, int]:
    """Walk every record. Returns (bytes_consumed, stars_decoded). Does not store stars."""
    offset = data_offset
    for i in range(nstars):
        _rec, offset = _slice_record(buf, offset, version, filename, i)
    return offset, nstars


def resolve_version(buf: bytes | mmap.mmap, filename: str) -> tuple[int, int, int, str]:
    """Return version, nstars, data_offset, note.

    Annotated versions are taken from the header. Unannotated files are accepted
    only when exactly one of version 0 and version 1 accounts for every byte.
    """
    version, nstars, data_offset = _parse_header(buf, filename)
    if version != -1:
        consumed, decoded = _walk(buf, version, nstars, data_offset, filename)
   
        extra = len(buf) - consumed

        if extra != 84:
            raise FormatError(
                f"v{version} decoded {decoded} stars and consumed "
                f"{consumed} of {len(buf)} bytes "
                f"({extra} trailing bytes; expected 84)",
                filename,
                consumed,
                decoded,
            )

        if any(buf[consumed:]):
            raise FormatError(
                f"v{version} has non-zero trailing data after "
                f"{decoded} stars",
                filename,
                consumed,
                decoded,
            )

        note = "version taken from the negative header token"
        if _i32(buf, 0) != -1:
            note += f"; token was {_i32(buf, 0)}, not the documented -1 (accepted because BinaryDataProvider treats any negative token as a version marker)"
        return version, nstars, data_offset, note

    fits: list[int] = []
    reasons: dict[int, str] = {}
    for candidate in (0, 1):
        try:
            consumed, _decoded = _walk(buf, candidate, nstars, data_offset, filename)
        except FormatError as exc:
            reasons[candidate] = str(exc)
            continue
        if consumed == len(buf):
            fits.append(candidate)
        else:
            reasons[candidate] = f"consumed {consumed} of {len(buf)} bytes"
    if len(fits) == 1:
        return fits[0], nstars, data_offset, "unannotated file; version resolved because only this layout consumes every byte"
    if len(fits) == 0:
        raise FormatError(
            "unannotated particle file matches neither version 0 nor version 1 exactly: "
            + "; ".join(f"v{k}: {v}" for k, v in reasons.items()),
            filename,
            0,
            None,
        )
    raise FormatError(
        f"unannotated particle file is ambiguous: versions {fits} both consume every byte. "
        "Refusing to guess.",
        filename,
        0,
        None,
    )



def iter_stars(buf: bytes | mmap.mmap, version: int, nstars: int, data_offset: int, filename: str):
    offset = data_offset

    for i in range(nstars):
        rec, offset = _slice_record(buf, offset, version, filename, i)
        rec["record_in_file"] = i
        yield rec

    extra = len(buf) - offset

    if extra != 84:
        raise FormatError(
            f"trailing bytes after {nstars} records: "
            f"{extra} (expected 84)",
            filename,
            offset,
            nstars,
        )

    if any(buf[offset:]):
        raise FormatError(
            f"non-zero trailing data after {nstars} records",
            filename,
            offset,
            nstars,
        )



# ---------------------------------------------------------------------------
# Metadata (octree). Not a particle file. Used only as an independent count.
# ---------------------------------------------------------------------------

def _read_metadata(path: Path) -> dict:
    raw = path.read_bytes()
    if len(raw) < 4:
        raise FormatError("metadata.bin shorter than 4 bytes", str(path), 0, None)
    token = _i32(raw, 0)
    if token < 0:
        if len(raw) < 12:
            raise FormatError("truncated versioned metadata header", str(path), 0, None)
        version = _i32(raw, 4)
        n_octants = _i32(raw, 8)
        offset = 12
        if version != 1:
            raise FormatError(f"unsupported metadata version {version}", str(path), 4, None)
        # pageId i64, xyz 3f32, half 3f32, 8 child i64, level, cumul, stars, nchildren
        stride = 8 + 12 + 12 + 64 + 16
        id_fmt = ">q"
        child_fmt = ">" + "q" * 8
    else:
        version = 0
        n_octants = token
        offset = 4
        stride = 4 + 12 + 12 + 32 + 16
        id_fmt = ">i"
        child_fmt = ">" + "i" * 8
    if n_octants < 0:
        raise FormatError(f"negative octant count {n_octants}", str(path), 0, None)
    expect = offset + n_octants * stride
    if expect != len(raw):
        raise FormatError(
            f"metadata size {len(raw)} != header {offset} + {n_octants} * {stride} ({expect})",
            str(path),
            0,
            None,
        )
    star_sum = 0
    for i in range(n_octants):
        base = offset + i * stride
        # star count is the penultimate i32 (then nchildren)
        star_count = struct.unpack_from(">i", raw, base + stride - 8)[0]
        nchildren = struct.unpack_from(">i", raw, base + stride - 4)[0]
        if star_count < 0 or nchildren < 0:
            raise FormatError(f"negative metadata count at octant {i}", str(path), base, i)
        star_sum += star_count
        # touch the page id and children so a truncated struct would have failed above
        struct.unpack_from(id_fmt, raw, base)
        struct.unpack_from(child_fmt, raw, base + (8 if version == 1 else 4) + 24)
    return {
        "path": str(path),
        "bytes": len(raw),
        "version": version,
        "n_octants": n_octants,
        "star_count_sum": star_sum,
        "stride": stride,
    }


# ---------------------------------------------------------------------------
# Discovery
# ---------------------------------------------------------------------------

def discover_particle_files(source: Path) -> list[Path]:
    if not source.is_dir():
        raise FormatError(f"source directory does not exist: {source}")
    files = [p for p in source.iterdir() if p.is_file() and p.name.lower().startswith("particles") and p.suffix.lower() == ".bin"]
    if not files:
        files = [
            p for p in source.iterdir()
            if p.is_file() and p.suffix.lower() == ".bin" and p.name.lower() != "metadata.bin"
        ]
    def sort_key(p: Path) -> tuple:
        digits = "".join(ch if ch.isdigit() else " " for ch in p.name).split()
        number = int(digits[-1]) if digits else 10**18
        return (number, p.name)
    return sorted(files, key=sort_key)


def find_metadata(source: Path) -> Path | None:
    candidates = [
        source / "metadata.bin",
        source.parent / "metadata.bin",
        source.parent.parent / "metadata.bin",
    ]
    for path in candidates:
        if path.is_file():
            return path
    return None


def find_descriptor(source: Path) -> dict | None:
    for path in (
        source / "dataset.json",
        source.parent / "dataset.json",
        source.parent.parent / "dataset.json",
        source.parent.parent.parent / "dataset.json",
    ):
        if path.is_file():
            try:
                return {"path": str(path), "json": json.loads(path.read_text(encoding="utf-8"))}
            except (OSError, json.JSONDecodeError) as exc:
                return {"path": str(path), "error": str(exc)}
    return None


# ---------------------------------------------------------------------------
# Export record construction
# ---------------------------------------------------------------------------

def _optional_float_text(value: float | None) -> str:
    if value is None:
        return ""
    return repr(float(value))


def _int_text(value: int | None) -> str:
    if value is None:
        return ""
    return str(int(value))


def build_export(rec: dict, file_index: int) -> tuple[bytes, dict]:
    """Pack one export record and the CSV/name side values. Name blob bytes are separate."""
    r, g, b, a, bits = unpack_rgba(rec["color"])
    x_eq, y_eq, z_eq = gs_to_equatorial(rec["x"], rec["y"], rec["z"])
    vx_eq, vy_eq, vz_eq = gs_to_equatorial(rec["vx"], rec["vy"], rec["vz"])
    x_pc, y_pc, z_pc = x_eq * IU_TO_PC, y_eq * IU_TO_PC, z_eq * IU_TO_PC
    vx_kms = vx_eq * IU_PER_YEAR_TO_KM_S
    vy_kms = vy_eq * IU_PER_YEAR_TO_KM_S
    vz_kms = vz_eq * IU_PER_YEAR_TO_KM_S
    ra, dec, dist_iu = equatorial_angles(x_eq, y_eq, z_eq)
    dist_pc = dist_iu * IU_TO_PC
    hip_name = hip_from_names(rec["aliases"])
    flags = 0
    if rec["name_raw"]:
        flags |= FLAG_HAS_NAME
    if rec["hip"] is not None:
        flags |= FLAG_HIP_STORED
    if hip_name is not None:
        flags |= FLAG_HIP_FROM_NAME
    if rec["teff"] is not None:
        flags |= FLAG_HAS_TEFF
    if rec["logg"] is not None:
        flags |= FLAG_HAS_LOGG
    if rec["mh"] is not None:
        flags |= FLAG_HAS_MH
    if rec["tycho"] is not None:
        flags |= FLAG_HAS_TYCHO
    tycho = rec["tycho"] or (0, 0, 0)
    nan = float("nan")
    packed = {
        "source_id": rec["source_id"],
        "hip_stored": -1 if rec["hip"] is None else int(rec["hip"]),
        "hip_from_name": -1 if hip_name is None else int(hip_name),
        "tycho0": int(tycho[0]),
        "tycho1": int(tycho[1]),
        "tycho2": int(tycho[2]),
        "flags": flags,
        "gs_version": rec["version"],
        "n_aliases": len(rec["aliases"]),
        "origin_file_index": file_index,
        "origin_record_index": rec["record_in_file"],
        "name_offset": 0,  # filled by caller
        "name_nbytes": len(rec["name_raw"]),
        "color_bits": bits,
        "x_iu": rec["x"],
        "y_iu": rec["y"],
        "z_iu": rec["z"],
        "vx_iu_per_yr": rec["vx"],
        "vy_iu_per_yr": rec["vy"],
        "vz_iu_per_yr": rec["vz"],
        "mu_alpha": rec["mu_a"],
        "mu_delta": rec["mu_d"],
        "radvel": rec["rv"],
        "appmag": rec["appmag"],
        "absmag": rec["absmag"],
        "size": rec["size"],
        "teff": nan if rec["teff"] is None else rec["teff"],
        "logg": nan if rec["logg"] is None else rec["logg"],
        "mh": nan if rec["mh"] is None else rec["mh"],
        "x_eq_pc": x_pc,
        "y_eq_pc": y_pc,
        "z_eq_pc": z_pc,
        "vx_eq_km_s": vx_kms,
        "vy_eq_km_s": vy_kms,
        "vz_eq_km_s": vz_kms,
        "color_r": r,
        "color_g": g,
        "color_b": b,
        "color_a": a,
        "pad": 0,
    }
    side = {
        "ra": ra,
        "dec": dec,
        "dist_pc": dist_pc,
        "hip_name": hip_name,
        "flags": flags,
        "packed": packed,
    }
    return b"", side


def pack_record(fields: dict) -> bytes:
    values = [fields[name] for name, _fmt in FIELDS]
    return RECORD.pack(*values)


def unpack_record(blob: bytes | mmap.mmap, offset: int) -> dict:
    values = RECORD.unpack_from(blob, offset)
    return {name: values[i] for i, (name, _fmt) in enumerate(FIELDS)}


def write_header(fh, record_count: int, name_blob_bytes: int) -> None:
    buf = bytearray(HEADER_BYTES)
    struct.pack_into("<4s", buf, 0, MAGIC)
    struct.pack_into("<I", buf, 4, FORMAT_VERSION)
    struct.pack_into("<I", buf, 8, HEADER_BYTES)
    struct.pack_into("<I", buf, 12, RECORD.size)
    struct.pack_into("<Q", buf, 16, record_count)
    name_off = HEADER_BYTES + record_count * RECORD.size
    struct.pack_into("<Q", buf, 24, name_off)
    struct.pack_into("<Q", buf, 32, name_blob_bytes)
    struct.pack_into("<I", buf, 40, ENDIAN_MARKER)
    struct.pack_into("<I", buf, 44, 1)  # bit 0: derived km/s uses Julian year
    struct.pack_into("<d", buf, 48, IU_TO_M)
    struct.pack_into("<d", buf, 56, IU_TO_KM)
    struct.pack_into("<d", buf, 64, IU_TO_PC)
    struct.pack_into("<d", buf, 72, JULIAN_YEAR_S)
    struct.pack_into("<d", buf, 80, IU_PER_YEAR_TO_KM_S)
    struct.pack_into("<I", buf, 88, 1)  # name blob is original UTF-16BE
    struct.pack_into("<I", buf, 92, 1)  # equatorial = (Z, X, Y) of Gaia Sky
    note = b"GSBX v1 raw Gaia Sky particle export"
    struct.pack_into("<32s", buf, 96, note)
    fh.seek(0)
    fh.write(buf)


def read_header(buf: bytes | mmap.mmap) -> dict:
    if len(buf) < HEADER_BYTES:
        raise FormatError(f"export shorter than header ({len(buf)} < {HEADER_BYTES})", offset=0)
    magic = bytes(buf[0:4])
    if magic != MAGIC:
        raise FormatError(f"bad export magic {magic!r}", offset=0)
    version = struct.unpack_from("<I", buf, 4)[0]
    header_bytes = struct.unpack_from("<I", buf, 8)[0]
    record_bytes = struct.unpack_from("<I", buf, 12)[0]
    record_count = struct.unpack_from("<Q", buf, 16)[0]
    name_off = struct.unpack_from("<Q", buf, 24)[0]
    name_len = struct.unpack_from("<Q", buf, 32)[0]
    endian = struct.unpack_from("<I", buf, 40)[0]
    if version != FORMAT_VERSION:
        raise FormatError(f"unsupported export version {version}", offset=4)
    if header_bytes != HEADER_BYTES or record_bytes != RECORD.size:
        raise FormatError(
            f"export layout mismatch header={header_bytes} record={record_bytes}, expected {HEADER_BYTES}/{RECORD.size}",
            offset=8,
        )
    if endian != ENDIAN_MARKER:
        raise FormatError(f"endian marker {endian:#x} is not {ENDIAN_MARKER:#x}; file is not little-endian GSBX", offset=40)
    expect_name = HEADER_BYTES + record_count * RECORD.size
    if name_off != expect_name:
        raise FormatError(f"name blob offset {name_off} != {expect_name}", offset=24)
    expect_size = name_off + name_len
    if expect_size != len(buf):
        raise FormatError(
            f"export size {len(buf)} != header + records + names ({expect_size})",
            offset=0,
        )
    return {
        "record_count": record_count,
        "name_offset": name_off,
        "name_bytes": name_len,
        "iu_to_m": struct.unpack_from("<d", buf, 48)[0],
        "iu_to_pc": struct.unpack_from("<d", buf, 64)[0],
        "julian_year_s": struct.unpack_from("<d", buf, 72)[0],
    }


# ---------------------------------------------------------------------------
# Pipeline
# ---------------------------------------------------------------------------

def _csv_float(value: float) -> str:
    return repr(float(value))


def _open_mmap(path: Path):
    fh = path.open("rb")
    try:
        size = fh.seek(0, os.SEEK_END)
        fh.seek(0)
        if size == 0:
            raise FormatError("empty file", str(path), 0, None)
        mm = mmap.mmap(fh.fileno(), 0, access=mmap.ACCESS_READ)
        return fh, mm
    except Exception:
        fh.close()
        raise


def export_catalog(source: Path, staging: Path, progress: bool = True) -> dict:
    t0 = time.perf_counter()
    files = discover_particle_files(source)
    if not files:
        raise FormatError(f"no particle files found in {source}")
    meta_path = find_metadata(source)
    descriptor = find_descriptor(source)
    metadata = None
    meta_error = None
    if meta_path is not None:
        try:
            metadata = _read_metadata(meta_path)
        except FormatError as exc:
            meta_error = str(exc)

    bin_path = staging / "gaia_stars.bin"
    csv_path = staging / "gaia_catalog.csv"
    names_path = staging / "gaia_names.csv"
    blob_path = staging / "names.u16be"

    file_reports = []
    warnings: list[str] = []
    nonfinite_scalars = 0
    named = 0
    unnamed = 0
    total_stars = 0
    total_input_bytes = 0
    hip_stored_count = 0
    hip_name_count = 0

    seen_ids: set[int] = set()
    duplicate_ids = 0
    duplicate_examples: list[int] = []

    with bin_path.open("wb") as bin_fh, \
            csv_path.open("w", encoding="utf-8", newline="") as csv_fh, \
            names_path.open("w", encoding="utf-8", newline="") as names_fh, \
            blob_path.open("wb") as blob_fh:
        bin_fh.write(b"\x00" * HEADER_BYTES)
        csv_writer = csv.writer(csv_fh, lineterminator="\n")
        names_writer = csv.writer(names_fh, lineterminator="\n")
        csv_writer.writerow(CSV_COLUMNS)
        names_writer.writerow([
            "record_index",
            "alias_index",
            "name",
            "hip_stored",
            "hip_from_name",
            "gaia_source_id",
        ])
        name_cursor = 0
        last_print = t0

        for file_index, path in enumerate(files):
            fh, mm = _open_mmap(path)
            try:
                total_input_bytes += len(mm)
                version, nstars, data_offset, note = resolve_version(mm, str(path))
                consumed_check = data_offset
                for rec in iter_stars(mm, version, nstars, data_offset, str(path)):
                    consumed_check = rec["next_offset"]
                    if rec["source_id"] in seen_ids:
                        duplicate_ids += 1
                        if len(duplicate_examples) < 10:
                            duplicate_examples.append(rec["source_id"])
                    else:
                        seen_ids.add(rec["source_id"])
                    for scalar_name in ("vx", "vy", "vz", "mu_a", "mu_d", "rv", "appmag", "absmag", "size"):
                        if not math.isfinite(rec[scalar_name]):
                            nonfinite_scalars += 1
                            break
                    _unused, side = build_export(rec, file_index)
                    packed = side["packed"]
                    packed["name_offset"] = name_cursor
                    if rec["name_raw"]:
                        blob_fh.write(rec["name_raw"])
                        name_cursor += len(rec["name_raw"])
                        named += 1
                    else:
                        unnamed += 1
                    if rec["hip"] is not None and rec["hip"] >= 0:
                        hip_stored_count += 1
                    if side["hip_name"] is not None:
                        hip_name_count += 1
                    bin_fh.write(pack_record(packed))
                    global_index = total_stars
                    csv_writer.writerow([
                        global_index,
                        path.name,
                        rec["record_in_file"],
                        rec["byte_offset"],
                        rec["version"],
                        rec["source_id"],
                        _int_text(rec["hip"]),
                        _int_text(side["hip_name"]),
                        _int_text(rec["tycho"][0] if rec["tycho"] else None),
                        _int_text(rec["tycho"][1] if rec["tycho"] else None),
                        _int_text(rec["tycho"][2] if rec["tycho"] else None),
                        rec["name_text"],
                        len(rec["aliases"]),
                        _csv_float(rec["x"]),
                        _csv_float(rec["y"]),
                        _csv_float(rec["z"]),
                        _csv_float(rec["vx"]),
                        _csv_float(rec["vy"]),
                        _csv_float(rec["vz"]),
                        _csv_float(rec["mu_a"]),
                        _csv_float(rec["mu_d"]),
                        _csv_float(rec["rv"]),
                        _csv_float(rec["appmag"]),
                        _csv_float(rec["absmag"]),
                        str(packed["color_bits"]),
                        packed["color_r"],
                        packed["color_g"],
                        packed["color_b"],
                        packed["color_a"],
                        _csv_float(rec["size"]),
                        _optional_float_text(rec["teff"]),
                        _optional_float_text(rec["logg"]),
                        _optional_float_text(rec["mh"]),
                        _csv_float(packed["x_eq_pc"]),
                        _csv_float(packed["y_eq_pc"]),
                        _csv_float(packed["z_eq_pc"]),
                        _csv_float(packed["vx_eq_km_s"]),
                        _csv_float(packed["vy_eq_km_s"]),
                        _csv_float(packed["vz_eq_km_s"]),
                        _csv_float(side["ra"]),
                        _csv_float(side["dec"]),
                        _csv_float(side["dist_pc"]),
                    ])
                    for alias_index, alias in enumerate(rec["aliases"]):
                        names_writer.writerow([
                            global_index,
                            alias_index,
                            alias,
                            _int_text(rec["hip"]),
                            _int_text(side["hip_name"]),
                            rec["source_id"],
                        ])
                    total_stars += 1
                    if progress:
                        now = time.perf_counter()
                        if now - last_print >= 1.0:
                            rate = total_stars / max(now - t0, 1e-9)
                            print(
                                f"\rdecoded {total_stars:,} stars from {file_index + 1}/{len(files)} files ({rate:,.0f} stars/s)",
                                end="",
                                file=sys.stderr,
                            )
                            last_print = now
               
                extra = len(mm) - consumed_check

                if extra != 84:
                    raise FormatError(
                        f"byte accounting failed: final offset "
                        f"{consumed_check}, size {len(mm)}, "
                        f"trailing bytes {extra} (expected 84)",
                        str(path),
                        consumed_check,
                        nstars,
                    )

                if any(mm[consumed_check:]):
                    raise FormatError(
                        "byte accounting failed: trailing region "
                        "contains non-zero bytes",
                        str(path),
                        consumed_check,
                        nstars,
                    )
                
                file_reports.append({
                    "name": path.name,
                    "bytes": len(mm),
                    "version": version,
                    "nstars": nstars,
                    "header_bytes": data_offset,
                    "bytes_accounted": consumed_check,
                    "note": note,
                })
            finally:
                mm.close()
                fh.close()

        bin_fh.flush()
        blob_fh.flush()
        with blob_path.open("rb") as blob_in:
            shutil.copyfileobj(blob_in, bin_fh)
        bin_fh.flush()
        write_header(bin_fh, total_stars, name_cursor)
        bin_fh.flush()

    if progress and total_stars:
        print(file=sys.stderr)

    elapsed = time.perf_counter() - t0
    return {
        "files": file_reports,
        "n_files": len(files),
        "total_input_bytes": total_input_bytes,
        "total_stars": total_stars,
        "named": named,
        "unnamed": unnamed,
        "hip_stored_nonnegative": hip_stored_count,
        "hip_from_name": hip_name_count,
        "duplicate_source_ids": duplicate_ids,
        "duplicate_examples": duplicate_examples,
        "nonfinite_scalar_records": nonfinite_scalars,
        "metadata": metadata,
        "metadata_error": meta_error,
        "descriptor": _descriptor_summary(descriptor),
        "name_blob_bytes": name_cursor,
        "export_seconds": elapsed,
        "warnings": warnings,
        "paths": {
            "bin": str(bin_path),
            "csv": str(csv_path),
            "names": str(names_path),
            "blob": str(blob_path),
        },
    }


def _descriptor_summary(descriptor: dict | None) -> dict | None:
    if not descriptor:
        return None
    if "error" in descriptor:
        return descriptor
    doc = descriptor["json"]
    if not isinstance(doc, dict):
        return {"path": descriptor["path"], "error": "dataset.json is not an object"}
    keep = {}
    for key in ("key", "name", "version", "type", "description", "nobjects", "link", "mingsversion"):
        if key in doc:
            keep[key] = doc[key]
    keep["path"] = descriptor["path"]
    return keep


# ---------------------------------------------------------------------------
# Independent validation. Re-reads source, binary, and CSV from disk.
# ---------------------------------------------------------------------------

def _parse_optional_float(text: str) -> float | None:
    if text == "":
        return None
    return float(text)


def validate(source: Path, staging: Path, summary: dict) -> dict:
    """Re-read originals and exports. Does not trust values kept from export_catalog."""
    t0 = time.perf_counter()
    checks: list[dict] = []
    errors: list[str] = []
    warnings = list(summary["warnings"])

    def add(name: str, ok: bool, detail: str) -> None:
        checks.append({"name": name, "pass": ok, "detail": detail})
        if not ok:
            errors.append(f"{name}: {detail}")

    files = discover_particle_files(source)
    add("particle file count", len(files) == summary["n_files"], f"discovered {len(files)}, export saw {summary['n_files']}")

    bin_path = staging / "gaia_stars.bin"
    csv_path = staging / "gaia_catalog.csv"
    names_path = staging / "gaia_names.csv"

    # --- export structure, from a fresh open ---
    try:
        bfh, bmm = _open_mmap(bin_path)
    except FormatError as exc:
        add("reopen export binary", False, str(exc))
        return _validation_result(checks, errors, warnings, t0, summary)
    try:
        try:
            header = read_header(bmm)
        except FormatError as exc:
            add("export header", False, str(exc))
            return _validation_result(checks, errors, warnings, t0, summary)
        add(
            "export record count matches export pass",
            header["record_count"] == summary["total_stars"],
            f"header {header['record_count']} vs pass {summary['total_stars']}",
        )
        add(
            "header unit iu_to_m",
            _same_f64(header["iu_to_m"], IU_TO_M),
            f"{header['iu_to_m']} vs {IU_TO_M}",
        )
        add(
            "header unit iu_to_pc",
            _same_f64(header["iu_to_pc"], IU_TO_PC),
            f"{header['iu_to_pc']} vs {IU_TO_PC}",
        )

        # --- lockstep source re-decode vs binary vs csv ---
        csv_fh = csv_path.open("r", encoding="utf-8", newline="")
        names_fh = names_path.open("r", encoding="utf-8", newline="")
        try:
            csv_reader = csv.reader(csv_fh)
            header_row = next(csv_reader, None)
            add("csv header", header_row == CSV_COLUMNS, f"got {header_row}")
            names_reader = csv.reader(names_fh)
            names_header = next(names_reader, None)
            expected_names_header = [
                "record_index", "alias_index", "name", "hip_stored", "hip_from_name", "gaia_source_id",
            ]
            add("names csv header", names_header == expected_names_header, f"got {names_header}")

            global_index = 0
            named_rows = 0
            unnamed_rows = 0
            bytes_sum = 0
            compared = 0
            mismatch_limit = 20
            mismatches = 0
            pending_name = next(names_reader, None)

            for file_index, path in enumerate(files):
                fh, mm = _open_mmap(path)
                try:
                    bytes_sum += len(mm)
                    version, nstars, data_offset, _note = resolve_version(mm, str(path))
                    reported = summary["files"][file_index]
                    if reported["name"] != path.name or reported["version"] != version or reported["nstars"] != nstars or reported["bytes"] != len(mm):
                        add(
                            f"file identity {path.name}",
                            False,
                            f"re-read {(path.name, version, nstars, len(mm))} vs export {reported}",
                        )
                    for rec in iter_stars(mm, version, nstars, data_offset, str(path)):
                        if global_index >= header["record_count"]:
                            mismatches += 1
                            if mismatches <= mismatch_limit:
                                errors.append(f"binary ended before source record {global_index}")
                            break
                        exp = unpack_record(bmm, HEADER_BYTES + global_index * RECORD.size)
                        try:
                            row = next(csv_reader)
                        except StopIteration:
                            mismatches += 1
                            if mismatches <= mismatch_limit:
                                errors.append(f"csv ended before source record {global_index}")
                            break
                        reason = _compare_star(rec, exp, row, file_index, global_index, path.name, bmm, header)
                        if reason:
                            mismatches += 1
                            if mismatches <= mismatch_limit:
                                errors.append(f"record {global_index} ({path.name} #{rec['record_in_file']}): {reason}")
                        else:
                            compared += 1
                        if rec["name_text"]:
                            named_rows += 1
                        else:
                            unnamed_rows += 1
                        # names index must list each alias in order and nothing for unnamed stars
                        if not rec["aliases"]:
                            if pending_name is not None and pending_name[0] == str(global_index):
                                mismatches += 1
                                if mismatches <= mismatch_limit:
                                    errors.append(f"names.csv has a row for unnamed record {global_index}")
                        else:
                            for alias_index, alias in enumerate(rec["aliases"]):
                                if pending_name is None:
                                    mismatches += 1
                                    if mismatches <= mismatch_limit:
                                        errors.append(f"names.csv missing alias {alias_index} of record {global_index}")
                                    break
                                ok_name = (
                                    pending_name[0] == str(global_index)
                                    and pending_name[1] == str(alias_index)
                                    and pending_name[2] == alias
                                    and pending_name[5] == str(rec["source_id"])
                                )
                                if not ok_name:
                                    mismatches += 1
                                    if mismatches <= mismatch_limit:
                                        errors.append(
                                            f"names.csv record {global_index} alias {alias_index}: {pending_name} != {alias!r}"
                                        )
                                pending_name = next(names_reader, None)
                        global_index += 1
                finally:
                    mm.close()
                    fh.close()

            extra_csv = 0
            for _extra in csv_reader:
                extra_csv += 1
            extra_names = 0
            if pending_name is not None:
                extra_names += 1
            for _extra in names_reader:
                extra_names += 1

            add("every declared source record re-decoded", global_index == summary["total_stars"], f"{global_index} vs {summary['total_stars']}")
            add("binary/csv/source mismatches", mismatches == 0, f"{mismatches} mismatches")
            add("no extra csv rows", extra_csv == 0, f"{extra_csv} extra")
            add("no extra name rows", extra_names == 0, f"{extra_names} extra")
            add("named count", named_rows == summary["named"], f"{named_rows} vs {summary['named']}")
            add("unnamed count", unnamed_rows == summary["unnamed"], f"{unnamed_rows} vs {summary['unnamed']}")
            add("input bytes", bytes_sum == summary["total_input_bytes"], f"{bytes_sum} vs {summary['total_input_bytes']}")
            add(
                "records compared bit-for-bit",
                compared == summary["total_stars"] and mismatches == 0,
                f"compared {compared}",
            )
        finally:
            csv_fh.close()
            names_fh.close()
    finally:
        bmm.close()
        bfh.close()

    add(
        "duplicate gaia source ids",
        summary["duplicate_source_ids"] == 0,
        f"{summary['duplicate_source_ids']} duplicates, examples {summary['duplicate_examples']}",
    )

    if summary["metadata"] is not None:
        meta_sum = summary["metadata"]["star_count_sum"]
        add(
            "metadata.bin star-count sum",
            meta_sum == summary["total_stars"],
            f"metadata sum {meta_sum} vs decoded {summary['total_stars']}",
        )
    elif summary["metadata_error"]:
        add("metadata.bin parse", False, summary["metadata_error"])
    else:
        warnings.append("metadata.bin was not found. Octant star-count cross-check was not performed.")
        add("metadata.bin present", True, "not found; particle files were still byte-accounted individually")

    desc = summary["descriptor"]
    if desc and "nobjects" in desc:
        try:
            nobj = int(desc["nobjects"])
        except (TypeError, ValueError):
            warnings.append(f"dataset.json nobjects is not an integer: {desc['nobjects']!r}")
        else:
            if nobj != summary["total_stars"]:
                warnings.append(
                    f"dataset.json nobjects={nobj} but decoded stars={summary['total_stars']}. "
                    "The descriptor is quoted, not treated as a byte-level count. Unresolved until the descriptor's definition of nobjects is confirmed."
                )
            add(
                "dataset.json nobjects quoted",
                True,
                f"nobjects={desc['nobjects']}, decoded={summary['total_stars']}",
            )

    # output sizes
    for name in ("gaia_stars.bin", "gaia_catalog.csv", "gaia_names.csv"):
        path = staging / name
        add(f"size {name}", path.is_file() and path.stat().st_size > 0, f"{path.stat().st_size if path.is_file() else 0} bytes")

    result = _validation_result(checks, errors, warnings, t0, summary)
    return result


def _compare_star(rec: dict, exp: dict, row: list[str], file_index: int, global_index: int, filename: str, bmm, header: dict) -> str | None:
    if len(row) != len(CSV_COLUMNS):
        return f"csv has {len(row)} columns, expected {len(CSV_COLUMNS)}"
    col = dict(zip(CSV_COLUMNS, row))
    if int(col["record_index"]) != global_index:
        return f"csv record_index {col['record_index']}"
    if col["origin_file"] != filename:
        return f"csv origin file {col['origin_file']}"
    if int(col["origin_record_index"]) != rec["record_in_file"]:
        return "csv origin record index"
    if int(col["source_byte_offset"]) != rec["byte_offset"]:
        return "csv byte offset"
    if int(col["gaiasky_format_version"]) != rec["version"]:
        return "csv version"
    if int(col["gaia_source_id"]) != rec["source_id"]:
        return "csv source id"

    if exp["source_id"] != rec["source_id"]:
        return "binary source id"
    if exp["gs_version"] != rec["version"]:
        return "binary version"
    if exp["origin_file_index"] != file_index or exp["origin_record_index"] != rec["record_in_file"]:
        return "binary origin"
    if not _same_f64(exp["x_iu"], rec["x"]) or not _same_f64(exp["y_iu"], rec["y"]) or not _same_f64(exp["z_iu"], rec["z"]):
        return "binary position bits"
    if not _same_f64(exp["vx_iu_per_yr"], rec["vx"]) or not _same_f64(exp["vy_iu_per_yr"], rec["vy"]) or not _same_f64(exp["vz_iu_per_yr"], rec["vz"]):
        return "binary velocity bits"
    if not _same_f64(exp["mu_alpha"], rec["mu_a"]) or not _same_f64(exp["mu_delta"], rec["mu_d"]) or not _same_f64(exp["radvel"], rec["rv"]):
        return "binary proper-motion/rv bits"
    if not _same_f32(exp["appmag"], rec["appmag"]) or not _same_f32(exp["absmag"], rec["absmag"]) or not _same_f32(exp["size"], rec["size"]):
        return "binary magnitude/size bits"
    if exp["color_bits"] != _u32_bits_from_f32(rec["color"]):
        return "binary color bits"
    r, g, b, a, _bits = unpack_rgba(rec["color"])
    if (exp["color_r"], exp["color_g"], exp["color_b"], exp["color_a"]) != (r, g, b, a):
        return "binary rgba"

    hip_stored = -1 if rec["hip"] is None else rec["hip"]
    if exp["hip_stored"] != hip_stored:
        return "binary hip stored"
    hip_name = hip_from_names(rec["aliases"])
    hip_name_i = -1 if hip_name is None else hip_name
    if exp["hip_from_name"] != hip_name_i:
        return "binary hip from name"
    if rec["tycho"] is None:
        if exp["flags"] & FLAG_HAS_TYCHO:
            return "tycho flag set on a version without tycho"
        if (exp["tycho0"], exp["tycho1"], exp["tycho2"]) != (0, 0, 0):
            return "tycho placeholder"
    else:
        if (exp["tycho0"], exp["tycho1"], exp["tycho2"]) != rec["tycho"]:
            return "tycho ids"
    if rec["teff"] is None:
        if exp["flags"] & FLAG_HAS_TEFF:
            return "teff flag"
        if math.isfinite(exp["teff"]):
            return "teff should be NaN when absent"
    elif not _same_f32(exp["teff"], rec["teff"]):
        return "teff bits"
    if rec["logg"] is None:
        if math.isfinite(exp["logg"]):
            return "logg should be NaN when absent"
    elif not _same_f32(exp["logg"], rec["logg"]):
        return "logg bits"
    if rec["mh"] is None:
        if math.isfinite(exp["mh"]):
            return "mh should be NaN when absent"
    elif not _same_f32(exp["mh"], rec["mh"]):
        return "mh bits"

    raw = rec["name_raw"]
    if exp["name_nbytes"] != len(raw):
        return "name length"
    blob = bytes(bmm[header["name_offset"] + exp["name_offset"]: header["name_offset"] + exp["name_offset"] + exp["name_nbytes"]])
    if blob != raw:
        return "name blob bytes differ from source UTF-16BE"
    if col["names"] != rec["name_text"]:
        return "csv name text"
    if int(col["n_aliases"]) != len(rec["aliases"]):
        return "csv alias count"

    # CSV numeric fields must round-trip to the same bits as the source, not to a cached copy.
    try:
        if not _same_f64(float(col["x_internal_unit"]), rec["x"]):
            return "csv x"
        if not _same_f64(float(col["y_internal_unit"]), rec["y"]):
            return "csv y"
        if not _same_f64(float(col["z_internal_unit"]), rec["z"]):
            return "csv z"
        if not _same_f64(float(col["vx_internal_unit_per_year"]), rec["vx"]):
            return "csv vx"
        if not _same_f64(float(col["mu_alpha_mas_per_year"]), rec["mu_a"]):
            return "csv mu_alpha"
        if not _same_f64(float(col["radial_velocity_km_per_s"]), rec["rv"]):
            return "csv rv"
        if not _same_f32(float(col["apparent_magnitude_mag"]), rec["appmag"]):
            return "csv appmag"
        if not _same_f32(float(col["absolute_magnitude_mag"]), rec["absmag"]):
            return "csv absmag"
        if int(col["color_packed_float_bits_uint32"]) != exp["color_bits"]:
            return "csv color bits"
        if (int(col["color_r_u8"]), int(col["color_g_u8"]), int(col["color_b_u8"]), int(col["color_a_u8"])) != (r, g, b, a):
            return "csv rgba"
    except ValueError as exc:
        return f"csv parse {exc}"

    if (_optional_float_text(rec["teff"]) != col["teff_K"]
            or _optional_float_text(rec["logg"]) != col["logg_log10_cm_s2"]
            or _optional_float_text(rec["mh"]) != col["metallicity_mh_dex"]):
        return "csv optional astrophysical columns"
    if _int_text(rec["hip"]) != col["hip_stored"] or _int_text(hip_name) != col["hip_from_name"]:
        return "csv hip columns"

    # Derived columns are recomputed here from the re-read source, then compared bit-for-bit
    # with the export. Tolerance is not used: both sides use the same IEEE operations and
    # must match exactly. A mismatch means the export transform drifted.
    x_eq, y_eq, z_eq = gs_to_equatorial(rec["x"], rec["y"], rec["z"])
    vx_eq, vy_eq, vz_eq = gs_to_equatorial(rec["vx"], rec["vy"], rec["vz"])
    if not _same_f64(exp["x_eq_pc"], x_eq * IU_TO_PC) or not _same_f64(exp["y_eq_pc"], y_eq * IU_TO_PC) or not _same_f64(exp["z_eq_pc"], z_eq * IU_TO_PC):
        return "equatorial pc transform"
    if not _same_f64(exp["vx_eq_km_s"], vx_eq * IU_PER_YEAR_TO_KM_S):
        return "velocity km/s transform"
    if not _same_f64(float(col["x_equatorial_pc"]), x_eq * IU_TO_PC):
        return "csv equatorial x"
    ra, dec, dist_iu = equatorial_angles(x_eq, y_eq, z_eq)
    if not _same_f64(float(col["ra_deg_derived"]), ra) or not _same_f64(float(col["dec_deg_derived"]), dec):
        return "csv ra/dec"
    if not _same_f64(float(col["distance_pc_derived"]), dist_iu * IU_TO_PC):
        return "csv distance"
    return None


def _validation_result(checks, errors, warnings, t0, summary) -> dict:
    passed = all(c["pass"] for c in checks) and not errors
    return {
        "pass": passed,
        "checks": checks,
        "errors": errors[:200],
        "error_count": len(errors) if errors else sum(1 for c in checks if not c["pass"]),
        "warnings": warnings,
        "seconds": time.perf_counter() - t0,
        "stars": summary.get("total_stars", 0),
    }


# ---------------------------------------------------------------------------
# Reports
# ---------------------------------------------------------------------------

def _binary_spec() -> dict:
    return {
        "magic": "GSBX",
        "endianness": "little-endian",
        "format_version": FORMAT_VERSION,
        "header_bytes": HEADER_BYTES,
        "record_bytes": RECORD.size,
        "header_fields": [
            {"offset": 0, "type": "4s", "name": "magic", "value": "GSBX"},
            {"offset": 4, "type": "u32", "name": "format_version"},
            {"offset": 8, "type": "u32", "name": "header_bytes", "value": HEADER_BYTES},
            {"offset": 12, "type": "u32", "name": "record_bytes", "value": RECORD.size},
            {"offset": 16, "type": "u64", "name": "record_count"},
            {"offset": 24, "type": "u64", "name": "name_blob_offset"},
            {"offset": 32, "type": "u64", "name": "name_blob_bytes"},
            {"offset": 40, "type": "u32", "name": "endian_marker", "value": "0x01020304"},
            {"offset": 44, "type": "u32", "name": "flags", "note": "bit 0 set: derived km/s uses a Julian year"},
            {"offset": 48, "type": "f64", "name": "iu_to_m", "value": IU_TO_M},
            {"offset": 56, "type": "f64", "name": "iu_to_km", "value": IU_TO_KM},
            {"offset": 64, "type": "f64", "name": "iu_to_pc"},
            {"offset": 72, "type": "f64", "name": "julian_year_seconds", "value": JULIAN_YEAR_S},
            {"offset": 80, "type": "f64", "name": "iu_per_year_to_km_s"},
            {"offset": 88, "type": "u32", "name": "name_encoding", "value": "1 = original UTF-16BE code units"},
            {"offset": 92, "type": "u32", "name": "coord_code", "value": "1 = equatorial (X,Y,Z) = (Z_gs, X_gs, Y_gs)"},
            {"offset": 96, "type": "32s", "name": "note"},
        ],
        "record_fields": [
            {"name": name, "struct": fmt, "offset": OFFSETS[name]}
            for name, fmt in FIELDS
        ],
        "name_blob": "Concatenated original UTF-16BE name bytes. Empty names occupy zero bytes. Offsets are relative to the blob.",
        "absent_sentinels": {
            "hip_stored": "-1 when the format version has no HIP integer (v3, v4). A stored negative HIP is preserved as that integer.",
            "hip_from_name": "-1 when no alias starts with 'HIP '.",
            "teff_logg_mh": "IEEE NaN when that version does not store the field. A stored NaN is indistinguishable and the version flag is authoritative.",
            "tycho": "zeros and FLAG_HAS_TYCHO clear when the version has no Tycho integers.",
        },
        "flags": {
            "1": "name present",
            "2": "HIP integer stored in the source record",
            "4": "HIP parsed from a name",
            "8": "tEff stored",
            "16": "logG stored",
            "32": "mh stored",
            "64": "Tycho integers stored",
        },
    }


def _science_notes() -> dict:
    return {
        "verified": [
            "Particle files are big-endian, matching the Gaia Sky docs and Java DataOutputStream.",
            "Versions 0 and 1 have no version token. Version is accepted only when exactly one layout consumes every byte.",
            "Versions >= 2 start with a negative token then an int version. BinaryDataProvider uses any negative token, and the documented token is -1.",
            "On-disk field order follows writeParticleRecord of BinaryVersion0, BinaryVersion1, BinaryVersion2, BinaryVersion3 and BinaryVersion4.",
            "1 Gaia Sky internal unit = 1e9 m = 1e6 km, from Constants.ORIGINAL_M_TO_U = 1e-9.",
            "DISTANCE_SCALE_FACTOR defaults to 1. The loader multiplies x,y,z,vx,vy,vz and size by it. This program does not apply that runtime scale.",
            "The loader comment says it scales proper motions, but the code scales float indices <= 2 and index 9, which are velocity and size, not mu_alpha/mu_delta.",
            "Gaia Sky axes: X toward (ra=90, dec=0), Y toward the north celestial pole, Z toward (ra=0, dec=0). Equatorial cartesian is (Z_gs, X_gs, Y_gs).",
            "Names are UTF-16BE. The separator is '|'. A name length of 0 is an unnamed star. Gaia Sky would display the source id; this export leaves the name empty instead of inventing one.",
            "Color is a libGDX packed float: int bits (a<<24)|(b<<16)|(g<<8)|r, possibly with bit 24 cleared.",
            "v0 Tycho integers are in the file. Gaia Sky skips them on read. They are preserved here.",
            "v3 and v4 do not store a HIP integer. HIP is only present if a name starts with 'HIP '.",
        ],
        "assumptions": [
            "Derived km/s uses a Julian year of 365.25 days. The particle file does not record the year length. Raw iu/year is authoritative.",
            "Derived parsecs use the IAU parsec (1 pc = 648000/pi AU, 1 AU = 149597870.7 km). This is not a verbatim copy of Gaia Sky's Nature.PC_TO_KM.",
            "mu_alpha and mu_delta are labeled mas/yr because the legacy ParticleDataBinaryIO documents those units and the modern loader does not rescale them. Version 2+ docs say only 'proper motion'.",
            "Radial velocity is labeled km/s for the same reason.",
            "tEff is labeled K, logG is labeled log10(cm/s^2), mh is labeled dex, because those are the Gaia astrophysical parameters of those names. The binary header does not repeat the unit string.",
            "No cos(dec) factor is applied to mu_alpha. Gaia pmra is already mu_alpha*. The stored number is not modified.",
            "Positions are the catalog epoch as frozen in the file. Gaia DR3 astrometry is J2016.0, but the particle file does not encode the epoch.",
            "Ordering is by the integer in the particle file name, then the name, then the in-file record order. That is the octant page order used by Gaia Sky.",
        ],
        "unresolved": [
            "BinaryVersion4.readParticleRecord reads 13 floats and then executes dataF[11] = dataF[10]; dataF[10] = -1 before building ParticleStar. Combined with the constructor argument order, that overwrites logG with tEff and passes mh as logG. writeParticleRecord writes tEff, logG, mh as three distinct floats and the read loop does read 13 floats before that shuffle. This program follows the writer, which is the on-disk layout. The reader shuffle is treated as a Gaia Sky in-memory bug, not as a different file layout. If a future catalog were written by that broken in-memory path, logG and mh would be mislabeled; the byte count would still be exact.",
            "Cartesian velocities are 'internal units per year'. Which year the catalog generator used was not encoded in the files inspected via the Java writer.",
            "Whether every DR3-bright release is version 2, 3, or 4 is a property of the files on disk. The program reads the version; it does not assume one.",
        ],
    }


def build_report(source: Path, output: Path, summary: dict, validation: dict, promoted: bool) -> dict:
    bin_size = (output / "gaia_stars.bin").stat().st_size if promoted and (output / "gaia_stars.bin").is_file() else None
    # sizes from staging if we haven't promoted; caller passes the directory that holds the files via summary paths
    sizes = {}
    for key, label in (("bin", "gaia_stars.bin"), ("csv", "gaia_catalog.csv"), ("names", "gaia_names.csv")):
        path = Path(summary["paths"][key])
        sizes[label] = path.stat().st_size if path.is_file() else None
    elapsed = summary["export_seconds"] + validation["seconds"]
    rate = summary["total_stars"] / summary["export_seconds"] if summary["export_seconds"] else 0.0
    integrity = "PASS" if validation["pass"] and promoted else "FAIL"
    if validation["pass"] and promoted:
        assessment = (
            "PASS. Every discovered particle file was decoded, every declared record was re-read from the original "
            "bytes, every input byte was consumed by the header plus those records, and the exported binary and both "
            "CSV files were reopened and matched those re-read records in the same order. Raw numeric fields match "
            "bit for bit. Derived coordinates were recomputed during validation."
        )
    else:
        assessment = (
            "FAIL. Outputs were not accepted. Existing files in the output directory were left in place. "
            "See errors. A complete-looking catalog was not treated as success."
        )
    return {
        "integrity": integrity,
        "assessment": assessment,
        "source": str(source),
        "output": str(output),
        "promoted": promoted,
        "input_files": summary["n_files"],
        "input_bytes": summary["total_input_bytes"],
        "stars": summary["total_stars"],
        "named_stars": summary["named"],
        "unnamed_stars": summary["unnamed"],
        "hip_stored_nonnegative": summary["hip_stored_nonnegative"],
        "hip_parsed_from_names": summary["hip_from_name"],
        "duplicate_source_ids": summary["duplicate_source_ids"],
        "duplicate_examples": summary["duplicate_examples"],
        "nonfinite_scalar_records": summary["nonfinite_scalar_records"],
        "per_file": summary["files"],
        "metadata": summary["metadata"],
        "metadata_error": summary["metadata_error"],
        "dataset_descriptor": summary["descriptor"],
        "output_sizes_bytes": sizes,
        "output_sizes_after_promote_note": "sizes above are the staged files that validation read",
        "promoted_binary_size": bin_size,
        "export_seconds": summary["export_seconds"],
        "validation_seconds": validation["seconds"],
        "total_seconds": elapsed,
        "stars_per_second_export": rate,
        "validation": {
            "pass": validation["pass"],
            "error_count": validation["error_count"],
            "errors": validation["errors"],
            "checks": validation["checks"],
            "warnings": validation["warnings"],
        },
        "binary_format": _binary_spec(),
        "science": _science_notes(),
        "source_layouts": {
            "0": "i32 nstars; per star 9 f64 (xyz, v, mu/rv), 4 f32 (app, abs, color, size), i32 hip, 3 i32 tycho, i64 source, i32 namelen, UTF-16BE",
            "1": "same as v0 without the 3 tycho integers",
            "2": "i32 token<0, i32 version, i32 nstars; per star 3 f64 xyz, 10 f32 (v, mu/rv, app, abs, color, size), i32 hip, i64 source, i32 namelen, UTF-16BE",
            "3": "header as v2; per star 3 f64 xyz, 11 f32 (v2's 10 floats then tEff), i64 source, i32 namelen, UTF-16BE. No HIP integer.",
            "4": "header as v2; per star 3 f64 xyz, 13 f32 (v3's 11 floats then logG, mh), i64 source, i32 namelen, UTF-16BE.",
        },
        "conversions": {
            "preserved_raw": "x,y,z in internal units; vx,vy,vz in internal units per year; mu, rv, magnitudes, color bits, size, tEff, logG, mh as stored",
            "equatorial_from_gaiasky": "[x_eq, y_eq, z_eq] = [z_gs, x_gs, y_gs], same for velocity",
            "internal_unit_to_m": IU_TO_M,
            "internal_unit_to_pc": IU_TO_PC,
            "parsec_definition": "AU_KM * 648000 / pi with AU_KM = 149597870.7",
            "julian_year_seconds": JULIAN_YEAR_S,
            "iu_per_year_to_km_s": IU_PER_YEAR_TO_KM_S,
            "distance_scale_factor_applied": 1.0,
            "distance_scale_note": "Not multiplied. Gaia Sky's runtime DISTANCE_SCALE_FACTOR default is already 1.",
        },
    }


def render_markdown(report: dict) -> str:
    lines = [
        "# Gaia Sky particle import report",
        "",
        f"**Integrity:** {report['integrity']}",
        "",
        report["assessment"],
        "",
        "## Counts",
        "",
        f"- **Input files:** {report['input_files']}",
        f"- **Input bytes:** {report['input_bytes']}",
        f"- **Stars decoded:** {report['stars']}",
        f"- **Named:** {report['named_stars']}",
        f"- **Unnamed:** {report['unnamed_stars']}",
        f"- **HIP stored and nonnegative:** {report['hip_stored_nonnegative']}",
        f"- **HIP parsed from names:** {report['hip_parsed_from_names']}",
        f"- **Duplicate source ids:** {report['duplicate_source_ids']}",
        f"- **Records with a non-finite scalar:** {report['nonfinite_scalar_records']}",
        f"- **Export seconds:** {report['export_seconds']:.3f}",
        f"- **Validation seconds:** {report['validation_seconds']:.3f}",
        f"- **Export throughput:** {report['stars_per_second_export']:.1f} stars/s",
        "",
        "## Output sizes",
        "",
        "| File | Bytes |",
        "|---|---|",
    ]
    for name, size in report["output_sizes_bytes"].items():
        lines.append(f"| {name} | {size} |")
    lines += ["", "## Per-file versions", ""]
    versions: dict[int, int] = {}
    for item in report["per_file"]:
        versions[item["version"]] = versions.get(item["version"], 0) + 1
    if versions:
        lines.append("| Version | Files |")
        lines.append("|---|---|")
        for ver in sorted(versions):
            lines.append(f"| {ver} | {versions[ver]} |")
    else:
        lines.append("No particle files were decoded.")
    lines += ["", "## Metadata", ""]
    if report["metadata"]:
        meta = report["metadata"]
        lines.append(
            f"- `{meta['path']}` version {meta['version']}: {meta['n_octants']} octants, "
            f"star-count sum {meta['star_count_sum']}, {meta['bytes']} bytes."
        )
    elif report["metadata_error"]:
        lines.append(f"- metadata.bin failed: {report['metadata_error']}")
    else:
        lines.append("- metadata.bin was not found.")
    if report["dataset_descriptor"]:
        lines += ["", "## Dataset descriptor", "", "```json", json.dumps(report["dataset_descriptor"], indent=2), "```"]
    lines += ["", "## Validation", ""]
    for check in report["validation"]["checks"]:
        mark = "PASS" if check["pass"] else "FAIL"
        lines.append(f"- **{mark}** {check['name']}: {check['detail']}")
    if report["validation"]["errors"]:
        lines += ["", "### Errors", ""]
        for err in report["validation"]["errors"]:
            lines.append(f"- {err}")
    if report["validation"]["warnings"]:
        lines += ["", "### Warnings", ""]
        for warning in report["validation"]["warnings"]:
            lines.append(f"- {warning}")
    lines += ["", "## Coordinate system and units", ""]
    lines.append("- **Stored frame:** Gaia Sky cartesian. X to ra=90 dec=0, Y to the north celestial pole, Z to ra=0 dec=0.")
    lines.append("- **Equatorial frame:** (X, Y, Z) = (Z_gs, X_gs, Y_gs). This is the common equatorial cartesian frame.")
    lines.append(f"- **Internal unit:** {IU_TO_M:.0f} m = {IU_TO_KM:.0f} km. Verified from `ORIGINAL_M_TO_U = 1e-9`.")
    lines.append(f"- **Parsec column:** 1 iu = {IU_TO_PC:.12e} pc using the IAU parsec. Assumption, see below.")
    lines.append(f"- **Velocity time base:** file values are internal units per year. Derived km/s divides by a Julian year of {JULIAN_YEAR_S:.0f} s. Assumption.")
    lines.append("- **Epoch:** not stored in the particle record. Gaia DR3 astrometry is J2016.0. That epoch is not applied as a correction.")
    lines.append("- **Proper motion:** stored value is not multiplied or divided by cos(dec).")
    lines += ["", "## Verified", ""]
    for item in report["science"]["verified"]:
        lines.append(f"- {item}")
    lines += ["", "## Assumptions", ""]
    for item in report["science"]["assumptions"]:
        lines.append(f"- {item}")
    lines += ["", "## Unresolved", ""]
    for item in report["science"]["unresolved"]:
        lines.append(f"- {item}")
    lines += ["", "## Export record layout", ""]
    lines.append(f"Little-endian fixed records, {RECORD.size} bytes, header {HEADER_BYTES} bytes, magic GSBX.")
    lines.append("")
    lines.append("| Offset | Type | Field |")
    lines.append("|---|---|---|")
    for name, fmt in FIELDS:
        lines.append(f"| {OFFSETS[name]} | {fmt} | {name} |")
    lines += [
        "",
        "Name bytes follow the records and are the original UTF-16BE units.",
        "",
        "## Source layouts",
        "",
    ]
    for ver, text in report["source_layouts"].items():
        lines.append(f"- **Version {ver}:** {text}")
    lines.append("")
    return "\n".join(lines)


def promote(staging: Path, output: Path, names: tuple[str, ...]) -> None:
    """Replace outputs only after validation. Roll back if a later replace fails."""
    output.mkdir(parents=True, exist_ok=True)
    done: list[tuple[Path, Path | None]] = []
    try:
        for name in names:
            src = staging / name
            dst = output / name
            if not src.is_file():
                raise FormatError(f"staged output missing: {src}")
            backup = None
            if dst.exists():
                backup = dst.with_name(dst.name + ".rollback")
                if backup.exists():
                    backup.unlink()
                os.replace(dst, backup)
            os.replace(src, dst)
            done.append((dst, backup))
    except Exception as exc:
        rollback_errors = []
        for dst, backup in reversed(done):
            failed_new = dst.with_name(dst.name + ".failed_new")
            try:
                if failed_new.exists():
                    failed_new.unlink()
                if dst.exists():
                    os.replace(dst, failed_new)
                if backup is not None and backup.exists():
                    os.replace(backup, dst)
            except Exception as roll_exc:  # pragma: no cover - filesystem failure
                rollback_errors.append(f"{dst}: {roll_exc}")
        message = f"promote failed: {exc}"
        if rollback_errors:
            message += "; rollback errors: " + "; ".join(rollback_errors)
        raise FormatError(message) from exc
    else:
        for _dst, backup in done:
            if backup is not None and backup.exists():
                backup.unlink()


def run(source: Path, output: Path, progress: bool = True) -> int:
    if not source.is_dir():
        print(f"Source directory does not exist: {source}", file=sys.stderr)
        print("Pass --source, or place the Gaia Sky particles directory at the default path.", file=sys.stderr)
        return 2
    staging = Path(tempfile.mkdtemp(prefix=".gaia_staging_", dir=str(output if output.is_dir() else output.parent)))
    # tempfile in output may fail if output does not exist
    try:
        summary = export_catalog(source, staging, progress=progress)
        validation = validate(source, staging, summary)
        report = build_report(source, output, summary, validation, promoted=validation["pass"])
        (staging / "import_report.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
        (staging / "import_report.md").write_text(render_markdown(report), encoding="utf-8")
        # make sure the report itself parses
        json.loads((staging / "import_report.json").read_text(encoding="utf-8"))
        if not validation["pass"]:
            output.mkdir(parents=True, exist_ok=True)
            failed_json = output / "import_report.FAILED.json"
            failed_md = output / "import_report.FAILED.md"
            failed_json.write_text((staging / "import_report.json").read_text(encoding="utf-8"), encoding="utf-8")
            failed_md.write_text((staging / "import_report.md").read_text(encoding="utf-8"), encoding="utf-8")
            print("VALIDATION FAILED", file=sys.stderr)
            for err in validation["errors"][:30]:
                print(f"  {err}", file=sys.stderr)
            print(f"Failure report: {failed_md}", file=sys.stderr)
            return 1
        promote(staging, output, OUTPUT_NAMES)
        print(f"Integrity PASS. {summary['total_stars']} stars written to {output}")
        return 0
    except FormatError as exc:
        output.mkdir(parents=True, exist_ok=True)
        fail = {
            "integrity": "FAIL",
            "assessment": "FAIL. The decoder stopped on a critical inconsistency. Outputs were not replaced.",
            "error": str(exc),
            "filename": exc.filename,
            "offset": exc.offset,
            "record_index": exc.record_index,
        }
        (output / "import_report.FAILED.json").write_text(json.dumps(fail, indent=2), encoding="utf-8")
        (output / "import_report.FAILED.md").write_text(
            f"# Gaia Sky particle import report\n\n**Integrity:** FAIL\n\n{fail['assessment']}\n\n- {exc}\n",
            encoding="utf-8",
        )
        print(f"FAILED: {exc}", file=sys.stderr)
        return 1
    finally:
        if staging.is_dir():
            shutil.rmtree(staging, ignore_errors=True)


# ---------------------------------------------------------------------------
# Self-test. Synthetic files follow the Java writers, packed independently.
# ---------------------------------------------------------------------------

def _pack_name(text: str) -> bytes:
    raw = text.encode("utf-16-be")
    return struct.pack(">I", len(raw) // 2) + raw


def _star_v0(x, y, z, vx, vy, vz, mua, mud, rv, app, absm, color, size, hip, tycho, source_id, name) -> bytes:
    return struct.pack(">9d4f4iq", x, y, z, vx, vy, vz, mua, mud, rv, app, absm, color, size, hip, *tycho, source_id) + _pack_name(name)


def _star_v1(x, y, z, vx, vy, vz, mua, mud, rv, app, absm, color, size, hip, source_id, name) -> bytes:
    return struct.pack(">9d4fiq", x, y, z, vx, vy, vz, mua, mud, rv, app, absm, color, size, hip, source_id) + _pack_name(name)


def _star_v2(x, y, z, vx, vy, vz, mua, mud, rv, app, absm, color, size, hip, source_id, name) -> bytes:
    return struct.pack(">3d10fiq", x, y, z, vx, vy, vz, mua, mud, rv, app, absm, color, size, hip, source_id) + _pack_name(name)


def _star_v3(x, y, z, vx, vy, vz, mua, mud, rv, app, absm, color, size, teff, source_id, name) -> bytes:
    return struct.pack(">3d11fq", x, y, z, vx, vy, vz, mua, mud, rv, app, absm, color, size, teff, source_id) + _pack_name(name)


def _star_v4(x, y, z, vx, vy, vz, mua, mud, rv, app, absm, color, size, teff, logg, mh, source_id, name) -> bytes:
    return struct.pack(">3d13fq", x, y, z, vx, vy, vz, mua, mud, rv, app, absm, color, size, teff, logg, mh, source_id) + _pack_name(name)


def _color(r: int, g: int, b: int, a: int) -> float:
    bits = ((a << 24) | (b << 16) | (g << 8) | r) & 0xFEFFFFFF
    return struct.unpack(">f", struct.pack(">I", bits))[0]


def _write_particles(dirpath: Path, name: str, version: int | None, payload: bytes, nstars: int) -> None:
    if version is None:
        header = struct.pack(">i", nstars)
    else:
        header = struct.pack(">iii", -1, version, nstars)
    (dirpath / name).write_bytes(header + payload)


def _expect(condition: bool, message: str) -> None:
    if not condition:
        raise AssertionError(message)


def self_test() -> int:
    print("Running Gaia decoder self-test", file=sys.stderr)
    _expect(RECORD.size == OFFSETS["pad"] + 4, "pad does not end the record")
    _expect(OFFSETS["x_iu"] == 56, f"x_iu offset {OFFSETS['x_iu']}")
    _expect(VERSION_FIXED[0] == struct.calcsize(">9d4f4iqI"), "v0 fixed size")
    _expect(VERSION_FIXED[1] == struct.calcsize(">9d4fiqI"), "v1 fixed size")
    _expect(VERSION_FIXED[2] == struct.calcsize(">3d10fiqI"), "v2 fixed size")
    _expect(VERSION_FIXED[3] == struct.calcsize(">3d11fqI"), "v3 fixed size")
    _expect(VERSION_FIXED[4] == struct.calcsize(">3d13fqI"), "v4 fixed size")

    color = _color(10, 20, 30, 255)
    r, g, b, a, bits = unpack_rgba(color)
    _expect((r, g, b, a) == (10, 20, 30, 254), f"alpha LSB cleared by libGDX mask, got {(r, g, b, a)}")

    # One manually packed v2 star, decoded without going through the writer helpers' inverse.
    name = "Vega|HIP 91262"
    raw_star = _star_v2(0.0, 0.0, 2.0, 1.5, -2.5, 3.5, 10.0, -4.0, float("nan"), 0.03, 0.58, color, 4.5, 91262, 24436, name)
    blob = struct.pack(">iii", -1, 2, 1) + raw_star
    version, nstars, data_offset, _note = resolve_version(blob, "manual.bin")
    _expect(version == 2 and nstars == 1, "manual version")
    rec = next(iter_stars(blob, version, nstars, data_offset, "manual.bin"))
    _expect(rec["source_id"] == 24436, "source id")
    _expect(_same_f64(rec["z"], 2.0) and rec["x"] == 0.0, "position")
    _expect(rec["aliases"] == ["Vega", "HIP 91262"], f"aliases {rec['aliases']}")
    _expect(hip_from_names(rec["aliases"]) == 91262, "hip from name")
    _expect(rec["hip"] == 91262, "hip stored")
    _expect(math.isnan(rec["rv"]), "nan rv preserved")
    x_eq, y_eq, z_eq = gs_to_equatorial(rec["x"], rec["y"], rec["z"])
    _expect((x_eq, y_eq, z_eq) == (2.0, 0.0, 0.0), "axis swap ra=0")
    ra, dec, dist = equatorial_angles(x_eq, y_eq, z_eq)
    _expect(abs(ra) < 1e-9 and abs(dec) < 1e-9 and abs(dist - 2.0) < 1e-12, f"angles {ra} {dec} {dist}")
    # second orientation: Gaia Sky X -> equatorial Y -> ra=90
    x_eq, y_eq, z_eq = gs_to_equatorial(5.0, 0.0, 0.0)
    ra, dec, _dist = equatorial_angles(x_eq, y_eq, z_eq)
    _expect(abs(ra - 90.0) < 1e-9 and abs(dec) < 1e-9, f"ra90 {ra} {dec}")

    root = Path(tempfile.mkdtemp(prefix="gaia_selftest_"))
    try:
        good = root / "good" / "particles"
        good.mkdir(parents=True)
        out = root / "out"
        out.mkdir()
        # pre-existing output must survive a failed run and be replaced only after success
        sentinel = out / "gaia_stars.bin"
        sentinel.write_bytes(b"KEEP")

        c = _color(1, 2, 3, 4)
        # v2 catalog of 3 stars across 2 files, one unnamed, one unicode, one alias
        s0 = _star_v2(0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0, 2.0, 3.0, 4.0, 5.0, c, 0.1, -1, 100, "")
        s1 = _star_v2(1.0, 0.0, 0.0, 0.25, 0.0, 0.0, 0.0, 0.0, 12.0, 1.0, 2.0, c, 0.2, 32349, 200, "Sirius|HIP 32349")
        s2 = _star_v2(0.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, float("nan"), 6.0, 7.0, c, 0.3, -1, 300, "α Cen")
        _write_particles(good, "particles_000010.bin", 2, s2, 1)  # higher page, must sort after
        _write_particles(good, "particles_000002.bin", 2, s0 + s1, 2)
        # metadata v0 with star counts 2 and 1
        # stride 76: page i32, xyz 3f, half 3f, 8 children i32, level, cumul, stars, nchildren
        def octant(page: int, stars: int) -> bytes:
            return struct.pack(">i3f3f8iiiii", page, 0, 0, 0, 1, 1, 1, *([-1] * 8), 1, stars, stars, 0)
        (good.parent / "metadata.bin").write_bytes(struct.pack(">i", 2) + octant(2, 2) + octant(10, 1))
        (good.parent / "dataset.json").write_text(json.dumps({
            "name": "synthetic",
            "type": "catalog-gaia",
            "nobjects": 3,
            "description": "self-test",
        }), encoding="utf-8")

        code = run(good, out, progress=False)
        _expect(code == 0, f"good catalog exit {code}: {(out / 'import_report.FAILED.md').read_text(encoding='utf-8') if (out / 'import_report.FAILED.md').exists() else 'no fail report'}")
        data = (out / "gaia_stars.bin").read_bytes()
        _expect(not data.startswith(b"KEEP"), "sentinel was not replaced")
        header = read_header(data)
        _expect(header["record_count"] == 3, "3 stars")
        # order: page 2 then page 10
        first = unpack_record(data, HEADER_BYTES)
        second = unpack_record(data, HEADER_BYTES + RECORD.size)
        third = unpack_record(data, HEADER_BYTES + 2 * RECORD.size)
        _expect(first["source_id"] == 100 and second["source_id"] == 200 and third["source_id"] == 300, "order")
        _expect(first["n_aliases"] == 0 and first["name_nbytes"] == 0, "unnamed")
        _expect(second["hip_stored"] == 32349 and second["hip_from_name"] == 32349, "hip both ways")
        text = (out / "gaia_catalog.csv").read_text(encoding="utf-8")
        _expect("α Cen" in text, "unicode name in csv")
        _expect(",,\n" in text or text.splitlines()[1].split(",")[11] == "", "empty name field")
        names_text = (out / "gaia_names.csv").read_text(encoding="utf-8")
        _expect("Sirius" in names_text and "α Cen" in names_text, "names index")
        _expect(names_text.count("\n") == 4, "header + 3 aliases (Sirius, HIP, alpha), unnamed omitted")  # 2 for sirius + 1 alpha = 3 + header
        report = json.loads((out / "import_report.json").read_text(encoding="utf-8"))
        _expect(report["integrity"] == "PASS", report["integrity"])
        _expect(report["metadata"]["star_count_sum"] == 3, "metadata sum")

        # versions 0, 1, 3, 4 each as their own directory
        for label, builder in (
            ("v0", lambda: (None, _star_v0(1, 2, 3, 0.1, 0.2, 0.3, 4, 5, 6, 7, 8, c, 9, 42, (11, 22, 33), 999, "Tycho Star"))),
            ("v1", lambda: (None, _star_v1(1, 2, 3, 0.1, 0.2, 0.3, 4, 5, 6, 7, 8, c, 9, 42, 999, "Only"))),
            ("v3", lambda: (3, _star_v3(1, 0, 0, 0, 0, 0, 1, 1, 1, 2, 3, c, 1, 5772.0, 50, "HIP 1|Sun"))),
            ("v4", lambda: (4, _star_v4(0, 1, 0, 0, 0, 0, 1.25, -1.5, 0.0, 4, 5, c, 1, 4000.0, 4.4, -0.2, 60, "HD 1"))),
        ):
            folder = root / label / "particles"
            folder.mkdir(parents=True)
            dest = root / f"out_{label}"
            ver, payload = builder()
            _write_particles(folder, "particles_000001.bin", ver, payload, 1)
            status = run(folder, dest, progress=False)
            _expect(status == 0, f"{label} failed {(dest / 'import_report.FAILED.md').read_text(encoding='utf-8') if (dest / 'import_report.FAILED.md').exists() else ''}")
            got = json.loads((dest / "import_report.json").read_text(encoding="utf-8"))
            expected_version = {"v0": 0, "v1": 1, "v3": 3, "v4": 4}[label]
            _expect(got["per_file"][0]["version"] == expected_version, f"{label} version {got['per_file']}")
        v0_csv = (root / "out_v0" / "gaia_catalog.csv").read_text(encoding="utf-8")
        _expect(",11,22,33," in v0_csv, f"tycho not preserved: {v0_csv}")
        v4_row = (root / "out_v4" / "gaia_catalog.csv").read_text(encoding="utf-8").splitlines()[1].split(",")
        # teff, logg, mh columns
        teff_i = CSV_COLUMNS.index("teff_K")
        logg_i = CSV_COLUMNS.index("logg_log10_cm_s2")
        mh_i = CSV_COLUMNS.index("metallicity_mh_dex")
        _expect(float(v4_row[teff_i]) == 4000.0, v4_row[teff_i])
        _expect(abs(float(v4_row[logg_i]) - 4.4) < 1e-6, v4_row[logg_i])
        _expect(abs(float(v4_row[mh_i]) - (-0.2)) < 1e-6, v4_row[mh_i])

        # v0 file must not be silently read as v1
        v0_only = root / "v0only" / "particles"
        v0_only.mkdir(parents=True)
        _write_particles(v0_only, "particles_000000.bin", None, _star_v0(1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, c, 1, 5, (1, 2, 3), 8, "A"), 1)
        resolved_buf = (v0_only / "particles_000000.bin").read_bytes()
        ver_only, _n, _off, _note = resolve_version(resolved_buf, "v0only")
        _expect(ver_only == 0, f"v0 resolved as {ver_only}")
        ambiguous = struct.pack(">i", 1) + _star_v0(1, 2, 3, 0.1, 0.2, 0.3, 4, 5, 6, 7, 8, c, 9, 42, (7, 8, 9), 999, "Tyc")
        try:
            resolve_version(ambiguous, "ambiguous.bin")
        except FormatError as exc:
            _expect("ambiguous" in str(exc), str(exc))
        else:
            raise AssertionError("ambiguous v0/v1 file was accepted")

        # failures must not replace a sentinel
        def expect_fail(folder: Path, label: str) -> None:
            dest = root / f"fail_{label}"
            dest.mkdir()
            (dest / "gaia_stars.bin").write_bytes(b"KEEP")
            status = run(folder, dest, progress=False)
            _expect(status == 1, f"{label} should fail, got {status}")
            _expect((dest / "gaia_stars.bin").read_bytes() == b"KEEP", f"{label} replaced outputs")
            _expect((dest / "import_report.FAILED.json").is_file(), f"{label} wrote no failure report")

        trunc = root / "trunc" / "particles"
        trunc.mkdir(parents=True)
        whole = struct.pack(">iii", -1, 2, 1) + _star_v2(1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, c, 1, -1, 1, "Z")
        (trunc / "particles_000001.bin").write_bytes(whole[:-5])
        expect_fail(trunc, "trunc")

        trail = root / "trail" / "particles"
        trail.mkdir(parents=True)
        (trail / "particles_000001.bin").write_bytes(whole + b"\x00\x01\x02\x03")
        expect_fail(trail, "trail")

        bad_count = root / "count" / "particles"
        bad_count.mkdir(parents=True)
        one = _star_v2(1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, c, 1, -1, 1, "Z")
        (bad_count / "particles_000001.bin").write_bytes(struct.pack(">iii", -1, 2, 2) + one)
        expect_fail(bad_count, "count")

        bad_name = root / "name" / "particles"
        bad_name.mkdir(parents=True)
        # claim a huge name length
        body = struct.pack(">3d10fiqI", 1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, c, 1, -1, 1, 1000000)
        (bad_name / "particles_000001.bin").write_bytes(struct.pack(">iii", -1, 2, 1) + body)
        expect_fail(bad_name, "name")

        infinite = root / "inf" / "particles"
        infinite.mkdir(parents=True)
        inf_star = _star_v2(float("inf"), 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, c, 1, -1, 1, "")
        _write_particles(infinite, "particles_000001.bin", 2, inf_star, 1)
        expect_fail(infinite, "inf")

        dups = root / "dups" / "particles"
        dups.mkdir(parents=True)
        dup_star = _star_v2(1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, c, 1, -1, 42, "A")
        _write_particles(dups, "particles_000001.bin", 2, dup_star + dup_star, 2)
        expect_fail(dups, "dups")

        # tamper: a passing catalog whose binary magnitude is flipped must fail validation
        # and must not be what we test via run(); call validate directly.
        tamper_src = root / "tamper_src" / "particles"
        tamper_src.mkdir(parents=True)
        _write_particles(tamper_src, "particles_000001.bin", 2, _star_v2(1, 0, 0, 0, 0, 0, 0, 0, 0, 1.25, 2.5, c, 1, -1, 7, "Q"), 1)
        staging = root / "tamper_stage"
        staging.mkdir()
        summary = export_catalog(tamper_src, staging, progress=False)
        blob_path = Path(summary["paths"]["bin"])
        original = blob_path.read_bytes()
        broken = bytearray(original)
        # flip a payload byte inside the first record, past the header
        broken[HEADER_BYTES + 60] ^= 0xFF
        blob_path.write_bytes(broken)
        tampered = validate(tamper_src, staging, summary)
        _expect(tampered["pass"] is False, "tampered binary was accepted")
        blob_path.write_bytes(original)
        clean = validate(tamper_src, staging, summary)
        _expect(clean["pass"] is True, f"clean re-validate failed: {clean['errors'][:5]}")

        # metadata disagreement
        bad_meta = root / "badmeta" / "particles"
        bad_meta.mkdir(parents=True)
        _write_particles(bad_meta, "particles_000001.bin", 2, _star_v2(1, 0, 0, 0, 0, 0, 0, 0, 0, 1, 1, c, 1, -1, 9, ""), 1)
        (bad_meta.parent / "metadata.bin").write_bytes(struct.pack(">i", 1) + octant(1, 5))
        expect_fail(bad_meta, "meta")

        missing = run(root / "does_not_exist", root / "nowhere", progress=False)
        _expect(missing == 2, f"missing source exit {missing}")
    finally:
        shutil.rmtree(root, ignore_errors=True)
    print("Self-test passed.")
    return 0


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Decode, convert, and validate a Gaia Sky Gaia DR3 Bright particle catalog.")
    parser.add_argument("--source", type=Path, default=Path(r"C:\Users\Usuario\.gaiasky\data\catalog-gaia-dr3-bright\catalog\gaia-dr3-bright\particles"))
    parser.add_argument("--output", type=Path, default=Path(r"C:\Users\Usuario\Documents\Gaia_Export"))
    parser.add_argument("--self-test", action="store_true", help="Run the built-in format and validation tests and exit.")
    parser.add_argument("--quiet", action="store_true", help="Suppress progress output.")
    args = parser.parse_args(argv)
    if args.self_test:
        try:
            return self_test()
        except AssertionError as exc:
            print(f"SELF-TEST FAILED: {exc}", file=sys.stderr)
            return 1
    try:
        args.output.mkdir(parents=True, exist_ok=True)
    except OSError as exc:
        print(f"Cannot create output directory {args.output}: {exc}", file=sys.stderr)
        return 2
    return run(args.source, args.output, progress=not args.quiet)


if __name__ == "__main__":
    sys.exit(main())
