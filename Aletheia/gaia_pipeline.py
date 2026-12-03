#!/usr/bin/env python3
"""Independent, disk-backed Gaia Sky particle importer and verifier.

No third-party dependencies. Pass 1 translates original particle records into a
canonical source ledger. Pass 2 exports GSBX2/CSV or verifies an existing GSBX2
or legacy 208-byte GSBX v1 export against that ledger.

Important scientific policy: source fields are preserved as observed. Units or
semantics not proven by the particle format remain explicitly qualified in the
manifest rather than being silently asserted.
"""
from __future__ import annotations

import argparse
import base64
import csv
import hashlib
import json
import math
import mmap
import os
import re
import shutil
import logging
import sqlite3
import struct
import sys
import tempfile
import time
import traceback
from dataclasses import dataclass
from pathlib import Path
from typing import BinaryIO, Iterable, Iterator

# ---------------------------------------------------------------------------
# Fixed scientific constants (Gaia Sky internal units; documented in docs)
# ---------------------------------------------------------------------------
IU_TO_M = 1.0e9
IU_TO_KM = 1.0e6
AU_KM = 149597870.7
PC_KM = AU_KM * (648000.0 / math.pi)
IU_TO_PC = IU_TO_KM / PC_KM
JULIAN_YEAR_S = 365.25 * 86400.0
IU_PER_JULIAN_YEAR_TO_KM_S = IU_TO_KM / JULIAN_YEAR_S
NAME_SEPARATOR = "|"
MAX_NAME_UNITS = 8192

# Gaia Sky input record specification. Fixed size includes int32 name length.
SOURCE_FIXED = {0: 116, 1: 104, 2: 80, 3: 80, 4: 88}

# Canonical on-disk ledger: header then framed, byte-exact source records.
CANON_MAGIC = b"GSCAN1\0\0"
CANON_HEADER = struct.Struct("<8sQQ32s")  # magic, record count, payload bytes, payload SHA-256
CANON_FRAME = struct.Struct("<QIIQH2xI")  # global, file, local, source offset, version, raw length

# New GSBX format v2. Header is deliberately fixed and zero-reserved.
GSBX2_MAGIC = b"GSBX2\r\n\x1a"
GSBX2_VERSION = 2
GSBX2_HEADER_BYTES = 512
GSBX2_ENDIAN_MARKER = 0x01020304
GSBX2_RECORD = struct.Struct("<qiiiiiIHHIIQQIQII21d4B4x")
assert GSBX2_RECORD.size == 256, GSBX2_RECORD.size

# Exact, independent validator field map. It intentionally does not use the
# writer's struct unpacking to validate individual values.
GSBX2_MAP = {
    "source_id_raw": (0, "q"), "hip_stored": (8, "i"), "hip_from_name": (12, "i"),
    "tycho0": (16, "i"), "tycho1": (20, "i"), "tycho2": (24, "i"),
    "flags": (28, "I"), "source_version": (32, "H"), "alias_count": (34, "H"),
    "origin_file_index": (36, "I"), "origin_record_index": (40, "I"),
    "source_byte_offset": (44, "Q"), "name_offset": (52, "Q"), "name_nbytes": (60, "I"),
    "source_raw_offset": (64, "Q"), "source_raw_nbytes": (72, "I"), "color_bits": (76, "I"),
    "x_iu": (80, "d"), "y_iu": (88, "d"), "z_iu": (96, "d"),
    "vx_iu_per_year": (104, "d"), "vy_iu_per_year": (112, "d"), "vz_iu_per_year": (120, "d"),
    "mu_alpha_raw": (128, "d"), "mu_delta_raw": (136, "d"), "radvel_raw": (144, "d"),
    "apparent_magnitude": (152, "d"), "absolute_magnitude": (160, "d"), "rendering_size": (168, "d"),
    "teff_K": (176, "d"), "logg_log10_cgs": (184, "d"), "metallicity_dex": (192, "d"),
    "x_equatorial_pc": (200, "d"), "y_equatorial_pc": (208, "d"), "z_equatorial_pc": (216, "d"),
    "vx_equatorial_km_s_julian_year_assumption": (224, "d"),
    "vy_equatorial_km_s_julian_year_assumption": (232, "d"),
    "vz_equatorial_km_s_julian_year_assumption": (240, "d"),
    "color_r": (248, "B"), "color_g": (249, "B"), "color_b": (250, "B"), "color_a": (251, "B"),
}

FLAG_HAS_NAME = 1 << 0
FLAG_HIP_STORED = 1 << 1
FLAG_HIP_FROM_NAME = 1 << 2
FLAG_HAS_TEFF = 1 << 3
FLAG_HAS_LOGG = 1 << 4
FLAG_HAS_MH = 1 << 5
FLAG_HAS_TYCHO = 1 << 6
FLAG_SOURCE_ID_EQUALS_HIP = 1 << 7
FLAG_ZERO_RADVEL_VALUE = 1 << 8  # diagnostic only; NOT a missing-value assertion
FLAG_DISTANCE_25KPC = 1 << 9    # diagnostic only; NOT an error assertion

CSV_COLUMNS = [
    "record_index", "origin_file", "origin_file_index", "origin_record_index", "source_byte_offset",
    "gaiasky_format_version", "gaia_source_id", "source_id_semantics", "hip_stored", "hip_from_name",
    "tycho_id_0", "tycho_id_1", "tycho_id_2", "names", "n_aliases",
    "x_internal_unit", "y_internal_unit", "z_internal_unit",
    "vx_internal_unit_per_year", "vy_internal_unit_per_year", "vz_internal_unit_per_year",
    "mu_alpha_source_value", "mu_delta_source_value", "radial_velocity_source_value",
    "apparent_magnitude_mag", "absolute_magnitude_mag", "color_packed_float_bits_uint32",
    "color_r_u8", "color_g_u8", "color_b_u8", "color_a_u8", "rendering_size_internal_unit",
    "teff_K", "logg_log10_cm_s2", "metallicity_mh_dex",
    "x_equatorial_pc", "y_equatorial_pc", "z_equatorial_pc",
    "vx_equatorial_km_per_s_julian_year_assumption", "vy_equatorial_km_per_s_julian_year_assumption",
    "vz_equatorial_km_per_s_julian_year_assumption",
    "ra_deg_derived", "dec_deg_derived", "distance_pc_derived", "quality_flags_hex",
]
NAMES_COLUMNS = ["record_index", "alias_index", "name", "hip_stored", "hip_from_name", "gaia_source_id"]

class PipelineError(RuntimeError):
    pass


LOGGER = logging.getLogger("gaia_pipeline")


class JsonLineFormatter(logging.Formatter):
    def format(self, record: logging.LogRecord) -> str:
        stamp = time.strftime("%Y-%m-%dT%H:%M:%S", time.gmtime(record.created))
        payload = {"timestamp_utc": f"{stamp}.{int(record.msecs):03d}Z",
                   "level": record.levelname, "event": record.getMessage()}
        fields = getattr(record, "event_fields", None)
        if isinstance(fields, dict):
            payload.update(fields)
        if record.exc_info:
            payload["exception"] = self.formatException(record.exc_info)
        return json.dumps(payload, ensure_ascii=False, default=str, separators=(",", ":"))


def configure_json_logging(path: Path | None) -> None:
    """Configure optional structured JSON Lines logging; no file is created by default."""
    for handler in list(LOGGER.handlers):
        LOGGER.removeHandler(handler)
        handler.close()
    LOGGER.setLevel(logging.INFO)
    LOGGER.propagate = False
    if path is None:
        LOGGER.addHandler(logging.NullHandler())
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    handler = logging.FileHandler(path, mode="a", encoding="utf-8")
    handler.setFormatter(JsonLineFormatter())
    LOGGER.addHandler(handler)


def log_event(event: str, level: int = logging.INFO, **fields) -> None:
    LOGGER.log(level, event, extra={"event_fields": fields})


def sha256_file(path: Path, chunk_size: int = 8 * 1024 * 1024) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        while True:
            b = f.read(chunk_size)
            if not b:
                break
            h.update(b)
    return h.hexdigest()


def sha256_bytes(data: bytes | mmap.mmap) -> str:
    h = hashlib.sha256()
    view = memoryview(data)
    for pos in range(0, len(view), 8 * 1024 * 1024):
        h.update(view[pos:pos + 8 * 1024 * 1024])
    return h.hexdigest()


def peak_rss_mb() -> float | None:
    try:
        import resource
        value=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        # Linux/BSD report KiB; macOS reports bytes.
        return float(value / (1024.0 if sys.platform != "darwin" else (1024.0*1024.0)))
    except (ImportError, AttributeError, OSError):
        return None


def source_files(source: Path) -> list[Path]:
    if not source.is_dir():
        raise PipelineError(f"Source directory does not exist: {source}")
    files = [p for p in source.iterdir() if p.is_file() and p.suffix.lower() == ".bin"
             and p.name.lower().startswith("particles")]
    if not files:
        raise PipelineError(f"No particles*.bin files found in {source}")
    def key(p: Path):
        nums = re.findall(r"\d+", p.stem)
        return (int(nums[-1]) if nums else 2**63 - 1, p.name)
    return sorted(files, key=key)


def _name_id(filename: str) -> int | None:
    nums = re.findall(r"\d+", Path(filename).stem)
    return int(nums[-1]) if nums else None


def _u32(buf, off): return struct.unpack_from(">I", buf, off)[0]
def _i32(buf, off): return struct.unpack_from(">i", buf, off)[0]


def decode_particle_record(buf: bytes | mmap.mmap, offset: int, version: int,
                           filename: str, local_index: int) -> tuple[dict, int]:
    """Source decoder. Reads one on-disk record and returns (record, next offset)."""
    if version not in SOURCE_FIXED:
        raise PipelineError(f"Unsupported source version {version} in {filename}")
    start = offset
    if offset < 0 or offset + SOURCE_FIXED[version] > len(buf):
        raise PipelineError(f"Truncated v{version} fixed record: {filename} record {local_index} offset {offset}")
    pos = offset
    def f64():
        nonlocal pos
        x = struct.unpack_from(">d", buf, pos)[0]; pos += 8; return x
    def f32():
        nonlocal pos
        x = struct.unpack_from(">f", buf, pos)[0]; pos += 4; return x
    def i32():
        nonlocal pos
        x = struct.unpack_from(">i", buf, pos)[0]; pos += 4; return x
    def i64():
        nonlocal pos
        x = struct.unpack_from(">q", buf, pos)[0]; pos += 8; return x

    hip = None
    tycho = None
    teff = logg = mh = None
    if version in (0, 1):
        xyz = (f64(), f64(), f64())
        vel = (f64(), f64(), f64())
        pmrv = (f64(), f64(), f64())
        app, absolute, color, size = f32(), f32(), f32(), f32()
        hip = i32()
        if version == 0:
            tycho = (i32(), i32(), i32())
        sid = i64()
    else:
        xyz = (f64(), f64(), f64())
        nfloat = {2: 10, 3: 11, 4: 13}[version]
        vals_start = pos
        vals = [f32() for _ in range(nfloat)]
        vel = tuple(vals[0:3])
        pmrv = tuple(vals[3:6])
        app, absolute, color, size = vals[6:10]
        if version == 2:
            hip = i32()
            sid = i64()
        elif version == 3:
            teff = vals[10]
            sid = i64()
        else:
            teff, logg, mh = vals[10:13]
            sid = i64()
    name_units = i32()
    if pos - start != SOURCE_FIXED[version]:
        raise PipelineError(f"Internal source decoder size error for v{version}")
    if name_units < 0:
        raise PipelineError(f"Negative UTF-16 code-unit length {name_units} in {filename} record {local_index}")
    if name_units > MAX_NAME_UNITS:
        raise PipelineError(f"UTF-16 name length {name_units} exceeds safety limit {MAX_NAME_UNITS} in {filename} record {local_index}")
    name_nbytes = name_units * 2
    if pos + name_nbytes > len(buf):
        raise PipelineError(f"Truncated name in {filename} record {local_index} at offset {pos}")
    raw_name = bytes(buf[pos:pos + name_nbytes])
    pos += name_nbytes
    try:
        name_text = raw_name.decode("utf-16-be", errors="strict") if raw_name else ""
    except UnicodeDecodeError as exc:
        raise PipelineError(f"Malformed UTF-16BE name in {filename} record {local_index}: {exc}") from exc
    if not all(math.isfinite(v) for v in xyz):
        raise PipelineError(f"Non-finite position in {filename} record {local_index}")
    aliases = [s for s in name_text.split(NAME_SEPARATOR) if s]
    raw_record = bytes(buf[start:pos])
    return ({
        "version": version, "x": xyz[0], "y": xyz[1], "z": xyz[2],
        "vx": vel[0], "vy": vel[1], "vz": vel[2],
        "mu_a": pmrv[0], "mu_d": pmrv[1], "rv": pmrv[2],
        "appmag": app, "absmag": absolute, "color": color,
        "color_bits": int.from_bytes(raw_record_color_bytes(raw_record, version), "big"),
        "size": size, "hip": hip, "tycho": tycho,
        "teff": teff, "logg": logg, "mh": mh, "source_id": sid,
        "name_raw": raw_name, "name_text": name_text, "aliases": aliases,
        "byte_offset": start, "next_offset": pos, "record_in_file": local_index,
        "raw_record": raw_record,
    }, pos)


def raw_record_color_bytes(raw: bytes, version: int) -> bytes:
    # Byte offsets are specified independently of decoded tuple positions.
    offset = 80 if version in (0, 1) else 56
    return raw[offset:offset + 4]


def parse_source_header(buf: bytes | mmap.mmap, filename: str) -> tuple[int, int, int]:
    if len(buf) < 4:
        raise PipelineError(f"Truncated particle header: {filename}")
    token = _i32(buf, 0)
    if token < 0:
        if len(buf) < 12:
            raise PipelineError(f"Truncated annotated particle header: {filename}")
        version = _i32(buf, 4)
        count = _i32(buf, 8)
        if token != -1:
            raise PipelineError(f"Unsupported annotation token {token} in {filename}; specification defines -1")
        if version not in SOURCE_FIXED:
            raise PipelineError(f"Unsupported particle version {version} in {filename}")
        if count < 0:
            raise PipelineError(f"Negative particle count in {filename}")
        return version, count, 12
    return -1, token, 4


def resolve_source_version(buf, filename: str, allow_zero_padding: bool) -> tuple[int, int, int]:
    version, count, data_off = parse_source_header(buf, filename)
    if version >= 0:
        return version, count, data_off
    matches = []
    for candidate in (0, 1):
        off = data_off
        try:
            for i in range(count):
                _, off = decode_particle_record(buf, off, candidate, filename, i)
        except (PipelineError, struct.error, OverflowError):
            continue
        tail = bytes(buf[off:])
        if not tail or (allow_zero_padding and not any(tail)):
            matches.append(candidate)
    if len(matches) != 1:
        why = "ambiguous" if matches else "no exact layout match"
        raise PipelineError(f"Unannotated {filename}: {why} for versions 0/1 (matches={matches}); refusing to guess")
    return matches[0], count, data_off


def discover_metadata(source: Path) -> Path | None:
    for p in (source / "metadata.bin", source.parent / "metadata.bin", source.parent.parent / "metadata.bin"):
        if p.is_file(): return p
    return None


def discover_descriptor(source: Path) -> Path | None:
    for p in (source / "dataset.json", source.parent / "dataset.json", source.parent.parent / "dataset.json", source.parent.parent.parent / "dataset.json"):
        if p.is_file(): return p
    return None


def parse_metadata(path: Path) -> dict:
    raw = path.read_bytes()
    if len(raw) < 4: raise PipelineError(f"metadata too short: {path}")
    token = _i32(raw, 0)
    if token < 0:
        if len(raw) < 12: raise PipelineError("truncated metadata header")
        if _i32(raw, 4) != 1: raise PipelineError("unsupported metadata version")
        version, count, off = 1, _i32(raw, 8), 12
        stride, idfmt, childfmt, idbytes = 112, ">q", ">8q", 8
    else:
        version, count, off = 0, token, 4
        stride, idfmt, childfmt, idbytes = 76, ">i", ">8i", 4
    if count < 0 or off + count * stride != len(raw):
        raise PipelineError(f"metadata length/count mismatch: count={count}, bytes={len(raw)}, expected={off + count * stride}")
    nodes = []
    star_sum = 0
    for n in range(count):
        b = off + n * stride
        page = struct.unpack_from(idfmt, raw, b)[0]
        center = struct.unpack_from(">3f", raw, b + idbytes)
        half = struct.unpack_from(">3f", raw, b + idbytes + 12)
        children = struct.unpack_from(childfmt, raw, b + idbytes + 24)
        tail = struct.unpack_from(">4i", raw, b + stride - 16)
        level, cumulative, nstars, nchildren = tail
        if min(level, cumulative, nstars, nchildren) < 0:
            raise PipelineError(f"negative metadata count/level in octant {page}")
        if cumulative < nstars:
            raise PipelineError(f"metadata cumulative star count smaller than local star count for octant {page}")
        if nchildren != sum(1 for c in children if c >= 0):
            raise PipelineError(f"metadata child count inconsistent for octant {page}")
        if nchildren > 8: raise PipelineError(f"too many children for octant {page}")
        star_sum += nstars
        nodes.append({"page_id": page, "center_iu": list(center), "half_size_iu": list(half),
                      "children": list(children), "level": level, "cumulative_stars": cumulative,
                      "stars": nstars, "children_count": nchildren})
    pages = [n["page_id"] for n in nodes]
    if len(set(pages)) != len(pages): raise PipelineError("duplicate metadata page IDs")
    page_set = set(pages)
    for node in nodes:
        for child in node["children"]:
            if child >= 0 and child not in page_set:
                raise PipelineError(f"metadata child page {child} not present")
    return {"path": str(path), "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw),
            "version": version, "octant_count": count, "star_count_sum": star_sum, "nodes": nodes}


def hip_from_aliases(aliases: list[str]) -> int | None:
    for alias in aliases:
        if alias.startswith("HIP "):
            token = alias[4:].strip()
            try:
                value = int(token)
            except ValueError:
                continue
            if -(2**31) <= value < 2**31:
                return value
    return None


def equatorial_transform(x: float, y: float, z: float) -> tuple[float, float, float]:
    # Official Gaia Sky internal axes: X'=Y, Y'=Z, Z'=X; invert to eq XYZ.
    return z, x, y


def angles_distance(x: float, y: float, z: float) -> tuple[float, float, float]:
    d = math.hypot(x, y, z)
    if d == 0.0: return float("nan"), float("nan"), 0.0
    ra = math.degrees(math.atan2(y, x)) % 360.0
    dec = math.degrees(math.atan2(z, math.hypot(x, y)))
    return ra, dec, d


def derived(rec: dict) -> dict:
    xe, ye, ze = equatorial_transform(rec["x"], rec["y"], rec["z"])
    vxe, vye, vze = equatorial_transform(rec["vx"], rec["vy"], rec["vz"])
    ra, dec, dist_iu = angles_distance(xe, ye, ze)
    return {"x_equatorial_pc": xe * IU_TO_PC, "y_equatorial_pc": ye * IU_TO_PC,
            "z_equatorial_pc": ze * IU_TO_PC,
            "vx_equatorial_km_s": vxe * IU_PER_JULIAN_YEAR_TO_KM_S,
            "vy_equatorial_km_s": vye * IU_PER_JULIAN_YEAR_TO_KM_S,
            "vz_equatorial_km_s": vze * IU_PER_JULIAN_YEAR_TO_KM_S,
            "ra_deg": ra, "dec_deg": dec, "distance_pc": dist_iu * IU_TO_PC}


def quality_flags(rec: dict, d: dict) -> int:
    f = 0
    if rec["name_raw"]: f |= FLAG_HAS_NAME
    if rec["hip"] is not None: f |= FLAG_HIP_STORED
    if hip_from_aliases(rec["aliases"]) is not None: f |= FLAG_HIP_FROM_NAME
    if rec["teff"] is not None: f |= FLAG_HAS_TEFF
    if rec["logg"] is not None: f |= FLAG_HAS_LOGG
    if rec["mh"] is not None: f |= FLAG_HAS_MH
    if rec["tycho"] is not None: f |= FLAG_HAS_TYCHO
    if rec["hip"] is not None and rec["source_id"] == rec["hip"]: f |= FLAG_SOURCE_ID_EQUALS_HIP
    if rec["rv"] == 0.0: f |= FLAG_ZERO_RADVEL_VALUE
    if math.isclose(d["distance_pc"], 25000.0, rel_tol=0.0, abs_tol=1e-7): f |= FLAG_DISTANCE_25KPC
    return f

# ---------------------------------------------------------------------------
# Pass 1: canonical source translation
# ---------------------------------------------------------------------------
class CanonicalWriter:
    def __init__(self, path: Path):
        self.path = path
        self.f = path.open("w+b")
        self.f.write(b"\0" * CANON_HEADER.size)
        self.h = hashlib.sha256()
        self.count = 0
        self.payload_bytes = 0
    def add(self, global_index: int, file_index: int, local_index: int,
            source_offset: int, version: int, raw_record: bytes) -> None:
        frame = CANON_FRAME.pack(global_index, file_index, local_index, source_offset, version, len(raw_record))
        self.f.write(frame); self.f.write(raw_record)
        self.h.update(frame); self.h.update(raw_record)
        self.count += 1; self.payload_bytes += len(frame) + len(raw_record)
    def close(self):
        self.f.seek(0)
        self.f.write(CANON_HEADER.pack(CANON_MAGIC, self.count, self.payload_bytes, self.h.digest()))
        self.f.flush(); os.fsync(self.f.fileno()); self.f.close()


def canonical_records(path: Path) -> Iterator[tuple[int, int, int, int, int, bytes]]:
    with path.open("rb") as f:
        head = f.read(CANON_HEADER.size)
        if len(head) != CANON_HEADER.size: raise PipelineError("Canonical ledger header truncated")
        magic, expected_count, expected_bytes, expected_hash = CANON_HEADER.unpack(head)
        if magic != CANON_MAGIC: raise PipelineError("Bad canonical ledger magic")
        h = hashlib.sha256(); count = 0; total = 0
        while True:
            fr = f.read(CANON_FRAME.size)
            if not fr: break
            if len(fr) != CANON_FRAME.size: raise PipelineError("Truncated canonical frame")
            global_i, file_i, local_i, source_off, version, rawlen = CANON_FRAME.unpack(fr)
            if global_i != count:
                raise PipelineError(f"Canonical global record order mismatch: {global_i} after {count - 1}")
            if version not in SOURCE_FIXED:
                raise PipelineError(f"Canonical ledger contains unsupported source version {version}")
            maximum_raw = SOURCE_FIXED[version] + 2 * MAX_NAME_UNITS
            if rawlen < SOURCE_FIXED[version] or rawlen > maximum_raw:
                raise PipelineError(f"Canonical raw-record length {rawlen} outside permitted bounds for v{version}")
            raw = f.read(rawlen)
            if len(raw) != rawlen: raise PipelineError("Truncated canonical raw record")
            h.update(fr); h.update(raw); count += 1; total += len(fr) + rawlen
            yield global_i, file_i, local_i, source_off, version, raw
        if count != expected_count or total != expected_bytes or h.digest() != expected_hash:
            raise PipelineError("Canonical ledger count/length/SHA-256 mismatch")


def decode_canonical_record(raw: bytes, ver: int, file_i: int, local_i: int,
                            src_off: int, global_i: int) -> dict:
    """Independent reference decoder used only after raw bytes are canonicalized.

    Its declarative layouts and offset-based extraction intentionally differ from
    decode_particle_record's sequential cursor parser.
    """
    layouts = {
        0: {"xyz": 0, "vel": 24, "pmrv": 48, "phot": 72, "hip": 88, "tycho": 92, "sid": 104, "namelen": 112},
        1: {"xyz": 0, "vel": 24, "pmrv": 48, "phot": 72, "hip": 88, "tycho": None, "sid": 92, "namelen": 100},
        2: {"xyz": 0, "vel": 24, "pmrv": 36, "phot": 48, "hip": 64, "tycho": None, "sid": 68, "namelen": 76},
        3: {"xyz": 0, "vel": 24, "pmrv": 36, "phot": 48, "hip": None, "tycho": None, "sid": 68, "namelen": 76},
        4: {"xyz": 0, "vel": 24, "pmrv": 36, "phot": 48, "hip": None, "tycho": None, "sid": 76, "namelen": 84},
    }
    if ver not in layouts: raise PipelineError(f"Canonical decoder doesn't support v{ver}")
    o = layouts[ver]
    xyz = struct.unpack_from(">3d", raw, o["xyz"])
    if ver in (0, 1):
        vel = struct.unpack_from(">3d", raw, o["vel"])
        pmrv = struct.unpack_from(">3d", raw, o["pmrv"])
        phot = struct.unpack_from(">4f", raw, o["phot"])
    else:
        # Version 2-4 store all components after xyz as float32.
        nfloat = {2: 10, 3: 11, 4: 13}[ver]
        fs = struct.unpack_from(">" + "f" * nfloat, raw, 24)
        vel, pmrv, phot = fs[0:3], fs[3:6], fs[6:10]
    hip = struct.unpack_from(">i", raw, o["hip"])[0] if o["hip"] is not None else None
    tycho = struct.unpack_from(">3i", raw, o["tycho"]) if o["tycho"] is not None else None
    sid = struct.unpack_from(">q", raw, o["sid"])[0]
    nunit = struct.unpack_from(">i", raw, o["namelen"])[0]
    if nunit < 0: raise PipelineError("Canonical raw record has negative name length")
    if nunit > MAX_NAME_UNITS: raise PipelineError("Canonical raw record name exceeds configured safety limit")
    name_start = o["namelen"] + 4
    if len(raw) != name_start + nunit * 2: raise PipelineError("Canonical raw-record length mismatch")
    raw_name = raw[name_start:]
    try: text = raw_name.decode("utf-16-be") if raw_name else ""
    except UnicodeDecodeError as e: raise PipelineError(f"Canonical name invalid UTF-16BE: {e}") from e
    alias = [a for a in text.split(NAME_SEPARATOR) if a]
    if ver >= 3:
        fields = struct.unpack_from(">" + "f" * ({3: 11, 4: 13}[ver]), raw, 24)
        teff = fields[10]; logg = fields[11] if ver == 4 else None; mh = fields[12] if ver == 4 else None
    else:
        teff = logg = mh = None
    color_offset = 80 if ver in (0, 1) else 56
    cbytes = raw[color_offset:color_offset + 4]
    cbits = int.from_bytes(cbytes, "big")
    return {"version": ver, "x": xyz[0], "y": xyz[1], "z": xyz[2],
            "vx": float(vel[0]), "vy": float(vel[1]), "vz": float(vel[2]),
            "mu_a": float(pmrv[0]), "mu_d": float(pmrv[1]), "rv": float(pmrv[2]),
            "appmag": float(phot[0]), "absmag": float(phot[1]), "color": float(phot[2]),
            "color_bits": cbits, "size": float(phot[3]), "hip": hip, "tycho": tycho,
            "teff": float(teff) if teff is not None else None,
            "logg": float(logg) if logg is not None else None,
            "mh": float(mh) if mh is not None else None,
            "source_id": sid, "name_raw": raw_name, "name_text": text, "aliases": alias,
            "record_in_file": local_i, "byte_offset": src_off, "global_index": global_i,
            "file_index": file_i, "raw_record": raw}


class DuplicateChecker:
    """Disk-backed exact duplicate-ID check with bounded Python memory."""
    def __init__(self, path: Path):
        self.db = sqlite3.connect(path)
        self.db.execute("PRAGMA journal_mode=OFF")
        self.db.execute("PRAGMA synchronous=OFF")
        self.db.execute("PRAGMA temp_store=FILE")
        self.db.execute("CREATE TABLE ids (id INTEGER PRIMARY KEY)")
        self.duplicates = 0
    def add(self, sid: int):
        try: self.db.execute("INSERT INTO ids(id) VALUES (?)", (sid,))
        except sqlite3.IntegrityError: self.duplicates += 1
    def close(self): self.db.commit(); self.db.close()


class Stats:
    def __init__(self):
        self.fields = {}
        self.counts = {"named": 0, "unnamed": 0, "zero_radial_velocity": 0,
                       "distance_25kpc": 0, "distance_near_11111_pc": 0,
                       "source_id_equals_hip": 0, "source_id_zero": 0,
                       "missing_teff": 0, "missing_logg": 0, "missing_mh": 0}
        self.histograms = {
            "distance_pc": {k:0 for k in ("0-1","1-10","10-100","100-1000","1000-10000","10000-20000","20000-30000",">30000")},
            "apparent_magnitude": {k:0 for k in ("<-5","-5-0","0-5","5-10","10-15","15-20",">=20")},
            "speed_iu_per_year": {k:0 for k in ("0","0-1","1-10","10-100",">=100")},
        }
    def add_field(self, name: str, value):
        s = self.fields.setdefault(name, {"count": 0, "nonfinite": 0, "min": None, "max": None})
        if value is None: s["nonfinite"] += 1; return
        v = float(value)
        if not math.isfinite(v): s["nonfinite"] += 1; return
        s["count"] += 1; s["min"] = v if s["min"] is None else min(s["min"], v)
        s["max"] = v if s["max"] is None else max(s["max"], v)
    def add(self, r: dict, d: dict):
        self.counts["named" if r["name_raw"] else "unnamed"] += 1
        if r["rv"] == 0.0: self.counts["zero_radial_velocity"] += 1
        if math.isclose(d["distance_pc"], 25000.0, rel_tol=0, abs_tol=1e-7): self.counts["distance_25kpc"] += 1
        if math.isclose(d["distance_pc"], 11111.111111, rel_tol=1e-7, abs_tol=1e-6):
            self.counts["distance_near_11111_pc"] += 1
        if r["hip"] is not None and r["hip"] == r["source_id"]: self.counts["source_id_equals_hip"] += 1
        if r["source_id"] == 0: self.counts["source_id_zero"] += 1
        for f in ("teff", "logg", "mh"):
            if r[f] is None: self.counts[f"missing_{f}"] += 1
        for f in ("x", "y", "z", "vx", "vy", "vz", "mu_a", "mu_d", "rv", "appmag", "absmag", "size", "teff", "logg", "mh"):
            self.add_field(f, r[f])
        for f in ("ra_deg", "dec_deg", "distance_pc", "x_equatorial_pc", "y_equatorial_pc", "z_equatorial_pc"):
            self.add_field(f, d[f])
        distance = d["distance_pc"]
        if math.isfinite(distance):
            bucket = ("0-1" if distance < 1 else "1-10" if distance < 10 else
                      "10-100" if distance < 100 else "100-1000" if distance < 1000 else
                      "1000-10000" if distance < 10000 else "10000-20000" if distance < 20000 else
                      "20000-30000" if distance < 30000 else ">30000")
            self.histograms["distance_pc"][bucket] += 1
        mag = r["appmag"]
        if math.isfinite(mag):
            bucket = ("<-5" if mag < -5 else "-5-0" if mag < 0 else "0-5" if mag < 5 else
                      "5-10" if mag < 10 else "10-15" if mag < 15 else "15-20" if mag < 20 else ">=20")
            self.histograms["apparent_magnitude"][bucket] += 1
        speed = math.hypot(r["vx"], r["vy"], r["vz"])
        if math.isfinite(speed):
            bucket = ("0" if speed == 0 else "0-1" if speed < 1 else "1-10" if speed < 10 else
                      "10-100" if speed < 100 else ">=100")
            self.histograms["speed_iu_per_year"][bucket] += 1



def canonical_manifest_digest(manifest: dict) -> str:
    """Stable source-identity digest, independent of temporary paths and timings."""
    stable = json.loads(json.dumps(manifest, sort_keys=True, separators=(",", ":"), default=str))
    stable.pop("pass1_seconds", None)
    stable.pop("pass1_records_per_second", None)
    stable.pop("peak_process_rss_mb", None)
    # Provenance paths remain in the human-facing manifest, but the content
    # identity digest should not change merely because a dataset or work dir
    # was moved to another machine or volume.
    stable.pop("source_directory", None)
    canonical = stable.get("canonical_ledger")
    if isinstance(canonical, dict):
        canonical.pop("path", None)
    metadata = stable.get("metadata")
    if isinstance(metadata, dict):
        metadata.pop("path", None)
    return hashlib.sha256(json.dumps(stable, sort_keys=True, separators=(",", ":"), default=str).encode()).hexdigest()

def translate_source(source: Path, work: Path, allow_zero_padding: bool = False, progress: bool = True) -> dict:
    """PASS 1: source-only translation to canonical ledger and provenance manifest."""
    work.mkdir(parents=True, exist_ok=True)
    ledger = work / "canonical.gsc"
    manifest_path = work / "canonical_manifest.json"
    files = source_files(source)
    metadata_path = discover_metadata(source)
    descriptor_path = discover_descriptor(source)
    metadata = parse_metadata(metadata_path) if metadata_path else None
    source_metadata_snapshots = {}
    if metadata_path is not None:
        meta_raw = metadata_path.read_bytes()
        if metadata is None or hashlib.sha256(meta_raw).hexdigest() != metadata["sha256"]:
            raise PipelineError(f"metadata.bin changed while being read: {metadata_path}")
        source_metadata_snapshots["metadata"] = {
            "filename": metadata_path.name, "bytes": len(meta_raw),
            "sha256": hashlib.sha256(meta_raw).hexdigest(),
            "base64": base64.b64encode(meta_raw).decode("ascii")}
    descriptor_raw = None
    try:
        if descriptor_path is not None:
            descriptor_raw = descriptor_path.read_bytes()
            descriptor = json.loads(descriptor_raw.decode("utf-8"))
            source_metadata_snapshots["dataset_descriptor"] = {
                "filename": descriptor_path.name, "bytes": len(descriptor_raw),
                "sha256": hashlib.sha256(descriptor_raw).hexdigest(),
                "base64": base64.b64encode(descriptor_raw).decode("ascii")}
        else:
            descriptor = None
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as e:
        raise PipelineError(f"Cannot read dataset descriptor {descriptor_path}: {e}") from e
    stats = Stats(); per_file = []; versions = {}; total_input_bytes = 0; global_i = 0
    started = time.perf_counter(); last_progress = started
    estimate_total = (metadata or {}).get("star_count_sum")
    if estimate_total is None and isinstance(descriptor,dict):
        try: estimate_total=int(descriptor.get("nobjects"))
        except (TypeError,ValueError): estimate_total=None
    dup_path = work / "source_ids.sqlite"
    dup_path.unlink(missing_ok=True)
    dup = DuplicateChecker(dup_path)
    cw = CanonicalWriter(ledger)
    try:
        for fi, path in enumerate(files):
            with path.open("rb") as fh:
                size = os.fstat(fh.fileno()).st_size
                if size < 4: raise PipelineError(f"Particle file too short: {path}")
                with mmap.mmap(fh.fileno(), 0, access=mmap.ACCESS_READ) as mm:
                    digest = sha256_bytes(mm)
                    ver, nstars, data_off = resolve_source_version(mm, str(path), allow_zero_padding)
                    off = data_off
                    local_count = 0
                    for ri in range(nstars):
                        rec, next_off = decode_particle_record(mm, off, ver, path.name, ri)
                        d = derived(rec)
                        cw.add(global_i, fi, ri, off, ver, rec["raw_record"])
                        dup.add(rec["source_id"])
                        stats.add(rec, d)
                        off = next_off; local_count += 1; global_i += 1
                        if progress and global_i % 100000 == 0:
                            now = time.perf_counter()
                            if now - last_progress >= 1.0:
                                rate = global_i / max(now - started, 1e-9)
                                eta = max(0.0,(estimate_total-global_i)/rate) if estimate_total and estimate_total>global_i else None
                                eta_text = f", ETA {eta/60.0:.1f} min" if eta is not None else ""
                                print(f"\rPass 1: {global_i:,} records ({rate:,.0f}/s){eta_text}, file {fi+1}/{len(files)}",
                                      end="", file=sys.stderr)
                                last_progress = now
                    trailer = bytes(mm[off:])
                    if trailer and (not allow_zero_padding or any(trailer)):
                        raise PipelineError(f"Unrecognized trailing bytes in {path.name}: {len(trailer)} bytes; nonzero or padding disabled")
                    versions[ver] = versions.get(ver, 0) + 1
                    page = _name_id(path.name)
                    per_file.append({"name": path.name, "page_id_from_filename": page, "bytes": size,
                        "sha256": digest, "version": ver, "declared_records": nstars,
                        "decoded_records": local_count, "header_bytes": data_off,
                        "header_bytes_hex": bytes(mm[:data_off]).hex(),
                        "records_end_offset": off, "trailing_bytes": len(trailer),
                        "trailing_sha256": hashlib.sha256(trailer).hexdigest(),
                        "trailing_classification": "zero-only trailing region; not specified by published particle schema" if trailer else "none"})
                    total_input_bytes += size
                    # Detect source mutation after the mmap snapshot was hashed/read.
                    if path.stat().st_size != size or sha256_file(path) != digest:
                        raise PipelineError(f"Source file changed while being imported: {path}")
        # Verify metadata/descriptor snapshots remained stable across the first pass.
        for metadata_source in (metadata_path, descriptor_path):
            if metadata_source is not None:
                snap = source_metadata_snapshots.get("metadata" if metadata_source == metadata_path else "dataset_descriptor")
                if metadata_source.stat().st_size != snap["bytes"] or sha256_file(metadata_source) != snap["sha256"]:
                    raise PipelineError(f"Source metadata file changed while being imported: {metadata_source}")
    finally:
        dup.close(); cw.close()
    if progress and global_i:
        print(file=sys.stderr)
    meta_warnings = []
    if metadata is None: meta_warnings.append("metadata.bin not found; octree topology and metadata star-count cross-check unavailable")
    if descriptor is None: meta_warnings.append("dataset.json not found; dataset descriptor identity/version cross-check unavailable")
    if any(v >= 3 for v in versions): meta_warnings.append("Source versions 3/4 are implemented from the prior decoder's writer-layout analysis but are not in the current public particle-format page; verify against the exact writer source used for this dataset")
    if metadata:
        if metadata["star_count_sum"] != global_i:
            raise PipelineError(f"metadata star count sum {metadata['star_count_sum']} != particle record total {global_i}")
        page_list = [x["page_id_from_filename"] for x in per_file if x["page_id_from_filename"] is not None]
        file_pages = set(page_list)
        meta_pages = {n["page_id"] for n in metadata["nodes"]}
        missing_from_metadata = sorted(file_pages - meta_pages)
        missing_particle_files = sorted(meta_pages - file_pages)
        if missing_from_metadata: meta_warnings.append(f"Particle file page IDs absent from metadata: {missing_from_metadata[:20]}")
        if missing_particle_files: meta_warnings.append(f"Metadata page IDs without a discovered particle file: {missing_particle_files[:20]}")
        if len(page_list) != len(file_pages): meta_warnings.append("Duplicate numeric page IDs found in particle filenames")
    if descriptor is not None and not isinstance(descriptor, dict):
        meta_warnings.append("dataset.json is not a JSON object; descriptor metadata not interpreted")
    if descriptor and isinstance(descriptor, dict) and "nobjects" in descriptor:
        try: nobj = int(descriptor["nobjects"])
        except (TypeError, ValueError): meta_warnings.append(f"dataset.json nobjects is not an integer: {descriptor['nobjects']!r}")
        else:
            if nobj != global_i: meta_warnings.append(f"dataset.json nobjects={nobj}, decoded={global_i}")
    manifest = {
        "canonical_schema": "GSCAN1", "source_directory": str(source.resolve()),
        "input_files": per_file, "file_count": len(files), "input_bytes": total_input_bytes,
        "record_count": global_i, "versions_by_file": versions,
        "canonical_ledger": {"path": str(ledger), "bytes": ledger.stat().st_size, "sha256": sha256_file(ledger)},
        "metadata": metadata, "dataset_descriptor": descriptor,
        "source_metadata_snapshots": source_metadata_snapshots, "statistics": stats.counts,
        "numeric_ranges": stats.fields, "histograms": stats.histograms, "duplicate_source_ids": dup.duplicates,
        "warnings": meta_warnings,
        "trailing_policy": "Zero-only trailing bytes are recorded with exact length and SHA-256; they are not assumed to be a fixed 84-byte structure. Nonzero trailers are rejected.",
        "science_semantics": {
            "source_id": "Gaia Sky particle-format SourceID slot as specified by Gaia Sky; its interpretation for HIP-only objects must be confirmed from catalog-generation provenance.",
            "position": "Gaia Sky internal Cartesian coordinates, transformed to the documented equatorial axis order; 1 IU = 1e9 m; origin is not asserted.",
            "equatorial_mapping": "(Xeq,Yeq,Zeq)=(Zgs,Xgs,Ygs), documented Gaia Sky axis permutation.",
            "epoch": "Not encoded per record. Gaia DR3 astrometry is associated with J2016.0, but exact epoch/provenance for merged Hipparcos entries must be verified before dynamical propagation.",
            "velocity": "Raw values preserved as IU/year; Julian-year km/s conversion is derived under an explicit 365.25-day assumption.",
            "proper_motion": "Raw source values preserved; particle specification does not fully define alpha-star/cos(dec) convention.",
            "radial_velocity": "Raw source value preserved; zero is retained as zero and not interpreted as missing without upstream provenance.",
            "distance": "Derived Euclidean norm of source Cartesian coordinates, converted to pc; no parallax inversion is performed by this importer.",
            "input_version_scope": "Published current Gaia Sky particle documentation explicitly specifies versions 0, 1 and 2. Versions 3/4 are retained only as supported legacy-code layouts and require writer-source/release evidence before they are considered officially verified.",
            "distance_quality": "Gaia Sky documentation states that negative-parallax stars may receive a default 0.04 mas parallax (25 kpc); individual source-record provenance is still needed to prove that any given 25 kpc position was produced by that rule.",
        },
    }
    elapsed=time.perf_counter()-started
    manifest["pass1_seconds"]=elapsed
    manifest["pass1_records_per_second"]=global_i/elapsed if elapsed else 0.0
    manifest["peak_process_rss_mb"]=peak_rss_mb()
    manifest_path.write_text(json.dumps(manifest, indent=2, allow_nan=False), encoding="utf-8")
    return {"ledger": ledger, "manifest_path": manifest_path, "manifest": manifest,
            "manifest_sha256": sha256_file(manifest_path), "seconds": 0.0}

# ---------------------------------------------------------------------------
# Pass 2 export serialization
# ---------------------------------------------------------------------------
def _f(value):
    if value is None: return ""
    if isinstance(value, float) and not math.isfinite(value): return repr(value)
    return repr(float(value))

def expected_values(r: dict, name_off: int, raw_off: int, d: dict | None = None) -> dict:
    d = d or derived(r)
    hipname = hip_from_aliases(r["aliases"])
    if len(r["aliases"]) > 65535:
        raise PipelineError("Alias count exceeds the GSBX2 uint16 field width")
    flags = quality_flags(r, d)
    ty = r["tycho"] or (0, 0, 0)
    return {"source_id_raw": r["source_id"], "hip_stored": -1 if r["hip"] is None else r["hip"],
        "hip_from_name": -1 if hipname is None else hipname, "tycho0": ty[0], "tycho1": ty[1], "tycho2": ty[2],
        "flags": flags, "source_version": r["version"], "alias_count": len(r["aliases"]),
        "origin_file_index": r["file_index"], "origin_record_index": r["record_in_file"],
        "source_byte_offset": r["byte_offset"], "name_offset": name_off, "name_nbytes": len(r["name_raw"]),
        "source_raw_offset": raw_off, "source_raw_nbytes": len(r["raw_record"]), "color_bits": r["color_bits"],
        "numeric": [r["x"], r["y"], r["z"], r["vx"], r["vy"], r["vz"], r["mu_a"], r["mu_d"], r["rv"],
                    r["appmag"], r["absmag"], r["size"],
                    float("nan") if r["teff"] is None else r["teff"],
                    float("nan") if r["logg"] is None else r["logg"],
                    float("nan") if r["mh"] is None else r["mh"],
                    d["x_equatorial_pc"], d["y_equatorial_pc"], d["z_equatorial_pc"],
                    d["vx_equatorial_km_s"], d["vy_equatorial_km_s"], d["vz_equatorial_km_s"]],
        "rgba": [(r["color_bits"] >> s) & 255 for s in (0, 8, 16, 24)]}


def pack_gsbx2(v: dict) -> bytes:
    return GSBX2_RECORD.pack(v["source_id_raw"], v["hip_stored"], v["hip_from_name"],
        v["tycho0"], v["tycho1"], v["tycho2"], v["flags"], v["source_version"], v["alias_count"],
        v["origin_file_index"], v["origin_record_index"], v["source_byte_offset"], v["name_offset"],
        v["name_nbytes"], v["source_raw_offset"], v["source_raw_nbytes"], v["color_bits"],
        *v["numeric"], *v["rgba"])


def make_csv_row(r: dict, d: dict, global_i: int, file_name: str, file_i: int) -> list[str]:
    hipn = hip_from_aliases(r["aliases"])
    ty = r["tycho"] or (None, None, None)
    # The CSV keeps the historical gaia_source_id field name but states the
    # source-slot qualification explicitly rather than asserting Gaia DR3 for all entries.
    return [str(global_i), file_name, str(file_i), str(r["record_in_file"]), str(r["byte_offset"]),
        str(r["version"]), str(r["source_id"]), "Gaia Sky SourceID slot; HIP-only provenance not independently certified",
        "" if r["hip"] is None else str(r["hip"]), "" if hipn is None else str(hipn),
        *("" if x is None else str(x) for x in ty), r["name_text"], str(len(r["aliases"])),
        *(_f(r[k]) for k in ("x", "y", "z", "vx", "vy", "vz", "mu_a", "mu_d", "rv", "appmag", "absmag")),
        str(r["color_bits"]), *(str((r["color_bits"] >> s) & 255) for s in (0, 8, 16, 24)),
        _f(r["size"]), _f(r["teff"]), _f(r["logg"]), _f(r["mh"]),
        *(_f(d[k]) for k in ("x_equatorial_pc", "y_equatorial_pc", "z_equatorial_pc",
           "vx_equatorial_km_s", "vy_equatorial_km_s", "vz_equatorial_km_s", "ra_deg", "dec_deg", "distance_pc")),
        f"0x{quality_flags(r,d):08x}"]


def make_names_rows(r: dict, global_i: int) -> Iterable[list[str]]:
    hipn = hip_from_aliases(r["aliases"])
    for ai, alias in enumerate(r["aliases"]):
        yield [str(global_i), str(ai), alias, "" if r["hip"] is None else str(r["hip"]),
               "" if hipn is None else str(hipn), str(r["source_id"])]


def _write_gsbx2_header(path: Path, count: int, sizes: dict, hashes: dict, manifest_hash: str):
    h = bytearray(GSBX2_HEADER_BYTES)
    struct.pack_into("<8sIIII", h, 0, GSBX2_MAGIC, GSBX2_VERSION, GSBX2_HEADER_BYTES,
                     GSBX2_ENDIAN_MARKER, 0x3)  # names + exact source record section
    struct.pack_into("<II", h, 24, GSBX2_RECORD.size, 0)
    rec_off = GSBX2_HEADER_BYTES
    rec_size = count * GSBX2_RECORD.size
    names_off = rec_off + rec_size
    raw_off = names_off + sizes["names"]
    file_size = raw_off + sizes["raw"]
    struct.pack_into("<QQQQQQQ", h, 32, count, rec_off, rec_size, names_off, sizes["names"], raw_off, sizes["raw"])
    struct.pack_into("<Q", h, 88, file_size)
    h[96:128] = bytes.fromhex(hashes["records"])
    h[128:160] = bytes.fromhex(hashes["names"])
    h[160:192] = bytes.fromhex(hashes["raw"])
    h[192:224] = bytes.fromhex(manifest_hash)
    # Semantic codes: coordinates 1=Gaia Sky equatorial Cartesian axis order; 0=epoch unspecified;
    # position units 1=Gaia Sky IU; velocity source units 1=IU/year; pm/radvel 0=source-native.
    struct.pack_into("<IIIIII", h, 224, 1, 0, 1, 1, 0, 0)
    struct.pack_into("<5d", h, 248, 0.0, IU_TO_M, IU_TO_PC, JULIAN_YEAR_S, IU_PER_JULIAN_YEAR_TO_KM_S)
    h[288:320] = b"Gaia Sky equatorial Cartesian"[:32].ljust(32, b"\0")
    h[320:384] = b"Raw proper motion/radial-velocity units retain source semantics; see manifest."[:64].ljust(64,b"\0")
    path.write_bytes(h)


def export_gsbx2(ledger: Path, manifest_hash: str, manifest: dict, stage: Path, progress: bool = True) -> dict:
    started=time.perf_counter(); last_progress=started
    stage.mkdir(parents=True, exist_ok=True)
    rec_tmp, name_tmp, raw_tmp = (stage / "records.part", stage / "names.part", stage / "source_records.part")
    rec_h = hashlib.sha256(); name_h = hashlib.sha256(); raw_h = hashlib.sha256()
    count = 0; name_cursor = 0; raw_cursor = 0
    csv_path, names_path = stage / "gaia_catalog.csv", stage / "gaia_names.csv"
    file_names = [x["name"] for x in manifest["input_files"]]
    with rec_tmp.open("wb") as rf, name_tmp.open("wb") as nf, raw_tmp.open("wb") as sf, \
            csv_path.open("w", encoding="utf-8", newline="") as cf, names_path.open("w", encoding="utf-8", newline="") as ncf:
        cw = csv.writer(cf, lineterminator="\n"); nw = csv.writer(ncf, lineterminator="\n")
        cw.writerow(CSV_COLUMNS); nw.writerow(NAMES_COLUMNS)
        for gi, fi, li, so, ver, raw in canonical_records(ledger):
            r = decode_canonical_record(raw, ver, fi, li, so, gi)
            if gi != count: raise PipelineError("Canonical global order discontinuity")
            d = derived(r); v = expected_values(r, name_cursor, raw_cursor, d)
            packed = pack_gsbx2(v)
            rf.write(packed); rec_h.update(packed)
            if r["name_raw"]: nf.write(r["name_raw"]); name_h.update(r["name_raw"]); name_cursor += len(r["name_raw"])
            sf.write(raw); raw_h.update(raw); raw_cursor += len(raw)
            cw.writerow(make_csv_row(r,d,gi,file_names[fi],fi))
            nw.writerows(make_names_rows(r,gi))
            count += 1
            if progress and count % 200000 == 0:
                now=time.perf_counter()
                if now-last_progress>=1.0:
                    rate=count/max(now-started,1e-9); eta=max(0,(manifest["record_count"]-count)/rate)
                    print(f"\rPass 2 export: {count:,}/{manifest['record_count']:,} ({rate:,.0f}/s), ETA {eta/60:.1f} min",end="",file=sys.stderr)
                    last_progress=now
    sizes = {"records": rec_tmp.stat().st_size, "names": name_tmp.stat().st_size, "raw": raw_tmp.stat().st_size}
    hashes = {"records": rec_h.hexdigest(), "names": name_h.hexdigest(), "raw": raw_h.hexdigest()}
    bin_path = stage / "gaia_stars.bin"
    _write_gsbx2_header(bin_path, count, sizes, hashes, manifest_hash)
    with bin_path.open("ab") as out:
        for p in (rec_tmp, name_tmp, raw_tmp):
            with p.open("rb") as src: shutil.copyfileobj(src, out, length=8*1024*1024)
        out.flush(); os.fsync(out.fileno())
    for p in (rec_tmp,name_tmp,raw_tmp): p.unlink()
    if progress and count: print(file=sys.stderr)
    elapsed=time.perf_counter()-started
    return {"record_count": count, "record_size": GSBX2_RECORD.size, "header_size": GSBX2_HEADER_BYTES,
            "section_sizes": sizes, "section_sha256": hashes,
            "binary_sha256": sha256_file(bin_path), "csv_sha256": sha256_file(csv_path),
            "export_seconds": elapsed, "export_records_per_second": count/elapsed if elapsed else 0.0,
            "peak_process_rss_mb": peak_rss_mb(),
            "binary_bytes": bin_path.stat().st_size, "csv_bytes": csv_path.stat().st_size,
            "names_csv_bytes": names_path.stat().st_size,
            "names_csv_sha256": sha256_file(names_path),
            "files": [bin_path.name,csv_path.name,names_path.name]}

# ---------------------------------------------------------------------------
# Independent validation of GSBX2 and CSV
# ---------------------------------------------------------------------------
def _read_gsbx2_header(f: BinaryIO, filesize: int) -> dict:
    h = f.read(GSBX2_HEADER_BYTES)
    if len(h) != GSBX2_HEADER_BYTES: raise PipelineError("GSBX2 header truncated")
    if h[:8] != GSBX2_MAGIC: raise PipelineError("Bad GSBX2 magic")
    ver, hs, endian, flags = struct.unpack_from("<IIII", h, 8)
    if (ver,hs,endian) != (2,512,GSBX2_ENDIAN_MARKER): raise PipelineError("Unsupported GSBX2 header/version/endian")
    if flags != 3: raise PipelineError("Unexpected GSBX2 mandatory flags")
    recbytes, reserved = struct.unpack_from("<II", h, 24)
    if recbytes != 256 or reserved != 0: raise PipelineError("Invalid GSBX2 record size/reserved field")
    count, ro, rs, no, ns, so, ss, fs = struct.unpack_from("<QQQQQQQQ", h, 32)
    if rs != count * recbytes or ro != 512 or no != ro + rs or so != no + ns or fs != so + ss or fs != filesize:
        raise PipelineError("GSBX2 section offsets/sizes/file length inconsistent")
    if h[384:] != bytes(GSBX2_HEADER_BYTES - 384): raise PipelineError("Non-zero GSBX2 reserved header bytes")
    coord, epoch, posunit, velunit, pmunit, rvunit = struct.unpack_from("<IIIIII", h,224)
    if (coord,epoch,posunit,velunit,pmunit,rvunit) != (1,0,1,1,0,0):
        raise PipelineError("Unsupported/altered GSBX2 semantic metadata codes")
    constants = struct.unpack_from("<5d", h,248)
    expected_constants = (0.0,IU_TO_M,IU_TO_PC,JULIAN_YEAR_S,IU_PER_JULIAN_YEAR_TO_KM_S)
    if any(struct.pack("<d",a) != struct.pack("<d",b) for a,b in zip(constants,expected_constants)):
        raise PipelineError("GSBX2 conversion constants changed")
    if h[288:320] != b"Gaia Sky equatorial Cartesian"[:32].ljust(32,b"\0"):
        raise PipelineError("GSBX2 coordinate/epoch descriptor changed")
    if h[320:384] != b"Raw proper motion/radial-velocity units retain source semantics; see manifest."[:64].ljust(64,b"\0"):
        raise PipelineError("GSBX2 physical-semantics descriptor changed")
    return {"count":count,"record_offset":ro,"record_size":rs,"names_offset":no,"names_size":ns,
            "raw_offset":so,"raw_size":ss,"file_size":fs,"records_hash":h[96:128].hex(),
            "names_hash":h[128:160].hex(),"raw_hash":h[160:192].hex(),"manifest_hash":h[192:224].hex()}


def _unpack_independent_record(blob: bytes) -> dict:
    if len(blob) != 256: raise PipelineError("Wrong GSBX2 record length")
    out = {k: struct.unpack_from("<" + fmt, blob, off)[0] for k,(off,fmt) in GSBX2_MAP.items()}
    out["reserved_ok"] = blob[252:256] == b"\0\0\0\0"
    out["numeric"] = [struct.unpack_from("<d",blob,80+8*i)[0] for i in range(21)]
    out["rgba"] = list(blob[248:252])
    return out


def _expected_reference_record(r: dict, name_off: int, raw_off: int) -> dict:
    # Independently recompute transformations using explicit scalar equations,
    # not the exporter's derived() or pack_gsbx2().
    xx, yy, zz = r["z"], r["x"], r["y"]
    vv0, vv1, vv2 = r["vz"], r["vx"], r["vy"]
    dist = math.hypot(xx,yy,zz)
    ra = float("nan") if dist == 0 else math.degrees(math.atan2(yy,xx)) % 360.0
    dec = float("nan") if dist == 0 else math.degrees(math.atan2(zz,math.hypot(xx,yy)))
    pc_per_iu = (1.0e6 / (149597870.7 * (648000.0 / math.pi)))
    km_s_per_iu_year = 1.0e6 / (365.25 * 86400.0)
    hname = None
    for a in r["aliases"]:
        if a.startswith("HIP "):
            try: hname = int(a[4:].strip()); break
            except ValueError: pass
    ty = r["tycho"] or (0,0,0)
    f = 0
    if r["name_raw"]: f |= 1
    if r["hip"] is not None: f |= 2
    if hname is not None: f |= 4
    if r["teff"] is not None: f |= 8
    if r["logg"] is not None: f |= 16
    if r["mh"] is not None: f |= 32
    if r["tycho"] is not None: f |= 64
    if r["hip"] is not None and r["source_id"] == r["hip"]: f |= 128
    if r["rv"] == 0.0: f |= 256
    if math.isclose(dist*pc_per_iu,25000.0,rel_tol=0,abs_tol=1e-7): f |= 512
    return {"source_id_raw":r["source_id"],"hip_stored":-1 if r["hip"] is None else r["hip"],
        "hip_from_name":-1 if hname is None else hname,"tycho0":ty[0],"tycho1":ty[1],"tycho2":ty[2],
        "flags":f,"source_version":r["version"],"alias_count":len(r["aliases"]),
        "origin_file_index":r["file_index"],"origin_record_index":r["record_in_file"],
        "source_byte_offset":r["byte_offset"],"name_offset":name_off,"name_nbytes":len(r["name_raw"]),
        "source_raw_offset":raw_off,"source_raw_nbytes":len(r["raw_record"]),"color_bits":r["color_bits"],
        "numeric":[r["x"],r["y"],r["z"],r["vx"],r["vy"],r["vz"],r["mu_a"],r["mu_d"],r["rv"],
          r["appmag"],r["absmag"],r["size"],float("nan") if r["teff"] is None else r["teff"],
          float("nan") if r["logg"] is None else r["logg"],float("nan") if r["mh"] is None else r["mh"],
          xx*pc_per_iu,yy*pc_per_iu,zz*pc_per_iu,vv0*km_s_per_iu_year,vv1*km_s_per_iu_year,vv2*km_s_per_iu_year],
        "rgba":[(r["color_bits"]>>s)&255 for s in (0,8,16,24)]}


def _same_float(a: float, b: float) -> bool:
    # Exact IEEE-754 representation comparison, including signed zero and NaN payloads.
    return struct.pack("<d", a) == struct.pack("<d", b)


def expected_csv_reference(r: dict, global_i: int, file_name: str, fi: int) -> list[str]:
    # Separate field map and independent scalar conversion from CSV exporter.
    a,b,c = r["z"],r["x"],r["y"]
    rad = math.hypot(a,b,c)
    pc = 1.0e6/(149597870.7*(648000.0/math.pi))
    ky = 1.0e6/(365.25*86400.0)
    ra = float("nan") if rad==0 else math.degrees(math.atan2(b,a))%360
    dec = float("nan") if rad==0 else math.degrees(math.atan2(c,math.hypot(a,b)))
    hipname = None
    for n in r["aliases"]:
        if n.startswith("HIP "):
            try: hipname=int(n[4:].strip()); break
            except ValueError: continue
    color = r["color_bits"]
    vals = [str(global_i),file_name,str(fi),str(r["record_in_file"]),str(r["byte_offset"]),str(r["version"]),
      str(r["source_id"]),"Gaia Sky SourceID slot; HIP-only provenance not independently certified",
      "" if r["hip"] is None else str(r["hip"]),"" if hipname is None else str(hipname),
      *("" if q is None else str(q) for q in (r["tycho"] or (None,None,None))),r["name_text"],str(len(r["aliases"]))]
    vals += [repr(float(r[k])) for k in ("x","y","z","vx","vy","vz","mu_a","mu_d","rv","appmag","absmag")]
    vals += [str(color)] + [str((color>>s)&255) for s in (0,8,16,24)]
    vals += [repr(float(r["size"])),_f(r["teff"]),_f(r["logg"]),_f(r["mh"])]
    vals += [repr(float(q)) for q in (a*pc,b*pc,c*pc,r["vz"]*ky,r["vx"]*ky,r["vy"]*ky,ra,dec,rad*pc)]
    flags = 0
    if r["name_raw"]:flags|=1
    if r["hip"] is not None:flags|=2
    if hipname is not None:flags|=4
    if r["teff"] is not None:flags|=8
    if r["logg"] is not None:flags|=16
    if r["mh"] is not None:flags|=32
    if r["tycho"] is not None:flags|=64
    if r["hip"] is not None and r["source_id"]==r["hip"]:flags|=128
    if r["rv"]==0:flags|=256
    if math.isclose(rad*pc,25000,rel_tol=0,abs_tol=1e-7):flags|=512
    vals += [f"0x{flags:08x}"]
    return vals


def verify_gsbx2(ledger: Path, manifest: dict, binary: Path, csv_path: Path, names_path: Path,
                 report_path: Path | None = None, progress: bool = True,
                 error_log_path: Path | None = None) -> dict:
    t0=time.perf_counter(); errors=[]; checks=[]; last_progress=t0; failure_count=0
    error_fh = None
    if error_log_path is not None:
        error_log_path.parent.mkdir(parents=True, exist_ok=True)
        error_fh = error_log_path.open("w", encoding="utf-8")
    def add(name, ok, detail=""):
        nonlocal failure_count
        if len(checks) < 10000:
            checks.append({"name":name,"pass":bool(ok),"detail":str(detail)})
        if not ok:
            failure_count += 1
            message = f"{name}: {detail}"
            if len(errors) < 10000: errors.append(message)
            if error_fh is not None:
                error_fh.write(json.dumps({"check":name,"detail":str(detail)}, ensure_ascii=False) + "\n")
    if not all(p.is_file() for p in (binary,csv_path,names_path)):
        add("artifacts present", False, "One or more export artifacts are missing")
        if error_fh is not None: error_fh.close()
        return {"pass":False,"checks":checks,"errors":errors,"error_count":failure_count,
                "errors_truncated":False,"seconds":time.perf_counter()-t0}
    filesize=binary.stat().st_size
    with binary.open("rb") as bf, csv_path.open("r",encoding="utf-8",newline="") as cf, names_path.open("r",encoding="utf-8",newline="") as nf:
        try: h=_read_gsbx2_header(bf,filesize); add("header",True,"all mandatory fields and reserved bytes valid")
        except PipelineError as e:
            add("header",False,e)
            if error_fh is not None: error_fh.close()
            result={"pass":False,"checks":checks,"errors":errors,"error_count":failure_count,
                    "errors_truncated":False,"seconds":time.perf_counter()-t0}
            if report_path: report_path.write_text(json.dumps(result,indent=2),encoding="utf-8")
            return result
        add("record count",h["count"]==manifest["record_count"],f"{h['count']} vs {manifest['record_count']}")
        add("canonical manifest digest",h["manifest_hash"]==canonical_manifest_digest(manifest),"source manifest linkage")
        csvr=csv.reader(cf); namesr=csv.reader(nf)
        add("CSV header",next(csvr,None)==CSV_COLUMNS,"exact column list")
        add("names CSV header",next(namesr,None)==NAMES_COLUMNS,"exact column list")
        raw_source_offset=0; name_offset=0; count=0; rec_hash=hashlib.sha256(); name_hash=hashlib.sha256(); raw_hash=hashlib.sha256()
        pending_name=next(namesr,None)
        files=manifest["input_files"]
        for gi,fi,li,so,ver,raw in canonical_records(ledger):
            if count>=h["count"]:
                add(f"record {gi}",False,"binary has fewer/more records than canonical"); break
            r=decode_canonical_record(raw,ver,fi,li,so,gi)
            d=derived(r)
            blob=bf.read(256)
            if len(blob)!=256:
                add(f"record {gi}",False,"truncated record bytes"); break
            rec_hash.update(blob)
            expected=_expected_reference_record(r,name_offset,raw_source_offset)
            actual=_unpack_independent_record(blob)
            if not actual["reserved_ok"]:
                add(f"record {gi} reserved bytes",False,"must be four zero bytes")
            numeric_names = ["x_iu","y_iu","z_iu","vx_iu_per_year","vy_iu_per_year","vz_iu_per_year",
                "mu_alpha_raw","mu_delta_raw","radvel_raw","apparent_magnitude","absolute_magnitude","rendering_size",
                "teff_K","logg_log10_cgs","metallicity_dex","x_equatorial_pc","y_equatorial_pc","z_equatorial_pc",
                "vx_equatorial_km_s_julian_year_assumption","vy_equatorial_km_s_julian_year_assumption",
                "vz_equatorial_km_s_julian_year_assumption"]
            for j,nm in enumerate(numeric_names): expected[nm] = expected["numeric"][j]
            for nm, value in zip(("color_r","color_g","color_b","color_a"), expected["rgba"]): expected[nm] = value
            if actual is not None:
                for key in GSBX2_MAP:
                    a,b=actual[key],expected[key]
                    if isinstance(a,float): ok=_same_float(a,float(b))
                    else: ok=a==b
                    if not ok:
                        add(f"record {gi} field {key}",False,f"actual={a!r}, expected={b!r}")
                for j,(a,b) in enumerate(zip(actual["numeric"],expected["numeric"])):
                    if not _same_float(a,float(b)): add(f"record {gi} numeric[{j}]",False,f"actual={a!r}, expected={b!r}")
                if actual["rgba"]!=expected["rgba"]: add(f"record {gi} RGBA",False,"channel mismatch")
                if actual["name_offset"] != name_offset or actual["name_nbytes"] != len(r["name_raw"]):
                    add(f"record {gi} name reference",False,"offset/length incorrect")
            if r["name_raw"]:
                pos=h["names_offset"]+name_offset
                bf.seek(pos); got=bf.read(len(r["name_raw"]))
                if got!=r["name_raw"]: add(f"record {gi} name bytes",False,"UTF-16BE source bytes differ")
                name_hash.update(got); name_offset+=len(r["name_raw"])
            if actual["source_raw_offset"]!=raw_source_offset or actual["source_raw_nbytes"]!=len(raw):
                add(f"record {gi} raw source reference",False,"offset/length incorrect")
            bf.seek(h["raw_offset"]+raw_source_offset); gotraw=bf.read(len(raw))
            if gotraw!=raw: add(f"record {gi} raw source bytes",False,"not byte-identical to canonical source")
            raw_hash.update(gotraw); raw_source_offset+=len(raw)
            # All CSV fields independently reconstructed from canonical source.
            try: row=next(csvr)
            except StopIteration: row=None
            expected_row=expected_csv_reference(r,gi,files[fi]["name"],fi)
            if row!=expected_row:
                add(f"CSV row {gi}",False,_first_difference(row,expected_row))
            # Every alias row, in order, including metadata fields.
            for ai,alias in enumerate(r["aliases"]):
                expected_name=[str(gi),str(ai),alias,"" if r["hip"] is None else str(r["hip"]),
                               "" if hip_from_aliases(r["aliases"]) is None else str(hip_from_aliases(r["aliases"])),str(r["source_id"])]
                if pending_name != expected_name:
                    add(f"names CSV record {gi} alias {ai}",False,f"actual={pending_name!r}; expected={expected_name!r}")
                pending_name=next(namesr,None)
            count+=1
            if progress and count % 200000 == 0:
                now=time.perf_counter()
                if now-last_progress>=1.0:
                    rate=count/max(now-t0,1e-9); eta=max(0,(manifest["record_count"]-count)/rate)
                    print(f"\rPass 2 verify: {count:,}/{manifest['record_count']:,} ({rate:,.0f}/s), ETA {eta/60:.1f} min",end="",file=sys.stderr)
                    last_progress=now
            # keep binary cursor aligned despite random seeks above
            bf.seek(h["record_offset"] + count*256)
        # Validate counts and exact end of all streams.
        add("canonical records consumed",count==manifest["record_count"],f"{count} vs {manifest['record_count']}")
        extra_csv=sum(1 for _ in csvr)
        add("no extra CSV rows",extra_csv==0,f"{extra_csv} extra rows")
        extra_names=(1 if pending_name is not None else 0)+sum(1 for _ in namesr)
        add("no extra name rows",extra_names==0,f"{extra_names} extra rows")
        add("record-section SHA-256",rec_hash.hexdigest()==h["records_hash"],rec_hash.hexdigest())
        add("name-section SHA-256",name_hash.hexdigest()==h["names_hash"],name_hash.hexdigest())
        add("raw-source-section SHA-256",raw_hash.hexdigest()==h["raw_hash"],raw_hash.hexdigest())
        add("record-section byte size",h["record_size"]==count*256,"exact fixed record extent")
        add("name-section byte size",name_offset==h["names_size"],f"{name_offset} vs {h['names_size']}")
        add("raw-section byte size",raw_source_offset==h["raw_size"],f"{raw_source_offset} vs {h['raw_size']}")
        add("binary exact EOF",h["file_size"]==filesize,"no unaccounted trailing bytes")
    if progress and count: print(file=sys.stderr)
    if error_fh is not None: error_fh.close()
    result={"pass":failure_count==0,"scope":"SOURCE_TO_EXPORT_BYTE_AND_FIELD_VERIFICATION_ONLY",
            "scientific_validation":"NOT_PERFORMED","scientific_certification":"NOT_CERTIFIED",
            "checks":checks,"errors":errors,"error_count":failure_count,
            "errors_truncated":failure_count>len(errors),"error_log":str(error_log_path) if error_log_path else None,
            "seconds":time.perf_counter()-t0,"records":count}
    if report_path:
        report_path.write_text(json.dumps(result,indent=2),encoding="utf-8")
    return result


def _first_difference(actual, expected):
    if actual is None:return "row missing"
    if len(actual)!=len(expected):return f"column count {len(actual)} vs {len(expected)}"
    for i,(a,b) in enumerate(zip(actual,expected)):
        if a!=b:return f"column {CSV_COLUMNS[i] if i<len(CSV_COLUMNS) else i}: actual={a!r}, expected={b!r}"
    return "unknown row mismatch"

# ---------------------------------------------------------------------------
# Legacy 208-byte GSBX v1 reader and verifier / migration path
# ---------------------------------------------------------------------------
LEGACY_FIELDS = [
    ("source_id","q"),("hip_stored","i"),("hip_from_name","i"),("tycho0","i"),("tycho1","i"),("tycho2","i"),
    ("flags","I"),("gs_version","H"),("n_aliases","H"),("origin_file_index","I"),("origin_record_index","I"),
    ("name_offset","I"),("name_nbytes","I"),("color_bits","I"),
    ("x_iu","d"),("y_iu","d"),("z_iu","d"),("vx_iu_per_yr","d"),("vy_iu_per_yr","d"),("vz_iu_per_yr","d"),
    ("mu_alpha","d"),("mu_delta","d"),("radvel","d"),("appmag","f"),("absmag","f"),("size","f"),
    ("teff","f"),("logg","f"),("mh","f"),("x_eq_pc","d"),("y_eq_pc","d"),("z_eq_pc","d"),
    ("vx_eq_km_s","d"),("vy_eq_km_s","d"),("vz_eq_km_s","d"),
    ("color_r","B"),("color_g","B"),("color_b","B"),("color_a","B"),("pad","I")]
LEGACY_SIZE_MAP={"q":8,"i":4,"I":4,"H":2,"d":8,"f":4,"B":1}
LEGACY_OFFSETS={}; _cursor=0
for _n,_t in LEGACY_FIELDS: LEGACY_OFFSETS[_n]=_cursor; _cursor+=LEGACY_SIZE_MAP[_t]
LEGACY_STRUCT=struct.Struct("<"+"".join(t for _,t in LEGACY_FIELDS))
assert LEGACY_STRUCT.size==208


LEGACY_CSV_COLUMNS = [
    "record_index","origin_file","origin_record_index","source_byte_offset","gaiasky_format_version","gaia_source_id",
    "hip_stored","hip_from_name","tycho_id_0","tycho_id_1","tycho_id_2","names","n_aliases",
    "x_internal_unit","y_internal_unit","z_internal_unit","vx_internal_unit_per_year","vy_internal_unit_per_year","vz_internal_unit_per_year",
    "mu_alpha_mas_per_year","mu_delta_mas_per_year","radial_velocity_km_per_s","apparent_magnitude_mag","absolute_magnitude_mag",
    "color_packed_float_bits_uint32","color_r_u8","color_g_u8","color_b_u8","color_a_u8","rendering_size_internal_unit",
    "teff_K","logg_log10_cm_s2","metallicity_mh_dex","x_equatorial_pc","y_equatorial_pc","z_equatorial_pc",
    "vx_equatorial_km_per_s_julian_year","vy_equatorial_km_per_s_julian_year","vz_equatorial_km_per_s_julian_year",
    "ra_deg_derived","dec_deg_derived","distance_pc_derived"]


def _legacy_csv_reference(r: dict, d: dict, gi: int, filename: str) -> list[str]:
    hn=hip_from_aliases(r["aliases"]); ty=r["tycho"] or (None,None,None)
    rgba=[(r["color_bits"]>>s)&255 for s in (0,8,16,24)]
    opt=lambda x: "" if x is None else repr(float(x))
    return [str(gi),filename,str(r["record_in_file"]),str(r["byte_offset"]),str(r["version"]),str(r["source_id"]),
      "" if r["hip"] is None else str(r["hip"]),"" if hn is None else str(hn),
      *("" if x is None else str(x) for x in ty),r["name_text"],str(len(r["aliases"])),
      *(repr(float(r[k])) for k in ("x","y","z","vx","vy","vz","mu_a","mu_d","rv","appmag","absmag")),
      str(r["color_bits"]),*(str(x) for x in rgba),repr(float(r["size"])),opt(r["teff"]),opt(r["logg"]),opt(r["mh"]),
      *(repr(float(d[k])) for k in ("x_equatorial_pc","y_equatorial_pc","z_equatorial_pc","vx_equatorial_km_s",
         "vy_equatorial_km_s","vz_equatorial_km_s","ra_deg","dec_deg","distance_pc"))]


def verify_legacy208(ledger: Path, manifest: dict, binary: Path, csv_path: Path, names_path: Path,
                     error_log_path: Path | None = None) -> dict:
    """Read-only full-field verifier for the previous GSBX v1 208-byte layout."""
    t0=time.perf_counter(); checks=[]; errors=[]; failure_count=0; error_fh=None
    if error_log_path is not None:
        error_log_path.parent.mkdir(parents=True,exist_ok=True)
        error_fh=error_log_path.open("w",encoding="utf-8")
    def add(n,ok,d=""):
        nonlocal failure_count
        if len(checks)<10000: checks.append({"name":n,"pass":bool(ok),"detail":str(d)})
        if not ok:
            failure_count+=1; message=f"{n}: {d}"
            if len(errors)<10000: errors.append(message)
            if error_fh is not None: error_fh.write(json.dumps({"check":n,"detail":str(d)},ensure_ascii=False)+"\n")
    if not all(p.is_file() for p in (binary,csv_path,names_path)):
        add("artifacts present",False,"Missing legacy artifact")
        if error_fh is not None:error_fh.close()
        return {"pass":False,"scope":"SOURCE_TO_EXPORT_BYTE_AND_FIELD_VERIFICATION_ONLY",
                "scientific_validation":"NOT_PERFORMED","scientific_certification":"NOT_CERTIFIED",
                "checks":checks,"errors":errors,"error_count":failure_count,
                "errors_truncated":False,"seconds":time.perf_counter()-t0}
    size=binary.stat().st_size
    with binary.open("rb") as bf, csv_path.open("r",encoding="utf-8",newline="") as cf, names_path.open("r",encoding="utf-8",newline="") as nf:
        header=bf.read(256)
        if len(header)!=256 or header[:4]!=b"GSBX":
            add("legacy header",False,"Invalid legacy header")
            if error_fh is not None:error_fh.close()
            return {"pass":False,"scope":"SOURCE_TO_EXPORT_BYTE_AND_FIELD_VERIFICATION_ONLY",
                    "scientific_validation":"NOT_PERFORMED","scientific_certification":"NOT_CERTIFIED",
                    "checks":checks,"errors":errors,"error_count":failure_count,
                    "errors_truncated":False,"seconds":time.perf_counter()-t0}
        ver,hsize,rsize=struct.unpack_from("<III",header,4)
        count=struct.unpack_from("<Q",header,16)[0]
        nameoff=struct.unpack_from("<Q",header,24)[0]; namelen=struct.unpack_from("<Q",header,32)[0]
        endian,flags=struct.unpack_from("<II",header,40)
        nameenc,coord=struct.unpack_from("<II",header,88)
        add("legacy header fields",ver==1 and hsize==256 and rsize==208 and endian==0x01020304 and flags==1 and nameenc==1 and coord==1,
            f"version={ver}, header={hsize}, record={rsize}, endian={endian:#x}, flags={flags}, name_encoding={nameenc}, coord={coord}")
        add("legacy header unit constants",all(_same_float(x,y) for x,y in zip(struct.unpack_from("<5d",header,48),(IU_TO_M,IU_TO_KM,IU_TO_PC,JULIAN_YEAR_S,IU_PER_JULIAN_YEAR_TO_KM_S))),"unit constants")
        note=b"GSBX v1 raw Gaia Sky particle export"
        add("legacy header note/reserved",header[96:128]==note[:32].ljust(32,b"\0") and header[128:]==bytes(128),"note and reserved bytes")
        add("legacy record count",count==manifest["record_count"],f"{count} vs {manifest['record_count']}")
        add("legacy name-section offset",nameoff==256+count*208,"record table end")
        add("legacy exact file size",nameoff+namelen==size,"no trailing bytes")
        cr=csv.reader(cf); nr=csv.reader(nf)
        add("legacy CSV header",next(cr,None)==LEGACY_CSV_COLUMNS,"exact legacy column definitions")
        add("legacy names header",next(nr,None)==NAMES_COLUMNS,"exact names column definitions")
        pending=next(nr,None); idx=0; name_cursor=0
        file_names=[x["name"] for x in manifest["input_files"]]
        for gi,fi,li,so,v,raw in canonical_records(ledger):
            r=decode_canonical_record(raw,v,fi,li,so,gi); d=derived(r)
            bf.seek(256+gi*208); b=bf.read(208)
            if len(b)!=208:
                add(f"legacy record {gi}",False,"truncated record")
                break
            actual={n:struct.unpack_from("<"+t,b,LEGACY_OFFSETS[n])[0] for n,t in LEGACY_FIELDS}
            hn=hip_from_aliases(r["aliases"]); ty=r["tycho"] or (0,0,0)
            # Historical v1 flags are the seven low source-presence flags only.
            lf=(1 if r["name_raw"] else 0)|(2 if r["hip"] is not None else 0)|(4 if hn is not None else 0)|\
               (8 if r["teff"] is not None else 0)|(16 if r["logg"] is not None else 0)|\
               (32 if r["mh"] is not None else 0)|(64 if r["tycho"] is not None else 0)
            exp={"source_id":r["source_id"],"hip_stored":-1 if r["hip"] is None else r["hip"],
                "hip_from_name":-1 if hn is None else hn,"tycho0":ty[0],"tycho1":ty[1],"tycho2":ty[2],
                "flags":lf,"gs_version":v,"n_aliases":len(r["aliases"]),"origin_file_index":fi,
                "origin_record_index":li,"name_offset":name_cursor,"name_nbytes":len(r["name_raw"]),
                "color_bits":r["color_bits"],"x_iu":r["x"],"y_iu":r["y"],"z_iu":r["z"],
                "vx_iu_per_yr":r["vx"],"vy_iu_per_yr":r["vy"],"vz_iu_per_yr":r["vz"],
                "mu_alpha":r["mu_a"],"mu_delta":r["mu_d"],"radvel":r["rv"],
                "appmag":r["appmag"],"absmag":r["absmag"],"size":r["size"],
                "teff":float("nan") if r["teff"] is None else r["teff"],
                "logg":float("nan") if r["logg"] is None else r["logg"],
                "mh":float("nan") if r["mh"] is None else r["mh"],
                "x_eq_pc":d["x_equatorial_pc"],"y_eq_pc":d["y_equatorial_pc"],"z_eq_pc":d["z_equatorial_pc"],
                "vx_eq_km_s":d["vx_equatorial_km_s"],"vy_eq_km_s":d["vy_equatorial_km_s"],"vz_eq_km_s":d["vz_equatorial_km_s"],
                "color_r":(r["color_bits"]>>0)&255,"color_g":(r["color_bits"]>>8)&255,
                "color_b":(r["color_bits"]>>16)&255,"color_a":(r["color_bits"]>>24)&255,"pad":0}
            for key,ex in exp.items():
                ac=actual[key]
                ok=_same_float(ac,float(ex)) if isinstance(ac,float) else ac==ex
                if not ok:add(f"legacy record {gi} field {key}",False,f"actual={ac!r}, expected={ex!r}")
            if r["name_raw"]:
                bf.seek(nameoff+name_cursor); got=bf.read(len(r["name_raw"]))
                if got!=r["name_raw"]:add(f"legacy name bytes {gi}",False,"source UTF-16BE bytes differ")
                name_cursor+=len(r["name_raw"])
            row=next(cr,None); expected_row=_legacy_csv_reference(r,d,gi,file_names[fi])
            if row!=expected_row:
                # report exact first differing legacy column
                if row is None: detail="row missing"
                elif len(row)!=len(expected_row):detail=f"{len(row)} columns vs {len(expected_row)}"
                else:
                    j=next((j for j,(a,b) in enumerate(zip(row,expected_row)) if a!=b),-1)
                    detail=f"column {LEGACY_CSV_COLUMNS[j] if j>=0 else 'unknown'}: {row[j] if j>=0 else row!r} vs {expected_row[j] if j>=0 else expected_row!r}"
                add(f"legacy CSV row {gi}",False,detail)
            for ai,alias in enumerate(r["aliases"]):
                expected_name=[str(gi),str(ai),alias,"" if r["hip"] is None else str(r["hip"]),
                    "" if hn is None else str(hn),str(r["source_id"])]
                if pending!=expected_name:add(f"legacy names row {gi}/{ai}",False,f"{pending!r} vs {expected_name!r}")
                pending=next(nr,None)
            idx+=1
        add("legacy record count consumed",idx==count,f"{idx} vs {count}")
        add("legacy name-section byte count",name_cursor==namelen,f"{name_cursor} vs {namelen}")
        add("legacy no extra CSV rows",next(cr,None) is None,"EOF")
        add("legacy no extra names rows",pending is None and next(nr,None) is None,"EOF")
    if error_fh is not None:error_fh.close()
    return {"pass":failure_count==0,"scope":"SOURCE_TO_EXPORT_BYTE_AND_FIELD_VERIFICATION_ONLY",
            "scientific_validation":"NOT_PERFORMED","scientific_certification":"NOT_CERTIFIED",
            "checks":checks,"errors":errors,"error_count":failure_count,
            "errors_truncated":failure_count>len(errors),"error_log":str(error_log_path) if error_log_path else None,
            "seconds":time.perf_counter()-t0}

# ---------------------------------------------------------------------------
# Safe promotion, version naming, reports
# ---------------------------------------------------------------------------
def artifact_names(version: int, suffix: str) -> dict[str,str]:
    tail="" if version==1 else f"_{version}"
    return {"bin":f"gaia_stars{tail}.bin","csv":f"gaia_catalog{tail}.csv",
            "names":f"gaia_names{tail}.csv","report_json":f"import_report{tail}.json",
            "report_md":f"import_report{tail}.md","validation_json":f"validation_report{tail}.json",
            "validation_md":f"validation_report{tail}.md",
            "migration_json":f"migration_report{tail}.json","migration_md":f"migration_report{tail}.md"}


def next_version(output: Path) -> int:
    seen=set()
    if output.exists():
        for p in output.iterdir():
            m=re.match(r"gaia_stars(?:_(\d+))?\.bin$",p.name)
            if m:seen.add(int(m.group(1) or 1))
    return max(seen, default=0) + 1


def available_versions(output: Path) -> dict[int,Path]:
    found={}
    if output.exists():
        for p in output.iterdir():
            m=re.match(r"gaia_stars(?:_(\d+))?\.bin$",p.name)
            if m:
                v=int(m.group(1) or 1)
                if v in found: raise PipelineError(f"Multiple binary files claim export version {v}")
                found[v]=p
    return found


def _fsync_directory(path: Path):
    try:
        fd=os.open(path,os.O_RDONLY)
        try: os.fsync(fd)
        finally: os.close(fd)
    except OSError:
        # Some filesystems/platforms do not support fsync on directory handles.
        pass


def _write_tx_state(tx: Path, state: dict):
    tmp = tx.with_suffix(tx.suffix + ".tmp")
    with tmp.open("w", encoding="utf-8") as f:
        json.dump(state, f, indent=2)
        f.flush(); os.fsync(f.fileno())
    os.replace(tmp, tx)
    _fsync_directory(tx.parent)


def transactional_promote(stage: Path, output: Path, names: dict[str,str], keys: tuple[str,...]):
    """Recoverable promotion; records intent before moving any previous artifact."""
    output.mkdir(parents=True,exist_ok=True)
    tx=output/".gaia_promotion_transaction.json"
    # Keep backups on the same persistent volume as the destination, not in
    # a temporary work directory that an OS cleanup could remove after reboot.
    backup_dir=output/".gaia_backups";backup_dir.mkdir(exist_ok=True)
    # Flush every fully-validated staged artifact before recording/performing renames.
    for key in keys:
        staged=stage/names[key]
        if not staged.is_file():
            raise PipelineError(f"Missing staged artifact {staged}")
        with staged.open("rb+") as staged_fh:
            os.fsync(staged_fh.fileno())
    _fsync_directory(stage)
    state={"state":"promoting","items":[]}
    _write_tx_state(tx,state)
    try:
        for key in keys:
            src=stage/names[key]; dst=output/names[key]
            if not src.is_file():raise PipelineError(f"Missing staged artifact {src}")
            backup=backup_dir/(dst.name+".backup") if dst.exists() else None
            item={"destination":str(dst),"backup":str(backup) if backup else None,"installed":False}
            state["items"].append(item)
            # Persist planned paths first: a crash after the backup rename is recoverable.
            _write_tx_state(tx,state)
            if backup is not None:
                os.replace(dst,backup)
                _fsync_directory(output)
                _fsync_directory(backup_dir)
            os.replace(src,dst)
            _fsync_directory(output)
            item["installed"]=True
            _write_tx_state(tx,state)
        _fsync_directory(output)
        # Commit marker goes down before backup cleanup. A crash during cleanup
        # must keep the fully promoted generation, not roll it back incompletely.
        state["state"]="committed"
        _write_tx_state(tx,state)
    except Exception as exc:
        restore_errors=[]
        for item in reversed(state["items"]):
            dst=Path(item["destination"]); backup=Path(item["backup"]) if item["backup"] else None
            try:
                if backup is not None and backup.exists():
                    if dst.exists(): dst.unlink()
                    os.replace(backup,dst)
                elif backup is None and dst.exists():
                    # The transaction journal recorded that this destination did not exist
                    # before promotion. If it exists during rollback, it is our staged file
                    # even when a post-rename fsync failed before installed=True was saved.
                    dst.unlink()
                # If a planned backup does not exist, the original destination
                # was never moved; leave it untouched.
            except OSError as rexc: restore_errors.append(f"{dst}: {rexc}")
        if restore_errors: raise PipelineError(f"Promotion failed ({exc}); rollback errors: {restore_errors}") from exc
        tx.unlink(missing_ok=True)
        if backup_dir.exists() and not any(backup_dir.iterdir()): backup_dir.rmdir()
        _fsync_directory(output)
        raise PipelineError(f"Promotion failed; previous outputs restored: {exc}") from exc
    else:
        cleanup_failed=False
        for item in state["items"]:
            if item["backup"]:
                try:
                    Path(item["backup"]).unlink(missing_ok=True)
                except OSError as cleanup_exc:
                    cleanup_failed=True
                    log_event("committed_backup_cleanup_deferred",level=logging.WARNING,
                              backup=item["backup"],error=str(cleanup_exc))
        # Keep the committed journal when cleanup is incomplete; next non-read-only
        # run can safely finish deleting backups without rolling back the new files.
        if not cleanup_failed:
            tx.unlink(missing_ok=True)
            if backup_dir.exists() and not any(backup_dir.iterdir()): backup_dir.rmdir()
            _fsync_directory(output)


def recover_promotion(output: Path):
    """Recover an interrupted promotion; verification mode never calls this."""
    tx=output/".gaia_promotion_transaction.json"
    if not tx.is_file():return
    state=json.loads(tx.read_text(encoding="utf-8"))
    backup_dirs=set()
    if state.get("state")=="committed":
        for item in state.get("items",[]):
            if item.get("backup"):
                backup=Path(item["backup"]); backup.unlink(missing_ok=True); backup_dirs.add(backup.parent)
        tx.unlink(missing_ok=True)
        for d in backup_dirs:
            if d.exists() and not any(d.iterdir()): d.rmdir()
        _fsync_directory(output)
        return
    for item in reversed(state.get("items",[])):
        dst=Path(item["destination"]); backup=Path(item["backup"]) if item.get("backup") else None
        if backup:
            backup_dirs.add(backup.parent)
        if backup and backup.exists():
            if dst.exists():dst.unlink()
            os.replace(backup,dst)
        elif backup is None and dst.exists():
            # The journal records that the path was absent before promotion.
            # Remove any new file even if the process died before persisting
            # the installed=True marker.
            dst.unlink()
    tx.unlink(missing_ok=True)
    for d in backup_dirs:
        if d.exists() and not any(d.iterdir()): d.rmdir()
    _fsync_directory(output)


def render_markdown(title: str, data: dict) -> str:
    integrity_value=data.get("source_to_export_integrity",data.get("pass","UNKNOWN"))
    lines=[f"# {title}","",f"- **Source-to-export integrity:** {integrity_value}",
           f"- **Records:** {data.get('record_count',data.get('records','unknown'))}",
           f"- **Elapsed:** {data.get('seconds',data.get('total_seconds','unknown'))}","","## Findings",""]
    for c in data.get("checks",[]):lines.append(f"- **{'PASS' if c['pass'] else 'FAIL'}** {c['name']}: {c['detail']}")
    if data.get("errors"):
        lines += ["","## Errors",""]+[f"- {x}" for x in data["errors"]]
    if data.get("warnings"):
        lines += ["","## Warnings",""]+[f"- {x}" for x in data["warnings"]]
    return "\n".join(lines)+"\n"


def write_import_reports(stage: Path, names: dict, manifest: dict, export_result: dict, validation: dict, mode: str):
    report={"project":"Gaia Sky DR3 Bright","mode":mode,
      "source_to_export_integrity":"PASS" if validation["pass"] else "FAIL",
      "scientific_validation":"NOT_PERFORMED", "scientific_certification":"NOT_CERTIFIED",
      "canonical_record_count":manifest["record_count"],"source_file_count":manifest["file_count"],
      "source_manifest":manifest,"export":export_result,"validation":validation,
      "total_pipeline_seconds":manifest.get("pass1_seconds",0.0)+export_result.get("export_seconds",0.0)+validation.get("seconds",0.0),
      "created_utc":time.strftime("%Y-%m-%dT%H:%M:%SZ",time.gmtime()),
      "quality_interpretation": {
        "distance_25kpc": "Gaia Sky documents a 0.04 mas fallback parallax for some negative-parallax stars (25 kpc). The importer flags the derived distance but does not infer it for any individual star.",
        "distance_near_11111_pc": "Reported as a diagnostic population only; source parallax/generator evidence is required to explain it.",
        "zero_radial_velocity": "Preserved and counted; not automatically classified as missing.",
        "source_id_equals_hip": "Preserved and counted; not automatically rewritten or declared erroneous.",
      },
      "performance_comparison":{"legacy_importer":"NOT_MEASURED_ON_THE_TARGET_DATASET",
        "new_pass1_seconds":manifest.get("pass1_seconds"),"new_pass1_records_per_second":manifest.get("pass1_records_per_second"),
        "new_export_seconds":export_result.get("export_seconds"),
        "new_export_records_per_second":export_result.get("export_records_per_second")},
      "important_limitations":["A checksum proves byte consistency, not scientific correctness.",
        "A source-to-export PASS is not an independent Gaia Archive scientific validation.",
        "The source particle format does not carry a per-record reference epoch.",
        "The published particle specification describes proper motion and radial velocity fields but does not fully establish their source-generator semantics.",
        "SourceID/HIP equality is retained and flagged; no semantic rewrite is performed.",
        "No performance comparison with the old importer can be claimed until both versions are run on the same full source dataset.",
        "No stellar masses are present in these particle records; the catalog alone is not an N-body mass model or REBOUND initial-condition file."]}
    (stage/names["report_json"]).write_text(json.dumps(report,indent=2,allow_nan=False),encoding="utf-8")
    (stage/names["report_md"]).write_text(render_markdown("Gaia Sky import report",report),encoding="utf-8")
    (stage/names["validation_json"]).write_text(json.dumps(validation,indent=2),encoding="utf-8")
    (stage/names["validation_md"]).write_text(render_markdown("Gaia Sky validation report",validation),encoding="utf-8")

# ---------------------------------------------------------------------------
# Operation modes and artifact version selection
# ---------------------------------------------------------------------------
def resolve_legacy_version(output: Path, requested: str | None) -> tuple[int,Path]:
    if requested is not None:
        v,p=resolve_export_version(output,requested)
        with p.open("rb") as f: magic=f.read(4)
        if magic!=b"GSBX": raise PipelineError(f"Export version {v} is not legacy GSBX v1")
        return v,p
    candidates={}
    for v,p in available_versions(output).items():
        with p.open("rb") as f: magic=f.read(4)
        if magic==b"GSBX": candidates[v]=p
    if not candidates: raise PipelineError("No legacy GSBX v1 export found to migrate")
    return max(candidates),candidates[max(candidates)]


def resolve_export_version(output: Path, requested: str | None) -> tuple[int,Path]:
    versions=available_versions(output)
    if not versions:raise PipelineError(f"No gaia_stars*.bin exports found in {output}")
    if requested:
        try:v=int(requested)
        except ValueError:raise PipelineError("--version must be a numeric export version")
        if v not in versions:raise PipelineError(f"Export version {v} not found")
        return v,versions[v]
    return max(versions),versions[max(versions)]


def run_pipeline(source: Path, output: Path, mode: str, version: str | None,
                 work_dir: Path | None, keep_canonical: bool, allow_zero_padding: bool,
                 output_format: str = "gsbx2", progress: bool = True) -> int:
    log_event("pipeline_started", mode=mode, source=str(source), exports=str(output))
    source_resolved=source.resolve()
    output_resolved=output.resolve()
    if source_resolved == output_resolved or source_resolved in output_resolved.parents:
        raise PipelineError("Exports must be outside the original particle source directory")
    if mode == "verify":
        if not output.is_dir():
            raise PipelineError(f"Export directory does not exist: {output}")
    else:
        output.mkdir(parents=True,exist_ok=True)
        recover_promotion(output)
    own_work=work_dir is None
    work=Path(tempfile.mkdtemp(prefix="gaia_canonical_")) if own_work else work_dir
    work_resolved=work.resolve()
    if (work_resolved == source_resolved or source_resolved in work_resolved.parents
            or work_resolved == output_resolved or output_resolved in work_resolved.parents):
        if own_work:
            shutil.rmtree(work,ignore_errors=True)
        raise PipelineError("Canonical work directory must be outside both the source and export directories")
    work.mkdir(parents=True,exist_ok=True)
    stage: Path | None = None
    t0=time.perf_counter()
    try:
        log_event("pass1_started", mode=mode, source=str(source))
        p1=translate_source(source,work,allow_zero_padding,progress)
        manifest=p1["manifest"]
        log_event("pass1_completed", records=manifest["record_count"], files=manifest["file_count"],
                  seconds=manifest.get("pass1_seconds"), throughput=manifest.get("pass1_records_per_second"),
                  duplicate_source_ids=manifest.get("duplicate_source_ids"))
        # Binary header ties to deterministic canonical manifest bytes.
        manifest_hash=canonical_manifest_digest(manifest)
        if mode=="verify":
            v,bin_path=resolve_export_version(output,version)
            names=artifact_names(v,"")
            csvp=output/names["csv"]; namesp=output/names["names"]
            if not csvp.exists() or not namesp.exists():raise PipelineError(f"Version {v} is missing its CSV/name companion files")
            with bin_path.open("rb") as magic_fh:
                magic=magic_fh.read(8)
            validation_log = work / "validation_errors.jsonl"
            if magic==GSBX2_MAGIC:
                validation=verify_gsbx2(p1["ledger"],manifest,bin_path,csvp,namesp,progress=progress,
                                        error_log_path=validation_log)
            elif magic[:4]==b"GSBX":
                validation=verify_legacy208(p1["ledger"],manifest,bin_path,csvp,namesp,
                                            error_log_path=validation_log)
            else:raise PipelineError(f"Unrecognized export format in {bin_path}")
            validation["mode"]="read-only verify"; validation["export_version"]=v
            # Reports are written beside, not inside, the directory being verified.
            stamp=time.strftime("%Y%m%d_%H%M%S",time.gmtime())+f"_{time.time_ns()%1000000000:09d}"
            report_dir=output.parent/(output.name+"_verification_reports")/f"version_{v}_{stamp}"
            report_dir.mkdir(parents=True,exist_ok=False)
            if validation_log.exists():
                shutil.copy2(validation_log, report_dir/"validation_errors.jsonl")
                validation["error_log"] = str(report_dir/"validation_errors.jsonl")
            (report_dir/"validation_report.json").write_text(json.dumps(validation,indent=2),encoding="utf-8")
            (report_dir/"validation_report.md").write_text(render_markdown("Read-only export verification",validation),encoding="utf-8")
            log_event("verification_completed", mode=mode, version=v, passed=validation["pass"],
                      error_count=validation.get("error_count",len(validation["errors"])), seconds=validation.get("seconds"))
            print(json.dumps({"mode":"verify","version":v,"pass":validation["pass"],"errors":validation.get("error_count",len(validation["errors"])) ,
                              "report_directory":str(report_dir)},indent=2))
            return 0 if validation["pass"] else 1
        legacy_precheck = None
        if mode == "migrate":
            old_version, old_binary = resolve_legacy_version(output, version)
            old_names = artifact_names(old_version, "")
            with old_binary.open("rb") as f: old_magic=f.read(8)
            if old_magic[:4] != b"GSBX":
                raise PipelineError("Migration source is not a legacy GSBX v1 export")
            legacy_error_log = work / "legacy_pre_migration_errors.jsonl"
            legacy_precheck = verify_legacy208(p1["ledger"], manifest, old_binary,
                                               output/old_names["csv"], output/old_names["names"],
                                               error_log_path=legacy_error_log)
            if not legacy_precheck["pass"]:
                stamp=time.strftime("%Y%m%d_%H%M%S",time.gmtime())+f"_{time.time_ns()%1000000000:09d}"
                failed_dir=output.parent/(output.name+"_failed_runs")/f"migration_precheck_{stamp}"
                failed_dir.mkdir(parents=True,exist_ok=False)
                (failed_dir/"migration_validation_report.json").write_text(json.dumps(legacy_precheck,indent=2),encoding="utf-8")
                (failed_dir/"migration_validation_report.md").write_text(
                    render_markdown("Legacy export failed pre-migration verification",legacy_precheck),encoding="utf-8")
                if legacy_error_log.is_file(): shutil.copy2(legacy_error_log,failed_dir/"validation_errors.jsonl")
                raise PipelineError(f"Legacy export failed source verification; migration refused. Full report: {failed_dir}")
            v = next_version(output)
        elif mode=="overwrite":
            existing=available_versions(output)
            if not existing:
                raise PipelineError("No existing export to overwrite; use --mode new to create the first export")
            if version:
                try: v=int(version)
                except ValueError: raise PipelineError("--version must be a numeric export version")
            else:
                v=max(existing) if existing else 1
            if existing and v not in existing:
                raise PipelineError(f"Cannot overwrite version {v}: it does not already exist; use --mode new to create a version")
            if v < 1: raise PipelineError("Export version must be >= 1")
        elif mode=="new":
            v=next_version(output)
        else:raise PipelineError(f"Unknown mode {mode}")
        names=artifact_names(v,"")
        # The staging directory is deliberately created on the destination volume.
        # The canonical ledger may live on another disk; os.replace during promotion
        # must nevertheless remain an atomic same-filesystem rename.
        stage_parent=output.resolve().parent
        stage=Path(tempfile.mkdtemp(prefix=".gaia_export_stage_",dir=str(stage_parent)))
        if output_format!="gsbx2":raise PipelineError("New exports currently support gsbx2; legacy208 is read-only/migration source")
        log_event("export_started", format=output_format, version=v, records=manifest["record_count"])
        export_result=export_gsbx2(p1["ledger"],manifest_hash,manifest,stage,progress)
        validation_log = work / "validation_errors.jsonl"
        validation=verify_gsbx2(p1["ledger"],manifest,stage/export_result["files"][0],
                                stage/export_result["files"][1],stage/export_result["files"][2],progress=progress,
                                error_log_path=validation_log)
        if not validation["pass"]:
            log_event("staged_validation_failed", level=logging.ERROR, version=v,
                      error_count=validation.get("error_count",len(validation.get("errors",[]))))
            write_import_reports(stage,names,manifest,export_result,validation,mode)
            stamp=time.strftime("%Y%m%d_%H%M%S",time.gmtime())+f"_{time.time_ns()%1000000000:09d}"
            failed_dir=output.parent/(output.name+"_failed_runs")/f"{mode}_{stamp}"
            failed_dir.mkdir(parents=True,exist_ok=False)
            (failed_dir/"validation_report.json").write_text(json.dumps(validation,indent=2),encoding="utf-8")
            (failed_dir/"validation_report.md").write_text(render_markdown("Failed staged export validation",validation),encoding="utf-8")
            (failed_dir/"canonical_manifest.json").write_text(json.dumps(manifest,indent=2),encoding="utf-8")
            if validation_log.exists(): shutil.copy2(validation_log, failed_dir/"validation_errors.jsonl")
            print(f"STAGED VALIDATION FAILED; existing export preserved. Report: {failed_dir}",file=sys.stderr)
            return 1
        export_result["format"]="GSBX2";export_result["version_suffix"]=v
        if legacy_precheck is not None:
            export_result["migrated_from_legacy_version"] = old_version
            export_result["legacy_pre_migration_verification"] = legacy_precheck
        # Stage names are unversioned internally; destination names are consistently versioned.
        for src_key,dst_key in (("gaia_stars.bin","bin"),("gaia_catalog.csv","csv"),("gaia_names.csv","names")):
            src=stage/src_key; dst=stage/names[dst_key]
            if src != dst: os.replace(src,dst)
        export_result["files"] = [names["bin"],names["csv"],names["names"]]
        validation["error_log"] = None if validation["pass"] else str(validation_log)
        write_import_reports(stage,names,manifest,export_result,validation,mode)
        # New/migration versions never overwrite. Overwrite mode uses recoverable backups.
        keys=("bin","csv","names","report_json","report_md","validation_json","validation_md")
        if legacy_precheck is not None:
            migration_report={"migration":"legacy GSBX v1 to GSBX2","migration_status":"PASS",
                "source_to_export_integrity":"PASS","source_legacy_version":old_version,
                "source_legacy_binary":str(old_binary),"source_legacy_binary_sha256":sha256_file(old_binary),
                "legacy_pre_migration_verification":legacy_precheck,
                "new_export_version":v,"new_export_source_to_export_verification":validation,
                "scientific_validation":"NOT_PERFORMED","scientific_certification":"NOT_CERTIFIED"}
            (stage/names["migration_json"]).write_text(json.dumps(migration_report,indent=2),encoding="utf-8")
            (stage/names["migration_md"]).write_text(render_markdown("Legacy-to-GSBX2 migration verification",migration_report),encoding="utf-8")
            keys=keys+("migration_json","migration_md")
        if mode in ("new","migrate"):
            conflicts=[names[k] for k in keys if (output/names[k]).exists()]
            if conflicts:raise PipelineError(f"Refusing to overwrite existing new-version artifacts: {conflicts}")
        log_event("promotion_started", mode=mode, version=v, artifact_count=len(keys))
        transactional_promote(stage,output,names,keys)
        log_event("promotion_committed", mode=mode, version=v, records=manifest["record_count"])
        print(f"{mode.upper()} SOURCE-TO-EXPORT VERIFICATION PASS: {manifest['record_count']:,} records -> {output} (version {v})")
        return 0
    finally:
        if stage is not None and stage.is_dir():
            shutil.rmtree(stage,ignore_errors=True)
        if own_work and not keep_canonical:
            shutil.rmtree(work,ignore_errors=True)
        elif keep_canonical:
            print(f"Canonical reference retained at: {work}",file=sys.stderr)

# ---------------------------------------------------------------------------
# Inspection/query utility (streaming; deliberately no large in-memory index)
# ---------------------------------------------------------------------------
def inspect_export(output: Path, version: str | None, source_id: int | None, hip: int | None,
                   name: str | None, limit: int = 20, distance_min: float | None = None,
                   distance_max: float | None = None, magnitude_max: float | None = None,
                   center_ra: float | None = None, center_dec: float | None = None,
                   radius_deg: float | None = None, observer_xyz_pc: tuple[float,float,float] | None = None,
                   radius_pc: float | None = None) -> list[dict]:
    v,binary=resolve_export_version(output,version)
    names=artifact_names(v,""); csv_path=output/names["csv"]
    if not csv_path.is_file():raise PipelineError(f"Missing CSV companion: {csv_path}")
    matches=[]; qname=name.casefold() if name else None
    with csv_path.open("r",encoding="utf-8",newline="") as f:
        reader=csv.DictReader(f)
        for row in reader:
            ok=True
            if source_id is not None:ok &= row.get("gaia_source_id")==str(source_id)
            if hip is not None:ok &= row.get("hip_stored")==str(hip) or row.get("hip_from_name")==str(hip)
            if qname is not None:
                aliases=(row.get("names") or "").split(NAME_SEPARATOR)
                ok &= any(qname in a.casefold() for a in aliases)
            try:
                dist=float(row.get("distance_pc_derived") or "nan")
                mag=float(row.get("apparent_magnitude_mag") or "nan")
                ra=float(row.get("ra_deg_derived") or "nan")
                dec=float(row.get("dec_deg_derived") or "nan")
                xyz=tuple(float(row[k]) for k in ("x_equatorial_pc","y_equatorial_pc","z_equatorial_pc"))
            except (ValueError,KeyError):
                continue
            if distance_min is not None: ok &= dist >= distance_min
            if distance_max is not None: ok &= dist <= distance_max
            if magnitude_max is not None: ok &= mag <= magnitude_max
            if center_ra is not None and center_dec is not None and radius_deg is not None and math.isfinite(ra) and math.isfinite(dec):
                ra1,dec1,ra2,dec2=map(math.radians,(center_ra,center_dec,ra,dec))
                cosang=math.sin(dec1)*math.sin(dec2)+math.cos(dec1)*math.cos(dec2)*math.cos(ra1-ra2)
                sep=math.degrees(math.acos(max(-1.0,min(1.0,cosang))))
                ok &= sep <= radius_deg
            if observer_xyz_pc is not None and radius_pc is not None:
                sep3=math.sqrt(sum((xyz[i]-observer_xyz_pc[i])**2 for i in range(3)))
                ok &= sep3 <= radius_pc
            if ok:
                matches.append(row)
                if len(matches)>=limit:break
    return matches

# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def build_parser():
    p=argparse.ArgumentParser(description="Independent Gaia Sky particle import, export and verification")
    sub=p.add_subparsers(dest="command",required=True)
    run=sub.add_parser("run",help="Two-pass import/export/verification")
    run.add_argument("--source",type=Path,required=True,help="Original Gaia Sky particles directory")
    run.add_argument("--exports",type=Path,required=True,help="Existing export directory")
    run.add_argument("--mode",choices=("overwrite","new","verify","migrate"),required=True)
    run.add_argument("--version",help="Numeric export version; verify defaults to highest version")
    run.add_argument("--work-dir",type=Path,help="Disk space for canonical ledger and SQLite index")
    run.add_argument("--keep-canonical",action="store_true")
    run.add_argument("--allow-zero-padding",action="store_true",help="Explicitly permit and report zero-only trailing bytes. Default is strict exact EOF after declared records.")
    run.add_argument("--format",choices=("gsbx2",),default="gsbx2")
    run.add_argument("--log-jsonl",type=Path,help="Optional path for structured JSON Lines event logging")
    run.add_argument("--quiet",action="store_true",help="Suppress progress output")
    ins=sub.add_parser("inspect",help="Lookup a star by source ID, HIP number, or alias")
    ins.add_argument("--exports",type=Path,required=True);ins.add_argument("--version")
    ins.add_argument("--source-id",type=int);ins.add_argument("--hip",type=int);ins.add_argument("--name")
    ins.add_argument("--limit",type=int,default=20)
    ins.add_argument("--distance-min-pc",type=float);ins.add_argument("--distance-max-pc",type=float)
    ins.add_argument("--magnitude-max",type=float)
    ins.add_argument("--center-ra-deg",type=float);ins.add_argument("--center-dec-deg",type=float);ins.add_argument("--radius-deg",type=float)
    ins.add_argument("--observer-x-pc",type=float);ins.add_argument("--observer-y-pc",type=float);ins.add_argument("--observer-z-pc",type=float)
    ins.add_argument("--radius-pc",type=float)
    tst=sub.add_parser("self-test",help="Run corruption-injection and clean-control tests")
    return p


def main(argv=None):
    args=build_parser().parse_args(argv)
    try:
        if args.command=="run":
            if args.log_jsonl is not None:
                log_resolved=args.log_jsonl.resolve()
                for protected, label in ((args.source.resolve(), "source"), (args.exports.resolve(), "export")):
                    if log_resolved == protected or protected in log_resolved.parents:
                        raise PipelineError(f"--log-jsonl must be outside both the {label} and export directories")
            configure_json_logging(args.log_jsonl)
            return run_pipeline(args.source,args.exports,args.mode,args.version,args.work_dir,args.keep_canonical,
                                args.allow_zero_padding,args.format,not args.quiet)
        if args.command=="inspect":
            if args.source_id is None and args.hip is None and not args.name:raise PipelineError("Specify --source-id, --hip, or --name")
            obs=None
            if any(x is not None for x in (args.observer_x_pc,args.observer_y_pc,args.observer_z_pc,args.radius_pc)):
                if not all(x is not None for x in (args.observer_x_pc,args.observer_y_pc,args.observer_z_pc,args.radius_pc)):
                    raise PipelineError("3D radius query requires all observer coordinates and --radius-pc")
                obs=(args.observer_x_pc,args.observer_y_pc,args.observer_z_pc)
            angular_args=(args.center_ra_deg,args.center_dec_deg,args.radius_deg)
            if any(x is not None for x in angular_args) and not all(x is not None for x in angular_args):
                raise PipelineError("Angular query requires --center-ra-deg, --center-dec-deg and --radius-deg together")
            if args.limit < 1:
                raise PipelineError("--limit must be positive")
            print(json.dumps(inspect_export(args.exports,args.version,args.source_id,args.hip,args.name,args.limit,
                args.distance_min_pc,args.distance_max_pc,args.magnitude_max,args.center_ra_deg,args.center_dec_deg,
                args.radius_deg,obs,args.radius_pc),indent=2,ensure_ascii=False))
            return 0
        if args.command=="self-test":
            from test_gaia_pipeline import run_corruption_suite
            report=run_corruption_suite()
            print(json.dumps(report,indent=2))
            return 0 if report["pass"] else 1
    except Exception as e:
        log_event("command_failed", level=logging.ERROR, command=args.command,
                  error_type=type(e).__name__, error=str(e))
        report_path=None
        if args.command=="run":
            try:
                stamp=time.strftime("%Y%m%d_%H%M%S",time.gmtime())+f"_{time.time_ns()%1000000000:09d}"
                failed_dir=args.exports.parent/(args.exports.name+"_failed_runs")/("error_"+stamp)
                failed_dir.mkdir(parents=True,exist_ok=False)
                report={"integrity":"FAIL","mode":args.mode,"error_type":type(e).__name__,
                        "error":str(e),"source":str(args.source),"exports":str(args.exports),
                        "existing_exports_modified":False,
                        "scientific_validation":"NOT_PERFORMED"}
                (failed_dir/"failure_report.json").write_text(json.dumps(report,indent=2),encoding="utf-8")
                (failed_dir/"failure_report.md").write_text(
                    "# Gaia Sky pipeline failure\n\n"+f"- **Mode:** {args.mode}\n- **Error:** `{type(e).__name__}: {e}`\n"
                    +"- **Existing export promotion:** not performed by this failed operation\n",encoding="utf-8")
                report_path=failed_dir
            except Exception:
                pass
        print(f"ERROR: {e}"+(f"\nFailure report: {report_path}" if report_path else ""),file=sys.stderr)
        return 2
    return 2

if __name__=="__main__":
    sys.exit(main())
