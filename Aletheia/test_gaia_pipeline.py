"""Synthetic clean-control and corruption-injection tests for gaia_pipeline.py.

Run: python -m unittest -v test_gaia_pipeline
or:  python gaia_pipeline.py self-test
"""
from __future__ import annotations
import base64
import csv
import hashlib
import json
import math
import shutil
import struct
import tempfile
import unittest
from pathlib import Path

import gaia_pipeline as g


def color_float(bits: int) -> float:
    return struct.unpack(">f", struct.pack(">I", bits))[0]


def make_v2_star(x, y, z, vx, vy, vz, mua, mud, rv, app, absm, cbits, size,
                 hip, sid, name) -> bytes:
    rawname = name.encode("utf-16-be")
    return (struct.pack(">3d10fiq", x, y, z, vx, vy, vz, mua, mud, rv,
                         app, absm, color_float(cbits), size, hip, sid)
            + struct.pack(">i", len(rawname)//2) + rawname)


def _pack_source_name(name: str) -> bytes:
    raw=name.encode("utf-16-be")
    return struct.pack(">i",len(raw)//2)+raw

def make_v0_star(name="V0", sid=1000):
    color=color_float(0xFE123456)
    return struct.pack(">9d4f4iq",1.0,2.0,3.0,0.1,0.2,0.3,4.0,5.0,6.0,
                        7.0,8.0,color,0.5,42,11,22,33,sid)+_pack_source_name(name)

def make_v1_star(name="V1", sid=1001):
    color=color_float(0xFE234567)
    return struct.pack(">9d4fiq",1.5,2.5,3.5,0.11,0.22,0.33,4.1,5.1,6.1,
                        7.1,8.1,color,0.6,43,sid)+_pack_source_name(name)

def make_v3_star(name="V3", sid=1003):
    color=color_float(0xFE345678)
    return struct.pack(">3d11fq",2.0,3.0,4.0,0.1,0.2,0.3,4.0,5.0,6.0,
                        7.0,8.0,color,0.7,5772.0,sid)+_pack_source_name(name)

def make_v4_star(name="V4", sid=1004):
    color=color_float(0xFE456789)
    return struct.pack(">3d13fq",3.0,4.0,5.0,0.3,0.4,0.5,6.0,7.0,8.0,
                        9.0,10.0,color,0.8,4500.0,4.2,-0.25,sid)+_pack_source_name(name)

def create_source(root: Path) -> Path:
    source = root / "particles"
    source.mkdir()
    s1 = make_v2_star(1.25, 2.5, 3.75, .1, .2, .3, 4.0, -5.0, 12.5,
                      2.1, 1.0, 0xFE332211, .05, 42, 1234567890123, "Alpha|HIP 42")
    s2 = make_v2_star(-5.0, 7.0, 9.0, -1., 2., -3., 0.5, -0.25, 0.0,
                      4.5, 3.2, 0x7F887766, .06, -1, 2234567890123, "β Centauri")
    s3 = make_v2_star(0.0, 0.0, 1.0, 0., 0., 0., float("nan"), float("nan"), float("nan"),
                      5.0, 4.0, 0xFEAABBCC, .07, -1, 3234567890123, "")
    (source / "particles_000001.bin").write_bytes(struct.pack(">iii", -1, 2, 2) + s1 + s2)
    # This file demonstrates a different zero-only trailer length (not a magic 84).
    (source / "particles_000002.bin").write_bytes(struct.pack(">iii", -1, 2, 1) + s3 + bytes(17))
    (source.parent / "dataset.json").write_text(json.dumps({"name":"synthetic","nobjects":3}),encoding="utf-8")
    # Gaia Sky metadata v0: two octant nodes with local star counts summing to 3.
    def octant_v0(page, stars):
        return struct.pack(">i3f3f8i4i", page, 0,0,0, 1,1,1, *([-1]*8), 0,stars,stars,0)
    (source.parent / "metadata.bin").write_bytes(struct.pack(">i",2)+octant_v0(1,2)+octant_v0(2,1))
    return source


def build_fixture(root: Path):
    source=create_source(root)
    work=root/"work"; work.mkdir()
    p1=g.translate_source(source,work,allow_zero_padding=True,progress=False)
    manifest=p1["manifest"]
    mh=g.canonical_manifest_digest(manifest)
    stage=root/"stage";stage.mkdir()
    exp=g.export_gsbx2(p1["ledger"],mh,manifest,stage,progress=False)
    return source,p1,stage,manifest,exp


def mutate_file(path: Path, fn):
    b=bytearray(path.read_bytes());fn(b);path.write_bytes(b)


def rewrite_csv_cell(path: Path, row_index: int, column: str, value: str):
    with path.open("r",encoding="utf-8",newline="") as f:
        rows=list(csv.DictReader(f)); fields=list(rows[0].keys())
    rows[row_index][column]=value
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=fields,lineterminator="\n");w.writeheader();w.writerows(rows)


def remove_csv_row(path: Path, row_index: int):
    with path.open("r",encoding="utf-8",newline="") as f: rows=list(csv.reader(f))
    del rows[row_index+1]
    with path.open("w",encoding="utf-8",newline="") as f: csv.writer(f,lineterminator="\n").writerows(rows)


def append_byte(path: Path):
    with path.open("ab") as f: f.write(b"X")


def remove_binary_last_record(path: Path):
    b=bytearray(path.read_bytes())
    # Remove record 2 (the last) while shifting following sections; leave stale
    # section checksums so the validator must flag the mismatch as well.
    del b[1024:1280]
    struct.pack_into("<Q",b,32,2)
    struct.pack_into("<Q",b,48,512)
    struct.pack_into("<Q",b,56,1024)
    struct.pack_into("<Q",b,72,1068)
    struct.pack_into("<Q",b,88,len(b))
    path.write_bytes(b)


def mutate_nan_payload_and_refresh_digest(path: Path):
    b=bytearray(path.read_bytes())
    # Third record's mu_alpha is a source NaN. Change only its IEEE-754
    # payload and refresh the section checksum: semantic/reference validation
    # must still reject the altered value.
    field=512 + 2*256 + 128
    struct.pack_into("<Q",b,field,0x7ff8000000000001)
    end=512 + 3*256
    b[96:128]=hashlib.sha256(b[512:end]).digest()
    path.write_bytes(b)

def rewrite_csv_header(path: Path):
    with path.open("r",encoding="utf-8",newline="") as f: rows=list(csv.reader(f))
    rows[0][0]="wrong_record_index"
    with path.open("w",encoding="utf-8",newline="") as f: csv.writer(f,lineterminator="\n").writerows(rows)


def corruption_cases(base: Path, exp: dict, manifest: dict, ledger: Path):
    cases=[]
    def run_case(name, artifact, change):
        d=base/("case_"+str(len(cases))); d.mkdir()
        for src in ("gaia_stars.bin","gaia_catalog.csv","gaia_names.csv"):
            shutil.copy2(base/"valid"/src,d/src)
        p=d/artifact; change(p)
        result=g.verify_gsbx2(ledger,manifest,d/"gaia_stars.bin",d/"gaia_catalog.csv",d/"gaia_names.csv",progress=False)
        cases.append({"corruption":name,"location":artifact,"expected":"FAIL","actual":"FAIL" if not result["pass"] else "PASS",
                      "pass":not result["pass"],"errors":result["errors"][:3]})

    def flip(off):return lambda p:mutate_file(p,lambda b:b.__setitem__(off,b[off]^0x01))
    run_case("binary position float bit flip","gaia_stars.bin",flip(512+80))
    run_case("binary identifier bit flip","gaia_stars.bin",flip(512+0))
    run_case("binary velocity float bit flip","gaia_stars.bin",flip(512+104))
    run_case("binary string offset bit flip","gaia_stars.bin",flip(512+52))
    run_case("binary reserved record padding","gaia_stars.bin",flip(512+252))
    run_case("binary header coordinate code","gaia_stars.bin",flip(224))
    run_case("binary header checksum","gaia_stars.bin",flip(96))
    run_case("binary raw source payload","gaia_stars.bin",lambda p:mutate_file(p,lambda b:b.__setitem__(-1,b[-1]^1)))
    run_case("binary string-table byte","gaia_stars.bin",lambda p:mutate_file(p,lambda b:b.__setitem__(struct.unpack_from("<Q",b,56)[0],b[struct.unpack_from("<Q",b,56)[0]]^1)))
    run_case("binary trailing byte","gaia_stars.bin",append_byte)
    run_case("binary truncate","gaia_stars.bin",lambda p:p.write_bytes(p.read_bytes()[:-1]))
    run_case("binary declared record count","gaia_stars.bin",lambda p:mutate_file(p,lambda b:struct.pack_into("<Q",b,32,4)))
    run_case("binary remove a record","gaia_stars.bin",remove_binary_last_record)
    run_case("binary record swap","gaia_stars.bin",lambda p:mutate_file(p,lambda b:b.__setitem__(slice(512,1024),b[768:1024]+b[512:768])))
    run_case("binary duplicate record","gaia_stars.bin",lambda p:mutate_file(p,lambda b:b.__setitem__(slice(768,1024),b[512:768])))
    run_case("binary NaN injection","gaia_stars.bin",lambda p:mutate_file(p,lambda b:struct.pack_into("<d",b,512+80,float("nan"))))
    run_case("binary NaN payload changed with refreshed section digest","gaia_stars.bin",mutate_nan_payload_and_refresh_digest)
    run_case("multiple binary fields simultaneously","gaia_stars.bin",lambda p:mutate_file(p,lambda b:(b.__setitem__(512+8,b[512+8]^1),b.__setitem__(512+104,b[512+104]^1),b.__setitem__(512+252,3))))
    # Exercise each explicitly mapped fixed-record field independently. Refresh
    # the record-section checksum so the reference comparison, not merely SHA-256,
    # has to identify the wrong value.
    for field_name,(offset,fmt) in g.GSBX2_MAP.items():
        def mutate_mapped_field(path, offset=offset):
            def change(b):
                b[512+offset] ^= 1
                end=512+3*256
                b[96:128]=hashlib.sha256(b[512:end]).digest()
            mutate_file(path,change)
        run_case(f"binary field map: {field_name}","gaia_stars.bin",mutate_mapped_field)
    run_case("CSV numeric value","gaia_catalog.csv",lambda p:rewrite_csv_cell(p,0,"vy_internal_unit_per_year","999999"))
    run_case("CSV identifier","gaia_catalog.csv",lambda p:rewrite_csv_cell(p,0,"gaia_source_id","0"))
    run_case("CSV string","gaia_catalog.csv",lambda p:rewrite_csv_cell(p,0,"names","CORRUPTED"))
    for column in g.CSV_COLUMNS:
        run_case(f"CSV every-field map: {column}","gaia_catalog.csv",
                 lambda p,column=column:rewrite_csv_cell(p,0,column,"CORRUPTED_CELL"))
    for column in g.NAMES_COLUMNS:
        run_case(f"names CSV every-field map: {column}","gaia_names.csv",
                 lambda p,column=column:rewrite_csv_cell(p,0,column,"CORRUPTED_CELL"))
    run_case("CSV remove row","gaia_catalog.csv",lambda p:remove_csv_row(p,1))
    run_case("CSV header field","gaia_catalog.csv",lambda p:rewrite_csv_header(p))
    run_case("CSV truncate","gaia_catalog.csv",lambda p:p.write_text("record_index,origin_file\n0,short\n",encoding="utf-8"))
    run_case("names CSV alias","gaia_names.csv",lambda p:rewrite_csv_cell(p,0,"name","Wrong Alias"))
    run_case("names CSV remove row","gaia_names.csv",lambda p:p.write_text("record_index,alias_index,name,hip_stored,hip_from_name,gaia_source_id\n",encoding="utf-8"))
    return cases


def run_corruption_suite() -> dict:
    with tempfile.TemporaryDirectory(prefix="gaia_corruption_test_") as td:
        root=Path(td); source,p1,stage,manifest,exp=build_fixture(root)
        clean=g.verify_gsbx2(p1["ledger"],manifest,stage/"gaia_stars.bin",stage/"gaia_catalog.csv",stage/"gaia_names.csv",progress=False)
        # Independent expected controls: clean binary/CSV/name outputs all pass.
        cases=[]; valid=root/"valid";valid.mkdir()
        for f in ("gaia_stars.bin","gaia_catalog.csv","gaia_names.csv"):shutil.copy2(stage/f,valid/f)
        cases=corruption_cases(root,exp,manifest,p1["ledger"])
        return {"pass":clean["pass"] and all(c["pass"] for c in cases),
                "clean_control":{"pass":clean["pass"],"records":clean.get("records"),"errors":clean["errors"][:5]},
                "corruption_tests":cases,"passed":sum(c["pass"] for c in cases),"total":len(cases)}


def create_legacy_export(ledger: Path, manifest: dict, folder: Path):
    folder.mkdir(exist_ok=True)
    recs=bytearray(); names=bytearray(); cat=[]; name_rows=[]; nameoff=0
    for gi,fi,li,so,v,raw in g.canonical_records(ledger):
        r=g.decode_canonical_record(raw,v,fi,li,so,gi); d=g.derived(r); hn=g.hip_from_aliases(r["aliases"])
        ty=r["tycho"] or (0,0,0)
        flags=(1 if r["name_raw"] else 0)|(2 if r["hip"] is not None else 0)|(4 if hn is not None else 0)|\
              (8 if r["teff"] is not None else 0)|(16 if r["logg"] is not None else 0)|(32 if r["mh"] is not None else 0)|(64 if r["tycho"] is not None else 0)
        values=[r["source_id"],-1 if r["hip"] is None else r["hip"],-1 if hn is None else hn,
          *ty,flags,v,len(r["aliases"]),fi,li,nameoff,len(r["name_raw"]),r["color_bits"],
          r["x"],r["y"],r["z"],r["vx"],r["vy"],r["vz"],r["mu_a"],r["mu_d"],r["rv"],
          r["appmag"],r["absmag"],r["size"],float("nan") if r["teff"] is None else r["teff"],
          float("nan") if r["logg"] is None else r["logg"],float("nan") if r["mh"] is None else r["mh"],
          d["x_equatorial_pc"],d["y_equatorial_pc"],d["z_equatorial_pc"],d["vx_equatorial_km_s"],d["vy_equatorial_km_s"],d["vz_equatorial_km_s"],
          (r["color_bits"]>>0)&255,(r["color_bits"]>>8)&255,(r["color_bits"]>>16)&255,(r["color_bits"]>>24)&255,0]
        recs.extend(g.LEGACY_STRUCT.pack(*values))
        names.extend(r["name_raw"]); nameoff+=len(r["name_raw"])
        cat.append(g._legacy_csv_reference(r,d,gi,manifest["input_files"][fi]["name"]))
        for ai,alias in enumerate(r["aliases"]):name_rows.append([str(gi),str(ai),alias,"" if r["hip"] is None else str(r["hip"]),"" if hn is None else str(hn),str(r["source_id"])])
    header=bytearray(256);struct.pack_into("<4sIIIQQQII",header,0,b"GSBX",1,256,208,len(cat),256+len(recs),len(names),0x01020304,1)
    struct.pack_into("<d",header,48,g.IU_TO_M);struct.pack_into("<d",header,56,g.IU_TO_KM);struct.pack_into("<d",header,64,g.IU_TO_PC)
    struct.pack_into("<d",header,72,g.JULIAN_YEAR_S);struct.pack_into("<d",header,80,g.IU_PER_JULIAN_YEAR_TO_KM_S)
    struct.pack_into("<I",header,88,1);struct.pack_into("<I",header,92,1);struct.pack_into("<32s",header,96,b"GSBX v1 raw Gaia Sky particle export")
    (folder/"gaia_stars.bin").write_bytes(header+recs+names)
    with (folder/"gaia_catalog.csv").open("w",encoding="utf-8",newline="") as f:
        w=csv.writer(f,lineterminator="\n");w.writerow(g.LEGACY_CSV_COLUMNS);w.writerows(cat)
    with (folder/"gaia_names.csv").open("w",encoding="utf-8",newline="") as f:
        w=csv.writer(f,lineterminator="\n");w.writerow(g.NAMES_COLUMNS);w.writerows(name_rows)


class PipelineTests(unittest.TestCase):
    def test_clean_control_and_all_corruption_cases(self):
        result=run_corruption_suite()
        self.assertTrue(result["pass"],json.dumps(result,indent=2))

    def test_legacy_reader_and_migration_source_control(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);source,p1,stage,manifest,exp=build_fixture(root)
            legacy=root/"legacy";create_legacy_export(p1["ledger"],manifest,legacy)
            result=g.verify_legacy208(p1["ledger"],manifest,legacy/"gaia_stars.bin",legacy/"gaia_catalog.csv",legacy/"gaia_names.csv")
            self.assertTrue(result["pass"],json.dumps(result,indent=2))

    def test_variable_zero_padding_is_reported(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td); source=create_source(root); work=root/"w";work.mkdir()
            result=g.translate_source(source,work,True,False)
            tails=[x["trailing_bytes"] for x in result["manifest"]["input_files"]]
            self.assertEqual(tails,[0,17])
            self.assertNotEqual(tails[0],tails[1])

    def test_zero_padding_is_not_enabled_by_default_and_legacy_missing_file_is_reported(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td); source=create_source(root); work=root/"work"; work.mkdir()
            # The fixture builder emits exact-EOF files. Append an all-zero region to prove
            # the Python API default is strict unless explicitly opted in.
            particle=next(source.glob("particles*.bin"))
            particle.write_bytes(particle.read_bytes()+bytes(84))
            with self.assertRaises(g.PipelineError):
                g.translate_source(source,work,progress=False)
            result=g.translate_source(source,work,allow_zero_padding=True,progress=False)
            missing=g.verify_legacy208(result["ledger"],result["manifest"],root/"absent.bin",
                                       root/"absent.csv",root/"absent_names.csv")
            self.assertFalse(missing["pass"])
            self.assertEqual(missing["error_count"],1)
            self.assertEqual(missing["scientific_certification"],"NOT_CERTIFIED")

    def test_output_and_work_directories_cannot_modify_particle_source(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);source=create_source(root);work=root/"external_work";work.mkdir()
            with self.assertRaises(g.PipelineError):
                g.run_pipeline(source,source/"exports","new",None,work,False,True,progress=False)
            self.assertFalse((source/"exports").exists())
            with self.assertRaises(g.PipelineError):
                g.run_pipeline(source,root/"exports","new",None,source/"work",False,True,progress=False)
            self.assertFalse((source/"work").exists())

    def test_verify_work_directory_must_be_outside_export(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td); source=create_source(root); exports=root/"exports"
            self.assertEqual(g.run_pipeline(source,exports,"new",None,None,False,True,progress=False),0)
            before={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in exports.iterdir() if p.is_file()}
            with self.assertRaises(g.PipelineError):
                g.run_pipeline(source,exports,"verify",None,exports/"temporary_work",False,False,progress=False)
            self.assertFalse((exports/"temporary_work").exists())
            after={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in exports.iterdir() if p.is_file()}
            self.assertEqual(before,after)

    def test_metadata_snapshots_and_both_metadata_versions(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td); source=create_source(root); work=root/"work"; work.mkdir()
            p1=g.translate_source(source,work,allow_zero_padding=True,progress=False)
            manifest=p1["manifest"]
            self.assertEqual(manifest["metadata"]["version"],0)
            snap=manifest["source_metadata_snapshots"]
            self.assertEqual(base64.b64decode(snap["metadata"]["base64"]),(root/"metadata.bin").read_bytes())
            self.assertEqual(base64.b64decode(snap["dataset_descriptor"]["base64"]),(root/"dataset.json").read_bytes())
            self.assertEqual(manifest["input_files"][0]["header_bytes_hex"],
                             (source/"particles_000001.bin").read_bytes()[:12].hex())
            # Rewrite metadata as annotated v1 using 64-bit page and child IDs.
            def octant_v1(page, stars):
                return struct.pack(">q3f3f8q4i",page,0,0,0,1,1,1,*([-1]*8),0,stars,stars,0)
            (root/"metadata.bin").write_bytes(struct.pack(">iii",-1,1,2)+octant_v1(1,2)+octant_v1(2,1))
            work2=root/"work_v1";work2.mkdir()
            p2=g.translate_source(source,work2,allow_zero_padding=True,progress=False)
            self.assertEqual(p2["manifest"]["metadata"]["version"],1)
            self.assertEqual(p2["manifest"]["metadata"]["star_count_sum"],3)

    def test_canonical_manifest_digest_is_independent_of_local_paths(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td); (root/"a").mkdir(); source_a=create_source(root/"a")
            work_a=root/"work_a";work_a.mkdir()
            p1=g.translate_source(source_a,work_a,allow_zero_padding=True,progress=False)
            source_b=root/"relocated"/"particles";source_b.parent.mkdir()
            shutil.copytree(source_a,source_b)
            shutil.copy2(root/"a"/"metadata.bin",source_b.parent/"metadata.bin")
            shutil.copy2(root/"a"/"dataset.json",source_b.parent/"dataset.json")
            work_b=root/"work_b";work_b.mkdir()
            p2=g.translate_source(source_b,work_b,allow_zero_padding=True,progress=False)
            self.assertNotEqual(p1["manifest"]["source_directory"],p2["manifest"]["source_directory"])
            self.assertEqual(g.canonical_manifest_digest(p1["manifest"]),g.canonical_manifest_digest(p2["manifest"]))

    def test_structured_jsonl_event_log(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);source=create_source(root);exports=root/"exports";log=root/"events.jsonl"
            g.configure_json_logging(log)
            try:
                self.assertEqual(g.run_pipeline(source,exports,"new",None,None,False,True,progress=False),0)
            finally:
                g.configure_json_logging(None)
            events=[json.loads(line) for line in log.read_text(encoding="utf-8").splitlines()]
            names={x["event"] for x in events}
            self.assertIn("pipeline_started",names)
            self.assertIn("pass1_completed",names)
            self.assertIn("promotion_committed",names)

    def test_nonzero_trailer_rejected(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td); source=create_source(root)
            p=source/"particles_000002.bin";p.write_bytes(p.read_bytes()[:-1]+b"X")
            work=root/"w";work.mkdir()
            with self.assertRaises(g.PipelineError):g.translate_source(source,work,True,False)

    def test_coordinate_reference_axes(self):
        self.assertEqual(g.equatorial_transform(0,0,1),(1,0,0))
        self.assertEqual(g.equatorial_transform(1,0,0),(0,1,0))
        self.assertEqual(g.equatorial_transform(0,1,0),(0,0,1))
        ra,dec,d=g.angles_distance(0,1,0)
        self.assertAlmostEqual(ra,90);self.assertAlmostEqual(dec,0);self.assertEqual(d,1)

    def test_all_source_versions_decode_and_round_trip(self):
        builders=[(0,None,make_v0_star),(1,None,make_v1_star),(3,3,make_v3_star),(4,4,make_v4_star)]
        for version,annotated,builder in builders:
            with self.subTest(version=version), tempfile.TemporaryDirectory() as td:
                root=Path(td);source=root/"particles";source.mkdir()
                payload=builder()
                header=struct.pack(">iii",-1,version,1) if annotated is not None else struct.pack(">i",1)
                (source/"particles_000001.bin").write_bytes(header+payload)
                work=root/"work";work.mkdir()
                p1=g.translate_source(source,work,allow_zero_padding=False,progress=False)
                self.assertEqual(p1["manifest"]["versions_by_file"],{version:1})
                mh=g.canonical_manifest_digest(p1["manifest"]);stage=root/"stage";stage.mkdir()
                g.export_gsbx2(p1["ledger"],mh,p1["manifest"],stage,progress=False)
                valid=g.verify_gsbx2(p1["ledger"],p1["manifest"],stage/"gaia_stars.bin",
                                     stage/"gaia_catalog.csv",stage/"gaia_names.csv",progress=False)
                self.assertTrue(valid["pass"],json.dumps(valid,indent=2))
                rec=next(g.canonical_records(p1["ledger"]))
                decoded=g.decode_canonical_record(rec[-1],rec[4],rec[1],rec[2],rec[3],rec[0])
                self.assertEqual(decoded["source_id"],{0:1000,1:1001,3:1003,4:1004}[version])
                if version==0:self.assertEqual(decoded["tycho"],(11,22,33))
                if version==3:self.assertEqual(decoded["teff"],5772.0)
                if version==4:
                    self.assertEqual(decoded["logg"],struct.unpack(">f",struct.pack(">f",4.2))[0])
                    self.assertEqual(decoded["mh"],-0.25)

    def test_source_id_64bit_preserved(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);source=create_source(root);work=root/"w";work.mkdir()
            p1=g.translate_source(source,work,True,False)
            ids=[g.decode_canonical_record(raw,v,fi,li,so,gi)["source_id"]
                 for gi,fi,li,so,v,raw in g.canonical_records(p1["ledger"])]
            self.assertEqual(ids,[1234567890123,2234567890123,3234567890123])

    def test_new_verify_overwrite_modes_and_read_only_verification(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td); source=create_source(root); exports=root/"exports"
            self.assertEqual(g.run_pipeline(source,exports,"new",None,None,False,True,progress=False),0)
            self.assertTrue((exports/"gaia_stars.bin").is_file())
            self.assertEqual(g.run_pipeline(source,exports,"new",None,None,False,True,progress=False),0)
            self.assertTrue((exports/"gaia_stars_2.bin").is_file())
            before={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in exports.iterdir() if p.is_file()}
            self.assertEqual(g.run_pipeline(source,exports,"verify",None,None,False,True,progress=False),0)
            after={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in exports.iterdir() if p.is_file()}
            self.assertEqual(before,after,"verify mode modified an existing export artifact")
            self.assertEqual(g.run_pipeline(source,exports,"overwrite","1",None,False,True,progress=False),0)
            self.assertTrue((exports/"gaia_stars.bin").is_file())
            self.assertFalse(any(p.name.endswith(".backup") or p.name.endswith(".rollback") for p in exports.iterdir()))

    def test_export_stage_is_created_on_destination_volume_and_cleaned(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td); source=create_source(root); exports=root/"exports"
            observed=[]
            original=g.export_gsbx2
            def capture_stage(ledger, manifest_hash, manifest, stage, progress=True):
                stage_path=Path(stage)
                observed.append(stage_path)
                self.assertEqual(stage_path.parent.resolve(), exports.resolve().parent)
                self.assertTrue(stage_path.name.startswith(".gaia_export_stage_"))
                return original(ledger,manifest_hash,manifest,stage,progress)
            g.export_gsbx2=capture_stage
            try:
                self.assertEqual(g.run_pipeline(source,exports,"new",None,root/"canonical_work",False,True,progress=False),0)
            finally:
                g.export_gsbx2=original
            self.assertEqual(len(observed),1)
            self.assertFalse(observed[0].exists(),"temporary export stage should be removed after promotion")
            self.assertFalse(list(root.glob(".gaia_export_stage_*")),"staging directory leaked")
            self.assertTrue((exports/"gaia_stars.bin").is_file())

    def test_star_inspection_by_source_id_hip_alias_and_spatial_constraints(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);source=create_source(root);exports=root/"exports"
            self.assertEqual(g.run_pipeline(source,exports,"new",None,None,False,True,progress=False),0)
            by_id=g.inspect_export(exports,None,1234567890123,None,None)
            self.assertEqual(len(by_id),1)
            self.assertEqual(by_id[0]["names"],"Alpha|HIP 42")
            by_hip=g.inspect_export(exports,None,None,42,None)
            self.assertEqual(len(by_hip),1)
            by_name=g.inspect_export(exports,None,None,None,"β centauri")
            self.assertEqual(len(by_name),1)
            row=by_name[0]
            ra=float(row["ra_deg_derived"]);dec=float(row["dec_deg_derived"])
            cone=g.inspect_export(exports,None,None,None,"β Centauri",center_ra=ra,center_dec=dec,radius_deg=0.01)
            self.assertEqual(len(cone),1)
            xyz=tuple(float(row[k]) for k in ("x_equatorial_pc","y_equatorial_pc","z_equatorial_pc"))
            around=g.inspect_export(exports,None,None,None,"β Centauri",observer_xyz_pc=xyz,radius_pc=0.001)
            self.assertEqual(len(around),1)
            outside=g.inspect_export(exports,None,None,None,"β Centauri",observer_xyz_pc=(100.0,100.0,100.0),radius_pc=0.001)
            self.assertEqual(len(outside),0)

    def test_legacy_verify_and_migrate_mode(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td);source=create_source(root);work=root/"legacy_work";work.mkdir()
            p1=g.translate_source(source,work,allow_zero_padding=True,progress=False)
            exports=root/"exports";create_legacy_export(p1["ledger"],p1["manifest"],exports)
            before={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in exports.iterdir() if p.is_file()}
            self.assertEqual(g.run_pipeline(source,exports,"verify","1",None,False,True,progress=False),0)
            after={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in exports.iterdir() if p.is_file()}
            self.assertEqual(before,after,"legacy verify must not modify export files")
            self.assertEqual(g.run_pipeline(source,exports,"migrate",None,None,False,True,progress=False),0)
            self.assertTrue((exports/"gaia_stars_2.bin").is_file())
            migration=json.loads((exports/"import_report_2.json").read_text(encoding="utf-8"))
            self.assertEqual(migration["export"]["migrated_from_legacy_version"],1)
            self.assertTrue(migration["export"]["legacy_pre_migration_verification"]["pass"])
            migration_report=json.loads((exports/"migration_report_2.json").read_text(encoding="utf-8"))
            self.assertEqual(migration_report["migration_status"],"PASS")
            self.assertTrue((exports/"migration_report_2.md").is_file())

    def test_promotion_rolls_back_new_destination_after_post_rename_fsync_failure(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td); output=root/"out"; output.mkdir(); stage=root/"stage"; stage.mkdir()
            names={"bin":"gaia_stars.bin"}
            (stage/names["bin"]).write_bytes(b"NEW")
            original=g._fsync_directory
            calls={"output":0}
            def fail_after_rename(path):
                if Path(path)==output:
                    calls["output"]+=1
                    if calls["output"]==2:
                        raise OSError("injected directory fsync failure after rename")
                return original(path)
            g._fsync_directory=fail_after_rename
            try:
                with self.assertRaises(g.PipelineError):
                    g.transactional_promote(stage,output,names,("bin",))
            finally:
                g._fsync_directory=original
            self.assertFalse((output/names["bin"]).exists(),"new destination must be removed on rollback")
            self.assertFalse((output/".gaia_promotion_transaction.json").exists())

    def test_promotion_rollback_and_interrupted_recovery(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td); output=root/"out"; output.mkdir(); stage=root/"stage";stage.mkdir()
            names={"bin":"gaia_stars.bin","csv":"gaia_catalog.csv"}
            (output/names["bin"]).write_bytes(b"OLD")
            (stage/names["bin"]).write_bytes(b"NEW")
            with self.assertRaises(g.PipelineError):
                g.transactional_promote(stage,output,names,("bin","csv"))
            self.assertEqual((output/names["bin"]).read_bytes(),b"OLD")
            # Simulate process death after an absent destination was installed
            # but before the journal's installed marker was persisted.
            newfile=output/"new_artifact.bin";newfile.write_bytes(b"UNCOMMITTED")
            tx={"state":"promoting","items":[{"destination":str(newfile),"backup":None,"installed":False}]}
            (output/".gaia_promotion_transaction.json").write_text(json.dumps(tx),encoding="utf-8")
            g.recover_promotion(output)
            self.assertFalse(newfile.exists())
            self.assertFalse((output/".gaia_promotion_transaction.json").exists())


if __name__=="__main__":unittest.main(verbosity=2)
