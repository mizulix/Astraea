# GSBX2 Binary Format Specification — Version 2

## 1. General

- Magic: 8 bytes `GSBX2\r\n\x1a`
- Format version: `u32 = 2`
- Endianness: little-endian for all numeric fields
- Header: 512 bytes
- Fixed record: 256 bytes
- Records are followed by a UTF-16BE name table and then an exact copy of all original per-star source record byte sequences.
- No implicit compiler padding is used in the serialized record.
- Reserved bytes must be zero.

All offsets below are byte offsets from the beginning of the file unless explicitly stated as relative to a section.

## 2. Header layout

| Offset | Type | Field | Required value / interpretation |
|---:|---|---|---|
| 0 | `char[8]` | magic | `GSBX2\r\n\x1a` |
| 8 | `u32` | version | 2 |
| 12 | `u32` | header_bytes | 512 |
| 16 | `u32` | endian_marker | `0x01020304` |
| 20 | `u32` | required_flags | 3 (bit 0 names section; bit 1 source raw-record section) |
| 24 | `u32` | record_bytes | 256 |
| 28 | `u32` | reserved0 | 0 |
| 32 | `u64` | record_count | Number of fixed records |
| 40 | `u64` | records_offset | 512 |
| 48 | `u64` | records_bytes | `record_count * 256` |
| 56 | `u64` | names_offset | Immediately after records |
| 64 | `u64` | names_bytes | Exact UTF-16BE name-table extent |
| 72 | `u64` | source_raw_offset | Immediately after names |
| 80 | `u64` | source_raw_bytes | Exact original source-record byte extent |
| 88 | `u64` | file_bytes | Exact file length / EOF |
| 96 | `byte[32]` | records_sha256 | SHA-256 of fixed-record section |
| 128 | `byte[32]` | names_sha256 | SHA-256 of names section |
| 160 | `byte[32]` | source_raw_sha256 | SHA-256 of original raw-record section |
| 192 | `byte[32]` | source_manifest_sha256 | Digest of stable source identity manifest |
| 224 | `u32` | coordinate_code | 1 = Gaia Sky equatorial Cartesian axis order `(Zgs, Xgs, Ygs)`; origin is not asserted |
| 228 | `u32` | epoch_code | 0 = no explicit per-record epoch asserted |
| 232 | `u32` | position_unit_code | 1 = Gaia Sky internal unit (IU), `1 IU = 1e9 m` |
| 236 | `u32` | velocity_unit_code | 1 = source velocity in IU/year; Julian-year conversion is an assumption |
| 240 | `u32` | proper_motion_unit_code | 0 = source-native value; exact semantic/unit convention unresolved |
| 244 | `u32` | radial_velocity_unit_code | 0 = source-native value; exact generator provenance unresolved |
| 248 | `f64` | reference_epoch_jyear | 0.0 = unspecified, not a claim that epoch is J2000 |
| 256 | `f64` | iu_to_m | `1e9` |
| 264 | `f64` | iu_to_pc | IAU parsec conversion constant used by this exporter |
| 272 | `f64` | julian_year_seconds | `31557600` |
| 280 | `f64` | iu_per_year_to_km_s | `1e6 / 31557600` |
| 288 | `byte[32]` | coordinate_descriptor | Fixed ASCII descriptor, NUL-padded |
| 320 | `byte[64]` | physical_semantics_descriptor | Fixed ASCII descriptor, NUL-padded |
| 384–511 | `byte[128]` | reserved | All zero |

### 2.1 Section offsets

Let `N` be record count, `R = 256*N`, `S` be name bytes and `P` be raw source-record bytes:

- `records_offset = 512`
- `names_offset = 512 + R`
- `source_raw_offset = 512 + R + S`
- `file_bytes = 512 + R + S + P`

The verifier checks exact adjacency and exact EOF. Gaps, overlaps, unaccounted bytes, unsupported semantic codes, or nonzero reserved bytes are rejected.

## 3. Fixed record layout (256 bytes)

All multibyte fields are little-endian. `q` is signed 64-bit, `i` signed 32-bit, `I` unsigned 32-bit, `H` unsigned 16-bit, `Q` unsigned 64-bit, `d` IEEE-754 binary64, and `B` unsigned 8-bit.

| Offset | Type | Field | Meaning |
|---:|---|---|---|
| 0 | `q` | source_id_raw | Exact signed 64-bit identifier value from Gaia Sky SourceID slot; HIP-only object provenance is not independently certified |
| 8 | `i` | hip_stored | Source HIP integer; `-1` only when the source version has no HIP integer field; otherwise stored value is retained |
| 12 | `i` | hip_from_name | Parsed from first alias beginning `HIP `; `-1` if absent |
| 16 | `i` | tycho0 | First source Tycho integer, or zero placeholder when absent |
| 20 | `i` | tycho1 | Second source Tycho integer, or zero placeholder when absent |
| 24 | `i` | tycho2 | Third source Tycho integer, or zero placeholder when absent |
| 28 | `I` | flags | Bit flags defined below |
| 32 | `H` | source_version | Original Gaia Sky particle version |
| 34 | `H` | alias_count | Number of non-empty `|`-separated aliases |
| 36 | `I` | origin_file_index | Index into ordered `input_files` manifest list |
| 40 | `I` | origin_record_index | Zero-based record index inside source particle file |
| 44 | `Q` | source_byte_offset | Original source file byte offset of this record |
| 52 | `Q` | name_offset | Byte offset relative to name section |
| 60 | `I` | name_nbytes | Number of UTF-16BE bytes; excludes source name-length prefix |
| 64 | `Q` | source_raw_offset | Byte offset relative to original raw-record section |
| 72 | `I` | source_raw_nbytes | Exact number of original source-record bytes, including name-length prefix and name bytes |
| 76 | `I` | color_bits | Original packed libGDX RGBA float bit pattern as a big-endian source integer value |
| 80 | `d` | x_iu | Original Gaia Sky X, internal units |
| 88 | `d` | y_iu | Original Gaia Sky Y, internal units |
| 96 | `d` | z_iu | Original Gaia Sky Z, internal units |
| 104 | `d` | vx_iu_per_year | Original Gaia Sky Vx, IU/year |
| 112 | `d` | vy_iu_per_year | Original Gaia Sky Vy, IU/year |
| 120 | `d` | vz_iu_per_year | Original Gaia Sky Vz, IU/year |
| 128 | `d` | mu_alpha_raw | Original source proper-motion field 1, unmodified |
| 136 | `d` | mu_delta_raw | Original source proper-motion field 2, unmodified |
| 144 | `d` | radvel_raw | Original source radial-velocity field, unmodified |
| 152 | `d` | apparent_magnitude | Original apparent magnitude |
| 160 | `d` | absolute_magnitude | Original absolute magnitude |
| 168 | `d` | rendering_size | Original Gaia Sky rendering size |
| 176 | `d` | teff_K | Effective temperature where present; NaN where source version has no field |
| 184 | `d` | logg_log10_cgs | Surface gravity where present; NaN where source version has no field |
| 192 | `d` | metallicity_dex | Metallicity where present; NaN where source version has no field |
| 200 | `d` | x_equatorial_pc | Derived `Zgs * IU_TO_PC` |
| 208 | `d` | y_equatorial_pc | Derived `Xgs * IU_TO_PC` |
| 216 | `d` | z_equatorial_pc | Derived `Ygs * IU_TO_PC` |
| 224 | `d` | vx_equatorial_km_s_julian_year_assumption | Derived `Vz * 1e6 / 31557600` |
| 232 | `d` | vy_equatorial_km_s_julian_year_assumption | Derived `Vx * 1e6 / 31557600` |
| 240 | `d` | vz_equatorial_km_s_julian_year_assumption | Derived `Vy * 1e6 / 31557600` |
| 248 | `B` | color_r | Low byte of packed color bits |
| 249 | `B` | color_g | Bits 8–15 |
| 250 | `B` | color_b | Bits 16–23 |
| 251 | `B` | color_a | Bits 24–31; libGDX may clear alpha's low bit |
| 252–255 | `byte[4]` | reserved | All zero |

The record stores raw f32-source values as f64 numeric values for uniformity. The appended original raw-record section retains the exact original source bytes, including float32 bit patterns and name-length encoding.

## 4. Flags

| Bit | Mask | Meaning |
|---:|---:|---|
| 0 | `0x0001` | Source name payload non-empty |
| 1 | `0x0002` | Source particle version contains a HIP integer field (stored value retained even when negative) |
| 2 | `0x0004` | HIP number parsed from an alias |
| 3 | `0x0008` | Source version contains effective-temperature field |
| 4 | `0x0010` | Source version contains log-g field |
| 5 | `0x0020` | Source version contains metallicity field |
| 6 | `0x0040` | Source version contains Tycho identifiers |
| 7 | `0x0080` | Stored HIP integer equals source identifier slot; diagnostic only |
| 8 | `0x0100` | Radial-velocity source value is exactly zero; diagnostic only, not a missing-data declaration |
| 9 | `0x0200` | Cartesian-derived distance is 25 kpc within a small numeric tolerance; diagnostic only |

Unknown future bits are not defined in version 2. Readers should preserve or reject unknown bits according to their compatibility policy; this verifier expects exactly the bits derived from source data.

## 5. Name section

The section is a concatenation of the original UTF-16BE name payloads in record order. It contains no length prefixes and no terminators. Each record gives a byte offset relative to the beginning of this section and a byte length. Empty names have length zero. The original source record, including the original UTF-16 code-unit count prefix, is preserved in the raw source-record section.

## 6. Original raw source-record section

The section concatenates the exact bytes for every per-star source record, in global record order. It includes the source record's fixed-width fields, signed 32-bit name length, and original UTF-16BE name payload. It does not include the particle file header or any bytes after the declared records. File-level headers, source file SHA-256 values, record offsets, and any allowed zero-only trailing region are recorded in the canonical manifest.

## 7. Coordinate and unit semantics

Gaia Sky axes map to equatorial Cartesian axes as:

`(Xeq, Yeq, Zeq) = (Zgs, Xgs, Ygs)`.

The permutation is a proper rotation (determinant +1). The position conversion is `1 IU = 1e9 m`; the parsec conversion uses `1 pc = (648000/pi) AU` and `1 AU = 149597870.7 km`. Source Cartesian velocities are specified by Gaia Sky as IU/year. The exported km/s components use a Julian year of 365.25 days and are explicitly marked as an assumption.

The particle format does not encode a per-record reference epoch. The output therefore sets epoch code zero (unspecified). Proper-motion and radial-velocity raw values are preserved; the header does not invent an unverified unit or cos(dec) convention.

## 8. Validation expectations

A conforming verifier should check:

- Every header field and reserved byte
- All section offsets, sizes, adjacency and exact EOF
- Section SHA-256 values
- Every fixed-record field, including exact IEEE-754 representation (NaN payloads and signed zero included)
- Every record's source provenance and order
- Every string offset, length, code unit and source bytes
- Every source raw-record byte
- Every CSV header, row and cell
- Every alias-index row and metadata field
- Cross-section and source-manifest consistency

A checksum alone does not establish scientific correctness. A successful source-to-export verification is not an independent Gaia Archive measurement validation.
