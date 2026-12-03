# Gaia Sky DR3 Bright — Independent Import and Verification Pipeline

This package is a staged refactor of the original `gaiadecoder.py`. It is intended for reproducible source-to-export translation and verification, not as a claim that all Gaia DR3 physical semantics have been independently certified.

## Requirements

- Python 3.10 or newer
- Standard library only (no third-party packages)
- Read access to the original Gaia Sky particle directory
- Write access to a separate work directory and export directory
- Several GB of free disk space for a full 11.27-million-record conversion

The output uses a disk-backed canonical ledger. It does not keep all decoded stars or all identifiers in a Python set in RAM. SQLite is used for exact duplicate-ID detection.

## First run: tests only

```bash
python -m unittest -v test_gaia_pipeline
python gaiadecoder.py self-test
```

The current synthetic suite contains 19 unittest methods and 119 corruption-injection cases. It exercises a clean control, all mapped GSBX2 record fields, all CSV columns, all name-index columns, record reorder/removal/duplication, header and checksum damage, NaN-payload changes, legacy reads, migrations, and promotion recovery.

These synthetic tests do not replace a full run against the user's original 1,632 files.

## Operating modes

`--source` must identify the directory containing the original `particles*.bin` files. `--exports` identifies the separate directory containing or intended to contain the exports.

### Create a separate new version

```bash
python gaiadecoder.py run \
  --source "D:/Gaia/catalog/particles" \
  --exports "D:/Gaia/exports" \
  --mode new
```

This chooses the next available numeric version. Version 1 uses the unsuffixed names (`gaia_stars.bin`, `gaia_catalog.csv`, etc.); later versions use `_2`, `_3`, and so on. Existing versions are never overwritten in `new` mode.

### Overwrite an existing version

```bash
python gaiadecoder.py run \
  --source "D:/Gaia/catalog/particles" \
  --exports "D:/Gaia/exports" \
  --mode overwrite \
  --version 2
```

Without `--version`, overwrite chooses the newest existing version. Overwrite refuses to create the first export; use `new` for that. Staged artifacts are fully source-verified before promotion. Previous files are backed up under `.gaia_backups` on the destination volume and a transaction journal supports recovery after interruption.

### Verify an existing export (read-only)

```bash
python gaiadecoder.py run \
  --source "D:/Gaia/catalog/particles" \
  --exports "D:/Gaia/exports" \
  --mode verify
```

The highest numeric version is selected automatically. Use `--version 1` to select a specific version. Verification reads the original source and the selected export, builds a fresh canonical reference, compares every field and CSV cell, and writes reports beside (not inside) the export directory, in `exports_verification_reports`. The selected export directory is not modified. An explicitly supplied `--work-dir` inside the export directory is rejected to preserve read-only behavior.

### Migrate a legacy 208-byte GSBX v1 export

```bash
python gaiadecoder.py run \
  --source "D:/Gaia/catalog/particles" \
  --exports "D:/Gaia/exports" \
  --mode migrate \
  --version 1
```

Migration first verifies the old export against the original source. Only a passing legacy export can be migrated. The result is written as the next GSBX2 version; legacy files remain unchanged.

## Trailing bytes and padding

Strict exact EOF after the declared records is the default. The published Gaia Sky particle specification describes the header and per-record name payload but does not define a universal fixed 84-byte trailing structure.

Only after inspecting the actual files and deciding that a zero-only trailing region is an intentional source artifact, opt in with:

```bash
--allow-zero-padding
```

The importer then accepts only all-zero trailing bytes, records the exact length and SHA-256 for every affected file, and emits a warning/manifest classification. It does not assume every file has the same length. Non-zero trailing data is always rejected. An all-zero tail remains ambiguous: without upstream writer evidence, it cannot be proven not to be an undeclared all-zero record. Do not enable the option casually.

## Work directory and retained canonical reference

By default, the program creates a temporary work directory and removes it after the operation. Use `--work-dir` to choose where the canonical ledger and SQLite identifier index live. Export staging is always created beside the destination on the destination filesystem so final `os.replace` promotion remains same-volume and atomic. Work directories must be outside both the source and export directories. Add `--keep-canonical` to retain `canonical.gsc`, `canonical_manifest.json`, and the SQLite duplicate-ID database for inspection/reuse.

The canonical ledger stores, for each record, its original raw source-record bytes and provenance (global index, source file index, in-file index, source byte offset, and source format version). It is independent of GSBX2 serialization. The manifest includes source file SHA-256 values, counts, versions, exact source-file header bytes, byte-exact `metadata.bin` / `dataset.json` snapshots (base64 plus SHA-256), parsed octree metadata, distributions, anomalies, and timings. Allowed all-zero trailers are represented by their exact length and SHA-256; since they are proven all-zero, the exact bytes are reconstructible.

## Stellar lookup and basic filtering

```bash
python gaiadecoder.py inspect --exports "D:/Gaia/exports" --source-id 123456789012345678
python gaiadecoder.py inspect --exports "D:/Gaia/exports" --hip 91262
python gaiadecoder.py inspect --exports "D:/Gaia/exports" --name "Vega"
python gaiadecoder.py inspect --exports "D:/Gaia/exports" --distance-min-pc 10 --distance-max-pc 100 --magnitude-max 8
python gaiadecoder.py inspect --exports "D:/Gaia/exports" --center-ra-deg 279.23 --center-dec-deg 38.78 --radius-deg 2
```

The current inspector streams the CSV and is intentionally memory-bounded, but it is a linear scan. It is suitable for occasional inspection, not indexed high-frequency query workloads. Spatial indexes are a future optimization.

## Structured logging

Add `--log-jsonl "D:/Gaia/logs/import.jsonl"` to `run` for optional newline-delimited JSON events (pass starts/completions, verification outcome, promotion, and failures). In read-only `verify` mode, the log path must be outside the export directory. No log file is created unless requested.

## Reports

Successful export writes:

- `import_report*.json` and `.md`
- `validation_report*.json` and `.md`
- `migration_report*.json` and `.md` (migration mode only)
- `gaia_stars*.bin`
- `gaia_catalog*.csv`
- `gaia_names*.csv`

The validation report limits the inline error array to 10,000 entries; when an error log is produced, the full discrepancy stream is written to `validation_errors.jsonl` in the report directory. A source-to-export PASS is explicitly not a scientific certification.

## Important scientific limitations

- The output preserves raw position, velocity, proper-motion, radial-velocity, photometric, color, identifier, and source-record information. Raw source record bytes are also carried into GSBX2.
- Gaia Sky documents the original Cartesian velocity values as internal units per year. The Julian-year km/s fields are derived under an explicit 365.25-day assumption; raw values remain authoritative.
- The public particle-format page identifies proper motion and radial velocity fields but does not settle every upstream generator convention. Those columns are preserved and labeled as source-native rather than silently assigned unverified units or a cos(dec) correction.
- The source files do not encode an explicit per-record reference epoch. Gaia DR3's J2016.0 reference epoch must not automatically be assumed for every object in a merged bright/LOD catalog without checking provenance.
- The importer derives distance from the Cartesian position norm; it does not invert parallax.
- Gaia Sky documentation describes a 0.04 mas fallback parallax for certain negative-parallax stars, corresponding to 25 kpc. The importer flags 25 kpc values but does not claim that every such record came from that policy.
- Zero radial velocity is preserved as zero and counted as a diagnostic. It is not treated as missing without upstream evidence.
- SourceID/HIP equality is preserved and flagged. The source identifier slot is not silently rewritten or certified as a Gaia Archive source_id for HIP-only objects.
- Version 3 and 4 readers are retained from the previous implementation's writer-layout analysis, but those layouts need confirmation against the exact Gaia Sky writer release used for the source files.
- Stellar masses are not included. This catalog alone is not a REBOUND N-body mass model or a complete set of dynamical initial conditions.

See `GSBX2_FORMAT.md` for the binary specification and `AUDIT_AND_LIMITATIONS.md` for confirmed, unresolved, and unperformed checks.
