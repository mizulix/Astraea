# Implementation Status, Audit Decisions, and Limitations

## Confirmed from code and public documentation

- Gaia Sky particle records are big-endian. The published v2 file header is three signed 32-bit integers: `-1`, version `2`, and record count.
- The published v2 fixed record portion is 80 bytes before the variable UTF-16 name payload.
- The published v2 layout uses float64 positions, float32 velocity/proper-motion/radial-velocity/photometry/size values, a signed 32-bit HIP integer, a signed 64-bit source identifier slot, and a signed 32-bit UTF-16 code-unit length.
- Gaia Sky documents Cartesian velocities as internal units per year.
- Gaia Sky's internal coordinate axis mapping used here is `(Xeq,Yeq,Zeq)=(Zgs,Xgs,Ygs)`.
- Gaia Sky documents `1 IU = 1e9 m`.
- The 84-byte file trailer from the old importer is not present in the published particle layout as a universal required structure. The revised importer does not hardcode it.

## Confirmed software defects addressed

1. The previous parser required exactly 84 zero bytes after every annotated source file, while its own synthetic writers omitted those bytes. The revised parser uses strict EOF by default and makes zero-only trailer acceptance explicit and per-file.
2. The previous validator omitted several binary/CSV fields. The new verifier has a declarative, independent offset map and compares every record field and every CSV cell against a separately decoded canonical source ledger.
3. The previous promotion routine could fail to register a destination backup before attempting to install a new file. The revised transaction journal records intent before moves, keeps backups on the destination volume, fsyncs state/metadata where supported, and recovers interrupted transactions.
4. The previous self-test could raise an uncaught `FormatError` because of the 84-byte trailer assumption. The new test suite independently builds variable-length synthetic files and has no such fixed trailer dependency.
5. The old export verification was internally circular for some derived values. GSBX2 validation recalculates conversions using separately authored scalar formulas and compares exact bit patterns.
6. The old validator treated any NaN as equivalent. The revised validator compares exact IEEE-754 bit representations, including NaN payloads and signed zero.

## New architecture

### Pass 1 — source-only canonical translation

- Discovers `particles*.bin` files and sorts deterministically by numeric page suffix then filename.
- Parses metadata and dataset descriptor.
- Decodes each source record.
- Writes a disk-backed canonical ledger containing each exact per-star record byte sequence and provenance frame.
- Uses SQLite for exact duplicate-source-ID detection.
- Computes source file SHA-256 values, counts, ranges, histograms, quality diagnostics, and throughput/memory statistics.
- Retains exact source particle-file header bytes and byte-exact metadata.bin / dataset.json snapshots (base64 plus SHA-256) in the source manifest. Allowed all-zero trailers are recorded by exact length and hash and are reconstructible as zero bytes.
- Verifies source files did not change during processing by re-hashing them after the decode pass.

### Pass 2 — export or verify

- Export mode writes GSBX2 and CSV artifacts from the canonical ledger, then verifies every output against that ledger before promotion.
- Verify mode builds the canonical representation afresh from original source files and checks the selected existing GSBX2 or legacy GSBX v1 export without modifying the export directory.
- Migration mode verifies a legacy GSBX v1 export against the original source first and only then creates the next GSBX2 version.

## Synthetic test evidence

The test suite currently has 19 unittest methods and 119 corruption-injection variants. It includes:

- Clean control files
- Every explicitly mapped GSBX2 fixed-record field
- Every GSBX2 numeric field, including changed NaN payload with refreshed record digest
- Every CSV column
- Every name-index column
- Identifier, name, alias, string-offset and source-record corruption
- Record swap, duplicate, removal, truncation, and unexpected EOF
- Header semantic code, count, checksum, reserved byte and section size corruption
- Variable zero-only trailer lengths and non-zero trailer rejection
- 64-bit identifiers
- Coordinate-axis reference vectors
- Legacy 208-byte read/verify
- Legacy migration
- Read-only verification
- Promotion rollback and interrupted transaction recovery

Latest synthetic result: 119/119 corruption cases detected; clean control passed. This is evidence about the implemented test fixtures, not the complete Gaia DR3 Bright dataset.

## Scientific ambiguities deliberately not guessed

- SourceID/HIP equality is counted and flagged, but never rewritten. The origin and semantics for the observed 20,265 cases require source-generator provenance and Gaia Archive comparisons.
- 25,000 pc positions are flagged, not removed. Gaia Sky documentation describes a 0.04 mas fallback parallax for some negative-parallax stars, which corresponds to 25 kpc; individual records need provenance to prove that this policy generated their positions.
- Approximately 11,111 pc values are counted diagnostically; their origin has not been proven.
- Zero radial velocities are preserved and counted but are not treated as missing.
- Temperature, log-g and metallicity values absent from v2 source records remain absent. Version 3/4 layout interpretation is retained from the prior implementation but not certified against the exact writer release until source version evidence is available.
- Proper-motion fields and radial velocity are preserved without extra cos(dec) adjustments or unverified units. The official particle-format field descriptions do not fully settle their exact source-generator semantics.
- No epoch is invented. The output marks epoch unspecified. Gaia DR3's J2016.0 epoch must not be applied to the entire merged bright catalog without checking provenance for its Hipparcos content.

## Not completed because the relevant source data was not uploaded

- Full translation of all 1,632 particle files / 11,269,665 records
- Actual distributions of 84-byte or other trailing data in the target files
- Verification of the 20,265 identifier-equality records
- Record-level proof for 25 kpc and 11,111.111 pc populations
- Determination of whether zero radial velocities mean measurement or missing-value substitution
- Validation of source metadata page IDs against every file in the real dataset
- Independent Gaia Archive comparison for a random astronomical sample
- Performance comparison against the previous importer on the same full dataset
- Actual output checksums and file sizes for the production catalog
- UE5 C++ reader integration / runtime loading benchmark

## Performance / scalability notes

- The source decoder uses memory-mapped input files and streams one record at a time.
- The canonical representation is disk-backed; duplicate detection uses SQLite rather than a large Python set.
- Validation streams binary records and CSV rows.
- The fixed GSBX2 record section for 11,269,665 stars is 2,885,034,240 bytes (about 2.69 GiB), before name and raw-source sections. CSV files and temporary staging add further disk requirements.
- The exact memory peak and throughput for the target machine cannot be estimated from the synthetic fixture. `resource.getrusage` is reported where supported.
- A linear-scan `inspect` command is present; a spatial/name index is intentionally deferred.

## REBOUND / simulation limitation

The Gaia Sky particle fields do not provide stellar masses in this export, and the velocity and epoch semantics remain qualified. GSBX2 is a stellar catalog/rendering and kinematic-data interchange format. It is not, by itself, a dynamically complete REBOUND N-body initial-condition set. External mass assignments, epoch reconciliation, frame transformations, and uncertainty handling are needed before gravitational integration.
