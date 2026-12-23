# Changelog

All notable changes to this project will be documented in this file.
## [0.15.0](https://github.com/fiberseq/fibertools-rs/compare/v0.14.0...v0.15.0) - 2026-12-23

### Fixed

- [**breaking**] ignore Fiber-seq tags that do not match the read sequence ([#162](https://github.com/fiberseq/fibertools-rs/pull/162))
- and hide ft pg-lift. --bam passes the output BAM positionally to pg-pansn ([#153](https://github.com/fiberseq/fibertools-rs/pull/153))

### Improved performance

- make ft pileup 2.5-6x faster ([#168](https://github.com/fiberseq/fibertools-rs/pull/168))
- speed up builds and tests, and skip empty regions in ft pileup ([#166](https://github.com/fiberseq/fibertools-rs/pull/166))
- make ft fire 2-3x faster ([#167](https://github.com/fiberseq/fibertools-rs/pull/167))
- build htslib with libdeflate and update gzp to 2.0 ([#164](https://github.com/fiberseq/fibertools-rs/pull/164))
- speed up the rolling max used by ft call-peaks and ft pileup --rolling-max ([#165](https://github.com/fiberseq/fibertools-rs/pull/165))

### Other

- give perf changes their own changelog section ([#169](https://github.com/fiberseq/fibertools-rs/pull/169))
- count perf commits when deciding what to release ([8ee68aa](https://github.com/fiberseq/fibertools-rs/commit/8ee68aa1457f7e416abfe83e9423b6865c0a6d53))
- fix changelog heading and double PR links in release-plz template ([81acc0f](https://github.com/fiberseq/fibertools-rs/commit/81acc0fcf0a7c397b9a6b0fbc497d7a0e67dce4c))

## [0.14.0](https://github.com/fiberseq/fibertools-rs/compare/v0.13.1...v0.14.0) - 2026-11-05

### Added

- add `ft union-peaks` to merge peak calls from many BED files ([#129](https://github.com/fiberseq/fibertools-rs/pull/129))
- [**breaking**] ft qc unfiltered/filtered columns (count, count_filtered) ([#130](https://github.com/fiberseq/fibertools-rs/pull/130))
- [**breaking**] callable-fibers filter model, scoped per command ([#130](https://github.com/fiberseq/fibertools-rs/pull/130))
- fiberseq_callable per-read tag with frame and SEQ-less semantics ([#130](https://github.com/fiberseq/fibertools-rs/pull/130))

### Fixed

- correctly set MA read length when making fibertig ([#156](https://github.com/fiberseq/fibertools-rs/pull/156))
- true median for peak consensus boundaries ([#135](https://github.com/fiberseq/fibertools-rs/pull/135))
- a fully-filtered chunk no longer ends the fiber stream ([#131](https://github.com/fiberseq/fibertools-rs/pull/131))
- harden edges found in backup review of fiber.rs and qc.rs ([#130](https://github.com/fiberseq/fibertools-rs/pull/130))

### Other

- fix clippy warnings from Rust 1.98 ([#157](https://github.com/fiberseq/fibertools-rs/pull/157))
- allow manual release-plz runs via workflow_dispatch ([#134](https://github.com/fiberseq/fibertools-rs/pull/134))
- link changelog entries to pull requests ([#133](https://github.com/fiberseq/fibertools-rs/pull/133))
- [**breaking**] remove the never-implemented ft fiber-hmm stub ([#130](https://github.com/fiberseq/fibertools-rs/pull/130))

## [0.13.1](https://github.com/fiberseq/fibertools-rs/compare/v0.13.0...v0.13.1) - 2026-09-18

### Fixed

- pin hts-sys 2.2.0 and turn off the release-plz semver check ([#148](https://github.com/fiberseq/fibertools-rs/pull/148))
- bump vergen-git2 to 9.1 so a fresh resolution builds again ([#146](https://github.com/fiberseq/fibertools-rs/pull/146))
- ft call-peaks --haps fills the H1/H2 columns ([#142](https://github.com/fiberseq/fibertools-rs/pull/142))

### Other

- put semver_check = false in the [workspace] table ([#150](https://github.com/fiberseq/fibertools-rs/pull/150))
- support patch releases from release/** branches ([#143](https://github.com/fiberseq/fibertools-rs/pull/143))

## [0.13.0](https://github.com/fiberseq/fibertools-rs/compare/v0.12.1...v0.13.0) - 2026-08-13

### Fixed

- [**breaking**] write MA-family tags as Ma/Aq/An (SAM local-use spelling) + legacy-tag hygiene ([#124](https://github.com/fiberseq/fibertools-rs/pull/124))
- make the Read the Docs (py-ft) build independent of the pyft Rust build ([#127](https://github.com/fiberseq/fibertools-rs/pull/127))
- MA-refactor fallout — qc, track-decorators, filter expressions, mock-fire ([#123](https://github.com/fiberseq/fibertools-rs/pull/123))

### Other

- cache cargo artifacts, parallelize jobs and tests ([#128](https://github.com/fiberseq/fibertools-rs/pull/128))

## [0.12.1](https://github.com/fiberseq/fibertools-rs/compare/v0.12.0...v0.12.1) - 2026-08-13

### Fixed

- ft fire --extract reported FDR 1.0 for every MSP ([#121](https://github.com/fiberseq/fibertools-rs/pull/121))

## [0.12.0](https://github.com/fiberseq/fibertools-rs/compare/v0.11.0...v0.12.0) - 2026-07-21

### Added

- sync MA python with Rust ([#118](https://github.com/fiberseq/fibertools-rs/pull/118))

## [0.11.0](https://github.com/fiberseq/fibertools-rs/compare/v0.10.1...v0.11.0) - 2026-07-21

### Added

- auto-detect sequencing platform per read in FIRE ([#116](https://github.com/fiberseq/fibertools-rs/pull/116))

### Other

- add install (curl) section to fibertools-rs release notes
- drop invalid protect_breaking_commits field from release-plz config
- only cut a release for feat/fix commits
- update docs on releases

## [0.10.1](https://github.com/fiberseq/fibertools-rs/compare/v0.10.0...v0.10.1) (2026-07-15)


### Bug Fixes

* group mock-fire intervals by chromosome and name ([0fc262e](https://github.com/fiberseq/fibertools-rs/commit/0fc262e02951af1c32297e0f62444d00133b8865))

## [0.10.0] - 2026-07-13

- **Annotations now use the [MolecularAnnotation (MA) spec](https://github.com/fiberseq/Molecular-annotation-spec).**
  Nucleosomes, MSPs, and FIRE elements are written as MA-spec aux tags
  (`MA`/`AL`/`AQ`/`AN`) instead of the legacy lowercase tags, so any MA-aware
  reader can consume fibertools output without a fibertools-specific parser.
- **Legacy lowercase tags (`ns`/`nl`, `as`/`al`/`aq`, FIRE-specific tags) are no
  longer emitted.** Tools that read them must switch to the MA tag set. Legacy
  tags are still *read* as a fallback when MA tags are absent.
- **New `convert-tags` subcommand** rewrites a BAM's legacy lowercase tags to
  MA-spec tags in place (MSP quality drops out to the `fire` type; `MM`/`ML` are
  left byte-identical), for migrating existing BAMs to the new tag set.
- **Block-boundary liftovers no longer stretch MSPs/nucleosomes into adjacent
  reference blocks** (#90); intervals snap inward, per the MA library's liftover
  semantics.
- **`MM`/`ML` base-modification tags round-trip byte-identically** on read/edit
  paths. Producer paths re-emit canonical fiberseq MM groups (`A+a`/`T-a` for
  m6a, `C+m`/`G+m` for 5mC); positions and `ML` qualities are preserved exactly,
  but grouped multi-code encodings (e.g. `C+mh`) are normalized to separate groups.

### 🔧 Internal

- All annotations share one in-memory `MolecularAnnotations` container; reads
  funnel through a single path (`ma_io::read_record`); liftover is unified on the
  MA library's single implementation.

## [0.9.0] - 2026-05-21

### 🚀 New subcommands

- **`ft call-peaks`**: peak caller for FIRE pileup BED output. Identifies enriched regions, applies optional FIRE fiber-level filters, and emits per-peak statistics.
- **`ft mock-fire`**: generate mock FIRE-style data for testing and benchmarking pipelines.
- **`ft benchmark`**: lightweight benchmarking harness for measuring throughput on key subcommands.

### 🔧 Improvements

- **`ft pileup`**: accepts multiple regions in a single invocation; default `--frac-fibers` filter applied to drop low-coverage windows.
- **FIRE fiber-level filters hoisted to global `FiberFilters`**: `--fire-filter`, `--min-msp`, `--min-ave-msp-size`, and `--skip-no-m6a` are now available as global flags shared by `ft fire`, `ft pileup`, and `ft call-peaks`. `--fire-filter` is a convenience preset; individual flags override its defaults.
- **Train-FIRE Snakemake pipeline** added under `Train-FIRE/` for end-to-end FIRE model training.
- Build/dev-loop improvements: thin-LTO and a dedicated test profile for faster iteration.

### 🐛 Bug fixes

- **fa:Z extras pairing on reverse-strand reads with overlapping/shared-start peaks (follow-up to #103)**: when multiple BED annotations share a query start position on a reverse-strand read, the post-hoc `ann_vals.reverse()` step in `FiberAnnotations::from_bam_tags` did not produce a permutation equivalent to the stable sort over flipped coordinates, scrambling the fa:Z extras (e.g. peak names/lengths) relative to their fs/fl annotations on extraction. Fix pre-pairs extras with annotations before the flip+sort so the permutation is consistent. BAM encodings were always correct; the bug only affected extraction. Affects v0.8.0–v0.8.2.
- **`hp` tag parsing accepts all integer widths.** longcalld writes `hp` as a 32-bit integer; the previous code only accepted one width and would error on those reads. `hp` is not in the SAM aux spec, so we now accept any integer type. (#108)

### 🧪 Tests

- `tests/call_peaks_test.rs`: end-to-end coverage of the new peak caller.
- `tests/fibertig_test.rs`: regression test for the fa:Z reverse-strand shared-start pairing bug, using Anna Minkina's exact failing input.
- Unit tests in `src/utils/input_bam.rs` covering `passes_fire_filter` semantics: skip-no-m6a behavior, min-msp, min-ave-msp-size, the `--fire-filter` combo, and explicit-flag overrides.
- **Regression test harness via `insta` snapshots** (`tests/regression/`, #106). Covers `ft extract --m6a/--nuc/--msp/--all`, `ft center`, `ft qc`, `ft pileup`, and `ft fire --extract` against the existing test BAMs. Update workflow documented in `CONTRIBUTING.md`. 

### ⚡ Performance

- Per-record FIRE feature extraction in `ft fire -f` is now parallelized (#104).

### [0.8.2]

#### Bug Fixes

- **`ft center`: fix off-by-one in `centered_query_start`/`centered_query_end` for minus strand reads.** The half-open interval negation was incorrect, causing m6a positions to index into the wrong base when slicing `query_sequence[-centered_query_end:]` on minus strand reads. Plus strand and `subset_sequence` were unaffected.
- **`ft center`: add missing `fire_qual` column to wide format header.** The header had 21 columns but data rows had 22, causing column misalignment when parsing.

### [0.8.1]

Fixed a bug where pg-inject could make fibertigs that were longer than needed at the end of chromosomes.

## [0.8.0]

### 🐛 **Bug Fix: Issue #90**

**Problem**: Nucleosome/MSP coordinates at alignment block boundaries were incorrectly extended into subsequent blocks, causing artificial length inflation.

### 🚀 **New Features: PanGenome Commands**

#### 1. `pg-inject`

Create mock BAM files from reference FASTA with perfectly aligned sequences while injecting annotation information from BED files.

#### 3. `pg-pansn`

Add/strip panSN-spec prefixes from BAM contig names

- Full panSN specification compliance
- Bidirectional prefix management

#### 2. `pg-lift`

Lift annotations through pangenome graphs from source to target coordinates

- Coordinate transformation across pangenome references
- Maintains annotation integrity during lifting
- Uses `vg` + `pg-pansn` + `pg-lift` under the hood.

### 📦 **New Core Architecture**

#### Major New Modules

- **`fibertig.rs`** (647 lines) - Core pangenome annotation framework
- **`bamannotations.rs`** (573 lines) - BED annotation handling & coordinate mapping
- **`panspec.rs`** (63 lines) - PanSN specification support

#### Enhanced Modules

- **`bamlift.rs`** - Improved coordinate lifting with better error handling
- **`bio_io.rs`** - Enhanced I/O capabilities (+114 lines)
- **`fiber.rs`** - Major cleanup and simplification (-218 lines)

#### Removed Legacy Code

- **`bamranges.rs`** (355 lines removed) - Replaced with more efficient implementations

#### Python (py-ft) Enhancements

- fiberplot - Standalone CLI tool for generating Altair HTML visualizations
- Updated dependencies and improved compatibility across the Python package

## [0.7.0] - 2025-07-10

### 🚀 Features

- Add `ft validate` subcommand for Fiber-seq BAM validation
- Add `-u` flag to all commands to allow uncompressed BAM output, this is very useful for piping Fiber-seq data between tools.
- Add haplotype support to footprint command
- Enable Revio model for Vega sequencing platform
- Allow uppercase letters for the mod code in modBAM parsing

### 🔧 Improvements

- Upgrade to burn 0.18 for improved ML model performance
- Outline Fiber-HMM functionality (experimental)
- Extensive clippy fixes and code cleanup

## [0.6.4] - 2025-01-31

- Fix: Error on unrecognized PacBio chemistry.

## [0.6.3] - 2025-01-31

- Fix: bit flag filtering #70.

## [0.6.1] - 2024-12-11

- Fix: the cli version string.

## [0.6.0] - 2024-11-14

- fix: do not report m6A predictions that happen within the first 7 or last 7 bp of a read. This is so the ML model only operates on real data. No changes to other calls. Will fix #65
- fix: report footprint codes even if there is no spanning msp, fixes #63
- feat: add a pyft utility that can take extract --all data and make it long format for plotting.
- feat: Add a shuffle option to pileup to help with the FDR calculations in FIRE
- feat: make nucleosomes and MSPs optional in pileup
- chore: use vergen for cli version
- feat: add phasing stats to QC
- feat: allow strip-base mods to filter on base mod quality.

## [0.5.4] - 2024-09-10

### ⚙️ Miscellaneous Tasks

- Update changelog with release
- Readme
- Readme
- Readme
- Release fibertools-rs version 0.5.4

## [0.5.3] - 2024-07-31

### ⚙️ Miscellaneous Tasks

- Update changelog with release
- Update changelog with release
- Update changelog with release
- Update changelog with release
- Update changelog with release
- Release fibertools-rs version 0.5.3

## [0.5.2] - 2024-07-31

### ⚙️ Miscellaneous Tasks

- Release fibertools-rs version 0.5.2

## [0.5.1] - 2024-07-31

### 🐛 Bug Fixes

- Remove windows target
- Citation

### Release

- Remove windows target

## [0.4.2] - 2024-03-21

### ⚙️ Miscellaneous Tasks

- Clean
- Clean
- Clean cargo config
- Update helps
- Clean changelog
- Clean docs
- Clean docs

## [0.4.1] - 2024-03-20

### 🚀 Features

- Convert pytorch models to onnx to allow more backends (#46)

### ⚙️ Miscellaneous Tasks

- Sync lock with branch
- Sync lock with branch
- Ignore notebook
- Make test data smaller
- Make cargo publish smaller
- Make cargo publish smaller
- Make cargo publish smaller
- Make cargo publish smaller
- Make cargo publish smaller
- Make test data larger again since I remove the whole dir from cargo publish
- Make test data larger again since I remove the whole dir from cargo publish
- Make test data larger again since I remove the whole dir from cargo publish
- Make test data larger again since I remove the whole dir from cargo publish

## [0.3.9] - 2024-02-28

### 🚀 Features

- Add optional min msp filter to fire output
- Add optional min msp filter to fire output
- Add optional min msp filter to fire output
- Add optional min msp filter to fire output

### 🐛 Bug Fixes

- Allow overwritting fire qual
- Typo

### ⚙️ Miscellaneous Tasks

- Pyft lock
- Pyft lock
- Pyft lock
- Tch update
- Tch update
- Release fibertools-rs version 0.3.9

## [0.3.8] - 2024-01-24

### 🚀 Features

- Update pyft
- Update pyft to have a writer function
- Update pyft to have a writer function
- Update pyft to have a writer function
- Better fire paralization
- Center and extract now include fire scores in the range of 0-255

### 🐛 Bug Fixes

- GBDT made a semvar breaking change, fixing and locking depandancies.

### ⚙️ Miscellaneous Tasks

- Improved error msg
- Clippy
- CI
- CI
- Simplify colos
- Whitespace
- Readme and help pages
- Readme and help pages
- Pyft lock

## [0.3.7] - 2024-01-10

### 🚀 Features

- Add hp tag to center
- Add hp tag to center
- Add simplify options to center
- Move prediction into a feature only avalible through Cargo, since bioocnda wont let me do large installs anymore.
- Add ability to print FIRE features to a text file, TODO predict FIREs in rust.
- Fire progress indicator.
- Add a min ML options to add-nucs and keep working on FIRE predictions
- Speed up writing FIRE results
- FIRE io
- Start working on decorators
- Start working on decorators
- Use threads better, fire feats
- Use threads better, fire feats
- Use threads better, fire feats
- Use threads better, fire feats
- Update fire model
- Adding rle information to fire feats
- Adding rle information to fire feats
- Adding rle information to fire feats
- Adding rle information to fire feats
- Adding rle information to fire feats
- Adding rle information to fire feats
- Adding rle information to fire feats
- Adding rle information to fire feats
- Adding rle information to fire feats
- Adding rle information to fire feats
- Adding rle information to fire feats
- Adding rle information to fire feats
- Adding rle information to fire feats
- Adding rle information to fire feats
- Adding rle information to fire feats
- Adding rle information to fire feats
- Adding rle information to fire feats
- Adding rle information to fire feats
- Adding rle information to fire feats
- FIRE now works in fibertools! TODO add info to extract, etc.
- Adding a fire bed+ extract for the fire pipeline.
- FIRE extract update
- FIRE extract update

### 🐛 Bug Fixes

- Try and better use threads.
- Try and better use threads.
- Make an iterator for fiberseq records
- Allow for the unaligned read start and read end
- Allow for the unaligned read start and read end

### ⚙️ Miscellaneous Tasks

- Update.
- Update.
- Update.
- Update.
- Update.
- Update.
- Update.
- Update.
- Add trace to ml mm parser

### Feat

- Adding code outline for footprinting tool

### Chroe

- Clippy
- Cli

## [0.3.6] - 2023-10-09

### ⚙️ Miscellaneous Tasks

- Update

## [bio-io-v0.3.2] - 2023-10-09

### ⚙️ Miscellaneous Tasks

- Improve progress bar
- Improve progress bar

## [bio-io-v0.3.1] - 2023-10-08

### Chrom

- Add docs.

## [0.3.3] - 2023-10-08

### 🐛 Bug Fixes

- Progress bar display issues.

### Chrom

- Add docs.
- Add docs.
- Add docs.
- Add docs.
- Add docs.
- Add docs.
- Add docs.
- Add docs.
- Add docs.
- Add docs.
- Add docs.
- Add docs.
- Add docs.
- Add docs.
- Add docs.
- Add docs.
- Add docs.
- Add docs.

## [0.3.2] - 2023-09-27

### 🐛 Bug Fixes

- Extra comma in ft center wide format. fixes 21

### ⚙️ Miscellaneous Tasks

- Fix typo in cli message
- Update deps

### Chrom

- Fix warning msg

## [bio-io-v0.3.0] - 2023-08-13

### 🚀 Features

- Better progress bar for extract.
- Move progress bar into bamchunk iterator, unify progress bar.
- Move progress bar into bamchunk iterator, unify progress bar.
- Move progress bar into bamchunk iterator, unify progress bar.
- Move progress bar into bamchunk iterator, unify progress bar.

## [bio-io-v0.2.0] - 2023-07-29

### ⚙️ Miscellaneous Tasks

- Release bio-io version 0.2.0

## [bamlift-v0.2.0] - 2023-07-29

### 🚀 Features

- Very large improvment in speed of lifting over ranges, some liftover results differ from before by 1bp but it is rare.
- Adding liftover to pyft
- Reorganize pyft api and docs
- Adding ft center to the python module!
- Add qual to ft cetner, and clean the ft center code more
- Change the result of liftovers to be an Option<i64>.

### 🐛 Bug Fixes

- Move nuc and msp logic out of extract into ranges struct and simplify. We ran on a whole genome ft extract to confirm results dont change.
- Reduce number of copies for nuc and msp.
- Unify api anming for liftover, optimize for inclusion in pyft

### ⚙️ Miscellaneous Tasks

- Example py-ft
- Hide more deps under features for pyft
- Clippy
- Clippy
- Readme
- Readme
- Readme
- Readme
- Readme
- Readme
- Readme
- Readme
- Readme
- Readme
- Regex update
- Fix docs and fetch
- Drop darkmode
- Improve docs
- Refactor a large part of the code base to reduce redudance. TODO simplify center and basemods with this new api.
- Simplifed center with new api.
- Release bamlift version 0.2.0

## [0.2.6] - 2023-07-21

### 🚀 Features

- I have a minimal working python package yay!
- Add cpg to python modele and make easier access in the rust basemod api

### 🐛 Bug Fixes

- Rework fiberdata to consume bam record to avoid extra copy
- Speed options

### ⚙️ Miscellaneous Tasks

- Add to changelog
- Add to changelog
- Readme
- Python docs
- Python docs
- Python docs
- Python docs
- Python docs
- Python docs
- Python docs
- Python docs
- Python docs
- Python docs
- Python docs
- Python docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Docs
- Rename iterator
- Rename iterator
- Rename iterator
- Rename iterator

## [0.2.5] - 2023-07-18

### ⚙️ Miscellaneous Tasks

- Release fibertools-rs version 0.2.5

## [0.2.4] - 2023-07-11

### ⚙️ Miscellaneous Tasks

- Release fibertools-rs version 0.2.4

## [0.2.3] - 2023-06-24

### ⚙️ Miscellaneous Tasks

- Release fibertools-rs version 0.2.3

## [0.2.2] - 2023-06-15

### ⚙️ Miscellaneous Tasks

- Release fibertools-rs version 0.2.2

## [0.2.1] - 2023-06-14

### ⚙️ Miscellaneous Tasks

- Release fibertools-rs version 0.2.1

## [0.2.0] - 2023-06-10

### ⚙️ Miscellaneous Tasks

- Release fibertools-rs version 0.2.0

## [0.1.4] - 2023-04-19

### ⚙️ Miscellaneous Tasks

- Release fibertools-rs version 0.1.4

## [0.1.3] - 2023-03-14

### ⚙️ Miscellaneous Tasks

- Release fibertools-rs version 0.1.3

## [0.1.2] - 2023-02-13

### ⚙️ Miscellaneous Tasks

- Release fibertools-rs version 0.1.2

## [0.1.1] - 2023-02-02

### ⚙️ Miscellaneous Tasks

- Release fibertools-rs version 0.1.1-alpha.4
- Release fibertools-rs version 0.1.1

## [0.1.1-alpha.3] - 2023-02-01

### ⚙️ Miscellaneous Tasks

- Release fibertools-rs version 0.1.1-alpha.3

## [0.1.1-alpha.2] - 2023-02-01

### ⚙️ Miscellaneous Tasks

- Release fibertools-rs version 0.1.1-alpha.1
- Release fibertools-rs version 0.1.1-alpha.2

## [0.1.1-alpha] - 2023-02-01

### ⚙️ Miscellaneous Tasks

- Release fibertools-rs version 0.1.1-alpha

<!-- generated by git-cliff -->
