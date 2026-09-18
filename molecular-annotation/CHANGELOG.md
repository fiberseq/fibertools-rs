# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]
## [0.0.4](https://github.com/fiberseq/fibertools-rs/compare/molecular-annotation-v0.0.3...molecular-annotation-v0.0.4) - 2026-11-05

### Added

- add `ft union-peaks` to merge peak calls from many BED files ([#129](https://github.com/fiberseq/fibertools-rs/pull/129))

### Added

- `AlignedBlocks::with_query_offset` / `query_offset`, `MolecularAnnotations::query_offset` / `set_query_offset`, and `liftover::{hard_clips, query_span, full_read_query_offset}`: lift full-read MA annotations on hard-clipped records ([#136](https://github.com/fiberseq/fibertools-rs/issues/136)). `from_record` (Rust and pyMA) no longer parses MM/ML in that frame, and `project_query` is SEQ-relative. pyMA `set_aligned_blocks` gains a `query_offset` keyword.

## [0.0.3](https://github.com/fiberseq/fibertools-rs/compare/molecular-annotation-v0.0.2...molecular-annotation-v0.0.3) - 2026-08-13

### Fixed

- [**breaking**] write MA-family tags as Ma/Aq/An (SAM local-use spelling) + legacy-tag hygiene ([#124](https://github.com/fiberseq/fibertools-rs/pull/124))
- leading soft clips double-counted in pyMA liftover ([#126](https://github.com/fiberseq/fibertools-rs/pull/126))
- MA-refactor fallout — qc, track-decorators, filter expressions, mock-fire ([#123](https://github.com/fiberseq/fibertools-rs/pull/123))

## [0.0.2](https://github.com/fiberseq/fibertools-rs/compare/molecular-annotation-v0.0.1...molecular-annotation-v0.0.2) - 2026-07-21

### Added

- sync MA python with Rust ([#118](https://github.com/fiberseq/fibertools-rs/pull/118))
