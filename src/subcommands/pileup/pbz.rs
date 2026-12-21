//! Flat, per-base PBZ tracks over the BAM header's concatenated reference.
use super::{columns, FiberseqPileup, PileupOptions, Values};
use anyhow::{ensure, Context, Result};
use pbzarr::{io::Dtype, Contig, Dataset, Reference, StreamWriter, TrackConfig};
use rayon::prelude::*;
use rust_htslib::bam::HeaderView;
use std::{fs, path::Path, sync::Arc};
use tempfile::TempDir;
use zarrs::array::{Array, ArraySubset};
use zarrs::filesystem::FilesystemStore;

pub(super) struct PbzWriter {
    staging: TempDir,
    mode: WriteMode,
}

enum WriteMode {
    Stream(Box<StreamWriter>),
    Subsets {
        reference: Reference,
        arrays: Vec<Array<FilesystemStore>>,
    },
}

// PBZ has one value per position. Unordered and overlapping requests need
// random writes in input order so the last emitted window wins.
fn can_stream<'a>(
    header: &HeaderView,
    regions: impl Iterator<Item = (&'a str, Option<(i64, i64)>)>,
) -> Result<bool> {
    let mut previous_end = None;
    let mut ordered = true;
    for (chrom, bounds) in regions {
        let id = header
            .tid(chrom.as_bytes())
            .with_context(|| format!("Chromosome {chrom} not found in BAM header"))?;
        let len = header.target_len(id).context("Missing contig length")? as i64;
        let (start, end) = bounds.unwrap_or((0, len));
        ensure!(
            start >= 0,
            "negative start in PBZ region {chrom}:{start}-{end}"
        );
        let end = end.min(len);
        if start >= end {
            continue;
        }
        if previous_end.is_some_and(|prev| (id, start) < prev) {
            // Continue validating the remaining regions before writing anything.
            ordered = false;
        }
        previous_end = Some((id, end));
    }
    Ok(ordered)
}

impl PbzWriter {
    pub(super) fn new<'a>(
        opts: &PileupOptions,
        header: &HeaderView,
        regions: impl Iterator<Item = (&'a str, Option<(i64, i64)>)>,
    ) -> Result<Self> {
        let contigs = header
            .target_names()
            .into_iter()
            .enumerate()
            .map(|(tid, name)| {
                Ok(Contig {
                    name: std::str::from_utf8(name)?.to_owned(),
                    length: header
                        .target_len(tid as u32)
                        .context("Missing contig length")?,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let reference = Reference::new(contigs)?;
        let ordered = can_stream(header, regions)?;
        let schema = columns(opts, None);
        let tracks = schema
            .iter()
            .map(|(name, values)| {
                let config = match values {
                    Values::Counts(_) => TrackConfig::new(Dtype::I32).fill_value(0.into()),
                    Values::Scores(_) => TrackConfig::new(Dtype::F32).fill_value((-1).into()),
                };
                // Partial updates can rewrite a whole shard. Keep these small
                // for random writes and use PBZ defaults for ordered writes.
                let config = if ordered { config } else { config.shard(8) };
                (name.clone(), config)
            })
            .collect();
        // The random writer needs visible track metadata before its first write.
        // Build beside the destination so failures cannot expose a partial store.
        let out = Path::new(&opts.out);
        if out.try_exists()? {
            ensure!(
                out.is_dir() && fs::read_dir(out)?.next().is_none(),
                "PBZ output must be a new or empty directory: {}",
                out.display()
            );
        }
        let parent = out.parent().context("Missing output directory")?;
        fs::create_dir_all(parent)?;
        let staging = tempfile::Builder::new()
            .prefix(".ft-pileup-")
            .tempdir_in(parent)?;
        let writer = Dataset::create(staging.path(), reference)?.stream(tracks)?;
        let mode = if ordered {
            WriteMode::Stream(Box::new(writer))
        } else {
            let dataset = writer.finish()?;
            let reference = dataset.reference()?.clone();
            let store = Arc::new(FilesystemStore::new(staging.path())?);
            let arrays = schema
                .into_iter()
                .map(|(name, _)| Array::open(store.clone(), &format!("/{name}")))
                .collect::<Result<_, _>>()?;
            WriteMode::Subsets { reference, arrays }
        };
        Ok(Self { staging, mode })
    }

    pub(super) fn write(
        &mut self,
        opts: &PileupOptions,
        pileup: &FiberseqPileup,
        contig: &str,
    ) -> Result<()> {
        // The extra element in each pileup buffer terminates the final BED run.
        let len = pileup.chrom_end - pileup.chrom_start;
        let columns = columns(opts, Some(pileup));
        match &mut self.mode {
            WriteMode::Stream(writer) => {
                let values: Vec<_> = columns
                    .into_iter()
                    .map(|(_, values)| match values {
                        Values::Counts(data) => pbzarr::Values::I32(&data[..len]),
                        Values::Scores(data) => pbzarr::Values::F32(&data[..len]),
                    })
                    .collect();
                writer.write_window(contig, pileup.chrom_start as u64, &values)?;
                Ok(())
            }
            WriteMode::Subsets { reference, arrays } => {
                let id = reference.id(contig).context("Unknown PBZ contig")?;
                let offset = reference.offsets()[id.as_usize()];
                let range = ArraySubset::new_with_start_shape(
                    vec![offset + pileup.chrom_start as u64],
                    vec![len as u64],
                )?;
                arrays
                    .par_iter()
                    .zip_eq(columns)
                    .try_for_each(|(array, (name, values))| {
                        match values {
                            Values::Counts(data) => array.store_array_subset(&range, &data[..len]),
                            Values::Scores(data) => array.store_array_subset(&range, &data[..len]),
                        }
                        .with_context(|| format!("writing PBZ track {name} on {}", pileup.chrom))
                    })
            }
        }
    }

    pub(super) fn finish(self, out: &str) -> Result<()> {
        if let WriteMode::Stream(writer) = self.mode {
            writer.finish()?;
        }
        fs::rename(self.staging.path(), out).with_context(|| format!("publishing {out}"))?;
        let _ = self.staging.keep();
        Ok(())
    }
}
