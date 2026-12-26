use super::common::{fixture, run, select_tsv_cols, tagged_bam};
use tempfile::NamedTempFile;

#[test]
fn pileup_default() {
    let tmp = NamedTempFile::new().unwrap();
    run(&[
        "pileup",
        fixture("all.bam").to_str().unwrap(),
        "-o",
        tmp.path().to_str().unwrap(),
    ]);
    let out = std::fs::read_to_string(tmp.path()).unwrap();
    insta::assert_snapshot!(select_tsv_cols(
        &out,
        &[
            "#chrom",
            "start",
            "end",
            "coverage",
            "fire_coverage",
            "score",
            "nuc_coverage",
            "msp_coverage",
        ]
    ));
}

#[test]
fn pileup_m6a() {
    let tmp = NamedTempFile::new().unwrap();
    run(&[
        "pileup",
        fixture("all.bam").to_str().unwrap(),
        "--m6a",
        "-o",
        tmp.path().to_str().unwrap(),
    ]);
    let out = std::fs::read_to_string(tmp.path()).unwrap();
    insta::assert_snapshot!(select_tsv_cols(
        &out,
        &[
            "#chrom",
            "start",
            "end",
            "coverage",
            "fire_coverage",
            "score",
            "nuc_coverage",
            "msp_coverage",
            "m6a_coverage",
        ]
    ));
}

#[test]
fn pileup_no_msp() {
    let tmp = NamedTempFile::new().unwrap();
    run(&[
        "pileup",
        fixture("all.bam").to_str().unwrap(),
        "--no-msp",
        "-o",
        tmp.path().to_str().unwrap(),
    ]);
    let out = std::fs::read_to_string(tmp.path()).unwrap();
    insta::assert_snapshot!(select_tsv_cols(
        &out,
        &[
            "#chrom",
            "start",
            "end",
            "coverage",
            "fire_coverage",
            "score",
            "nuc_coverage",
        ]
    ));
}

#[test]
fn pileup_no_nuc() {
    let tmp = NamedTempFile::new().unwrap();
    run(&[
        "pileup",
        fixture("all.bam").to_str().unwrap(),
        "--no-nuc",
        "-o",
        tmp.path().to_str().unwrap(),
    ]);
    let out = std::fs::read_to_string(tmp.path()).unwrap();
    insta::assert_snapshot!(select_tsv_cols(
        &out,
        &[
            "#chrom",
            "start",
            "end",
            "coverage",
            "fire_coverage",
            "score",
            "msp_coverage",
        ]
    ));
}

fn index(path: &std::path::Path) {
    rust_htslib::bam::index::build(path, None, rust_htslib::bam::index::Type::Bai, 1)
        .expect("index tagged bam");
}

/// --callable-fibers off must be inert: pileup on a tagged BAM is
/// byte-identical to the untagged input (an accidental default flip would
/// silently shrink every cached bigWig).
#[test]
fn pileup_callable_fibers_default_is_inert() {
    let tagged = tagged_bam("all.bam");
    index(tagged.path());
    let pile = |bam: &str| -> String {
        let tmp = NamedTempFile::new().unwrap();
        run(&["pileup", bam, "-o", tmp.path().to_str().unwrap()]);
        std::fs::read_to_string(tmp.path()).unwrap()
    };
    // Build a copy of the tagged BAM with ONLY the callable section
    // removed, so the two inputs differ in nothing else. With the flag
    // off, pileup must not read the tag: outputs are byte-identical.
    use fibertools_rs::utils::ma_io::{read_record, write_record, FIBERSEQ_CALLABLE_TYPE};
    use rust_htslib::bam::Read;
    let untagged = NamedTempFile::with_suffix(".bam").unwrap();
    {
        let mut reader = rust_htslib::bam::Reader::from_path(tagged.path()).unwrap();
        let header = rust_htslib::bam::Header::from_template(reader.header());
        let mut writer = rust_htslib::bam::Writer::from_path(
            untagged.path(),
            &header,
            rust_htslib::bam::Format::Bam,
        )
        .unwrap();
        for rec in reader.records() {
            let mut record = rec.unwrap();
            let mut annot = read_record(&record).unwrap();
            annot
                .annotation_types
                .retain(|t| t.name != FIBERSEQ_CALLABLE_TYPE);
            write_record(&mut record, &annot);
            writer.write(&record).unwrap();
        }
    }
    index(untagged.path());
    let with_tag = pile(tagged.path().to_str().unwrap());
    let without_tag = pile(untagged.path().to_str().unwrap());
    assert!(!with_tag.is_empty());
    assert_eq!(with_tag, without_tag, "flag off must never read the tag");
}

/// With the flag on, coverage shrinks; and combined with --fire-filter the
/// span can only narrow further (intersection semantics, never widen).
#[test]
fn pileup_callable_fibers_shrinks_and_intersects() {
    let tagged = tagged_bam("three_two.bam");
    index(tagged.path());
    let total_cov = |extra: &[&str]| -> i64 {
        let tmp = NamedTempFile::new().unwrap();
        let mut args = vec!["pileup", tagged.path().to_str().unwrap()];
        args.extend_from_slice(extra);
        args.extend_from_slice(&["-o", tmp.path().to_str().unwrap()]);
        run(&args);
        let out = std::fs::read_to_string(tmp.path()).unwrap();
        let mut lines = out.lines();
        let hdr: Vec<&str> = lines.next().unwrap().split('\t').collect();
        let (s, e, c) = (
            hdr.iter().position(|h| *h == "start").unwrap(),
            hdr.iter().position(|h| *h == "end").unwrap(),
            hdr.iter().position(|h| *h == "coverage").unwrap(),
        );
        lines
            .map(|l| {
                let f: Vec<&str> = l.split('\t').collect();
                let (st, en): (i64, i64) = (f[s].parse().unwrap(), f[e].parse().unwrap());
                let cov: i64 = f[c].parse().unwrap();
                (en - st) * cov
            })
            .sum()
    };
    let plain = total_cov(&[]);
    let callable = total_cov(&["--callable-fibers"]);
    let fiber = total_cov(&["--fiber-coverage"]);
    let fire = total_cov(&["--fire-coverage"]);
    let fire_filter = total_cov(&["--fire-filter"]);
    assert!(callable < plain, "the flag must shrink coverage");
    assert_eq!(callable, fiber, "--fiber-coverage is the same flag");
    assert_eq!(callable, fire, "--fire-coverage is the same flag");
    assert_eq!(callable, fire_filter, "--fire-filter is the same flag");
}

#[test]
fn pileup_pbz_matches_per_base_bed() {
    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("tracks.pbz");
    let bam = fixture("NAPA.bam");
    // Cross a 10,000-row BED formatting boundary at a covered position.
    let args = [
        "pileup",
        bam.to_str().unwrap(),
        "--rgn",
        "chr19:47504700-47514900",
        "--rgn",
        "chr19:47514950-47515000",
        "--haps",
        "--m6a",
        "--cpg",
        "--no-msp",
        "--rolling-max",
        "10",
    ];
    let bed = run(&[&args[..], &["--per-base", "--keep-zeros"]].concat());
    let output = run(&[&args[..], &["-o", path.to_str().unwrap()]].concat());
    assert!(output.is_empty());

    let ds = pbzarr::Dataset::open_read_only(&path).unwrap();
    let report = ds.validate().unwrap();
    assert!(
        matches!(report.status, pbzarr::ValidationStatus::Valid),
        "{report:?}"
    );
    // Include the gap between queries and one unqueried base at each end.
    let start = 47_504_699;
    let end = 47_515_001;
    let region = ds
        .reference()
        .unwrap()
        .parse_query(&format!("chr19:{start}-{end}"))
        .unwrap();
    let mut rows = bed.lines();
    let names: Vec<_> = rows.next().unwrap().split('\t').skip(3).collect();
    assert!(!names.iter().any(|name| name.starts_with("msp_coverage")));
    assert_eq!(
        ds.variables().values().filter(|v| v.is_track()).count(),
        names.len()
    );
    let mut expected: Vec<_> = names
        .iter()
        .map(|name| {
            let score = name.starts_with("score") || *name == "rolling_max";
            vec![if score { -1.0 } else { 0.0 }; end - start]
        })
        .collect();
    for pos in (47_504_700..47_514_900).chain(47_514_950..47_515_000) {
        let mut fields = rows.next().unwrap().split('\t');
        assert_eq!(fields.nth(1).unwrap().parse::<usize>().unwrap(), pos);
        assert_eq!(fields.next().unwrap().parse::<usize>().unwrap(), pos + 1);
        for (track, value) in expected.iter_mut().zip(fields) {
            track[pos - start] = value.parse::<f32>().unwrap();
        }
    }
    assert!(rows.next().is_none());
    // Pin distinct, nonempty haplotypes independently of the PBZ/BED comparison.
    let at = |name: &str, pos: usize| {
        expected[names.iter().position(|&n| n == name).unwrap()][pos - start]
    };
    assert_eq!(at("coverage", 47_514_700), 101.0);
    assert_eq!(at("coverage_H1", 47_514_700), 50.0);
    assert_eq!(at("coverage_H2", 47_514_700), 14.0);
    let h1 = at("score_H1", 47_514_950);
    let h2 = at("score_H2", 47_514_950);
    assert!(h1 > 0.0 && h2 > h1);
    for (name, values) in names.into_iter().zip(expected) {
        let actual: Vec<f32> = if name.starts_with("score") || name == "rolling_max" {
            ds.read_region::<f32>(name, &region)
                .unwrap()
                .iter()
                .copied()
                .collect()
        } else {
            ds.read_region::<i32>(name, &region)
                .unwrap()
                .iter()
                .map(|&v| v as f32)
                .collect()
        };
        assert_eq!(actual, values, "{name}");
    }
}

#[test]
fn pileup_pbz_shuffled_tracks() {
    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("shuffled.pbz");
    let shuffle = tmp.path().join("shuffle.bed");
    // Move a read from the start of the contig across the 65,536-base
    // chunk boundary. The query ends while that read is still covered.
    std::fs::write(
        &shuffle,
        "ptg000001l\t65535\t80925\tm54329U_210323_190418/5048829/ccs\t306\n",
    )
    .unwrap();
    run(&[
        "pileup",
        fixture("all.bam").to_str().unwrap(),
        "--rgn",
        "ptg000001l:0-65538",
        "--shuffle",
        shuffle.to_str().unwrap(),
        "--no-msp",
        "--no-nuc",
        "-o",
        path.to_str().unwrap(),
    ]);
    let ds = pbzarr::Dataset::open_read_only(&path).unwrap();
    assert_eq!(ds.variables().values().filter(|v| v.is_track()).count(), 6);
    let region = ds
        .reference()
        .unwrap()
        .parse_query("ptg000001l:65534-65539")
        .unwrap();
    let shuffled = ds.read_region::<i32>("coverage_shuffled", &region).unwrap();
    assert_eq!(shuffled.as_slice().unwrap(), &[0, 1, 1, 1, 0]);
}

#[test]
fn pileup_pbz_overlapping_bed_regions_preserve_input_order() {
    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("overlap.pbz");
    let regions = tmp.path().join("regions.bed");
    // Only the first query extends to the FIRE peak. The second query
    // starts earlier and replaces the rolling maximum in the overlap.
    std::fs::write(
        &regions,
        "chr19\t47512500\t47512900\nchr19\t47512400\t47512560\n",
    )
    .unwrap();
    let bam = fixture("NAPA.bam");
    let mut args = vec![
        "pileup",
        bam.to_str().unwrap(),
        "--bed",
        regions.to_str().unwrap(),
        "--rolling-max",
        "800",
        "--per-base",
        "--keep-zeros",
    ];
    let bed = select_tsv_cols(&run(&args), &["start", "rolling_max"]);
    let mut expected = [-1.0; 502];
    let mut changed = false;
    for row in bed.lines().skip(1) {
        let (start, value) = row.split_once('\t').unwrap();
        let i = start.parse::<usize>().unwrap() - 47_512_399;
        let value = value.parse::<f32>().unwrap();
        changed |= expected[i] > value;
        expected[i] = value;
    }
    assert!(
        changed,
        "the second interval should lower a rolling maximum"
    );

    args.extend(["-o", path.to_str().unwrap()]);
    run(&args);
    let ds = pbzarr::Dataset::open_read_only(&path).unwrap();
    let region = ds
        .reference()
        .unwrap()
        .parse_query("chr19:47512399-47512901")
        .unwrap();
    let rolling = ds.read_region::<f32>("rolling_max", &region).unwrap();
    assert_eq!(rolling.as_slice().unwrap(), expected.as_slice());
}

#[test]
fn pileup_pbz_preserves_rolling_window_at_one_million_bases() {
    // The first ft calculation window ends inside the NAPA reads. Check both
    // sides against two small BED windows with that same boundary.
    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("boundary.pbz");
    let bam = fixture("NAPA.bam");
    let args = ["pileup", bam.to_str().unwrap(), "--rolling-max", "40"];
    run(&[
        &args[..],
        &[
            "--rgn",
            "chr19:46512560-47512900",
            "-o",
            path.to_str().unwrap(),
        ],
    ]
    .concat());
    let bed = run(&[
        &args[..],
        &[
            "--rgn",
            "chr19:47512400-47512560",
            "--rgn",
            "chr19:47512560-47512900",
            "--per-base",
            "--keep-zeros",
        ],
    ]
    .concat());
    let ds = pbzarr::Dataset::open_read_only(&path).unwrap();
    let region = "chr19:47512520-47512600".parse().unwrap();
    let coverage = ds.read_region::<i32>("coverage", &region).unwrap();
    let rolling = ds.read_region::<f32>("rolling_max", &region).unwrap();
    let mut checked = 0;
    for line in select_tsv_cols(&bed, &["start", "coverage", "rolling_max"])
        .lines()
        .skip(1)
    {
        let mut fields = line.split('\t');
        let start = fields.next().unwrap().parse::<usize>().unwrap();
        if (47_512_520..47_512_600).contains(&start) {
            let i = start - 47_512_520;
            assert_eq!(coverage[i], fields.next().unwrap().parse::<i32>().unwrap());
            assert_eq!(rolling[i], fields.next().unwrap().parse::<f32>().unwrap());
            checked += 1;
        }
    }
    assert_eq!(checked, 80);
    assert!(coverage[39] > 0 && coverage[40] > 0);
}

#[test]
fn pileup_pbz_empty_query_keeps_tracks_and_fill_values() {
    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("empty.pbz");
    run(&[
        "pileup",
        fixture("all.bam").to_str().unwrap(),
        "--rgn",
        "ptg000001l:0-100",
        "-o",
        path.to_str().unwrap(),
    ]);
    let ds = pbzarr::Dataset::open_read_only(&path).unwrap();
    assert_eq!(ds.variables().values().filter(|v| v.is_track()).count(), 5);
    let region = ds
        .reference()
        .unwrap()
        .parse_query("ptg000001l:0-2")
        .unwrap();
    let coverage = ds.read_region::<i32>("coverage", &region).unwrap();
    let score = ds.read_region::<f32>("score", &region).unwrap();
    assert_eq!(coverage.as_slice().unwrap(), &[0, 0]);
    assert_eq!(score.as_slice().unwrap(), &[-1.0, -1.0]);
}

#[cfg(unix)]
#[test]
fn pileup_pbz_preserves_output_permissions() {
    use std::fs;
    use std::os::unix::fs::PermissionsExt;

    let tmp = tempfile::tempdir().unwrap();
    let mode = |path: &std::path::Path| fs::metadata(path).unwrap().permissions().mode() & 0o777;
    // A new store should respect the same umask as a normal directory.
    let ordinary = tmp.path().join("ordinary");
    fs::create_dir(&ordinary).unwrap();
    for existing in [Some(0o700), Some(0o750), None] {
        let path = tmp.path().join(format!("tracks-{existing:?}.pbz"));
        if let Some(bits) = existing {
            fs::create_dir(&path).unwrap();
            fs::set_permissions(&path, fs::Permissions::from_mode(bits)).unwrap();
        }
        run(&[
            "pileup",
            fixture("NAPA.bam").to_str().unwrap(),
            "--rgn",
            "chr19:47514700-47514900",
            "-o",
            path.to_str().unwrap(),
        ]);
        assert_eq!(mode(&path), existing.unwrap_or_else(|| mode(&ordinary)));
        assert!(path.join("zarr.json").is_file());
    }
}

#[test]
fn pileup_pbz_rejects_bad_regions_without_leaving_a_store() {
    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("failed.pbz");
    let bed = tmp.path().join("regions.bed");
    for (bad, message) in [
        ("missing\t0\t50", "missing"),
        ("ptg000001l\t-10\t400", "negative"),
    ] {
        // The overlap selects the random-write path before the bad record.
        std::fs::write(
            &bed,
            format!("ptg000001l\t400\t500\nptg000001l\t450\t510\n{bad}\n"),
        )
        .unwrap();
        let result = std::process::Command::new(super::common::ft())
            .arg("pileup")
            .arg(fixture("all.bam"))
            .arg("--bed")
            .arg(&bed)
            .arg("-o")
            .arg(&path)
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&result.stderr);
        assert!(!result.status.success());
        assert!(
            stderr.contains(message) && !stderr.contains("panicked"),
            "{stderr}"
        );
        assert!(!path.exists());
    }
}

#[test]
fn pileup_pbz_uses_bam_reference_order_and_resolves_aliases() {
    use rust_htslib::bam::{self, header::HeaderRecord, Read};

    let tmp = tempfile::tempdir().unwrap();
    let bam = tmp.path().join("tiny.bam");
    let mut header = bam::Header::new();
    // Both contigs fit into the same PBZ chunk. Only the second has data.
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", "z")
            .push_tag(b"LN", 7),
    );
    header.push_record(
        HeaderRecord::new(b"SQ")
            .push_tag(b"SN", "a")
            .push_tag(b"AN", "alt")
            .push_tag(b"LN", 20_000),
    );
    {
        let mut reader = bam::Reader::from_path(fixture("all.bam")).unwrap();
        let mut record = reader.records().next().unwrap().unwrap();
        record.set_tid(1);
        let mut writer = bam::Writer::from_path(&bam, &header, bam::Format::Bam).unwrap();
        writer.write(&record).unwrap();
    }
    index(&bam);

    for (file, regions) in [
        ("whole.pbz", &[][..]),
        ("ordered.pbz", &["--rgn", "alt:300-310"]),
        ("unordered.pbz", &["--rgn", "alt:300-310", "--rgn", "z"]),
    ] {
        let path = tmp.path().join(file);
        let mut args = vec!["pileup", bam.to_str().unwrap()];
        args.extend_from_slice(regions);
        args.extend(["-o", path.to_str().unwrap()]);
        run(&args);
        let ds = pbzarr::Dataset::open_read_only(&path).unwrap();
        assert_eq!(ds.reference().unwrap().offsets(), &[0, 7, 20_007]);
        let region = "a:305-310".parse().unwrap();
        let cov = ds.read_region::<i32>("coverage", &region).unwrap();
        assert_eq!(cov.as_slice().unwrap(), &[0, 1, 1, 1, 1], "{file}");
    }
}
