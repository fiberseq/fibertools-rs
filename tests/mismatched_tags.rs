//! Tags that do not match a record's SEQ are dropped on read and stripped on
//! write (#136), checked on synthetic records.

use fibertools_rs::utils::ma_io::{read_record, write_record_with_basemods, NUC_TYPE};
use molecular_annotation::{Encoding, QualitySpec, Strand};
use rust_htslib::bam::{self, record::Aux};

fn is_untagged(record: &bam::Record) -> bool {
    read_record(record).unwrap().annotation_types.is_empty()
}

/// A mapped synthetic record with the given SEQ, CIGAR and flags.
fn synth_aligned(seq: &[u8], cigar: &str, flags: u16) -> bam::Record {
    use rust_htslib::bam::record::CigarString;
    let mut record = bam::Record::new();
    let qual = vec![60u8; seq.len()];
    let cigar = CigarString::try_from(cigar).expect("cigar parses");
    record.set(b"frame_test", Some(&cigar), seq, &qual);
    record.set_flags(flags);
    record.set_tid(0);
    record.set_pos(0);
    record
}

fn nuc_starts(record: &bam::Record) -> Vec<u32> {
    let annot = read_record(record).expect("read_record");
    annot
        .get_type(NUC_TYPE)
        .map(|t| t.annotations.iter().map(|a| a.start).collect())
        .unwrap_or_default()
}

// MA carries its own frame: a mismatch is stale on either strand, a
// match is fine even with hard clips (tags computed after clipping).
#[test]
fn stale_frame_ma_read_length() {
    let seq = b"ACGT".repeat(50); // 200 bp
    for flags in [0u16, 16] {
        let mut r = synth_aligned(&seq, "200M", flags);
        r.push_aux(b"Ma", Aux::String("300;nuc.:10-40")).unwrap();
        assert!(is_untagged(&r), "flags {flags}");
        assert!(nuc_starts(&r).is_empty());
        assert_eq!(
            read_record(&r).unwrap().read_length,
            200,
            "frame reset to SEQ"
        );
    }
    let mut r = synth_aligned(&seq, "50H200M", 2048);
    r.push_aux(b"Ma", Aux::String("200;nuc.:10-40")).unwrap();
    assert!(!is_untagged(&r));
    assert_eq!(nuc_starts(&r), vec![9], "MA text is 1-based");
}

// MM/ML: MN is the frame when present, hard clips otherwise.
#[test]
fn stale_frame_mm_ml_uses_mn_then_hard_clips() {
    let seq = b"ACGT".repeat(50);
    let mm = |r: &mut bam::Record| {
        r.push_aux(b"MM", Aux::String("A+a.,0;")).unwrap();
        r.push_aux(b"ML", Aux::ArrayU8((&[200u8][..]).into()))
            .unwrap();
    };
    let mut mn_mismatch = synth_aligned(&seq, "200M", 0);
    mm(&mut mn_mismatch);
    mn_mismatch.push_aux(b"MN", Aux::I32(500)).unwrap();
    assert!(is_untagged(&mn_mismatch));
    assert!(read_record(&mn_mismatch)
        .unwrap()
        .annotation_types
        .is_empty());

    let mut mn_ok_clipped = synth_aligned(&seq, "50H200M", 2048);
    mm(&mut mn_ok_clipped);
    mn_ok_clipped.push_aux(b"MN", Aux::I32(200)).unwrap();
    assert!(!is_untagged(&mn_ok_clipped));
    assert!(!read_record(&mn_ok_clipped)
        .unwrap()
        .annotation_types
        .is_empty());

    let mut no_mn_clipped = synth_aligned(&seq, "50H200M", 2048);
    mm(&mut no_mn_clipped);
    assert!(is_untagged(&no_mn_clipped));

    let mut no_mn_soft = synth_aligned(&seq, "50S150M", 2048);
    mm(&mut no_mn_soft);
    assert!(!is_untagged(&no_mn_soft));

    // An MA tag written for this SEQ vouches for the MM/ML next to it:
    // that is the shape fibertools' own writers produce.
    let mut ma_vouches = synth_aligned(&seq, "50H200M", 2048);
    mm(&mut ma_vouches);
    ma_vouches
        .push_aux(b"Ma", Aux::String("200;nuc.:10-40"))
        .unwrap();
    assert!(!is_untagged(&ma_vouches));
    let annot = read_record(&ma_vouches).unwrap();
    assert!(annot.get_type(NUC_TYPE).is_some());
    assert!(annot
        .get_type(fibertools_rs::utils::basemods::M6A_TYPE)
        .is_some());

    let mut seqless = synth_aligned(b"", "200M", 256);
    mm(&mut seqless);
    assert!(is_untagged(&seqless));
}

// fibertools' own base-mod writer records the frame (MN) so its output
// survives a later hard clip check, including on a hard-clipped record.
#[test]
fn write_record_with_basemods_writes_mn_and_reads_back() {
    use fibertools_rs::utils::basemods::{canonical_header, M6A_TYPE};
    let seq = b"ACGT".repeat(50);
    let mut r = synth_aligned(&seq, "50H200M", 2048);
    let mut annot = read_record(&r).unwrap();
    let qspec = "Q".parse::<QualitySpec>().unwrap();
    let header = canonical_header(M6A_TYPE, b'A').unwrap().to_string();
    annot
        .add_annotation_type(M6A_TYPE, qspec, Encoding::mm_ml())
        .add(0, 1, Strand::Forward, vec![200], Some(header));
    write_record_with_basemods(&mut r, &annot);
    assert!(
        matches!(r.aux(b"MN"), Ok(Aux::I32(200))),
        "MN = {:?}",
        r.aux(b"MN")
    );
    assert!(!is_untagged(&r));
    let back = read_record(&r).unwrap();
    assert!(back.get_type(M6A_TYPE).is_some(), "m6a lost on re-read");
}

// An unmapped record has no CIGAR to read hard clips from.
#[test]
fn record_without_cigar_reads() {
    let mut r = bam::Record::new();
    r.set(b"no_cigar", None, b"ACGT", &[60; 4]);
    assert!(is_untagged(&r));
}
