//! ft's copy of revcomp matches the one in molecular-annotation.

#[test]
fn revcomp_copies_match() {
    let all_bytes: Vec<u8> = (0..=255).collect();
    assert_eq!(
        fibertools_rs::utils::revcomp::revcomp(&all_bytes),
        molecular_annotation::revcomp(&all_bytes)
    );
}
