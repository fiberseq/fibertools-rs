use molecular_annotation::revcomp;

#[test]
fn revcomp_handles_iupac_case_and_other_bytes() {
    assert_eq!(revcomp(b"GaTtaCA"), b"TGtaAtC");
    assert_eq!(revcomp(b"AGCTYRWSKMDVHBN"), b"NVDBHKMSWYRAGCT");
    assert_eq!(revcomp(b"agctyrwskmdvhbn"), b"nvdbhkmswyragct");
    assert_eq!(revcomp(b"A-*="), b"=*-T");
}
