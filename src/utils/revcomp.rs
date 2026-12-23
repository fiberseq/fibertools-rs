// shortcut: copy of molecular_annotation::revcomp, use that one once it is released

/// Reverse complement of a DNA sequence. Supports IUPAC codes and keeps case;
/// any other byte is unchanged.
pub fn revcomp(seq: impl AsRef<[u8]>) -> Vec<u8> {
    seq.as_ref().iter().rev().map(|&b| complement(b)).collect()
}

fn complement(base: u8) -> u8 {
    let comp = match base.to_ascii_uppercase() {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        b'Y' => b'R',
        b'R' => b'Y',
        b'K' => b'M',
        b'M' => b'K',
        b'D' => b'H',
        b'H' => b'D',
        b'V' => b'B',
        b'B' => b'V',
        _ => return base,
    };
    // keep the case bit of the input
    comp | (base & 0x20)
}
