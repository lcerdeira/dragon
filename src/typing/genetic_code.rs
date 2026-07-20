//! Standard genetic code (NCBI translation table 11).
//!
//! Table 11 (bacterial/archaeal/plant plastid) differs from the standard table
//! only in permissible *start* codons (GTG/TTG/ATT can initiate as Met). For
//! internal-codon translation — which is all the typing caller needs, since
//! resistance/lineage variants are numbered against an already-defined CDS —
//! table 11 is identical to the standard table. We therefore translate every
//! codon by its literal amino acid and leave start-codon reassignment to the
//! (rare) caller that needs it.

/// Translate a 3-base codon (case-insensitive, ACGT) to its one-letter amino
/// acid. Returns `'*'` for a stop codon and `'X'` for any codon containing a
/// non-ACGT base (e.g. an `N` or a gap that leaked through).
pub fn translate_codon(codon: &[u8]) -> char {
    if codon.len() != 3 {
        return 'X';
    }
    let b0 = codon[0].to_ascii_uppercase();
    let b1 = codon[1].to_ascii_uppercase();
    let b2 = codon[2].to_ascii_uppercase();
    let idx = |b: u8| -> Option<usize> {
        match b {
            b'T' | b'U' => Some(0),
            b'C' => Some(1),
            b'A' => Some(2),
            b'G' => Some(3),
            _ => None,
        }
    };
    let (i, j, k) = match (idx(b0), idx(b1), idx(b2)) {
        (Some(i), Some(j), Some(k)) => (i, j, k),
        _ => return 'X',
    };
    // TCAG-ordered translation table.
    const TABLE: &[u8; 64] = b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    TABLE[i * 16 + j * 4 + k] as char
}

/// One-letter → three-letter amino-acid name (HGVS `p.` nomenclature).
/// `*` (stop) maps to `Ter`; unknown maps to `Xaa`.
pub fn aa1_to_aa3(aa: char) -> &'static str {
    match aa.to_ascii_uppercase() {
        'A' => "Ala",
        'R' => "Arg",
        'N' => "Asn",
        'D' => "Asp",
        'C' => "Cys",
        'Q' => "Gln",
        'E' => "Glu",
        'G' => "Gly",
        'H' => "His",
        'I' => "Ile",
        'L' => "Leu",
        'K' => "Lys",
        'M' => "Met",
        'F' => "Phe",
        'P' => "Pro",
        'S' => "Ser",
        'T' => "Thr",
        'W' => "Trp",
        'Y' => "Tyr",
        'V' => "Val",
        '*' => "Ter",
        _ => "Xaa",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn translates_canonical_codons() {
        assert_eq!(translate_codon(b"ATG"), 'M');
        assert_eq!(translate_codon(b"TCT"), 'S'); // Ser
        assert_eq!(translate_codon(b"TTT"), 'F'); // Phe
        assert_eq!(translate_codon(b"TAC"), 'Y'); // Tyr
        assert_eq!(translate_codon(b"GAT"), 'D'); // Asp
        assert_eq!(translate_codon(b"GGG"), 'G'); // Gly
        assert_eq!(translate_codon(b"TAA"), '*'); // stop
        assert_eq!(translate_codon(b"TGA"), '*'); // stop
        assert_eq!(translate_codon(b"TAG"), '*'); // stop
    }

    #[test]
    fn case_insensitive_and_rna() {
        assert_eq!(translate_codon(b"atg"), 'M');
        assert_eq!(translate_codon(b"AUG"), 'M'); // U treated as T
    }

    #[test]
    fn non_acgt_is_unknown() {
        assert_eq!(translate_codon(b"ANG"), 'X');
        assert_eq!(translate_codon(b"AT"), 'X');
        assert_eq!(translate_codon(b"AT-"), 'X');
    }

    #[test]
    fn three_letter_names() {
        assert_eq!(aa1_to_aa3('S'), "Ser");
        assert_eq!(aa1_to_aa3('F'), "Phe");
        assert_eq!(aa1_to_aa3('*'), "Ter");
        assert_eq!(aa1_to_aa3('?'), "Xaa");
    }
}
