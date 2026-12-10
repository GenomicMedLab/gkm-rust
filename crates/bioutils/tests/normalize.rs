use bioutils::normalize::{
    NormalizationError as Error, NormalizationMode::*, NormalizationOptions, normalize,
};

const SEQUENCE: &str = "CCCCCCCCACACACACACTAGCAGCAGCA";

fn options(mode: Option<bioutils::normalize::NormalizationMode>) -> NormalizationOptions {
    NormalizationOptions {
        mode,
        ..Default::default()
    }
}

fn check(
    options: NormalizationOptions,
    interval: (usize, usize),
    alternates: &[&str],
    expected_interval: (usize, usize),
    expected_alleles: &[&str],
) {
    let input: Vec<_> = std::iter::once(None)
        .chain(alternates.iter().copied().map(Some))
        .collect();
    let (actual_interval, actual_alleles) = normalize(SEQUENCE, interval, &input, options).unwrap();
    assert_eq!(
        actual_interval, expected_interval,
        "{interval:?} {input:?} {options:?}"
    );
    assert_eq!(
        actual_alleles, expected_alleles,
        "{interval:?} {input:?} {options:?}"
    );
}

#[test]
fn trim_and_anchor() {
    for mode in [Some(TrimOnly), None] {
        let opts = options(mode);
        check(opts, (22, 25), &["AGCAC"], (25, 25), &["", "AC"]);
        check(
            opts,
            (22, 25),
            &["AG", "AGCAC"],
            (24, 25),
            &["C", "", "CAC"],
        );
        check(
            opts,
            (22, 25),
            &["AC", "AGCAC"],
            (23, 24),
            &["G", "", "GCA"],
        );
        check(
            opts,
            (22, 25),
            &["GC", "AGCAC"],
            (22, 24),
            &["AG", "G", "AGCA"],
        );

        let anchored = |anchor_length| NormalizationOptions {
            anchor_length,
            ..opts
        };
        check(anchored(0), (22, 25), &["A"], (23, 25), &["GC", ""]);
        check(anchored(1), (22, 25), &["A"], (22, 26), &["AGCA", "AA"]);
        check(anchored(2), (22, 25), &["A"], (21, 27), &["CAGCAG", "CAAG"]);
        check(anchored(0), (1, 1), &["C"], (1, 1), &["", "C"]);
        check(anchored(1), (1, 1), &["C"], (0, 2), &["CC", "CCC"]);
        check(anchored(2), (1, 1), &["C"], (0, 3), &["CCC", "CCCC"]);
        check(anchored(0), (28, 28), &["C"], (28, 28), &["", "C"]);
        check(anchored(1), (28, 28), &["C"], (27, 29), &["CA", "CCA"]);
        check(anchored(2), (28, 28), &["C"], (26, 29), &["GCA", "GCCA"]);
    }
}

#[test]
fn trinucleotide_shuffling_and_bounds() {
    check(
        options(Some(LeftShuffle)),
        (22, 22),
        &["AGC"],
        (19, 19),
        &["", "AGC"],
    );
    check(
        options(Some(RightShuffle)),
        (22, 22),
        &["AGC"],
        (29, 29),
        &["", "GCA"],
    );
    check(
        options(Some(Expand)),
        (22, 22),
        &["AGC"],
        (19, 29),
        &["AGCAGCAGCA", "AGCAGCAGCAGCA"],
    );
    let bounded = NormalizationOptions {
        bounds: Some((20, 24)),
        ..Default::default()
    };
    check(bounded, (22, 22), &["AGC"], (20, 24), &["GCAG", "GCAGCAG"]);
}

#[test]
fn without_trimming() {
    let untrimmed = |mode| NormalizationOptions {
        trim: false,
        ..options(mode)
    };
    check(
        untrimmed(None),
        (22, 25),
        &["AGC"],
        (22, 25),
        &["AGC", "AGC"],
    );
    check(
        untrimmed(None),
        (22, 25),
        &["AGCT"],
        (22, 25),
        &["AGC", "AGCT"],
    );
    check(
        untrimmed(Some(LeftShuffle)),
        (22, 25),
        &["AGC"],
        (19, 22),
        &["AGC", "AGC"],
    );
    check(
        untrimmed(Some(RightShuffle)),
        (22, 25),
        &["AGC"],
        (26, 29),
        &["GCA", "GCA"],
    );
    check(
        untrimmed(Some(Expand)),
        (22, 25),
        &["AGC"],
        (19, 29),
        &["AGCAGCAGCA", "AGCAGCAGCA"],
    );
}

#[test]
fn mode_string_and_default() {
    let mode = "VCF".parse().unwrap();
    check(
        options(Some(mode)),
        (28, 28),
        &["C"],
        (26, 27),
        &["G", "GC"],
    );
    assert_ne!(
        normalize(SEQUENCE, (28, 28), &[None, Some("C")], Default::default()).unwrap(),
        ((26, 27), vec!["G".to_owned(), "GC".to_owned()])
    );
}

#[test]
fn input_alleles_are_preserved() {
    let input = [None, Some("AGCAC")];
    normalize(SEQUENCE, (22, 25), &input, options(Some(TrimOnly))).unwrap();
    assert_eq!(input, [None, Some("AGCAC")]);
}

#[test]
fn validation() {
    let input = [None, Some("AGC")];
    for mode in [Some(TrimOnly), None] {
        assert_eq!(
            normalize(SEQUENCE, (22, 25), &input, options(mode)),
            Err(Error::IdenticalAlleles)
        );
    }
    assert_eq!(
        normalize(
            SEQUENCE,
            (22, 25),
            &[Some("foo"), Some("AGC")],
            options(Some(TrimOnly))
        ),
        Err(Error::MissingReferencePlaceholder)
    );
    assert_eq!(
        normalize(SEQUENCE, (25, 22), &input, Default::default()),
        Err(Error::InvalidInterval)
    );
    let bounded = NormalizationOptions {
        bounds: Some((23, 26)),
        ..Default::default()
    };
    assert_eq!(
        normalize(SEQUENCE, (22, 25), &input, bounded),
        Err(Error::InvalidBounds)
    );

    let vcf = options(Some(Vcf));
    let anchored = NormalizationOptions {
        anchor_length: 1,
        ..vcf
    };
    assert_eq!(
        normalize(SEQUENCE, (22, 25), &input, anchored),
        Err(Error::VcfAnchor)
    );
    let untrimmed = NormalizationOptions { trim: false, ..vcf };
    let error = normalize(SEQUENCE, (22, 25), &input, untrimmed).unwrap_err();
    assert_eq!(error, Error::VcfRequiresTrim);
    assert_eq!(
        error.to_string(),
        "May not disable trimming with VCF normalization mode"
    );
}

#[test]
fn vcf_padding() {
    let opts = options(Some(Vcf));
    check(opts, (22, 23), &["T"], (22, 23), &["A", "T"]);
    check(opts, (22, 24), &["TT"], (22, 24), &["AG", "TT"]);
    check(opts, (22, 24), &["T"], (22, 24), &["AG", "T"]);
    check(opts, (22, 25), &["T", "TT"], (22, 25), &["AGC", "T", "TT"]);
    check(opts, (22, 22), &["T"], (21, 22), &["C", "CT"]);
    check(opts, (22, 24), &[""], (21, 24), &["CAG", "C"]);
    check(opts, (22, 25), &["A", ""], (21, 25), &["CAGC", "CA", "C"]);
    check(opts, (0, 0), &["T"], (0, 1), &["C", "TC"]);
    check(opts, (0, 2), &[""], (0, 3), &["CCC", "C"]);
}
