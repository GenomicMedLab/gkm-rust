//! Normalize reference and alternate alleles using zero-based, half-open coordinates.

use std::{error::Error, fmt, str::FromStr};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NormalizationMode {
    /// Extend the interval in both directions across equivalent representations.
    Expand,
    LeftShuffle,
    RightShuffle,
    /// Skip shuffling. The `trim` option still controls trimming.
    TrimOnly,
    /// Trim, shuffle left, and pad if any allele is empty.
    Vcf,
}

impl FromStr for NormalizationMode {
    type Err = NormalizationError;

    fn from_str(mode: &str) -> Result<Self, Self::Err> {
        match mode {
            "EXPAND" => Ok(Self::Expand),
            "LEFTSHUFFLE" => Ok(Self::LeftShuffle),
            "RIGHTSHUFFLE" => Ok(Self::RightShuffle),
            "TRIMONLY" => Ok(Self::TrimOnly),
            "VCF" => Ok(Self::Vcf),
            _ => Err(NormalizationError::UnknownMode),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NormalizationOptions {
    /// Use `None` to skip shuffling.
    pub mode: Option<NormalizationMode>,
    /// Half-open bounds containing the variant. Defaults to the whole reference.
    pub bounds: Option<(usize, usize)>,
    /// Number of flanking residues to add on each side, limited by the bounds.
    pub anchor_length: usize,
    /// Remove the common prefix and suffix before shuffling.
    pub trim: bool,
}

impl Default for NormalizationOptions {
    fn default() -> Self {
        Self {
            mode: Some(NormalizationMode::Expand),
            bounds: None,
            anchor_length: 0,
            trim: true,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum NormalizationError {
    InvalidInterval,
    InvalidBounds,
    MissingReferencePlaceholder,
    MissingAlternateAllele,
    IdenticalAlleles,
    VcfAnchor,
    VcfRequiresTrim,
    UnknownMode,
}

impl fmt::Display for NormalizationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let message = match self {
            Self::InvalidInterval => "Interval must be ordered and within the reference sequence",
            Self::InvalidBounds => {
                "Bounds must contain the interval and lie within the reference sequence"
            }
            Self::MissingReferencePlaceholder => "First allele, the reference allele, must be None",
            Self::MissingAlternateAllele => "Alternate alleles must be provided as strings",
            Self::IdenticalAlleles => "Must have at least two distinct alleles to trim",
            Self::VcfAnchor => "May not provide non-zero anchor size with VCF normalization mode",
            Self::VcfRequiresTrim => "May not disable trimming with VCF normalization mode",
            Self::UnknownMode => "Unknown normalization mode",
        };
        f.write_str(message)
    }
}

impl Error for NormalizationError {}

/// Normalize co-occurring alleles and return the adjusted interval and alleles in input order.
///
/// Coordinates and anchor lengths count characters. The first allele must be `None`
/// and is filled from the reference. Alternate alleles may be empty strings.
pub fn normalize(
    sequence: &str,
    (mut start, mut end): (usize, usize),
    alleles: &[Option<&str>],
    options: NormalizationOptions,
) -> Result<((usize, usize), Vec<String>), NormalizationError> {
    use NormalizationError::*;
    use NormalizationMode::*;

    let sequence: Vec<char> = sequence.chars().collect();
    if start > end || end > sequence.len() {
        return Err(InvalidInterval);
    }
    let (lower, upper) = options.bounds.unwrap_or((0, sequence.len()));
    if lower > start || upper < end || upper > sequence.len() {
        return Err(InvalidBounds);
    }

    let vcf = options.mode == Some(Vcf);
    if vcf && options.anchor_length != 0 {
        return Err(VcfAnchor);
    }
    if vcf && !options.trim {
        return Err(VcfRequiresTrim);
    }

    let Some((None, alternates)) = alleles.split_first() else {
        return Err(MissingReferencePlaceholder);
    };
    let mut alleles = vec![sequence[start..end].to_vec()];
    for alternate in alternates {
        alleles.push(alternate.ok_or(MissingAlternateAllele)?.chars().collect());
    }

    if options.trim {
        if alleles.iter().all(|allele| *allele == alleles[0]) {
            return Err(IdenticalAlleles);
        }
        let prefix = common_end(&alleles, false);
        for allele in &mut alleles {
            allele.drain(..prefix);
        }
        let suffix = common_end(&alleles, true);
        for allele in &mut alleles {
            allele.truncate(allele.len() - suffix);
        }
        start += prefix;
        end -= suffix;
    }

    let mut left_anchor = options.anchor_length;
    let mut right_anchor = options.anchor_length;
    match options.mode {
        Some(LeftShuffle | Vcf) => {
            let distance = roll(sequence[lower..start].iter().rev(), &alleles, true);
            for allele in alleles.iter_mut().filter(|allele| !allele.is_empty()) {
                let rotation = distance % allele.len();
                allele.rotate_right(rotation);
            }
            start -= distance;
            end -= distance;
        }
        Some(RightShuffle) => {
            let distance = roll(sequence[end..upper].iter(), &alleles, false);
            for allele in alleles.iter_mut().filter(|allele| !allele.is_empty()) {
                let rotation = distance % allele.len();
                allele.rotate_left(rotation);
            }
            start += distance;
            end += distance;
        }
        Some(Expand) => {
            left_anchor = left_anchor.saturating_add(roll(
                sequence[lower..start].iter().rev(),
                &alleles,
                true,
            ));
            right_anchor =
                right_anchor.saturating_add(roll(sequence[end..upper].iter(), &alleles, false));
        }
        Some(TrimOnly) | None => {}
    }

    if vcf && alleles.iter().any(Vec::is_empty) {
        if start > lower {
            left_anchor = 1;
        } else {
            right_anchor = 1;
        }
    }

    let anchored_start = start.saturating_sub(left_anchor).max(lower);
    let anchored_end = end.saturating_add(right_anchor).min(upper);
    let alleles = alleles
        .into_iter()
        .map(|allele| {
            sequence[anchored_start..start]
                .iter()
                .copied()
                .chain(allele)
                .chain(sequence[end..anchored_end].iter().copied())
                .collect()
        })
        .collect();

    Ok(((anchored_start, anchored_end), alleles))
}

fn common_end(alleles: &[Vec<char>], from_right: bool) -> usize {
    let shortest = alleles.iter().map(Vec::len).min().unwrap_or(0);
    (0..shortest)
        .take_while(|&offset| {
            let index = |allele: &[char]| {
                if from_right {
                    allele.len() - 1 - offset
                } else {
                    offset
                }
            };
            let residue = alleles[0][index(&alleles[0])];
            alleles
                .iter()
                .all(|allele| allele[index(allele)] == residue)
        })
        .count()
}

fn roll<'a>(
    flank: impl Iterator<Item = &'a char>,
    alleles: &[Vec<char>],
    from_right: bool,
) -> usize {
    let Ok(distance) = try_roll(
        flank.copied().map(Ok::<_, std::convert::Infallible>),
        alleles,
        from_right,
    );
    distance
}

/// Count matching flank residues, stopping at the first mismatch or provider error.
/// Supply the flank nearest-first and set `from_right` for the left flank.
pub fn try_roll<E>(
    flank: impl Iterator<Item = Result<char, E>>,
    alleles: &[Vec<char>],
    from_right: bool,
) -> Result<usize, E> {
    let mut distance = 0;
    for residue in flank {
        let residue = residue?;
        if !alleles.iter().filter(|a| !a.is_empty()).all(|allele| {
            let offset = distance % allele.len();
            let index = if from_right {
                allele.len() - 1 - offset
            } else {
                offset
            };
            allele[index] == residue
        }) {
            break;
        }
        distance += 1;
    }
    Ok(distance)
}
