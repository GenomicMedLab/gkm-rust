use vrs::dataproxy::{DataProxy, DataProxyError};
use vrs_utils::annotator::VcfAnnotator;

// Windows from vrs-python test_annotate_vcf_grch38_noattrs.yaml.
// annotation.tsv retains POS, REF, ALT and IDs from the matching expected VCF.
// The REF mismatch has missing IDs instead of a separate error field.
struct Reference;
const ID: &str = "ga4gh:SQ.IIB53T8CNeJJdUqzn9V_JnRtQadwWCbl";
impl DataProxy for Reference {
    fn get_length(&self, id: &str) -> Result<i64, DataProxyError> {
        assert!(matches!(id, ID | "GRCh38:chr19"));
        Ok(58617616)
    }
    fn get_aliases(&self, id: &str) -> Result<Vec<String>, DataProxyError> {
        self.get_length(id)?;
        Ok(vec![ID.into()])
    }
    fn get_sequence(
        &self,
        id: &str,
        start: Option<i64>,
        end: Option<i64>,
    ) -> Result<String, DataProxyError> {
        self.get_length(id)?;
        let (a, b) = (start.unwrap(), end.unwrap());
        for (offset, seq) in [
            (82663, "C"),
            (284349, "CAAAAAAAAAAAAAAAAT"),
            (289463, "TCAG"),
            (490413, "ACTG"),
            (28946399, "T"),
            (54220023, "G"),
            (54220998, "T"),
            (54221653, "T"),
        ] {
            if a >= offset && b <= offset + seq.len() as i64 {
                return Ok(seq[(a - offset) as usize..(b - offset) as usize].into());
            }
        }
        panic!("unexpected interval {a}-{b}")
    }
}

#[test]
fn matches_python_ids_in_both_modes() {
    let mut annotator = VcfAnnotator::new(&Reference);
    for include in [true, false] {
        annotator.include_ref = include;
        let mut warnings = vec![];
        for row in include_str!("annotation.tsv").lines() {
            let fields: Vec<_> = row.split('\t').collect();
            let ids = annotator
                .annotate_record(
                    "chr19",
                    fields[0].parse().unwrap(),
                    fields[1],
                    fields[2],
                    |e| warnings.push(e),
                )
                .unwrap();
            let expected = if include {
                fields[3]
            } else {
                fields[3].split_once(',').unwrap().1
            };
            assert_eq!(
                ids.iter()
                    .map(|x| x.as_deref().unwrap_or("."))
                    .collect::<Vec<_>>()
                    .join(","),
                expected
            );
        }
        assert_eq!(warnings.len(), 2);
    }
}

#[test]
fn preserves_samples_and_replaces_prior_annotation() {
    let input = "##fileformat=VCFv4.2\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS\nchr19\t82664\trs1\tC\t<DEL>,T,*\t50.0\tPASS\tDP=9\tGT\t0|2\nchr19\t82664\t.\tC\t.\t.\t.\t.\tGT\t0/0\n";
    let mut a = VcfAnnotator::new(&Reference);
    let mut out = vec![];
    a.annotate(input.as_bytes(), &mut out, |e| panic!("{e}"))
        .unwrap();
    assert!(
        std::str::from_utf8(&out)
            .unwrap()
            .contains("VRS_Allele_IDs,Number=R")
    );
    a.include_ref = false;
    let mut result = vec![];
    a.annotate(&out[..], &mut result, |e| panic!("{e}"))
        .unwrap();
    let text = String::from_utf8(result).unwrap();
    assert_eq!(text.matches("VRS_Allele_IDs").count(), 2);
    assert!(text.contains("VRS_Allele_IDs,Number=A"));
    assert!(text.contains(
        "50.0\tPASS\tDP=9;VRS_Allele_IDs=.,ga4gh:VA.b9AIUegs1SOYO7nKY8l01yllkyUns-u4,.\tGT\t0|2"
    ));
    assert!(text.ends_with("\t.\tGT\t0/0\n"));
}

#[test]
fn duplicate_info_must_agree_on_number_and_type() {
    let header = "##fileformat=VCFv4.1\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total read depth at the locus\">\n##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Total read depth\">\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    let annotator = VcfAnnotator::new(&Reference);
    let mut out = Vec::new();
    annotator
        .annotate(header.as_bytes(), &mut out, |_| unreachable!())
        .unwrap();
    let text = String::from_utf8(out).unwrap();
    assert_eq!(text.matches("##INFO=<ID=DP,").count(), 1);
    assert!(text.contains("Total read depth at the locus"));
    for conflict in ["Number=2,Type=Integer", "Number=1,Type=String"] {
        let input = header.replacen("Number=1,Type=Integer", conflict, 1);
        assert!(
            annotator
                .annotate(input.as_bytes(), Vec::new(), |_| unreachable!())
                .is_err()
        );
    }
}
