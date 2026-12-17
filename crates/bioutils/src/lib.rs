pub mod accessions;
pub mod assemblies;
pub mod coordinates;
pub mod cytobands;
pub mod digest;
pub mod normalize;
pub mod par;
pub mod seqfetcher;
pub mod sequence_digests;
pub mod sequences;
pub mod vmc_digest;

pub fn add(left: u64, right: u64) -> u64 {
    left + right
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn it_works() {
        let result = add(2, 2);
        assert_eq!(result, 4);
    }
}
