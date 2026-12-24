use gtars_refget::{digest::types::digest_sequence, store::RefgetStore};
use std::{
    fs,
    io::Write,
    process::{Command, Stdio},
};

#[test]
fn annotates_files_and_pipes() {
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path();
    let mut store = RefgetStore::on_disk(path).unwrap();
    let record = digest_sequence("example", b"GAAAT");
    let digest = record.metadata().sha512t24u.clone();
    store.add_sequence_record(record, false).unwrap();
    store
        .add_sequence_alias("custom", "1", digest.trim_start_matches("SQ."))
        .unwrap();
    store.write().unwrap();
    drop(store);
    let cli = || {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_vrs"));
        cmd.args(["annotate-vcf", "--assembly", "custom", "--store"])
            .arg(path);
        cmd
    };
    let input = path.join("in.vcf");
    let output = path.join("out.vcf.gz");
    let vcf=b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n1\t1\t.\tG\tGA\t.\tPASS\t.\nX\t1\t.\tA\tC\t.\tPASS\t.\n";
    fs::write(&input, vcf).unwrap();
    let run = cli().arg(&input).arg("-o").arg(&output).output().unwrap();
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    assert!(run.stdout.is_empty());
    assert!(String::from_utf8_lossy(&run.stderr).contains("custom:X"));
    assert!(fs::read(&output).unwrap().starts_with(&[31, 139, 8, 4]));
    let run = cli().arg(&output).arg("--skip-ref").output().unwrap();
    assert!(run.status.success());
    let text = String::from_utf8(run.stdout).unwrap();
    assert!(text.contains("VRS_Allele_IDs,Number=A"));
    assert!(text.contains("PASS\tVRS_Allele_IDs=ga4gh:VA."));
    assert!(text.ends_with("VRS_Allele_IDs=.\n"));
    let mut child = cli()
        .args(["-", "--skip-ref"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(vcf).unwrap();
    let piped = child.wait_with_output().unwrap();
    assert!(piped.status.success());
    assert_eq!(piped.stdout, text.as_bytes());
    assert!(
        !cli()
            .arg(&input)
            .arg("-o")
            .arg(&input)
            .output()
            .unwrap()
            .status
            .success()
    );
    assert_eq!(fs::read(&input).unwrap(), vcf);
    let prior = fs::read(&output).unwrap();
    fs::write(
        &input,
        b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\nbad\n",
    )
    .unwrap();
    assert!(
        !cli()
            .arg(&input)
            .arg("-o")
            .arg(&output)
            .output()
            .unwrap()
            .status
            .success()
    );
    assert_eq!(fs::read(&output).unwrap(), prior);
}
