use flate2::read::MultiGzDecoder;
use noodles_bgzf::io::Writer as BgzfWriter;
use std::{
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Read, Write},
    path::Path,
};
use tempfile::NamedTempFile;
use vrs_utils::annotator::VcfAnnotator;

pub fn run(
    annotator: &VcfAnnotator<'_>,
    input: &Path,
    output: &Path,
    stdout: impl Write,
) -> Result<(), Box<dyn std::error::Error>> {
    let dash = Path::new("-");
    let source: Box<dyn Read> = if input == dash {
        Box::new(io::stdin().lock())
    } else {
        Box::new(File::open(input)?)
    };
    let mut reader = BufReader::new(source);
    let reader: Box<dyn BufRead> = if reader.fill_buf()?.starts_with(&[0x1f, 0x8b]) {
        Box::new(BufReader::new(MultiGzDecoder::new(reader)))
    } else {
        Box::new(reader)
    };
    let warn = |err| eprintln!("vrs: warning: {err}");
    if output == dash {
        annotator.annotate(reader, BufWriter::new(stdout), warn)?;
    } else {
        if input != dash && output.exists() && input.canonicalize()? == output.canonicalize()? {
            return Err("input and output must be different files".into());
        }
        // Publish only after the entire stream, including the BGZF footer, succeeds.
        let mut file = NamedTempFile::new_in(output.parent().unwrap_or(Path::new(".")))?;
        if matches!(
            output.extension().and_then(|ext| ext.to_str()),
            Some("gz" | "bgz" | "bgzf")
        ) {
            let mut writer = BgzfWriter::new(file.as_file_mut());
            annotator.annotate(reader, &mut writer, warn)?;
            writer.finish()?;
        } else {
            annotator.annotate(reader, BufWriter::new(file.as_file_mut()), warn)?;
        }
        file.persist(output)?;
    }
    Ok(())
}
