use okazaki::bam::IndexedReader;
use okazaki::core::Region;

fn count_region(path: &std::path::Path, spec: &str) -> std::io::Result<usize> {
    let mut reader = IndexedReader::from_path(path)?;
    reader.read_header()?;
    let region: Region = spec.parse()?;
    let mut count = 0usize;
    for rec in reader.query(&region)? {
        let _rec = rec?;
        count += 1;
    }
    Ok(count)
}
