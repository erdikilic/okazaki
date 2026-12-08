use okazaki::AlignmentReader;

fn scan_any_alignment(path: &std::path::Path) -> std::io::Result<u64> {
    let mut reader = AlignmentReader::from_path(path)?;
    let _header = reader.header();
    let mut count = 0u64;
    for rec in reader.records() {
        let _rec = rec?;
        count += 1;
    }
    Ok(count)
}
