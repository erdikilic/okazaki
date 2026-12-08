fn total_bases(path: &std::path::Path) -> std::io::Result<usize> {
    let mut bases = 0;
    for record in okazaki::fastx::open(path)? {
        bases += record?.seq().len();
    }
    Ok(bases)
}
