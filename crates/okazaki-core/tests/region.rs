//! `Region` used the way the readers use it: parsed from user input inside `io::Result` code.

use std::io;

use okazaki_core::Region;

fn parse(s: &str, names: &[&str]) -> io::Result<Region> {
    Ok(Region::parse_with(s, |n| names.contains(&n))?)
}

#[test]
fn errors_convert_into_io_errors() {
    let names = ["chr1", "chrUn:1"];
    let r = parse("chr1:10-20", &names).unwrap();
    assert_eq!(r.to_zero_based(), (9, 20));
    assert_eq!(
        parse("chr9:1", &names).unwrap_err().kind(),
        io::ErrorKind::NotFound
    );
    assert_eq!(
        parse("chr1:20-10", &names).unwrap_err().kind(),
        io::ErrorKind::InvalidInput
    );
    assert_eq!(parse("chrUn:1", &names).unwrap().name(), "chrUn:1");
}
