//! Decodes the precompressed test vectors of htscodecs, the codec library of htslib, and
//! compares them with the original data. With the htscodecs test programs at hand, streams
//! written by the rANS encoders of this crate are decoded by htscodecs and streams written by
//! htscodecs are decoded by this crate.
//!
//! Set `OKAZAKI_TEST_HTSCODECS` to the `tests` directory of an htscodecs checkout (the one
//! holding `dat/` and `names/`), and `OKAZAKI_TEST_HTSCODECS_TOOLS` to a directory holding the
//! `rans4x8` and `rans4x16pr` programs built from `tests/rANS_static_test.c` and
//! `tests/rANS_static4x16pr_test.c`. The tests pass without checking anything when they are
//! unset.

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;

use super::{arith, fqzcomp, rans_nx16, rans4x8, tok3};

fn root() -> Option<PathBuf> {
    std::env::var_os("OKAZAKI_TEST_HTSCODECS").map(PathBuf::from)
}

/// First tab-separated column of every line, newlines removed (`cut -f 1 | tr -d '\n'`).
fn first_column(path: &Path, keep_newlines: bool) -> Vec<u8> {
    let text = fs::read(path).unwrap();
    let mut out = Vec::new();
    for line in text.split_inclusive(|&b| b == b'\n') {
        let body = line.strip_suffix(b"\n").unwrap_or(line);
        let field = body.split(|&b| b == b'\t').next().unwrap_or_default();
        out.extend_from_slice(field);
        if keep_newlines && line.ends_with(b"\n") {
            out.push(b'\n');
        }
    }
    out
}

/// Runs `check` on every `<dir>/<input>.<suffix>` file, returning the number of files checked.
fn for_each_vector(dir: &Path, mut check: impl FnMut(&str, &[u8])) -> usize {
    let mut n = 0;
    let mut entries: Vec<_> = fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().path())
        .collect();
    entries.sort();
    for path in entries {
        let name = path.file_name().unwrap().to_str().unwrap().to_owned();
        let data = fs::read(&path).unwrap();
        check(&name, &data);
        n += 1;
    }
    n
}

fn input_name(vector: &str) -> &str {
    vector.rsplit_once('.').unwrap().0
}

#[test]
fn rans4x8_vectors() {
    let Some(root) = root() else { return };
    let n = for_each_vector(&root.join("dat/r4x8"), |name, data| {
        let expected = first_column(&root.join("dat").join(input_name(name)), false);
        let actual = rans4x8::decode(data).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(actual == expected, "{name}: decoded data differs");
    });
    assert!(n > 0);
}

#[test]
fn rans_nx16_vectors() {
    let Some(root) = root() else { return };
    let n = for_each_vector(&root.join("dat/r4x16"), |name, data| {
        let expected = first_column(&root.join("dat").join(input_name(name)), false);
        let actual = rans_nx16::decode(data, 0).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(actual == expected, "{name}: decoded data differs");
    });
    assert!(n > 0);
}

#[test]
fn arith_vectors() {
    let Some(root) = root() else { return };
    let n = for_each_vector(&root.join("dat/arith"), |name, data| {
        let input = root.join("dat").join(input_name(name));
        let expected = if input_name(name).starts_with('q') {
            first_column(&input, false)
        } else {
            fs::read(&input).unwrap()
        };
        let actual = arith::decode(data, 0).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(actual == expected, "{name}: decoded data differs");
    });
    assert!(n > 0);
}

#[test]
fn fqzcomp_vectors() {
    let Some(root) = root() else { return };
    let n = for_each_vector(&root.join("dat/fqzcomp"), |name, data| {
        let text = first_column(&root.join("dat").join(input_name(name)), true);
        let expected: Vec<u8> = text
            .iter()
            .filter(|&&b| b != b'\n')
            .map(|&b| b - 33)
            .collect();
        let actual = fqzcomp::decode(data).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(actual == expected, "{name}: decoded data differs");
    });
    assert!(n > 0);
}

#[test]
fn tok3_vectors() {
    let Some(root) = root() else { return };
    let n = for_each_vector(&root.join("names/tok3"), |name, data| {
        let mut expected = fs::read(root.join("names").join(input_name(name))).unwrap();
        for b in &mut expected {
            if *b == b'\n' {
                *b = 0;
            }
        }
        let actual = tok3::decode(data).unwrap_or_else(|e| panic!("{name}: {e}"));
        assert!(actual == expected, "{name}: decoded data differs");
    });
    assert!(n > 0);
}

fn tools() -> Option<PathBuf> {
    std::env::var_os("OKAZAKI_TEST_HTSCODECS_TOOLS").map(PathBuf::from)
}

/// Inputs of many sizes and symbol distributions, including long runs and few symbols so that
/// the PACK and RLE transforms apply.
fn codec_inputs() -> Vec<Vec<u8>> {
    let mut state = 0x9e37_79b9_7f4a_7c15u64;
    let mut next = move || {
        state ^= state >> 12;
        state ^= state << 25;
        state ^= state >> 27;
        state.wrapping_mul(0x2545_f491_4f6c_dd1d)
    };
    let mut out = vec![vec![42u8], vec![0; 3000], (0..=255).collect::<Vec<u8>>()];
    for len in [5usize, 33, 999, 1001, 5000, 100_000] {
        out.push((0..len).map(|_| b"ACGTN"[(next() % 5) as usize]).collect());
        out.push((0..len).map(|_| next() as u8).collect());
        out.push(
            (0..len)
                .map(|_| {
                    let r = next() % 100;
                    if r < 60 { b'?' } else { b'#' + (r % 41) as u8 }
                })
                .collect(),
        );
        let mut runs = Vec::with_capacity(len);
        while runs.len() < len {
            let b = b"AB C"[(next() % 4) as usize];
            let n = 1 + (next() % 60) as usize;
            runs.extend(std::iter::repeat_n(b, n.min(len - runs.len())));
        }
        out.push(runs);
    }
    out
}

/// Runs an htscodecs test program in raw mode on `input`, returning its output.
fn run_tool(label: &str, tool: &Path, args: &[&str], input: &[u8], scratch: &Path) -> Vec<u8> {
    let src = scratch.join("in");
    let dst = scratch.join("out");
    fs::write(&src, input).unwrap();
    let output = Command::new(tool)
        .args(args)
        .arg(&src)
        .arg(&dst)
        .output()
        .unwrap_or_else(|e| panic!("{}: {e}", tool.display()));
    assert!(
        output.status.success(),
        "{label}: {} {args:?} failed on {} input bytes: {}",
        tool.display(),
        input.len(),
        String::from_utf8_lossy(&output.stderr)
    );
    fs::read(&dst).unwrap()
}

fn scratch_dir(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("okazaki-cram-{name}-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    dir
}

#[test]
fn rans4x8_encoder_against_htscodecs() {
    let Some(tools) = tools() else { return };
    let tool = tools.join("rans4x8");
    let scratch = scratch_dir("rans4x8");
    for data in codec_inputs() {
        for (order, arg) in [(rans4x8::Order::Zero, "-o0"), (rans4x8::Order::One, "-o1")] {
            let label = format!("{order:?}, {} bytes", data.len());
            let ours = rans4x8::encode(order, &data).unwrap();
            let decoded = run_tool(&label, &tool, &["-r", "-d"], &ours, &scratch);
            assert!(
                decoded == data,
                "{order:?}, {} bytes: htscodecs decoding differs",
                data.len()
            );

            let theirs = run_tool(&label, &tool, &["-r", arg], &data, &scratch);
            let decoded = rans4x8::decode(&theirs).unwrap();
            assert!(
                decoded == data,
                "{order:?}, {} bytes: decoding differs",
                data.len()
            );
        }
    }
    fs::remove_dir_all(scratch).unwrap();
}

#[test]
fn rans_nx16_encoder_against_htscodecs() {
    let Some(tools) = tools() else { return };
    let tool = tools.join("rans4x16pr");
    let scratch = scratch_dir("rans4x16");
    let (order, x32, stripe, rle, pack) = (
        rans_nx16::ORDER,
        rans_nx16::X32,
        rans_nx16::STRIPE,
        rans_nx16::RLE,
        rans_nx16::PACK,
    );
    let flag_sets = [
        0,
        order,
        x32,
        order | x32,
        rle,
        order | rle,
        pack,
        order | pack,
        pack | rle,
        order | pack | rle,
        x32 | rle,
        order | x32 | pack | rle,
        stripe,
        stripe | order,
        stripe | rle | pack,
        rans_nx16::CAT,
    ];
    for data in codec_inputs() {
        for flags in flag_sets {
            let label = format!("flags {flags:#04x}, {} bytes", data.len());
            let ours = rans_nx16::encode(&data, flags).unwrap();
            let decoded = run_tool(&label, &tool, &["-r", "-d"], &ours, &scratch);
            assert!(
                decoded == data,
                "flags {flags:#04x}, {} bytes: htscodecs decoding differs",
                data.len()
            );

            let theirs = run_tool(
                &label,
                &tool,
                &["-r", &format!("-o{flags}")],
                &data,
                &scratch,
            );
            let decoded = rans_nx16::decode(&theirs, 0).unwrap();
            assert!(
                decoded == data,
                "flags {flags:#04x}, {} bytes: decoding differs",
                data.len()
            );
        }
    }
    fs::remove_dir_all(scratch).unwrap();
}
