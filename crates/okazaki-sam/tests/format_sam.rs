//! Writing records through the `FormatSam` trait.

use std::io;

use okazaki_sam::{FormatSam, Header, Record, Writer};

#[test]
fn writer_writes_format_sam_records() {
    let mut header = Header::new();
    header.add_reference("chr1", 100).unwrap();
    let mut record = Record::new();
    record.name = b"r".to_vec();
    record.reference_name = Some(b"chr1".to_vec());
    record.alignment_start = Some(5);

    let mut expected = Vec::new();
    record.format_sam_into(&header, &mut expected).unwrap();
    let mut writer = Writer::new(Vec::new());
    writer.write_alignment_record(&header, &record).unwrap();
    writer.write_record(&record).unwrap();
    assert_eq!(
        writer.into_inner().unwrap(),
        [expected.clone(), expected].concat()
    );
}

/// Inner writer that accepts `budget` bytes, then fails once with `kind`, then accepts
/// everything.
struct Flaky {
    out: Vec<u8>,
    budget: usize,
    fail: Option<io::ErrorKind>,
}

impl io::Write for Flaky {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if self.budget == 0
            && let Some(kind) = self.fail.take()
        {
            return Err(io::Error::new(kind, "injected"));
        }
        let n = if self.fail.is_some() {
            buf.len().min(self.budget)
        } else {
            buf.len()
        };
        self.budget -= n.min(self.budget);
        self.out.extend_from_slice(&buf[..n]);
        Ok(n)
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

fn sample_record() -> Record {
    let mut record = Record::new();
    record.name = b"r".to_vec();
    record.sequence = b"ACGT".to_vec();
    record
}

#[test]
fn writer_accessors_surface_errors_and_keep_unwritten_records() {
    let record = sample_record();
    let mut line = Vec::new();
    record.format_into(&mut line);

    // A failed write is reported by `get_mut` and `get_ref`, and no record is lost or repeated.
    let flaky = Flaky {
        out: Vec::new(),
        budget: 3,
        fail: Some(io::ErrorKind::Other),
    };
    let mut writer = Writer::new(flaky);
    writer.write_record(&record).unwrap();
    writer.write_record(&record).unwrap();
    assert_eq!(
        writer.get_mut().err().map(|e| e.kind()),
        Some(io::ErrorKind::Other)
    );
    assert_eq!(
        writer.get_ref().unwrap().out,
        [line.clone(), line.clone()].concat()
    );

    // `into_inner` reports the error too.
    let flaky = Flaky {
        out: Vec::new(),
        budget: 0,
        fail: Some(io::ErrorKind::BrokenPipe),
    };
    let mut writer = Writer::new(flaky);
    writer.write_record(&record).unwrap();
    assert_eq!(
        writer.into_inner().err().map(|e| e.kind()),
        Some(io::ErrorKind::BrokenPipe)
    );

    // `get_ref` shows every record written so far.
    let mut writer = Writer::new(Vec::new());
    writer.write_record(&record).unwrap();
    assert_eq!(writer.get_ref().unwrap(), &line);
    writer.write_record(&record).unwrap();
    assert_eq!(writer.get_mut().unwrap().len(), 2 * line.len());
    assert_eq!(writer.into_inner().unwrap(), [line.clone(), line].concat());
}
