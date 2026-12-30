/// Streaming FASTA reader.
///
/// Yields one `(name, sequence)` pair per record.  The sequence is returned
/// as an uppercase `Vec<u8>`.  Supports both plain and gzip-compressed files
/// via the shared `open_reader` helper.
use std::io::BufRead;
use std::path::Path;

pub struct FastaIter {
    reader: Box<dyn BufRead>,
    /// Name of the next record, read ahead when we hit a `>` line while
    /// assembling the previous record.
    pending_name: Option<String>,
}

impl FastaIter {
    pub fn new(path: &Path) -> Self {
        FastaIter {
            reader: super::open_reader(path),
            pending_name: None,
        }
    }
}

impl Iterator for FastaIter {
    type Item = (String, Vec<u8>);

    fn next(&mut self) -> Option<Self::Item> {
        let mut seq: Vec<u8> = Vec::new();
        let mut name: Option<String> = self.pending_name.take();

        loop {
            let mut line = String::new();
            match self.reader.read_line(&mut line) {
                Ok(0) | Err(_) => break,
                Ok(_) => {}
            }
            let trimmed = line.trim_end_matches(['\n', '\r', ' ']);
            if let Some(rest) = trimmed.strip_prefix('>') {
                let new_name = rest.trim().to_string();
                if name.is_some() {
                    self.pending_name = Some(new_name);
                    break;
                } else {
                    name = Some(new_name);
                }
            } else if name.is_some() {
                seq.extend(trimmed.bytes().map(|b| b.to_ascii_uppercase()));
            }
        }

        name.map(|n| (n, seq))
    }
}

// ---------------------------------------------------------------------------
// Streaming per-base scanner (model building)
// ---------------------------------------------------------------------------

/// Class of a sequence byte: `0..=3` for A/C/G/T (either case), `BASE_AMBIG`
/// for N and the IUB ambiguity codes, `BASE_SKIP` for everything else.
/// Only the first two kinds occupy a sequence position.
pub const BASE_AMBIG: u8 = 4;
pub const BASE_SKIP: u8 = 255;

pub static BASE_CLASS: [u8; 256] = base_class_table();

const fn base_class_table() -> [u8; 256] {
    let mut t = [BASE_SKIP; 256];
    let acgt = b"ACGT";
    let mut i = 0;
    while i < acgt.len() {
        t[acgt[i] as usize] = i as u8;
        t[acgt[i].to_ascii_lowercase() as usize] = i as u8;
        i += 1;
    }
    let ambig = b"NRYKMSWBDHV";
    let mut i = 0;
    while i < ambig.len() {
        t[ambig[i] as usize] = BASE_AMBIG;
        t[ambig[i].to_ascii_lowercase() as usize] = BASE_AMBIG;
        i += 1;
    }
    t
}

/// Receiver for [`scan`].  Every record produces one `start_seq`, then one
/// `base` per sequence position, then one `end_seq`.
pub trait FastaSink {
    /// A record starts; `name` is the header up to the first whitespace.
    fn start_seq(&mut self, name: &str);
    /// One sequence position: `0..=3` for A/C/G/T or `BASE_AMBIG`.
    fn base(&mut self, class: u8);
    /// The current record is complete.
    fn end_seq(&mut self);
}

/// Stream a FASTA file (plain or `.gz`) through `sink` without holding any
/// sequence in memory.
///
/// A header is a line whose first byte is `>`; a `>` anywhere else is not one.
/// The record name ends at the first space, tab or carriage return, so CRLF
/// files give the same names as LF files.  Bytes that are neither A/C/G/T nor
/// an ambiguity code (line ends, digits, gaps) take no sequence position.
/// Sequence before the first header forms a record with an empty name.
pub fn scan<S: FastaSink>(path: &Path, sink: &mut S) {
    use std::io::{ErrorKind, Read};

    let (mut reader, _) = super::open_raw(path);
    let mut buf = vec![0u8; 1 << 16];
    let mut name: Vec<u8> = Vec::new();
    let (mut in_header, mut name_done) = (false, false);
    let (mut at_line_start, mut in_record) = (true, false);

    loop {
        let n = match reader.read(&mut buf) {
            Ok(0) => break,
            Ok(n) => n,
            Err(ref e) if e.kind() == ErrorKind::Interrupted => continue,
            Err(e) => panic!("Read error in {:?}: {}", path, e),
        };
        for &ch in &buf[..n] {
            if in_header {
                if ch == b'\n' {
                    in_header = false;
                    at_line_start = true;
                    sink.start_seq(&String::from_utf8_lossy(&name));
                } else if !name_done {
                    if ch == b' ' || ch == b'\t' || ch == b'\r' {
                        name_done = true;
                    } else {
                        name.push(ch);
                    }
                }
                continue;
            }
            if ch == b'\n' {
                at_line_start = true;
                continue;
            }
            if at_line_start && ch == b'>' {
                if in_record {
                    sink.end_seq();
                }
                in_record = true;
                in_header = true;
                name_done = false;
                name.clear();
                at_line_start = false;
                continue;
            }
            at_line_start = false;
            let class = BASE_CLASS[ch as usize];
            if class == BASE_SKIP {
                continue;
            }
            if !in_record {
                in_record = true;
                sink.start_seq("");
            }
            sink.base(class);
        }
    }
    if in_header {
        // File ended inside a header line.
        sink.start_seq(&String::from_utf8_lossy(&name));
    }
    if in_record {
        sink.end_seq();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[derive(Default)]
    struct Collect(Vec<(String, Vec<u8>)>, usize);

    impl FastaSink for Collect {
        fn start_seq(&mut self, name: &str) {
            self.0.push((name.to_string(), Vec::new()));
        }
        fn base(&mut self, class: u8) {
            self.0.last_mut().unwrap().1.push(class);
        }
        fn end_seq(&mut self) {
            self.1 += 1;
        }
    }

    fn scan_bytes(test: &str, content: &[u8]) -> Collect {
        let path = std::env::temp_dir()
            .join(format!("garlic_scan_{}_{}.fa", test, std::process::id()));
        std::fs::write(&path, content).unwrap();
        let mut sink = Collect::default();
        scan(&path, &mut sink);
        let _ = std::fs::remove_file(&path);
        sink
    }

    #[test]
    fn scan_classifies_bases_and_names() {
        let s = scan_bytes("basic", b">chr1 desc\nACgt\nNr-*5\n>chr2\tx\nTT\n");
        assert_eq!(s.0.len(), 2);
        assert_eq!(s.0[0], ("chr1".to_string(), vec![0, 1, 2, 3, BASE_AMBIG, BASE_AMBIG]));
        assert_eq!(s.0[1], ("chr2".to_string(), vec![3, 3]));
        assert_eq!(s.1, 2, "one end_seq per record");
    }

    /// CRLF line ends must not leak a carriage return into the record name.
    #[test]
    fn scan_crlf_names() {
        let s = scan_bytes("crlf", b">chr1\r\nAC\r\nGT\r\n>chr2\r\nA\r\n");
        assert_eq!(s.0[0], ("chr1".to_string(), vec![0, 1, 2, 3]));
        assert_eq!(s.0[1], ("chr2".to_string(), vec![0]));
    }

    /// Only a `>` at the start of a line opens a record.
    #[test]
    fn scan_gt_inside_header_or_sequence() {
        let s = scan_bytes("gt", b">chr1 a>b >c\nAC>GT\n");
        assert_eq!(s.0.len(), 1);
        assert_eq!(s.0[0], ("chr1".to_string(), vec![0, 1, 2, 3]));
    }

    #[test]
    fn scan_headerless_and_unterminated() {
        let s = scan_bytes("headerless", b"ACGT");
        assert_eq!(s.0, vec![("".to_string(), vec![0, 1, 2, 3])]);
        assert_eq!(s.1, 1);
        let s = scan_bytes("nohdrnl", b">chr1\nAC\n>chr2");
        assert_eq!(s.0.len(), 2);
        assert_eq!(s.0[1], ("chr2".to_string(), vec![]));
        assert_eq!(s.1, 2);
    }
}
