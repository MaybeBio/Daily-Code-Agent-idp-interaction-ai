//! A static file server for the UI development loop.
//!
//! This exists because the two dev servers that would otherwise do the job
//! are pathologically slow on at least one developer machine. Serving the
//! 12.8 MB development wasm bundle from `trunk serve` measured 28.7 s, 50.3 s
//! and 28.6 s; from the Tauri CLI's built-in dev server, 109.1 s, 6.5 s,
//! 30.3 s, 6.0 s and 11.7 s. A stock `python -m http.server` served the same
//! file from the same directory in 0.18 s. The cause was never established --
//! it is not the bundle size, the disk or the loopback, all of which the
//! Python figure rules out -- so this does the one thing those two were slow
//! at, in the plainest way available: read the whole file, write it once.
//!
//! It is a development tool and binds to loopback only. It is not a web
//! server: no keep-alive, no ranges, no compression, no caching headers.

use std::io::{BufRead, BufReader, Read, Write};
use std::net::{Ipv4Addr, TcpListener, TcpStream};
use std::path::{Component, Path, PathBuf};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

/// The largest request line and header block accepted, to bound what a
/// malformed or hostile client can make this allocate.
const MAX_HEADER_BYTES: u64 = 16 * 1024;

/// Serve `root` on `127.0.0.1:port` until the process is stopped.
///
/// # Errors
///
/// Returns an error if the port cannot be bound. Errors on an individual
/// connection are reported and the server continues: one broken request from
/// a webview should not take the dev loop down.
pub fn serve(root: &Path, port: u16) -> Result<()> {
    let root = root.canonicalize().map_err(|e| format!("{}: {e}", root.display()))?;
    let listener = TcpListener::bind((Ipv4Addr::LOCALHOST, port))?;
    println!("serving {} on http://localhost:{port}", root.display());

    for stream in listener.incoming() {
        match stream {
            Ok(stream) => {
                let root = root.clone();
                // A thread per connection. A webview opening a page asks for
                // the document, the wasm, the CSS and every Mol* asset at
                // once, and a sequential loop would serialise all of it.
                std::thread::spawn(move || {
                    if let Err(e) = handle(&root, &stream) {
                        eprintln!("request failed: {e}");
                    }
                });
            }
            Err(e) => eprintln!("connection failed: {e}"),
        }
    }
    Ok(())
}

/// Answer one request, then close the connection.
fn handle(root: &Path, stream: &TcpStream) -> Result<()> {
    let mut reader = BufReader::new(stream.try_clone()?).take(MAX_HEADER_BYTES);
    let mut line = String::new();
    if reader.read_line(&mut line)? == 0 {
        return Ok(()); // The peer closed before saying anything.
    }

    // "GET /path?query HTTP/1.1". Only the method and target matter here.
    let mut parts = line.split_whitespace();
    let method = parts.next().unwrap_or_default().to_owned();
    let target = parts.next().unwrap_or("/").to_owned();

    // The headers are not used, but they have to be consumed before the
    // response is written or the client may see the reply as part of them.
    let mut header = String::new();
    while reader.read_line(&mut header)? > 0 {
        if header.trim_end().is_empty() {
            break;
        }
        header.clear();
    }

    if method != "GET" && method != "HEAD" {
        return respond(stream, 405, "text/plain; charset=utf-8", b"method not allowed", false);
    }

    let path = target.split(['?', '#']).next().unwrap_or("/");
    let Some(file) = resolve(root, path) else {
        return respond(stream, 404, "text/plain; charset=utf-8", b"not found", false);
    };

    match std::fs::read(&file) {
        // One read, one write. This is the whole point of the file.
        Ok(body) => respond(stream, 200, content_type(&file), &body, method == "HEAD"),
        Err(e) => {
            eprintln!("{}: {e}", file.display());
            respond(stream, 404, "text/plain; charset=utf-8", b"not found", false)
        }
    }
}

/// Map a request path to a file inside `root`, or `None` if it escapes.
///
/// A directory, and `/`, resolve to `index.html` within it.
fn resolve(root: &Path, path: &str) -> Option<PathBuf> {
    // Canonicalise the root here rather than trusting the caller to have done
    // it. On Windows canonicalising yields a `\\?\` verbatim path, so
    // comparing a canonicalised file against a raw root rejects every file.
    let root = root.canonicalize().ok()?;
    let mut out = root.clone();
    for segment in path.split('/').filter(|s| !s.is_empty() && *s != ".") {
        let decoded = percent_decode(segment);
        // Reject traversal before touching the filesystem, so a path that
        // climbs out is refused even where the target does not exist.
        if Path::new(&decoded).components().any(|c| !matches!(c, Component::Normal(_))) {
            return None;
        }
        out.push(decoded);
    }
    if out.is_dir() {
        out.push("index.html");
    }
    // Canonicalising also resolves symlinks, so a link inside the directory
    // cannot be used to read something outside it.
    let real = out.canonicalize().ok()?;
    real.starts_with(&root).then_some(real)
}

/// Decode `%XX` escapes; leave anything malformed as written.
fn percent_decode(segment: &str) -> String {
    let bytes = segment.as_bytes();
    let mut out = Vec::with_capacity(bytes.len());
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'%' && i + 2 < bytes.len() {
            let hex = std::str::from_utf8(&bytes[i + 1..=i + 2]).ok();
            if let Some(byte) = hex.and_then(|h| u8::from_str_radix(h, 16).ok()) {
                out.push(byte);
                i += 3;
                continue;
            }
        }
        out.push(bytes[i]);
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

/// The media type for an extension.
///
/// `application/wasm` is the one that matters: a browser refuses to stream
/// a module compiled from any other type, and falls back to a slower path or
/// fails outright.
fn content_type(path: &Path) -> &'static str {
    match path.extension().and_then(std::ffi::OsStr::to_str) {
        Some("wasm") => "application/wasm",
        Some("js" | "mjs") => "text/javascript; charset=utf-8",
        Some("css") => "text/css; charset=utf-8",
        Some("html") => "text/html; charset=utf-8",
        Some("json" | "map") => "application/json; charset=utf-8",
        Some("svg") => "image/svg+xml",
        Some("png") => "image/png",
        Some("jpg" | "jpeg") => "image/jpeg",
        Some("ico") => "image/x-icon",
        Some("woff2") => "font/woff2",
        // Mol*'s binary CIF files fall through here, as does anything else.
        _ => "application/octet-stream",
    }
}

/// Write one response: headers and body in a single `write_all`.
fn respond(mut stream: &TcpStream, status: u16, kind: &str, body: &[u8], head_only: bool) -> Result<()> {
    let reason = match status {
        200 => "OK",
        404 => "Not Found",
        405 => "Method Not Allowed",
        _ => "Error",
    };
    let head = format!(
        "HTTP/1.1 {status} {reason}\r\nContent-Type: {kind}\r\nContent-Length: {}\r\n\
         Cache-Control: no-store\r\nConnection: close\r\n\r\n",
        body.len()
    );
    let mut out = Vec::with_capacity(head.len() + if head_only { 0 } else { body.len() });
    out.extend_from_slice(head.as_bytes());
    if !head_only {
        out.extend_from_slice(body);
    }
    stream.write_all(&out)?;
    stream.flush()?;
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::{content_type, percent_decode, resolve};
    use std::path::Path;

    #[test]
    fn wasm_gets_the_type_a_browser_will_stream() {
        assert_eq!(content_type(Path::new("a/b.wasm")), "application/wasm");
        assert_eq!(content_type(Path::new("a/b.unknown")), "application/octet-stream");
    }

    #[test]
    fn percent_escapes_are_decoded_and_bad_ones_are_left_alone() {
        assert_eq!(percent_decode("a%20b"), "a b");
        assert_eq!(percent_decode("a%zzb"), "a%zzb");
        assert_eq!(percent_decode("plain"), "plain");
    }

    #[test]
    fn a_path_that_climbs_out_of_the_root_is_refused() {
        let dir = std::env::temp_dir().join("opendna-xtask-serve-test");
        let root = dir.join("root");
        std::fs::create_dir_all(&root).expect("create test root");
        std::fs::write(dir.join("secret.txt"), b"no").expect("write outside file");
        std::fs::write(root.join("ok.txt"), b"yes").expect("write inside file");

        assert!(resolve(&root, "/ok.txt").is_some());
        assert!(resolve(&root, "/../secret.txt").is_none());
        assert!(resolve(&root, "/%2e%2e/secret.txt").is_none());

        std::fs::remove_dir_all(&dir).ok();
    }
}
