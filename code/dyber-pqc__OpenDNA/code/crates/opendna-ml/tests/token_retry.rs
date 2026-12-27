//! A credential that the Hub refuses must not be worse than no credential.
//!
//! This reproduces a real failure. A released artefact, run on Linux with a
//! Hugging Face OAuth token that had expired, exited 3 with "Authentication
//! required: OAuth token has expired" while fetching
//! `facebook/esm2_t30_150M_UR50D` -- a **public** model that needs no
//! credentials at all. The same machine with the token removed worked. So the
//! stale token was strictly worse than nothing, which is the bug.
//!
//! It cannot be reproduced by setting a nonsense token: the Hub ignores a
//! malformed one and serves public files anyway, which is what a first attempt
//! at testing this showed -- a run with `HF_TOKEN=hf_thisTokenIsNotValid...`
//! and an empty cache downloaded ESM-2 and passed without the retry ever
//! firing. Only a credential the Hub actively rejects does it, and once a
//! user refreshes their token there is no longer one to hand.
//!
//! So the Hub's behaviour is stood in for exactly: a server on localhost that
//! refuses any request carrying an `Authorization` header and serves anything
//! else. `HF_ENDPOINT` points the client at it. Nothing here touches the
//! network, a real token, or the user's cache, so it runs anywhere CI does.
//!
//! What it proves is that the retry happens and that the second attempt is
//! made without credentials. It deliberately does not prove the fetch
//! succeeds: the stub serves no real model, so the run still ends in failure
//! -- but in a *later* failure, which is the whole point. The assertion is on
//! which failure comes back.

use std::io::{BufRead as _, BufReader, Write as _};
use std::net::{TcpListener, TcpStream};
use std::sync::mpsc;

/// Serve until told to stop: 401 to anything with credentials, 404 otherwise.
///
/// 404 rather than 200 so the second attempt fails too, and fails
/// *differently*. That difference is the evidence: a message naming both
/// attempts can only have been produced by making both.
fn stand_in_hub() -> (String, mpsc::Sender<()>) {
    let listener = TcpListener::bind("127.0.0.1:0").expect("bind a port");
    let port = listener.local_addr().expect("read the port").port();
    let (stop, stopped) = mpsc::channel();

    std::thread::spawn(move || {
        for incoming in listener.incoming() {
            if stopped.try_recv().is_ok() {
                return;
            }
            let Ok(stream) = incoming else { return };
            answer(stream);
        }
    });

    (format!("http://127.0.0.1:{port}"), stop)
}

fn answer(mut stream: TcpStream) {
    let mut reader = BufReader::new(match stream.try_clone() {
        Ok(copy) => copy,
        Err(_) => return,
    });
    let mut credentialed = false;
    // Read to the blank line that ends the headers, looking for the one that
    // matters. A request with no `Authorization` is an anonymous one.
    loop {
        let mut line = String::new();
        match reader.read_line(&mut line) {
            Ok(0) | Err(_) => break,
            Ok(_) => {
                if line.trim().is_empty() {
                    break;
                }
                if line.to_ascii_lowercase().starts_with("authorization:") {
                    credentialed = true;
                }
            }
        }
    }

    let response = if credentialed {
        // What the Hub says to a token it will not accept.
        "HTTP/1.1 401 Unauthorized\r\nContent-Length: 0\r\nConnection: close\r\n\r\n"
    } else {
        "HTTP/1.1 404 Not Found\r\nContent-Length: 0\r\nConnection: close\r\n\r\n"
    };
    let _ = stream.write_all(response.as_bytes());
    let _ = stream.flush();
}

#[test]
fn a_refused_credential_is_retried_without_it() {
    let (endpoint, stop) = stand_in_hub();

    // A cache of its own, so this cannot read the developer's real one and
    // return early from the cache instead of asking the stand-in.
    let cache = std::env::temp_dir().join(format!("opendna-token-retry-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&cache);
    std::fs::create_dir_all(&cache).expect("make a cache directory");

    let error = {
        // SAFETY-FREE: this crate forbids `unsafe`, and on edition 2021
        // `set_var` is a safe function. The test is single-threaded in its own
        // binary, so nothing else is reading these while they change.
        std::env::set_var("HF_ENDPOINT", &endpoint);
        std::env::set_var("HF_HOME", &cache);
        std::env::set_var("HF_TOKEN", "hf_aTokenThisStandInWillRefuse");
        opendna_ml::weights::fetch("stand-in/model").expect_err("the stand-in serves no model")
    };

    let _ = stop.send(());
    let _ = std::fs::remove_dir_all(&cache);

    let said = error.to_string();
    // The first attempt was refused for its credentials...
    assert!(said.contains("Retried without credentials"), "the retry did not happen; the error was:\n{said}");
    // ...and the second was made, and failed for a different reason, which is
    // what tells the two attempts apart.
    assert!(
        said.contains("404") || said.to_lowercase().contains("not found"),
        "the second attempt does not look like it went out without credentials:\n{said}"
    );
}
