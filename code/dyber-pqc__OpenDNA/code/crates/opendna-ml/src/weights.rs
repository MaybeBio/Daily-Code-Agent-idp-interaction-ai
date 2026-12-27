//! Fetching model weights from the Hugging Face Hub.
//!
//! Files are cached by the `hf-hub` client (under `HF_HOME`, or the user's
//! cache directory), so a repository is downloaded once per machine.
//!
//! **A cached repository is read, not re-fetched.** `download_file` takes a
//! lock and writes inside the cache even when every byte it wants is already
//! there, and on Windows a second process doing that at the same time is
//! refused the weights file outright. So [`fetch`] resolves the cache itself
//! and only calls the client when something is actually missing. Reading
//! files nobody is writing is safe for any number of processes, which is what
//! `opendna split` needs to be true.
//!
//! The trade is that once a repository is cached it is not checked against the
//! Hub again. That is the direction this project wants: an embedding model
//! that silently changed under a study would change its results, and the
//! weights digest recorded in every run manifest is what pins which copy
//! produced a number.

use crate::MlError;
use hf_hub::HFClientSync;
use std::path::PathBuf;

/// Local paths to a downloaded checkpoint.
#[derive(Debug, Clone)]
pub struct Checkpoint {
    /// `config.json`
    pub config: PathBuf,
    /// `model.safetensors`
    pub weights: PathBuf,
}

/// Download `repo`'s `config.json` and `model.safetensors`, or return the
/// cached copies. `repo` is `owner/name`, e.g. `facebook/esm2_t6_8M_UR50D`.
///
/// # Errors
/// [`MlError::Download`] if `repo` is malformed, the Hub cannot be reached,
/// or a file is absent.
pub fn fetch(repo: &str) -> Result<Checkpoint, MlError> {
    let fail = |message: String| MlError::Download { repo: repo.to_string(), message };
    let (owner, name) = repo
        .split_once('/')
        .ok_or_else(|| fail("expected an \"owner/name\" repository identifier".to_string()))?;
    // Already here: read it rather than asking the client for it. See the
    // module comment for why this is not just an optimisation.
    if let Some(found) = cached(repo) {
        return Ok(found);
    }
    let client = HFClientSync::new().map_err(|e| fail(e.to_string()))?;
    match download(&client, owner, name) {
        Ok(found) => Ok(found),
        // A credential that is refused must not be worse than no credential.
        // See `refused_credentials`.
        Err((file, error)) if refused_credentials(&error) => {
            eprintln!(
                "The Hugging Face credentials on this machine were refused for {repo} ({error}). \
                 Retrying without them, which works for a public repository. If {repo} is \
                 private, refresh the token with `hf auth login`."
            );
            let anonymous = anonymous_client().map_err(|e| {
                fail(format!("{file}: {error}, and a request without credentials could not be built: {e}"))
            })?;
            download(&anonymous, owner, name).map_err(|(file, second)| {
                fail(format!("{file}: {error}. Retried without credentials and that failed too: {second}"))
            })
        }
        Err((file, error)) => Err(fail(format!("{file}: {error}"))),
    }
}

/// Fetch the required files through `client`, naming the one that failed.
fn download(
    client: &HFClientSync,
    owner: &str,
    name: &str,
) -> Result<Checkpoint, (&'static str, hf_hub::HFError)> {
    let model = client.model(owner, name);
    let get = |file: &'static str| model.download_file().filename(file).send().map_err(|e| (file, e));
    Ok(Checkpoint { config: get(REQUIRED[0])?, weights: get(REQUIRED[1])? })
}

/// Whether the Hub rejected the credentials this machine sent.
///
/// This is worth a second attempt because of how the Hub answers a request
/// carrying a token it does not accept: it refuses, rather than ignoring the
/// token and serving a public file. So an expired token makes a *public*
/// model unfetchable, and somebody with no token at all succeeds where the
/// owner of a lapsed one fails. A real run on Linux hit exactly that --
/// `opendna selftest` exited 3 fetching ESM-2, which anyone can download
/// anonymously -- and that is the whole reason this exists.
///
/// It matches the typed variant rather than the message, so a wording change
/// upstream cannot silently turn the retry off.
fn refused_credentials(error: &hf_hub::HFError) -> bool {
    matches!(error, hf_hub::HFError::AuthRequired { .. })
}

/// The name of the variable that turns off `hf-hub`'s implicit token lookup.
const DISABLE_IMPLICIT_TOKEN: &str = "HF_HUB_DISABLE_IMPLICIT_TOKEN";

/// A client that sends no credentials at all.
///
/// `hf-hub`'s builder can set a token and cannot clear one: left unset it
/// falls back to `HF_TOKEN`, then a token file. The only documented way to
/// get a client with no token is the variable above, which the builder reads
/// while it is building. So this sets it, builds, and puts the environment
/// back.
///
/// Mutating the environment is not free of risk and is not pretended to be.
/// The lock makes the window safe against other threads of ours building a
/// client; it cannot stop an unrelated thread *reading* that variable during
/// it. The window is one builder call, the variable is read by nothing else
/// in this program, and the alternative -- reimplementing the Hub's cache
/// layout to fetch a file ourselves -- risks writing a wrong file into the
/// cache, which is a worse failure than a narrow race on a variable nobody
/// reads.
fn anonymous_client() -> Result<HFClientSync, hf_hub::HFError> {
    static ENVIRONMENT: std::sync::Mutex<()> = std::sync::Mutex::new(());
    let _held = ENVIRONMENT.lock().unwrap_or_else(std::sync::PoisonError::into_inner);

    let saved = std::env::var_os(DISABLE_IMPLICIT_TOKEN);
    std::env::set_var(DISABLE_IMPLICIT_TOKEN, "1");
    let built = hf_hub::HFClient::builder().build_sync();
    match saved {
        Some(value) => std::env::set_var(DISABLE_IMPLICIT_TOKEN, value),
        None => std::env::remove_var(DISABLE_IMPLICIT_TOKEN),
    }
    built
}

/// The files [`fetch`] needs from a checkpoint repository.
///
/// `cached` indexes this, so the order is `config.json` then
/// `model.safetensors` and [`Checkpoint`] is built in that order.
const REQUIRED: [&str; 2] = ["config.json", "model.safetensors"];

/// The cached files for `repo`, if a revision holds all of them.
///
/// Scanning the cache is a directory walk and a stat per file: no lock, no
/// request, nothing a second process can be refused. That is the whole point
/// of resolving it here instead of letting the client do it.
///
/// Every required file must come from one revision. Taking `config.json` from
/// one and `model.safetensors` from another would build a model from two
/// checkpoints, which is worse than downloading again.
///
/// A revision whose files are all present is returned even if the scan is
/// otherwise unhappy; a failed scan is a miss, and the cost of being wrong
/// that way is a download that was not needed rather than a wrong model.
pub fn cached(repo: &str) -> Option<Checkpoint> {
    let client = HFClientSync::new().ok()?;
    let cache = client.scan_cache().send().ok()?;
    cache
        .repos
        .iter()
        .filter(|r| r.repo_id == repo && r.repo_type == "model")
        .flat_map(|r| r.revisions.iter())
        .find_map(|rev| {
            let path = |needed: &str| {
                rev.files
                    .iter()
                    .find(|f| f.file_name == needed && f.blob_path.is_file())
                    .map(|f| f.blob_path.clone())
            };
            Some(Checkpoint { config: path(REQUIRED[0])?, weights: path(REQUIRED[1])? })
        })
}

/// Whether `repo` is already in the local cache, so loading it will not need
/// the network.
///
/// This exists so the application can tell the user that the first prediction
/// will download several hundred megabytes, *before* they trigger it. A
/// failure to scan the cache is reported as "not cached": the only cost of
/// being wrong that way is an unnecessary warning, where the opposite would
/// be a silent, long stall.
///
/// Both files are checked rather than just the repository folder, because an
/// interrupted download leaves the folder behind.
pub fn is_cached(repo: &str) -> bool {
    cached(repo).is_some()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn building_an_anonymous_client_puts_the_environment_back() {
        // The retry works by setting a variable the builder reads. Leaving it
        // set would turn every later request anonymous, including one to a
        // private repository that needs the token -- a silent downgrade.
        let before = std::env::var_os(DISABLE_IMPLICIT_TOKEN);
        let _ = anonymous_client();
        assert_eq!(std::env::var_os(DISABLE_IMPLICIT_TOKEN), before, "the variable was left changed");

        std::env::set_var(DISABLE_IMPLICIT_TOKEN, "set-by-the-user");
        let _ = anonymous_client();
        assert_eq!(
            std::env::var_os(DISABLE_IMPLICIT_TOKEN).as_deref(),
            Some(std::ffi::OsStr::new("set-by-the-user")),
            "a value the user set was not restored"
        );
        std::env::remove_var(DISABLE_IMPLICIT_TOKEN);
    }

    #[test]
    fn a_repository_that_was_never_fetched_is_not_cached() {
        // No network: a miss is decided by scanning the local cache only.
        assert!(!is_cached("opendna-test/definitely-not-a-real-checkpoint"));
    }

    #[test]
    fn a_malformed_identifier_is_not_cached() {
        assert!(!is_cached("no-slash-here"));
    }

    /// `is_cached` is now a thin question over `cached`, and the two must not
    /// be able to disagree: a caller warned "this will download" and then
    /// handed a cached path, or the reverse, would be worse than either
    /// answer alone.
    #[test]
    fn is_cached_agrees_with_what_cached_resolves() {
        for repo in ["opendna-test/definitely-not-a-real-checkpoint", "no-slash-here"] {
            assert_eq!(is_cached(repo), cached(repo).is_some(), "{repo}");
        }
    }

    /// Both files or neither. Taking `config.json` from one revision and
    /// `model.safetensors` from another would build a model from two
    /// checkpoints, which is a wrong model rather than a slow one.
    #[test]
    fn a_resolved_checkpoint_names_both_files_and_they_exist() {
        let Some(found) = cached(crate::esm2::ModelSize::Large150M.repo()) else {
            // Nothing cached on this machine, which is the ordinary state in
            // CI. The negative cases above still ran.
            return;
        };
        assert!(found.config.is_file(), "{}", found.config.display());
        assert!(found.weights.is_file(), "{}", found.weights.display());
        assert_eq!(found.config.file_name().and_then(|n| n.to_str()), Some(REQUIRED[0]));
    }
}
