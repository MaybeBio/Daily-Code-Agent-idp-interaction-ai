//! Checks on the committed `ProteinMPNN` reference fixture.
//!
//! The fixture is what the port will be measured against, so it is worth
//! knowing that it is internally consistent before anything is measured. These
//! tests do not exercise a port — there is not one yet. They assert that the
//! file says what the rest of the crate assumes it says, and that the numbers
//! in it are the numbers a correctly configured `ProteinMPNN` produces.
//!
//! The reason to spend tests on a data file: a fixture generated from the
//! wrong weights, or with coordinate noise left on, would look exactly like a
//! right one and would pin the port to numbers no implementation can
//! reproduce. The recovery check below is the one that would actually catch
//! that, because it compares the fixture against the outside world rather than
//! against itself.

use opendna_design::{virtual_cb, ALPHABET, BACKBONE_ATOMS, NEIGHBOURS, REFERENCE_SHA256, WEIGHTS_SHA256};
use serde::Deserialize;

#[derive(Deserialize)]
struct Reference {
    alphabet: String,
    augment_eps: f64,
    backbone_atoms: Vec<String>,
    decoding_order: String,
    fixtures: Vec<Fixture>,
    k_neighbors: usize,
    #[serde(rename = "reference_sha256")]
    implementation_sha256: String,
    weights_sha256: String,
}

#[derive(Deserialize)]
struct Fixture {
    argmax: String,
    backbone: Vec<Vec<[f64; 3]>>,
    length: usize,
    log_probs: Vec<Vec<f64>>,
    name: String,
    neighbours: Vec<Vec<usize>>,
    sequence: String,
}

fn reference() -> Reference {
    let text = include_str!("data/proteinmpnn_reference.json");
    serde_json::from_str(text).expect("the committed reference fixture does not parse")
}

/// The crate's constants and the fixture have to agree about which model this
/// is. If they drift, every later comparison is against the wrong thing.
#[test]
fn the_fixture_describes_the_model_this_crate_is_written_against() {
    let reference = reference();
    assert_eq!(reference.weights_sha256, WEIGHTS_SHA256);
    assert_eq!(reference.implementation_sha256, REFERENCE_SHA256);
    assert_eq!(reference.alphabet, ALPHABET);
    assert_eq!(reference.k_neighbors, NEIGHBOURS);
    assert_eq!(reference.backbone_atoms, BACKBONE_ATOMS);
}

/// Noise off and a fixed order, or the fixture is not reproducible and nothing
/// can be held to it. This is the check that catches a regenerated fixture
/// that forgot to switch the published default off.
#[test]
fn the_fixture_was_generated_deterministically() {
    let reference = reference();
    assert!(
        reference.augment_eps == 0.0,
        "coordinate noise was left on at {}, so these numbers are one sample and not a target",
        reference.augment_eps
    );
    assert_eq!(reference.decoding_order, "identity");
}

/// Shapes, lengths and ranges, per fixture.
#[test]
fn every_fixture_is_internally_consistent() {
    for fixture in reference().fixtures {
        let name = &fixture.name;
        assert_eq!(fixture.sequence.len(), fixture.length, "{name}: sequence length");
        assert_eq!(fixture.backbone.len(), fixture.length, "{name}: backbone rows");
        assert_eq!(fixture.argmax.len(), fixture.length, "{name}: argmax length");
        assert_eq!(fixture.log_probs.len(), fixture.length, "{name}: log_probs rows");
        assert_eq!(fixture.neighbours.len(), fixture.length, "{name}: neighbour rows");

        for atoms in &fixture.backbone {
            assert_eq!(atoms.len(), BACKBONE_ATOMS.len(), "{name}: four atoms per residue");
        }

        // Clamped to the chain length when the chain is shorter than k. Both
        // cases are meant to be present in the fixture set.
        let expected = fixture.length.min(NEIGHBOURS);
        for row in &fixture.neighbours {
            assert_eq!(row.len(), expected, "{name}: neighbours per residue");
            for &neighbour in row {
                assert!(neighbour < fixture.length, "{name}: neighbour {neighbour} is off the end");
            }
        }

        for row in &fixture.log_probs {
            assert_eq!(row.len(), ALPHABET.len(), "{name}: one log-probability per letter");
            let total: f64 = row.iter().map(|v| v.exp()).sum();
            assert!((total - 1.0).abs() < 1e-4, "{name}: probabilities sum to {total}");
            assert!(row.iter().all(|v| *v <= 0.0), "{name}: a log-probability above zero");
        }
    }
}

/// Both sides of the neighbour-count clamp must actually be covered, or the
/// shorter-than-k branch is untested and an untested branch in a neighbour
/// list is a wrong model that still produces numbers.
#[test]
fn the_fixtures_cover_chains_both_shorter_and_longer_than_k() {
    let fixtures = reference().fixtures;
    assert!(
        fixtures.iter().any(|f| f.length < NEIGHBOURS),
        "no fixture is shorter than {NEIGHBOURS} residues"
    );
    assert!(
        fixtures.iter().any(|f| f.length > NEIGHBOURS),
        "no fixture is longer than {NEIGHBOURS} residues"
    );
}

/// Each residue is its own first neighbour, at distance zero. The port depends
/// on this: the decoder reads position zero of the neighbour list as self.
#[test]
fn a_residue_is_its_own_first_neighbour() {
    for fixture in reference().fixtures {
        for (index, row) in fixture.neighbours.iter().enumerate() {
            assert_eq!(row[0], index, "{}: residue {index} is not its own first neighbour", fixture.name);
        }
    }
}

/// The argmax in the fixture has to be the argmax of the log-probabilities
/// beside it. If these disagree, one of the two was written from a different
/// run and the fixture is quietly self-contradictory.
#[test]
fn the_recorded_argmax_is_the_argmax_of_the_recorded_log_probabilities() {
    let letters: Vec<char> = ALPHABET.chars().collect();
    for fixture in reference().fixtures {
        let recomputed: String = fixture
            .log_probs
            .iter()
            .map(|row| {
                let best = row
                    .iter()
                    .enumerate()
                    .max_by(|a, b| a.1.partial_cmp(b.1).expect("a log-probability is NaN"))
                    .map(|(i, _)| i)
                    .expect("an empty row");
                letters[best]
            })
            .collect();
        assert_eq!(recomputed, fixture.argmax, "{}", fixture.name);
    }
}

/// The fixture is measuring `ProteinMPNN` and not noise.
///
/// This is the only check here that looks outside the file. Inverse folding
/// recovers a good fraction of a native sequence from its backbone — the
/// published median is around 45–52% — while a model loaded from the wrong
/// weights, or fed a mistaken featurisation, lands near chance, which is about
/// 5% on a 21-letter alphabet. The bound is loose on purpose: it is here to
/// catch a fixture generated from a broken setup, not to pin performance.
#[test]
fn the_fixture_recovers_much_of_each_native_sequence() {
    for fixture in reference().fixtures {
        let matched = fixture
            .sequence
            .chars()
            .zip(fixture.argmax.chars())
            .filter(|(native, designed)| native == designed)
            .count();
        #[allow(clippy::cast_precision_loss)]
        let recovery = matched as f64 / fixture.length as f64;
        assert!(
            recovery > 0.30,
            "{}: {:.1}% native recovery, which is too close to chance for this to be \
             ProteinMPNN reading this backbone",
            fixture.name,
            recovery * 100.0
        );
        assert!(
            recovery < 0.95,
            "{}: {:.1}% recovery, which is too good -- the sequence has most likely leaked \
             into the input the model was meant to infer it from",
            fixture.name,
            recovery * 100.0
        );
    }
}

/// A virtual Cb built from real backbone geometry lands near a bond length
/// from Ca, and on average almost exactly on one.
///
/// The per-residue bound is loose because the spread is real rather than
/// error. The coefficients are a fixed linear combination of the actual N-Ca
/// and Ca-C vectors, so however much a refined backbone's bond lengths and
/// N-Ca-C angle depart from ideal, that departure goes straight into the
/// result: across these two structures the distance runs from 1.36 to 1.66 A.
/// A tight per-residue bound here would fail on ordinary crystallography.
///
/// The mean bound catches a gross error -- a swapped vector, a sign flip, a
/// coefficient off by a factor -- because real variation is scatter about the
/// ideal and cancels while those move the whole distribution.
///
/// It does **not** catch a small one, and this comment used to claim it did.
/// `CB_A` was committed as -0.58773431 for one commit, two digits transposed
/// from the reference's -0.58273431. That moved every Cb by about 0.0085 A,
/// which this test passed without complaint: the shift is a sixth of the
/// bound, and tightening the bound far enough to see it would make the test
/// fail on ordinary crystallography instead. Geometry alone cannot distinguish
/// a slightly wrong idealised frame from a real one.
///
/// What found it was `tests/features.rs`, comparing the radial basis block
/// against the reference edge for edge -- a 0.0085 A shift in Cb moves the
/// Ca-Cb basis channels by about 4e-3, far outside its 1e-5 tolerance. That is
/// the argument for checking a port against the thing it ports rather than
/// against properties the port ought to have.
#[test]
fn a_virtual_cb_sits_near_a_bond_length_from_ca_and_on_average_on_one() {
    use opendna_core::Vec3;
    let at = |p: [f64; 3]| Vec3 { x: p[0], y: p[1], z: p[2] };
    for fixture in reference().fixtures {
        let mut total = 0.0_f64;
        for (index, atoms) in fixture.backbone.iter().enumerate() {
            let (n, ca, c) = (at(atoms[0]), at(atoms[1]), at(atoms[2]));
            let cb = virtual_cb(n, ca, c);
            let distance = ((cb.x - ca.x).powi(2) + (cb.y - ca.y).powi(2) + (cb.z - ca.z).powi(2)).sqrt();
            assert!(
                (1.30..=1.75).contains(&distance),
                "{}: residue {index} has Ca-Cb of {distance:.3} A, outside anything real \
                 backbone geometry explains",
                fixture.name
            );
            total += distance;
        }
        #[allow(clippy::cast_precision_loss)]
        let mean = total / fixture.length as f64;
        assert!(
            (mean - 1.53).abs() < 0.05,
            "{}: mean Ca-Cb is {mean:.3} A, so the construction is off systematically rather \
             than scattered",
            fixture.name
        );
    }
}
