//! Edge features, checked against the reference.
//!
//! The radial basis block and the relative offsets use no trained parameters,
//! so the reference dumps them directly and these comparisons need nothing
//! downloaded. That is the whole reason the generator was extended to record
//! them: `features.E` in the fixture is post-embedding, and checking against
//! it would have meant shipping somebody else's weights.

use opendna_core::Vec3;
use opendna_design::{radial_basis, radial_basis_block, relative_offsets, Backbone, RBF_COUNT, RBF_WIDTH};
use serde::Deserialize;

#[derive(Deserialize)]
struct Reference {
    fixtures: Vec<Fixture>,
}

#[derive(Deserialize)]
struct Fixture {
    backbone: Vec<Vec<[f64; 3]>>,
    name: String,
    neighbours: Vec<Vec<usize>>,
    offsets: Vec<Vec<usize>>,
    rbf: Rbf,
}

#[derive(Deserialize)]
struct Rbf {
    mean: f64,
    probes: Vec<Probe>,
    std: f64,
}

#[derive(Deserialize)]
struct Probe {
    neighbour_slot: usize,
    residue: usize,
    values: Vec<f64>,
}

fn fixtures() -> Vec<Fixture> {
    let text = include_str!("data/proteinmpnn_reference.json");
    serde_json::from_str::<Reference>(text).expect("the reference fixture does not parse").fixtures
}

fn backbone(fixture: &Fixture) -> Backbone {
    let residues: Vec<[Vec3; 4]> = fixture
        .backbone
        .iter()
        .map(|atoms| {
            let at = |i: usize| Vec3 { x: atoms[i][0], y: atoms[i][1], z: atoms[i][2] };
            [at(0), at(1), at(2), at(3)]
        })
        .collect();
    Backbone::from_coordinates(&residues)
}

/// The 400 numbers on a given edge, against the reference's own.
///
/// Each probe is a whole edge, so one passing probe pins all 25 pair blocks
/// and all 16 channels at that position -- including the ordering, since a
/// transposed pair list would move values between blocks.
#[test]
fn the_radial_basis_matches_the_reference_edge_for_edge() {
    for fixture in fixtures() {
        let built = radial_basis_block(&backbone(&fixture), &fixture.neighbours);
        for probe in &fixture.rbf.probes {
            let ours = &built[probe.residue][probe.neighbour_slot];
            assert_eq!(ours.len(), RBF_WIDTH, "{}: edge width", fixture.name);
            assert_eq!(probe.values.len(), RBF_WIDTH, "{}: reference edge width", fixture.name);
            for (channel, (ours, theirs)) in ours.iter().zip(&probe.values).enumerate() {
                assert!(
                    (ours - theirs).abs() < 1e-5,
                    "{}: residue {} slot {} channel {channel} (pair {}, basis {}) is {ours:.6}, \
                     reference has {theirs:.6}",
                    fixture.name,
                    probe.residue,
                    probe.neighbour_slot,
                    channel / RBF_COUNT,
                    channel % RBF_COUNT,
                );
            }
        }
    }
}

/// The probes cover a handful of edges; the mean and standard deviation cover
/// the rest, so a systematic error away from the probed positions still shows.
#[test]
fn the_whole_radial_basis_block_has_the_reference_distribution() {
    for fixture in fixtures() {
        let built = radial_basis_block(&backbone(&fixture), &fixture.neighbours);
        let values: Vec<f64> = built.iter().flatten().flatten().copied().collect();
        #[allow(clippy::cast_precision_loss)]
        let count = values.len() as f64;
        let mean = values.iter().sum::<f64>() / count;
        let variance = values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / count;
        assert!(
            (mean - fixture.rbf.mean).abs() < 1e-6,
            "{}: mean is {mean:.8}, reference has {:.8}",
            fixture.name,
            fixture.rbf.mean
        );
        assert!(
            (variance.sqrt() - fixture.rbf.std).abs() < 1e-6,
            "{}: std is {:.8}, reference has {:.8}",
            fixture.name,
            variance.sqrt(),
            fixture.rbf.std
        );
    }
}

/// Every offset, not a sample: they are integers, so the whole array is in the
/// fixture and an off-by-one anywhere in the clamp has nowhere to hide.
#[test]
fn the_relative_offsets_are_the_reference_offsets() {
    for fixture in fixtures() {
        let built = relative_offsets(&fixture.neighbours);
        assert_eq!(built, fixture.offsets, "{}: relative offsets differ", fixture.name);
    }
}

/// Zero separation sits at 32, which is what makes the range symmetric about
/// the self-edge rather than starting at it.
#[test]
fn an_edge_to_self_reads_the_middle_of_the_range() {
    for fixture in fixtures() {
        let built = relative_offsets(&fixture.neighbours);
        for (index, row) in built.iter().enumerate() {
            assert_eq!(
                row[0], 32,
                "{}: residue {index}'s self-edge reads {} rather than the zero point",
                fixture.name, row[0]
            );
        }
    }
}

/// The clamp holds in both directions, so nothing can index past the 65 slots
/// the embedding has.
#[test]
fn offsets_stay_inside_the_range_the_embedding_has() {
    for fixture in fixtures() {
        for row in relative_offsets(&fixture.neighbours) {
            for offset in row {
                assert!(offset <= 64, "{}: offset {offset} is past the clamp", fixture.name);
            }
        }
    }
}

/// A basis function peaks at its own centre and falls away. Worth asserting
/// because the reference's definition has neither a normalising factor nor the
/// textbook one-half in the exponent, and "fixing" it would rescale every edge
/// feature the model was trained on.
#[test]
fn a_basis_function_peaks_at_its_centre() {
    let at_centre = radial_basis(2.0);
    assert_eq!(at_centre.len(), RBF_COUNT);
    assert!((at_centre[0] - 1.0).abs() < 1e-12, "the first centre is 2 A, so it should read 1");
    assert!(at_centre[0] > at_centre[1], "the response should fall away from its centre");
    let far = radial_basis(60.0);
    assert!(far.iter().all(|v| *v < 1e-9), "well past the window everything should be near zero");
    // Not a normalised Gaussian: the peak is exactly one, not 1/(sigma*sqrt(2pi)).
    assert!((radial_basis(22.0)[RBF_COUNT - 1] - 1.0).abs() < 1e-12);
}
