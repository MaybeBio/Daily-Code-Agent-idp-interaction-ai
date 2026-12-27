//! The port's idea of the checkpoint, against the checkpoint.
//!
//! `proteinmpnn_tensors.json` is what `scripts/convert_proteinmpnn.py` wrote
//! out beside the converted weights: every tensor's name and shape, and
//! nothing else. It is the architecture with the numbers taken out, which is
//! what makes it committable -- 7 KB, no weights, somebody else's or anyone's.
//!
//! So the loader's expectations are checked against the real file's contents
//! in CI, on a machine that has never seen the weights. Without this the first
//! thing to discover a misunderstood layer would be a shape error at load
//! time, on a user's machine, after a download.

use opendna_design::weights::{expected_parameters, expected_tensors};
use serde::Deserialize;
use std::collections::BTreeMap;

#[derive(Deserialize)]
struct Manifest {
    k_neighbors: usize,
    noise_level: f64,
    parameters: usize,
    source: String,
    tensors: BTreeMap<String, Vec<usize>>,
}

fn manifest() -> Manifest {
    let text = include_str!("data/proteinmpnn_tensors.json");
    serde_json::from_str(text).expect("the committed tensor manifest does not parse")
}

/// Name for name and shape for shape, in both directions.
///
/// Reported as three separate groups rather than one diff, because the three
/// failures mean different things: a missing tensor is a layer this port does
/// not know about, an unexpected one is a layer it invented, and a wrong shape
/// is a width it misunderstood.
#[test]
fn the_expected_tensors_are_the_checkpoint_tensors() {
    let real = manifest().tensors;
    let ours = expected_tensors();

    let absent: Vec<&String> = real.keys().filter(|name| !ours.contains_key(*name)).collect();
    assert!(absent.is_empty(), "the checkpoint holds tensors this port does not expect: {absent:?}");

    let invented: Vec<&String> = ours.keys().filter(|name| !real.contains_key(*name)).collect();
    assert!(invented.is_empty(), "this port expects tensors the checkpoint does not hold: {invented:?}");

    let mut wrong = Vec::new();
    for (name, shape) in &ours {
        let theirs = &real[name];
        if shape != theirs {
            wrong.push(format!("{name}: expected {shape:?}, checkpoint has {theirs:?}"));
        }
    }
    assert!(wrong.is_empty(), "shapes differ:\n  {}", wrong.join("\n  "));
}

/// The parameter count is the cheapest single check that the whole shape table
/// is right, since a wrong width anywhere moves it.
#[test]
fn the_parameter_count_is_the_published_one() {
    let real = manifest();
    assert_eq!(
        expected_parameters(),
        real.parameters,
        "the architecture here sums to a different size than the checkpoint"
    );
    assert_eq!(expected_parameters(), 1_660_485, "the published figure for this model");
}

/// The manifest describes the checkpoint this crate is written against, not
/// some other one from the same family. `v_48_030` would load without
/// complaint and behave differently.
#[test]
fn the_manifest_is_the_checkpoint_this_crate_targets() {
    let real = manifest();
    assert_eq!(real.source, "v_48_020.pt");
    assert_eq!(real.k_neighbors, opendna_design::NEIGHBOURS);
    assert!(
        (real.noise_level - 0.2).abs() < 1e-9,
        "trained with {} A of backbone noise, not the 0.20 the name says",
        real.noise_level
    );
}

/// Two layers that look alike are not alike: an encoder layer updates edges as
/// well as nodes and carries a third normalisation for it, while a decoder
/// layer updates nodes only. Conflating them is the natural mistake, and it
/// would cost six tensors with no shape error to show for it.
#[test]
fn encoder_layers_carry_a_normalisation_decoder_layers_do_not() {
    let real = manifest().tensors;
    for layer in 0..3 {
        assert!(
            real.contains_key(&format!("encoder_layers.{layer}.norm3.weight")),
            "encoder layer {layer} should have a third norm"
        );
        assert!(
            !real.contains_key(&format!("decoder_layers.{layer}.norm3.weight")),
            "decoder layer {layer} should not have a third norm"
        );
        // And the edge update itself, which only the encoder has.
        for edge in ["W11", "W12", "W13"] {
            assert!(real.contains_key(&format!("encoder_layers.{layer}.{edge}.weight")));
            assert!(!real.contains_key(&format!("decoder_layers.{layer}.{edge}.weight")));
        }
    }
}

/// Two projections have no bias. A loader that assumes every linear has one
/// looks for tensors the file does not contain.
#[test]
fn the_edge_and_sequence_projections_have_no_bias() {
    let real = manifest().tensors;
    assert!(real.contains_key("features.edge_embedding.weight"));
    assert!(!real.contains_key("features.edge_embedding.bias"), "the edge embedding has no bias");
    assert!(real.contains_key("W_s.weight"));
    assert!(!real.contains_key("W_s.bias"), "the sequence embedding has no bias");
    // W_e does have one, so this is a property of those two and not of the model.
    assert!(real.contains_key("W_e.bias"));
}

/// The decoder's message function is wider than the encoder's, because its
/// edges carry the neighbour's sequence embedding as well. That difference is
/// how information about already-decoded positions reaches the rest.
#[test]
fn the_decoder_takes_a_wider_message_than_the_encoder() {
    let real = manifest().tensors;
    let encoder = &real["encoder_layers.0.W1.weight"];
    let decoder = &real["decoder_layers.0.W1.weight"];
    assert_eq!(encoder[1], 384, "three hidden vectors");
    assert_eq!(decoder[1], 512, "four: the extra one is the neighbour's sequence");
    assert_eq!(encoder[0], decoder[0], "both produce a hidden vector");
}
