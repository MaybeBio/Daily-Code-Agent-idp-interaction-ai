//! What the checkpoint holds, and what this port expects it to hold.
//!
//! The reference ships its weights as a `PyTorch` pickle. Unpickling executes
//! code in the file, so a `.pt` is a program rather than a document, and this
//! crate will not load one: `scripts/convert_proteinmpnn.py` converts it to
//! safetensors once, deliberately, and that is what gets loaded.
//!
//! The architecture here is written out parametrically rather than as a list
//! of 118 names copied from a checkpoint. A copied list would prove only that
//! the copying was careful; deriving the names and shapes from the layer count
//! and the hidden width means the test in `tests/weights.rs` -- which compares
//! this against a manifest taken from the real file -- is checking that the
//! port understands the model's shape, which is the thing that has to be true.

use std::collections::BTreeMap;

/// Width of every hidden representation in the network.
pub const HIDDEN: usize = 128;

/// Output width: the 20 amino acids and the unknown residue.
pub const VOCAB: usize = 21;

/// Encoder layers, each one round of message passing over the graph.
pub const ENCODER_LAYERS: usize = 3;

/// Decoder layers, which run in the autoregressive pass.
pub const DECODER_LAYERS: usize = 3;

/// Inner width of each layer's position-wise feed-forward block.
pub const FEEDFORWARD: usize = 4 * HIDDEN;

/// Input width of an encoder layer's message function.
///
/// Three hidden vectors concatenated: the residue, its neighbour, and the edge
/// between them.
pub const ENCODER_MESSAGE_IN: usize = 3 * HIDDEN;

/// Input width of a decoder layer's message function.
///
/// Four, not three: the decoder's edge carries the neighbour's sequence
/// embedding alongside what the encoder produced, which is how information
/// about already-decoded positions reaches the ones still to come.
pub const DECODER_MESSAGE_IN: usize = 4 * HIDDEN;

/// Width of the relative-position embedding.
pub const POSITIONAL_WIDTH: usize = 16;

/// Input width of the relative-position embedding: 65 clamped offsets plus one
/// slot meaning "different chains".
pub const POSITIONAL_IN: usize = 2 * 32 + 1 + 1;

/// Every tensor the checkpoint is expected to hold, with its shape.
///
/// Note what has no bias: the edge embedding and the sequence embedding `W_s`
/// are both plain matrices. Inventing a bias for either would leave the loader
/// looking for a tensor the file does not have.
#[must_use]
pub fn expected_tensors() -> BTreeMap<String, Vec<usize>> {
    let mut found = BTreeMap::new();

    // Featurisation.
    put(&mut found, "features.embeddings.linear.weight", vec![POSITIONAL_WIDTH, POSITIONAL_IN]);
    put(&mut found, "features.embeddings.linear.bias", vec![POSITIONAL_WIDTH]);
    put(&mut found, "features.edge_embedding.weight", vec![HIDDEN, crate::EDGE_FEATURES_IN]);
    put(&mut found, "features.norm_edges.weight", vec![HIDDEN]);
    put(&mut found, "features.norm_edges.bias", vec![HIDDEN]);

    // Edge and sequence projections, and the output head.
    put(&mut found, "W_e.weight", vec![HIDDEN, HIDDEN]);
    put(&mut found, "W_e.bias", vec![HIDDEN]);
    put(&mut found, "W_s.weight", vec![VOCAB, HIDDEN]);
    put(&mut found, "W_out.weight", vec![VOCAB, HIDDEN]);
    put(&mut found, "W_out.bias", vec![VOCAB]);

    for layer in 0..ENCODER_LAYERS {
        let prefix = format!("encoder_layers.{layer}");
        // The node update and the edge update, three linears each.
        linear(&mut found, &prefix, "W1", HIDDEN, ENCODER_MESSAGE_IN);
        linear(&mut found, &prefix, "W2", HIDDEN, HIDDEN);
        linear(&mut found, &prefix, "W3", HIDDEN, HIDDEN);
        linear(&mut found, &prefix, "W11", HIDDEN, ENCODER_MESSAGE_IN);
        linear(&mut found, &prefix, "W12", HIDDEN, HIDDEN);
        linear(&mut found, &prefix, "W13", HIDDEN, HIDDEN);
        linear(&mut found, &prefix, "dense.W_in", FEEDFORWARD, HIDDEN);
        linear(&mut found, &prefix, "dense.W_out", HIDDEN, FEEDFORWARD);
        // Three norms: after the message, after the feed-forward, and after
        // the edge update, which the decoder has no equivalent of.
        for name in ["norm1", "norm2", "norm3"] {
            norm(&mut found, &prefix, name);
        }
    }

    for layer in 0..DECODER_LAYERS {
        let prefix = format!("decoder_layers.{layer}");
        linear(&mut found, &prefix, "W1", HIDDEN, DECODER_MESSAGE_IN);
        linear(&mut found, &prefix, "W2", HIDDEN, HIDDEN);
        linear(&mut found, &prefix, "W3", HIDDEN, HIDDEN);
        linear(&mut found, &prefix, "dense.W_in", FEEDFORWARD, HIDDEN);
        linear(&mut found, &prefix, "dense.W_out", HIDDEN, FEEDFORWARD);
        // Two norms, because a decoder layer updates nodes but not edges.
        for name in ["norm1", "norm2"] {
            norm(&mut found, &prefix, name);
        }
    }

    found
}

type Shapes = BTreeMap<String, Vec<usize>>;

fn put(into: &mut Shapes, name: &str, shape: Vec<usize>) {
    into.insert(name.to_string(), shape);
}

/// A weight matrix and its bias.
fn linear(into: &mut Shapes, prefix: &str, name: &str, out: usize, inputs: usize) {
    put(into, &format!("{prefix}.{name}.weight"), vec![out, inputs]);
    put(into, &format!("{prefix}.{name}.bias"), vec![out]);
}

/// A layer normalisation's scale and shift.
fn norm(into: &mut Shapes, prefix: &str, name: &str) {
    put(into, &format!("{prefix}.{name}.weight"), vec![HIDDEN]);
    put(into, &format!("{prefix}.{name}.bias"), vec![HIDDEN]);
}

/// How many parameters the expected architecture comes to.
///
/// 1,660,485 for the published model. Worth having as a derived number rather
/// than a remembered one: it is the cheapest check that the shape table is
/// right, since a wrong width anywhere moves it.
#[must_use]
pub fn expected_parameters() -> usize {
    expected_tensors().values().map(|shape| shape.iter().product::<usize>()).sum()
}
