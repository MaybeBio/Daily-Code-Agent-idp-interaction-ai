//! Edge features: the distances and sequence offsets the model reads.
//!
//! Each edge in the [graph](crate::graph) carries 416 numbers. 400 of them are
//! 25 ordered atom-pair distances put through 16 radial basis functions each;
//! the other 16 come from an embedding of the two residues' separation in
//! sequence. This module produces the first 400 and the index the second looks
//! up, which together are the whole of the featurisation that uses no trained
//! parameters.
//!
//! That division is why these can be checked at all. The fixture's
//! `features.E` is the edge tensor after the embedding layer, so reproducing
//! it needs weights this repository does not redistribute. The radial basis
//! and the offsets use no parameters, so the reference dumps them directly and
//! `tests/features.rs` compares against them with nothing to download.

use crate::{rbf_centres, rbf_sigma, Backbone, ATOM_PAIRS, MAX_RELATIVE_OFFSET, RBF_COUNT};

/// Added inside the square root when taking a distance, as the reference does.
///
/// Unlike in the neighbour list, where it cannot change an ordering, here it
/// reaches the output: every distance is shifted before it is encoded, so
/// leaving it out moves all 400 numbers by a small amount that no later stage
/// would flag.
const DISTANCE_EPS: f64 = 1e-6;

/// Width of the radial basis block on each edge: 25 pairs x 16 functions.
pub const RBF_WIDTH: usize = ATOM_PAIRS.len() * RBF_COUNT;

/// Encode one distance as radial basis functions.
///
/// `exp(-((d - mu) / sigma)^2)` for each centre. Note it is not a normalised
/// Gaussian: there is no factor in front and no one-half in the exponent. That
/// is the reference's definition, and changing it to a textbook Gaussian would
/// rescale every edge feature the model was trained on.
#[must_use]
pub fn radial_basis(distance: f64) -> Vec<f64> {
    let sigma = rbf_sigma();
    rbf_centres().into_iter().map(|centre| (-(((distance - centre) / sigma).powi(2))).exp()).collect()
}

/// Distance between two atoms, as the model takes it.
fn distance(a: opendna_core::Vec3, b: opendna_core::Vec3) -> f64 {
    ((b.x - a.x).powi(2) + (b.y - a.y).powi(2) + (b.z - a.z).powi(2) + DISTANCE_EPS).sqrt()
}

/// The radial basis block for every edge.
///
/// Indexed `[residue][neighbour slot]`, each entry [`RBF_WIDTH`] long, with
/// pair `p` occupying columns `p * 16 .. (p + 1) * 16` in [`ATOM_PAIRS`] order.
///
/// The ordering is the thing to get right. A pair's distance runs from the
/// *centre* residue's first atom to the *neighbour's* second atom, so `Ca-N`
/// and `N-Ca` are different numbers on the same edge. Treating the pair as
/// unordered would compute 15 blocks where the weights expect 25.
#[must_use]
pub fn radial_basis_block(backbone: &Backbone, neighbours: &[Vec<usize>]) -> Vec<Vec<Vec<f64>>> {
    let residues = backbone.residues();
    neighbours
        .iter()
        .enumerate()
        .map(|(centre, row)| {
            row.iter()
                .map(|&neighbour| {
                    let mut edge = Vec::with_capacity(RBF_WIDTH);
                    for (from, to) in ATOM_PAIRS {
                        let span = distance(residues[centre].atom(from), residues[neighbour].atom(to));
                        edge.extend(radial_basis(span));
                    }
                    edge
                })
                .collect()
        })
        .collect()
}

/// The index the positional embedding looks up, for every edge.
///
/// A residue's separation from its neighbour in sequence, clamped to
/// `[-32, 32]` and shifted so that zero separation sits at 32. An edge to
/// self therefore reads 32, and the clamp means a neighbour 200 residues away
/// reads the same as one 33 away -- the model does not count past
/// [`MAX_RELATIVE_OFFSET`].
///
/// Two residues in different chains would instead take index 65, the slot
/// above the clamped range. That case is not produced here: this takes a
/// single chain, and the index is kept to the 0..=64 range a single chain can
/// reach rather than pretending to a generality the code does not have.
///
/// # Panics
///
/// If the chain is longer than `i64::MAX` residues, which no structure is.
#[must_use]
pub fn relative_offsets(neighbours: &[Vec<usize>]) -> Vec<Vec<usize>> {
    neighbours
        .iter()
        .enumerate()
        .map(|(centre, row)| {
            row.iter()
                .map(|&neighbour| {
                    let separation = i64::try_from(centre).expect("a chain shorter than 2^63")
                        - i64::try_from(neighbour).expect("a chain shorter than 2^63");
                    let shifted = separation + i64::from(MAX_RELATIVE_OFFSET);
                    let span = i64::from(2 * MAX_RELATIVE_OFFSET);
                    usize::try_from(shifted.clamp(0, span)).expect("a clamped index is positive")
                })
                .collect()
        })
        .collect()
}
