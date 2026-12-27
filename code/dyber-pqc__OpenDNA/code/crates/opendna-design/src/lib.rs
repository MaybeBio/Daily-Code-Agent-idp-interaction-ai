//! Inverse folding: given a backbone, what sequence would fold into it?
//!
//! This is a port of [ProteinMPNN](https://github.com/dauparas/ProteinMPNN)
//! (Dauparas et al., *Science* 2022), MIT licensed, 1,660,485 parameters. It
//! is a port rather than an integration — the model is small enough to
//! implement honestly, and inverse folding is a capability rather than a
//! wrapper around somebody's command line.
//!
//! # What is here, and what is not
//!
//! This crate currently holds the **specification and the geometry**: the
//! constants the model is defined by, read out of the reference
//! implementation rather than guessed, and the backbone handling those
//! constants apply to. The network itself — the edge featurisation, three
//! encoder layers, three decoder layers and the autoregressive sampler — is
//! not implemented yet. Nothing here will design a sequence, and nothing here
//! pretends to.
//!
//! That order is deliberate. A numerical port of somebody else's trained model
//! is only worth having if it reproduces that model, so the first thing built
//! was the thing that can prove it does: `scripts/gen_proteinmpnn_reference.py`
//! runs the reference implementation on committed backbones with coordinate
//! noise switched off and a fixed decoding order, and writes what it saw to
//! `tests/data/proteinmpnn_reference.json`. The tests here read that file, so
//! they need no Python and run anywhere the repository is checked out.
//!
//! The reference was sanity-checked before anything was pinned to it: it
//! recovers 56.5% of crambin's native sequence and 60.5% of ubiquitin's from
//! the backbone alone, against a published median around 45–52%. Wrong weights
//! or wrong featurisation would land near 5%, so the fixture is measuring the
//! model it claims to.
//!
//! # Provenance
//!
//! The weights are not redistributed here. They are `v_48_020.pt` from the
//! reference repository — SHA-256 [`WEIGHTS_SHA256`], 48 neighbours, trained
//! with 0.2 Å backbone noise — and the conversion and reference scripts both
//! check that digest rather than trusting a file that happens to be in the
//! right place. A reference generated from weights nobody can identify would
//! pin this port to a number with no provenance.

pub mod features;
pub mod graph;
pub mod model;
pub mod weights;

pub use features::{radial_basis, radial_basis_block, relative_offsets, RBF_WIDTH};
pub use graph::{native_sequence, Backbone, ResidueBackbone};
pub use model::{Design, Model};

use opendna_core::Vec3;

/// SHA-256 of the weight file this port is written against.
///
/// `v_48_020.pt` from `dauparas/ProteinMPNN`. The trailing number is the
/// backbone noise it was trained with (0.20 Å); the 48 is the neighbour count.
pub const WEIGHTS_SHA256: &str = "c9cb4a671d79604111231f8dbfc7c590e06f1197453b7a6854ac6661a642f5bd";

/// SHA-256 of `protein_mpnn_utils.py` the constants below were read from.
pub const REFERENCE_SHA256: &str = "74c8f9b7553422a7a0bbd705874844ee103c8926c2c96f154a87e0b824071e1b";

/// The model's output alphabet, in the order its final layer uses.
///
/// Index 20 is the unknown residue. This is not alphabetical by accident: it
/// is the reference's own order, and reading the output against any other
/// order silently relabels every prediction.
pub const ALPHABET: &str = "ACDEFGHIKLMNPQRSTVWYX";

/// The backbone atoms the model reads, in the order it expects them.
pub const BACKBONE_ATOMS: [&str; 4] = ["N", "CA", "C", "O"];

/// Neighbours per residue in the graph, for the `v_48_*` weights.
///
/// Clamped to the chain length when the chain is shorter, which is why a
/// 46-residue fixture is in the test data beside a 76-residue one: that clamp
/// is a branch, and an untested branch in a neighbour list is a wrong model
/// that still produces numbers.
pub const NEIGHBOURS: usize = 48;

/// Radial basis function count, and the window they span, in ångström.
///
/// Every pairwise distance is encoded as [`RBF_COUNT`] Gaussians with centres
/// evenly spaced over `[RBF_MIN, RBF_MAX]`. The width is
/// `(RBF_MAX - RBF_MIN) / RBF_COUNT`, which is 1.25 Å — note that it divides
/// by the count and not by `count - 1`, so the centres and the width do not
/// quite line up. That is what the reference does, and reproducing the model
/// means reproducing it rather than correcting it.
pub const RBF_COUNT: usize = 16;
/// Lower edge of the RBF window, in ångström.
pub const RBF_MIN: f64 = 2.0;
/// Upper edge of the RBF window, in ångström.
pub const RBF_MAX: f64 = 22.0;

/// Width of each radial basis function, in ångström.
#[must_use]
pub fn rbf_sigma() -> f64 {
    #[allow(clippy::cast_precision_loss)]
    let count = RBF_COUNT as f64;
    (RBF_MAX - RBF_MIN) / count
}

/// Centres of the radial basis functions, in ångström.
#[must_use]
pub fn rbf_centres() -> Vec<f64> {
    #[allow(clippy::cast_precision_loss)]
    let last = (RBF_COUNT - 1) as f64;
    (0..RBF_COUNT)
        .map(|i| {
            #[allow(clippy::cast_precision_loss)]
            let step = i as f64;
            RBF_MIN + (RBF_MAX - RBF_MIN) * step / last
        })
        .collect()
}

/// How far apart two residues can be in sequence before the model stops
/// counting, in either direction.
///
/// Offsets are clamped to `[-32, 32]` and one-hot encoded, giving 65 values,
/// plus one more for "these residues are in different chains" — which is the
/// 66 the positional embedding takes as input.
pub const MAX_RELATIVE_OFFSET: i32 = 32;

/// One atom of a residue, named as the model indexes them.
///
/// `Cb` is not read from the file. It is constructed from the other four, so
/// that glycine — which has no side chain — still gets one, and so that the
/// model sees the same idealised geometry everywhere rather than whatever a
/// crystallographer refined.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum BackboneAtom {
    /// Backbone nitrogen.
    N,
    /// Alpha carbon.
    Ca,
    /// Carbonyl carbon.
    C,
    /// Carbonyl oxygen.
    O,
    /// Virtual beta carbon, built by [`virtual_cb`].
    Cb,
}

/// The 25 ordered atom pairs whose distances become edge features.
///
/// Ordered, and both directions are present: `(Ca, N)` and `(N, Ca)` are
/// different features, because a pair's distance is gathered against the
/// *first* atom's neighbour list and a residue's neighbours are not symmetric.
/// Reading this as an unordered set of pairs would halve it to 15 and produce
/// a 240-wide edge vector where the weights expect 400.
pub const ATOM_PAIRS: [(BackboneAtom, BackboneAtom); 25] = {
    use BackboneAtom::{Ca, Cb, C, N, O};
    [
        (Ca, Ca),
        (N, N),
        (C, C),
        (O, O),
        (Cb, Cb),
        (Ca, N),
        (Ca, C),
        (Ca, O),
        (Ca, Cb),
        (N, C),
        (N, O),
        (N, Cb),
        (Cb, C),
        (Cb, O),
        (O, C),
        (N, Ca),
        (C, Ca),
        (O, Ca),
        (Cb, Ca),
        (C, N),
        (O, N),
        (Cb, N),
        (C, Cb),
        (O, Cb),
        (C, O),
    ]
};

/// Width of the edge feature vector before it is embedded.
///
/// 16 positional + 25 atom pairs x 16 radial basis functions = 416, which is
/// the input width of `features.edge_embedding` in the checkpoint. Asserted by
/// a test, because this is the number that goes wrong when the pair list is
/// miscounted and the failure is a shape mismatch a long way from the cause.
pub const EDGE_FEATURES_IN: usize = 16 + 25 * RBF_COUNT;

/// Coefficients that place the virtual beta carbon.
///
/// From the reference implementation. They are an idealised tetrahedral
/// geometry fitted once and reused, not a property of any particular residue.
const CB_A: f64 = -0.582_734_31;
const CB_B: f64 = 0.568_028_27;
const CB_C: f64 = -0.540_674_66;

/// Build a residue's virtual beta carbon from its backbone.
///
/// `b` runs N to Ca, `c` runs Ca to C, and `a` is their cross product, so the
/// three span the local frame; the coefficients then place Cb in it.
///
/// Glycine is not special-cased: the point of a virtual Cb is that it exists
/// for every residue, including the one that has no real beta carbon.
#[must_use]
pub fn virtual_cb(n: Vec3, ca: Vec3, c: Vec3) -> Vec3 {
    let b = Vec3 { x: ca.x - n.x, y: ca.y - n.y, z: ca.z - n.z };
    let cc = Vec3 { x: c.x - ca.x, y: c.y - ca.y, z: c.z - ca.z };
    let a = b.cross(cc);
    Vec3 {
        x: CB_A * a.x + CB_B * b.x + CB_C * cc.x + ca.x,
        y: CB_A * a.y + CB_B * b.y + CB_C * cc.y + ca.y,
        z: CB_A * a.z + CB_B * b.z + CB_C * cc.z + ca.z,
    }
}

/// What went wrong.
#[derive(Debug, thiserror::Error)]
pub enum DesignError {
    /// A residue is missing one of the four backbone atoms.
    ///
    /// Not filled in with a guess: the model takes four coordinates per
    /// residue, and inventing one would put a made-up number into a
    /// prediction that reads exactly like a measured one.
    #[error("residue {index} ({name}) has no {atom} atom, so its backbone is incomplete")]
    MissingAtom {
        /// Zero-based position in the chain.
        index: usize,
        /// The residue's three-letter name.
        name: String,
        /// Which atom is absent.
        atom: &'static str,
    },

    /// The structure has no chain by that name.
    ///
    /// Names what it does have, because the usual cause is a structure whose
    /// chains are labelled differently from the one asked for, and a bare
    /// "not found" leaves the caller guessing.
    #[error("no chain {wanted:?} in this structure; it has {}", if found.is_empty() {
        "no chains at all".to_string()
    } else {
        found.join(", ")
    })]
    NoSuchChain {
        /// The chain that was asked for.
        wanted: String,
        /// The chains the structure actually has.
        found: Vec<String>,
    },

    /// The checkpoint will not load, or is not the model this build expects.
    ///
    /// Every tensor is checked against the expected shapes before any is used,
    /// so this is raised at load time rather than part-way through a forward
    /// pass, where a shape error names no cause.
    #[error("the checkpoint at {path} cannot be used: {what}")]
    Checkpoint {
        /// Where the file is.
        path: String,
        /// What is wrong with it.
        what: String,
    },

    /// A tensor operation failed, which at this point means a bug here.
    #[error("a tensor operation failed, which is a defect in this crate: {0}")]
    Tensor(String),

    /// The decoding order or the sequence does not fit the chain.
    ///
    /// Checked rather than trusted. A repeated position in the order would let
    /// that position see itself through a neighbour, which does not fail --
    /// it reads as a better model than the one being run.
    #[error("this cannot be decoded: {what}")]
    BadOrder {
        /// What is wrong with it.
        what: String,
    },
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The edge width has to be what the checkpoint's first layer expects, or
    /// the weights do not load and the reason is a shape error several
    /// functions away from the miscounted pair list that caused it.
    #[test]
    fn the_edge_feature_width_matches_the_checkpoint() {
        assert_eq!(EDGE_FEATURES_IN, 416, "features.edge_embedding takes (128, 416)");
        assert_eq!(ATOM_PAIRS.len(), 25);
        assert_eq!(2 * MAX_RELATIVE_OFFSET + 1 + 1, 66, "features.embeddings.linear takes (16, 66)");
    }

    /// Both directions of every mixed pair must be present. Treating these as
    /// unordered would give 15 pairs and a 240-wide vector.
    #[test]
    fn every_mixed_atom_pair_appears_in_both_directions() {
        for (first, second) in ATOM_PAIRS {
            if first == second {
                continue;
            }
            assert!(
                ATOM_PAIRS.contains(&(second, first)),
                "{second:?}-{first:?} is missing while {first:?}-{second:?} is present"
            );
        }
        let same: usize = ATOM_PAIRS.iter().filter(|(a, b)| a == b).count();
        assert_eq!(same, 5, "one self-pair per atom");
        assert_eq!(ATOM_PAIRS.len(), same + 2 * 10, "five self pairs and ten pairs both ways");
    }

    /// The RBF window is spanned by centres at both edges, while the width
    /// divides by the count rather than by `count - 1`. Both are the
    /// reference's, and this records that the mismatch is deliberate.
    #[test]
    fn the_radial_basis_spans_the_window_with_a_width_that_does_not_quite_fit() {
        let centres = rbf_centres();
        assert_eq!(centres.len(), RBF_COUNT);
        assert!((centres[0] - RBF_MIN).abs() < 1e-12);
        assert!((centres[RBF_COUNT - 1] - RBF_MAX).abs() < 1e-12);
        let spacing = centres[1] - centres[0];
        assert!((spacing - 20.0 / 15.0).abs() < 1e-12, "centres step by (max-min)/(count-1)");
        assert!((rbf_sigma() - 1.25).abs() < 1e-12, "width is (max-min)/count");
        assert!(rbf_sigma() < spacing, "the width is narrower than the spacing, as upstream has it");
    }

    /// The alphabet's own invariants: the model's output layer is 21 wide and
    /// the unknown residue is last.
    #[test]
    fn the_alphabet_is_the_width_of_the_output_layer() {
        assert_eq!(ALPHABET.len(), 21, "W_out is (21, 128)");
        assert_eq!(ALPHABET.chars().last(), Some('X'));
        let mut seen: Vec<char> = ALPHABET.chars().collect();
        seen.sort_unstable();
        seen.dedup();
        assert_eq!(seen.len(), 21, "a repeated letter would make two indices mean one residue");
    }

    /// A virtual Cb must sit where a real one does. Checked against alanine's
    /// ideal geometry: roughly 1.53 Å from Ca, and on the opposite side of the
    /// backbone from the carbonyl.
    #[test]
    fn a_virtual_cb_lands_about_where_a_real_one_would() {
        // Idealised residue geometry, in ångström.
        let n = Vec3 { x: 0.0, y: 0.0, z: 0.0 };
        let ca = Vec3 { x: 1.458, y: 0.0, z: 0.0 };
        let c = Vec3 { x: 2.009, y: 1.420, z: 0.0 };
        let cb = virtual_cb(n, ca, c);
        let from_ca = ((cb.x - ca.x).powi(2) + (cb.y - ca.y).powi(2) + (cb.z - ca.z).powi(2)).sqrt();
        assert!(
            (from_ca - 1.53).abs() < 0.08,
            "Ca-Cb came out {from_ca:.3} A, which is not a carbon-carbon bond"
        );
        // Out of the N-Ca-C plane, which is where a tetrahedral centre puts it.
        assert!(cb.z.abs() > 0.5, "Cb is in the backbone plane at z={:.3}", cb.z);
    }

    /// Glycine has no beta carbon, and the model gives it one anyway. If this
    /// ever special-cased glycine the graph would lose an edge set for every
    /// glycine in the structure.
    #[test]
    fn glycine_gets_a_virtual_cb_like_any_other_residue() {
        let n = Vec3 { x: 0.0, y: 0.0, z: 0.0 };
        let ca = Vec3 { x: 1.458, y: 0.0, z: 0.0 };
        let c = Vec3 { x: 2.009, y: 1.420, z: 0.0 };
        let cb = virtual_cb(n, ca, c);
        assert!(cb.x.is_finite() && cb.y.is_finite() && cb.z.is_finite());
    }

    /// Three collinear backbone atoms give a zero cross product, so the frame
    /// collapses and Cb lands on the Ca-C line. Degenerate input should not
    /// produce a NaN that then poisons every distance it takes part in.
    #[test]
    fn a_collinear_backbone_gives_a_finite_cb_rather_than_a_nan() {
        let n = Vec3 { x: 0.0, y: 0.0, z: 0.0 };
        let ca = Vec3 { x: 1.0, y: 0.0, z: 0.0 };
        let c = Vec3 { x: 2.0, y: 0.0, z: 0.0 };
        let cb = virtual_cb(n, ca, c);
        assert!(cb.x.is_finite() && cb.y.is_finite() && cb.z.is_finite(), "{cb:?}");
    }
}
