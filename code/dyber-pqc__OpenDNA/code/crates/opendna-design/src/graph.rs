//! The graph the model reads a backbone as.
//!
//! `ProteinMPNN` does not see a chain. It sees each residue connected to its
//! [`NEIGHBOURS`] nearest neighbours by alpha-carbon distance, and every
//! feature it computes hangs off that neighbour list. Getting the list wrong
//! is the failure mode worth guarding against: an off-by-one or a different
//! tie-break still produces a full set of plausible numbers, just not the
//! model's.
//!
//! So the list is checked against the reference rather than reasoned about.
//! `tests/graph.rs` rebuilds it for both committed structures and compares it
//! index for index with what the reference produced.

use crate::{virtual_cb, DesignError, ALPHABET, BACKBONE_ATOMS, NEIGHBOURS};
use opendna_core::{Residue, Structure, Vec3};

/// Added inside the square root when taking a distance.
///
/// The reference does this, so this does. It cannot change the neighbour
/// ordering -- adding a constant under a square root is monotonic -- but it
/// does shift every distance that then goes into a radial basis function, and
/// it makes a residue's distance to itself 0.001 rather than 0.
const DISTANCE_EPS: f64 = 1e-6;

/// One residue's backbone, with the beta carbon the model uses.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ResidueBackbone {
    /// Backbone nitrogen.
    pub n: Vec3,
    /// Alpha carbon. The neighbour graph is built from these alone.
    pub ca: Vec3,
    /// Carbonyl carbon.
    pub c: Vec3,
    /// Carbonyl oxygen.
    pub o: Vec3,
    /// Virtual beta carbon, from [`virtual_cb`].
    pub cb: Vec3,
}

impl ResidueBackbone {
    /// Build one from its four real atoms, deriving the virtual beta carbon.
    #[must_use]
    pub fn new(n: Vec3, ca: Vec3, c: Vec3, o: Vec3) -> Self {
        Self { n, ca, c, o, cb: virtual_cb(n, ca, c) }
    }

    /// One of the five atoms, by the name the model indexes it under.
    #[must_use]
    pub fn atom(&self, which: crate::BackboneAtom) -> Vec3 {
        use crate::BackboneAtom::{Ca, Cb, C, N, O};
        match which {
            N => self.n,
            Ca => self.ca,
            C => self.c,
            O => self.o,
            Cb => self.cb,
        }
    }
}

/// A chain's backbone, ready to featurise.
#[derive(Debug, Clone, PartialEq)]
pub struct Backbone {
    residues: Vec<ResidueBackbone>,
}

impl Backbone {
    /// Build from coordinates already in the model's atom order.
    ///
    /// Each entry is `[N, CA, C, O]`, matching [`BACKBONE_ATOMS`].
    #[must_use]
    pub fn from_coordinates(residues: &[[Vec3; 4]]) -> Self {
        Self {
            residues: residues
                .iter()
                .map(|atoms| ResidueBackbone::new(atoms[0], atoms[1], atoms[2], atoms[3]))
                .collect(),
        }
    }

    /// Read one chain's backbone out of a parsed structure.
    ///
    /// Only amino acids are taken, in the order the file lists them. A residue
    /// missing any of the four atoms is an error rather than something to fill
    /// in or skip quietly: the model takes four coordinates per residue, and
    /// both inventing one and dropping a residue without saying so would
    /// change what the answer is about.
    ///
    /// # Errors
    ///
    /// [`DesignError::MissingAtom`] when a residue has an incomplete backbone,
    /// and [`DesignError::NoSuchChain`] when the structure has no such chain.
    pub fn from_structure(structure: &Structure, chain: &str) -> Result<Self, DesignError> {
        let mut residues = Vec::new();
        for (index, residue) in designable(structure, chain)?.enumerate() {
            let mut atoms = [Vec3 { x: 0.0, y: 0.0, z: 0.0 }; 4];
            for (slot, name) in BACKBONE_ATOMS.iter().enumerate() {
                let atom = residue.atom(name).ok_or_else(|| DesignError::MissingAtom {
                    index,
                    name: residue.name.clone(),
                    atom: name,
                })?;
                atoms[slot] = atom.position;
            }
            residues.push(ResidueBackbone::new(atoms[0], atoms[1], atoms[2], atoms[3]));
        }
        Ok(Self { residues })
    }

    /// How many residues the chain has.
    #[must_use]
    pub fn len(&self) -> usize {
        self.residues.len()
    }

    /// Whether the chain is empty.
    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.residues.is_empty()
    }

    /// The residues, in order.
    #[must_use]
    pub fn residues(&self) -> &[ResidueBackbone] {
        &self.residues
    }

    /// Neighbours per residue in this chain's graph.
    ///
    /// [`NEIGHBOURS`], or the chain length when the chain is shorter. A short
    /// chain is not padded: the model is run over however many neighbours
    /// exist, which is why a 46-residue structure is in the test data.
    #[must_use]
    pub fn neighbour_count(&self) -> usize {
        self.residues.len().min(NEIGHBOURS)
    }

    /// Distance between two residues' alpha carbons, as the model takes it.
    ///
    /// # Panics
    ///
    /// If either index is past the end of the chain.
    #[must_use]
    pub fn ca_distance(&self, i: usize, j: usize) -> f64 {
        let (a, b) = (self.residues[i].ca, self.residues[j].ca);
        ((b.x - a.x).powi(2) + (b.y - a.y).powi(2) + (b.z - a.z).powi(2) + DISTANCE_EPS).sqrt()
    }

    /// Each residue's nearest neighbours, nearest first.
    ///
    /// A residue is always its own first neighbour, because its distance to
    /// itself is the smallest there is and nothing excludes it. The decoder
    /// relies on that: it reads position zero of the list as self.
    ///
    /// Ties break towards the lower index, which is what makes this
    /// reproducible. Two residues at exactly equal distance from a third is
    /// vanishingly unlikely in refined coordinates, but "unlikely" is not a
    /// basis for a model's output depending on a sort's internal order.
    ///
    /// # Panics
    ///
    /// If a coordinate is NaN, which makes distances unorderable. Panicking is
    /// the right answer: a NaN here would otherwise sort arbitrarily and give
    /// a neighbour list that silently differs from run to run.
    #[must_use]
    pub fn neighbours(&self) -> Vec<Vec<usize>> {
        let count = self.neighbour_count();
        (0..self.residues.len())
            .map(|i| {
                let mut ranked: Vec<(f64, usize)> =
                    (0..self.residues.len()).map(|j| (self.ca_distance(i, j), j)).collect();
                ranked.sort_by(|a, b| {
                    a.0.partial_cmp(&b.0).expect("a backbone coordinate is NaN").then(a.1.cmp(&b.1))
                });
                ranked.into_iter().take(count).map(|(_, j)| j).collect()
            })
            .collect()
    }
}

/// The residues of one chain that the model designs over.
///
/// Both [`Backbone::from_structure`] and [`native_sequence`] read a chain
/// through this, so the backbone and the sequence are the same residues in the
/// same order by construction. Written as two call sites of one filter rather
/// than two filters that happen to match, because the failure of the second
/// arrangement is a sequence quietly offset against its own coordinates.
///
/// # Errors
///
/// [`DesignError::NoSuchChain`] when the structure has no such chain.
fn designable<'a>(
    structure: &'a Structure,
    chain: &str,
) -> Result<impl Iterator<Item = &'a Residue>, DesignError> {
    let found = structure.chain(chain).ok_or_else(|| DesignError::NoSuchChain {
        wanted: chain.to_string(),
        found: structure.chains.iter().map(|c| c.id.clone()).collect(),
    })?;
    Ok(found.residues.iter().filter(|r| r.amino_acid().is_some()))
}

/// The sequence already in a chain, as indices into [`ALPHABET`].
///
/// This is what was deposited, not what the model would choose. It is here so
/// a design run can report how much of the original it recovered, which is the
/// only check on a designed sequence that does not need a wet lab.
///
/// Every residue here is one of the twenty, so the alphabet's `X` is never
/// reached: [`Residue::amino_acid`] returns nothing for a modified or
/// non-standard residue, and the filter behind this has already dropped it. That drop
/// is consistent between the sequence and the backbone -- they come from the
/// same filter -- but it does mean a chain containing, say, selenomethionine
/// is designed one residue shorter than the file's numbering suggests. A
/// caller that cares should compare this length against the chain's own.
///
/// # Errors
///
/// [`DesignError::NoSuchChain`] when the structure has no such chain.
pub fn native_sequence(structure: &Structure, chain: &str) -> Result<Vec<usize>, DesignError> {
    Ok(designable(structure, chain)?
        .filter_map(Residue::amino_acid)
        .map(|acid| ALPHABET.find(acid.one_letter()).unwrap_or(ALPHABET.len() - 1))
        .collect())
}
