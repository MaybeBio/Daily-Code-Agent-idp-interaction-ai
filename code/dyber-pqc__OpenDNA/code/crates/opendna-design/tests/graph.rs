//! The neighbour graph, checked against the reference.
//!
//! Everything `ProteinMPNN` computes hangs off the neighbour list, and a wrong
//! list produces a complete set of plausible numbers rather than an error. So
//! the list this crate builds is compared index for index with the one the
//! reference built, for both committed structures, rather than argued about.

use opendna_core::{Atom, Chain, Residue, ResidueId, Structure, Vec3};
use opendna_design::{native_sequence, Backbone, DesignError, ALPHABET, NEIGHBOURS};
use serde::Deserialize;

#[derive(Deserialize)]
struct Reference {
    fixtures: Vec<Fixture>,
}

#[derive(Deserialize)]
struct Fixture {
    backbone: Vec<Vec<[f64; 3]>>,
    length: usize,
    name: String,
    neighbours: Vec<Vec<usize>>,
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

/// The check this module exists for.
#[test]
fn the_neighbour_list_is_the_reference_list() {
    for fixture in fixtures() {
        let built = backbone(&fixture).neighbours();
        assert_eq!(built.len(), fixture.neighbours.len(), "{}: row count", fixture.name);
        for (index, (ours, theirs)) in built.iter().zip(&fixture.neighbours).enumerate() {
            assert_eq!(
                ours, theirs,
                "{}: residue {index}'s neighbours differ from the reference's",
                fixture.name
            );
        }
    }
}

/// The count is k, or the chain length when the chain is shorter. Both cases
/// are in the fixture set on purpose.
#[test]
fn the_neighbour_count_is_clamped_to_the_chain_length() {
    let mut saw_clamped = false;
    let mut saw_full = false;
    for fixture in fixtures() {
        let built = backbone(&fixture);
        let expected = fixture.length.min(NEIGHBOURS);
        assert_eq!(built.neighbour_count(), expected, "{}", fixture.name);
        for row in built.neighbours() {
            assert_eq!(row.len(), expected, "{}", fixture.name);
        }
        if fixture.length < NEIGHBOURS {
            saw_clamped = true;
        } else {
            saw_full = true;
        }
    }
    assert!(saw_clamped, "no fixture exercises the shorter-than-k clamp");
    assert!(saw_full, "no fixture exercises the ordinary case");
}

/// Nearest first, and a residue is its own nearest. The decoder reads position
/// zero as self, so this is load-bearing rather than cosmetic.
#[test]
fn each_row_starts_at_self_and_runs_outwards() {
    for fixture in fixtures() {
        let built = backbone(&fixture);
        for (index, row) in built.neighbours().iter().enumerate() {
            assert_eq!(row[0], index, "{}: residue {index} is not its own first", fixture.name);
            let mut previous = 0.0_f64;
            for &neighbour in row {
                let distance = built.ca_distance(index, neighbour);
                assert!(
                    distance >= previous - 1e-9,
                    "{}: residue {index} has {distance:.4} after {previous:.4}",
                    fixture.name
                );
                previous = distance;
            }
        }
    }
}

/// A residue's distance to itself is the epsilon's square root and not zero,
/// because the reference adds the epsilon under the root. It changes no
/// ordering, but it does reach the radial basis functions.
#[test]
fn a_residue_sits_an_epsilon_from_itself() {
    let built = backbone(&fixtures()[0]);
    let self_distance = built.ca_distance(0, 0);
    assert!(
        (self_distance - 1e-3).abs() < 1e-9,
        "distance to self came out {self_distance:e}, not sqrt(1e-6)"
    );
}

/// Distances are symmetric, which the graph is not: i may be among j's nearest
/// while j is not among i's. Worth pinning, because assuming the graph is
/// symmetric is the natural mistake and the reference does not make it.
#[test]
fn distances_are_symmetric_even_though_the_graph_is_not() {
    let fixture = fixtures().into_iter().find(|f| f.length > NEIGHBOURS).expect("a long fixture");
    let built = backbone(&fixture);
    for i in [0, 5, 20, fixture.length - 1] {
        for j in [1, 7, 30, fixture.length - 2] {
            let there = built.ca_distance(i, j);
            let back = built.ca_distance(j, i);
            assert!((there - back).abs() < 1e-12, "{i}->{j} is {there}, {j}->{i} is {back}");
        }
    }
    let rows = built.neighbours();
    let asymmetric = rows.iter().enumerate().any(|(i, row)| row.iter().any(|&j| !rows[j].contains(&i)));
    assert!(asymmetric, "every edge happened to be mutual, so this proves nothing");
}

fn residue(name: &str, number: i32, atoms: &[(&str, f64)]) -> Residue {
    Residue {
        name: name.to_string(),
        id: ResidueId { number, insertion: None },
        hetero: false,
        atoms: atoms
            .iter()
            .enumerate()
            .map(|(serial, (atom, offset))| Atom {
                serial: u32::try_from(serial).expect("a small serial"),
                name: (*atom).to_string(),
                element: atom.chars().next().expect("a named atom").to_string(),
                position: Vec3 { x: *offset, y: f64::from(number), z: 0.0 },
                occupancy: 1.0,
                b_factor: 0.0,
            })
            .collect(),
    }
}

fn structure(residues: Vec<Residue>) -> Structure {
    Structure { chains: vec![Chain { id: "A".to_string(), residues }] }
}

/// The ordinary path: four named atoms per residue, read in the model's order.
#[test]
fn a_complete_chain_reads_out_of_a_structure() {
    let whole = &[("N", 0.0), ("CA", 1.458), ("C", 2.009), ("O", 3.1)];
    let parsed =
        Backbone::from_structure(&structure(vec![residue("ALA", 1, whole), residue("GLY", 2, whole)]), "A")
            .expect("a complete chain should read");
    assert_eq!(parsed.len(), 2);
    assert!(!parsed.is_empty());
    // Read in the model's order, not the file's.
    assert!((parsed.residues()[0].ca.x - 1.458).abs() < 1e-12);
    assert!((parsed.residues()[0].n.x - 0.0).abs() < 1e-12);
}

/// A residue missing a backbone atom is an error naming the atom, not a
/// quietly dropped residue and not an invented coordinate.
#[test]
fn an_incomplete_residue_is_an_error_that_names_the_atom() {
    let short = &[("N", 0.0), ("CA", 1.458), ("C", 2.009)];
    let error = Backbone::from_structure(
        &structure(vec![
            residue("ALA", 1, &[("N", 0.0), ("CA", 1.458), ("C", 2.009), ("O", 3.1)]),
            residue("SER", 2, short),
        ]),
        "A",
    )
    .expect_err("a residue with no carbonyl oxygen must not read as complete");
    match error {
        DesignError::MissingAtom { index, ref name, atom } => {
            assert_eq!(index, 1, "the second residue is the broken one");
            assert_eq!(name, "SER");
            assert_eq!(atom, "O");
        }
        other @ (DesignError::NoSuchChain { .. }
        | DesignError::Checkpoint { .. }
        | DesignError::Tensor(_)
        | DesignError::BadOrder { .. }) => panic!("wrong error: {other}"),
    }
    assert!(error.to_string().contains('O'), "the message should name the atom: {error}");
}

/// Asking for a chain that is not there says which chains are.
#[test]
fn a_missing_chain_lists_the_chains_that_exist() {
    let whole = &[("N", 0.0), ("CA", 1.458), ("C", 2.009), ("O", 3.1)];
    let error = Backbone::from_structure(&structure(vec![residue("ALA", 1, whole)]), "B")
        .expect_err("chain B is not in this structure");
    let message = error.to_string();
    assert!(message.contains("\"B\""), "{message}");
    assert!(message.contains('A'), "the message should name chain A: {message}");
}

/// Waters and ligands are not residues to design, and taking them would put
/// coordinates with no backbone into the graph.
#[test]
fn non_amino_acids_are_left_out() {
    let whole = &[("N", 0.0), ("CA", 1.458), ("C", 2.009), ("O", 3.1)];
    let parsed = Backbone::from_structure(
        &structure(vec![
            residue("ALA", 1, whole),
            residue("HOH", 2, &[("O", 0.0)]),
            residue("GLY", 3, whole),
        ]),
        "A",
    )
    .expect("water should be skipped, not fail the read");
    assert_eq!(parsed.len(), 2, "only the two amino acids belong in the graph");
}

/// The native sequence and the backbone must be the same residues in the same
/// order, because a design run subtracts one from the other to say how much of
/// the original it recovered. If they drifted apart, that figure would be
/// computed against a sequence offset from its own coordinates and would still
/// look like a percentage.
#[test]
fn the_native_sequence_lines_up_with_the_backbone() {
    let whole = &[("N", 0.0), ("CA", 1.458), ("C", 2.009), ("O", 3.1)];
    let parsed = structure(vec![
        residue("THR", 1, whole),
        residue("HOH", 2, &[("O", 0.0)]),
        residue("TRP", 3, whole),
        residue("GLY", 4, whole),
    ]);

    let backbone = Backbone::from_structure(&parsed, "A").expect("a complete chain should read");
    let native = native_sequence(&parsed, "A").expect("chain A is there");

    assert_eq!(native.len(), backbone.len(), "the sequence is not the length of the backbone");
    let letters: String = native.iter().map(|&index| ALPHABET.as_bytes()[index] as char).collect();
    assert_eq!(letters, "TWG", "the water should be dropped from both, not just one");
}

/// The same chain lookup, and the same error, as the backbone reader.
#[test]
fn the_native_sequence_refuses_a_chain_that_is_not_there() {
    let whole = &[("N", 0.0), ("CA", 1.458), ("C", 2.009), ("O", 3.1)];
    let parsed = structure(vec![residue("ALA", 1, whole)]);
    let message = native_sequence(&parsed, "Z").expect_err("chain Z is not here").to_string();
    assert!(message.contains("\"Z\""), "{message}");
}
