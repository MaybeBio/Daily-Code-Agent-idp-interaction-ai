//! Enough PDBQT to talk to a docking engine, and no more.
//!
//! PDBQT is AutoDock's variant of PDB: the same fixed columns, with a partial
//! charge and an AutoDock atom type appended, plus records describing which
//! bonds may rotate (`ROOT`, `BRANCH`, `TORSDOF`). Vina reads it and writes
//! it, so anything driving Vina has to read it too.
//!
//! This reader lives in the engine crate rather than in `opendna-io`, where
//! the PDB and mmCIF readers are, and the placement is the point: OpenDNA does
//! not handle PDBQT as a structure format. It cannot write one, and it cannot
//! make one — assigning AutoDock types and partial charges is a published
//! procedure with real chemistry in it, and a version of that invented here
//! would be exactly the kind of plausible-looking arithmetic this project was
//! rewritten to delete. Preparing inputs is Meeko's job (`mk_prepare_ligand.py`)
//! or the ADFR suite's (`prepare_receptor`). What this module does is read the
//! files those tools produce, and the files Vina writes, closely enough to
//! check that a result is the answer to the question that was asked.
//!
//! The columns are taken from Vina's own parser (`src/lib/parse_pdbqt.cpp`),
//! one-based and inclusive, so that a file this accepts is a file Vina
//! accepts in the fields that matter:
//!
//! | Field | Columns |
//! |---|---|
//! | serial | 7–11 |
//! | name | 13–16 |
//! | x, y, z | 31–38, 39–46, 47–54 |
//! | partial charge | 69–76 |
//! | AutoDock type | 78–79 |
//!
//! Nothing here interprets a type or a charge. They are read so that two
//! files can be compared atom for atom, which is what tells a pose that came
//! out of this run from a file left over from another one.

use std::fmt;

/// Why a PDBQT file could not be read.
#[derive(Debug, thiserror::Error)]
pub enum PdbqtError {
    /// An atom record was malformed.
    #[error("{label} line {number}: {reason}\n  {line}")]
    Atom {
        /// Which file.
        label: String,
        /// Its line number, counting from one.
        number: usize,
        /// What was wrong.
        reason: String,
        /// The line itself, so the column can be counted by eye.
        line: String,
    },
    /// The file held no atoms at all.
    #[error("{label} holds no ATOM or HETATM records{context}")]
    NoAtoms {
        /// Which file.
        label: String,
        /// What was there instead, when that is worth saying.
        context: String,
    },
    /// A `REMARK VINA RESULT:` line did not carry three numbers.
    #[error("{label} line {number}: a VINA RESULT remark should carry three numbers: {reason}\n  {line}")]
    Result {
        /// Which file.
        label: String,
        /// Its line number.
        number: usize,
        /// What was wrong.
        reason: String,
        /// The line itself.
        line: String,
    },
}

/// One atom, as far as this needs to know it.
#[derive(Debug, Clone, PartialEq)]
pub struct Atom {
    /// The serial number in columns 7–11.
    pub serial: u32,
    /// The atom name in columns 13–16, trimmed.
    pub name: String,
    /// The AutoDock type in columns 78–79, trimmed. Empty if absent.
    ///
    /// Not validated against AutoDock's type table. Vina has that table and
    /// rejects what it does not recognise; duplicating it here would be a
    /// second list to keep in step with the first.
    pub ad_type: String,
    /// The partial charge in columns 69–76. Zero if the field is blank, which
    /// is how Vina reads it.
    pub charge: f64,
    /// Coordinates, Ångström.
    pub xyz: [f64; 3],
}

/// What Vina wrote about a pose in its `REMARK VINA RESULT:` line.
///
/// Three numbers: the predicted affinity in kcal/mol, and the lower- and
/// upper-bound RMSD from the best mode. The names are Vina's.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct VinaResult {
    /// Predicted binding affinity, kcal/mol. Lower is better.
    pub affinity: f64,
    /// Lower-bound RMSD from the best mode, Ångström.
    pub rmsd_lb: f64,
    /// Upper-bound RMSD from the best mode, Ångström.
    pub rmsd_ub: f64,
}

/// One `MODEL`, or a whole file that has none.
#[derive(Debug, Clone)]
pub struct Model {
    /// The number on the `MODEL` record, or `None` for a file without one.
    ///
    /// An input ligand has no `MODEL` records; Vina's output has one per pose,
    /// numbered from 1. Keeping the distinction means a file can say which of
    /// the two it is rather than being asked to pretend.
    pub number: Option<usize>,
    /// Its atoms, in file order.
    pub atoms: Vec<Atom>,
    /// The `REMARK VINA RESULT:` values, if the model carried them.
    pub result: Option<VinaResult>,
    /// The number on the `TORSDOF` record, if there was one.
    ///
    /// Present in a prepared ligand and absent from a rigid receptor, which
    /// is the cheapest way to tell those two apart.
    pub torsdof: Option<u32>,
}

impl Model {
    /// The mean of the atom coordinates.
    ///
    /// Every atom, hydrogens included, and unweighted: this is used to ask
    /// whereabouts a pose sits, not to compute a physical quantity.
    #[must_use]
    pub fn centroid(&self) -> Option<[f64; 3]> {
        if self.atoms.is_empty() {
            return None;
        }
        let count = self.atoms.len() as f64;
        let mut sum = [0.0; 3];
        for atom in &self.atoms {
            for (axis, value) in sum.iter_mut().zip(atom.xyz) {
                *axis += value;
            }
        }
        Some(sum.map(|total| total / count))
    }

    /// The sequence of AutoDock types, which identifies the molecule well
    /// enough to catch a file that is a different one.
    ///
    /// Types rather than names: Vina rewrites coordinates into the lines it
    /// was given, so the names come through unchanged, but the type is what
    /// the scoring function actually used.
    #[must_use]
    pub fn types(&self) -> Vec<&str> {
        self.atoms.iter().map(|a| a.ad_type.as_str()).collect()
    }
}

impl fmt::Display for VinaResult {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{:.3} kcal/mol (rmsd {:.3}/{:.3})", self.affinity, self.rmsd_lb, self.rmsd_ub)
    }
}

/// Read every model in a PDBQT file.
///
/// `label` names the file in any error, because this is called on files the
/// caller chose and on files an engine wrote, and a message that does not say
/// which is a message that sends somebody to the wrong one.
///
/// A file with no `MODEL` records is one model. Records this does not know
/// are skipped: PDBQT carries `ROOT`, `BRANCH`, `ENDBRANCH` and more, none of
/// which this needs, and a reader that refused what it did not recognise
/// would refuse valid files for no benefit.
///
/// # Errors
/// [`PdbqtError::Atom`] for a record whose fixed columns do not hold what the
/// format says they do, [`PdbqtError::Result`] for a malformed Vina remark,
/// and [`PdbqtError::NoAtoms`] for a file with nothing in it. An atom with no
/// coordinates is an error rather than a skip: a silently dropped atom is how
/// a pose comes to be compared against a molecule it is not.
pub fn read(text: &str, label: &str) -> Result<Vec<Model>, PdbqtError> {
    let mut models: Vec<Model> = Vec::new();
    let mut current = Model { number: None, atoms: Vec::new(), result: None, torsdof: None };
    let mut open = false;

    for (index, line) in text.lines().enumerate() {
        let number = index + 1;
        if let Some(rest) = line.strip_prefix("MODEL") {
            // A new model closes whatever was being read, even if the file
            // never wrote ENDMDL: a truncated run should report the poses it
            // did write rather than losing the last one.
            if open || !current.atoms.is_empty() {
                models.push(std::mem::replace(
                    &mut current,
                    Model { number: None, atoms: Vec::new(), result: None, torsdof: None },
                ));
            }
            current.number = rest.trim().parse::<usize>().ok();
            open = true;
        } else if line.starts_with("ENDMDL") {
            models.push(std::mem::replace(
                &mut current,
                Model { number: None, atoms: Vec::new(), result: None, torsdof: None },
            ));
            open = false;
        } else if let Some(rest) = line.strip_prefix("REMARK VINA RESULT:") {
            current.result = Some(result(rest, label, number, line)?);
        } else if let Some(rest) = line.strip_prefix("TORSDOF") {
            current.torsdof = rest.trim().parse::<u32>().ok();
        } else if line.starts_with("ATOM  ") || line.starts_with("HETATM") {
            current.atoms.push(atom(line, label, number)?);
        }
    }
    if !current.atoms.is_empty() {
        models.push(current);
    }

    if models.iter().all(|m| m.atoms.is_empty()) {
        let lines = text.lines().filter(|l| !l.trim().is_empty()).count();
        return Err(PdbqtError::NoAtoms {
            label: label.to_string(),
            context: if lines == 0 {
                ". The file is empty".to_string()
            } else {
                format!(". It has {lines} non-blank line(s), none of them an atom")
            },
        });
    }
    Ok(models)
}

/// One atom record.
fn atom(line: &str, label: &str, number: usize) -> Result<Atom, PdbqtError> {
    let fail = |reason: String| PdbqtError::Atom {
        label: label.to_string(),
        number,
        reason,
        line: line.to_string(),
    };

    // Columns are one-based and inclusive in the format's own description;
    // `field` takes them that way so this reads like the table it came from.
    let field = |from: usize, to: usize| -> &str {
        let bytes = line.as_bytes();
        if from > bytes.len() {
            return "";
        }
        let end = to.min(bytes.len());
        line.get(from - 1..end).unwrap_or("").trim()
    };

    let coordinate = |from: usize, to: usize, axis: char| -> Result<f64, PdbqtError> {
        let text = field(from, to);
        if text.is_empty() {
            return Err(fail(format!(
                "no {axis} coordinate in columns {from}-{to}. A PDB file has its coordinates in \
                 the same columns, so this may be a PDB that was not prepared: ligands are \
                 prepared with Meeko's mk_prepare_ligand.py and receptors with prepare_receptor \
                 from the ADFR suite"
            )));
        }
        text.parse::<f64>().map_err(|e| {
            fail(format!("the {axis} coordinate {text:?} in columns {from}-{to} is not a number: {e}"))
        })
    };

    let serial = field(7, 11);
    let serial = serial
        .parse::<u32>()
        .map_err(|e| fail(format!("the serial number {serial:?} in columns 7-11 is not a number: {e}")))?;

    let xyz = [coordinate(31, 38, 'x')?, coordinate(39, 46, 'y')?, coordinate(47, 54, 'z')?];

    // Blank is zero, which is how Vina reads it. A charge that is present and
    // unparseable is an error, because that field is not optional in a
    // prepared file and a silent zero would change what the engine scored.
    let charge_text = field(69, 76);
    let charge = if charge_text.is_empty() {
        0.0
    } else {
        charge_text.parse::<f64>().map_err(|e| {
            fail(format!("the partial charge {charge_text:?} in columns 69-76 is not a number: {e}"))
        })?
    };

    Ok(Atom { serial, name: field(13, 16).to_string(), ad_type: field(78, 79).to_string(), charge, xyz })
}

/// The three numbers on a `REMARK VINA RESULT:` line.
fn result(rest: &str, label: &str, number: usize, line: &str) -> Result<VinaResult, PdbqtError> {
    let numbers: Vec<&str> = rest.split_whitespace().collect();
    let fail = |reason: String| PdbqtError::Result {
        label: label.to_string(),
        number,
        reason,
        line: line.to_string(),
    };
    let [affinity, lb, ub] = numbers[..] else {
        return Err(fail(format!("found {}", numbers.len())));
    };
    let parse = |text: &str, what: &str| {
        text.parse::<f64>().map_err(|e| fail(format!("the {what} {text:?} is not a number: {e}")))
    };
    Ok(VinaResult {
        affinity: parse(affinity, "affinity")?,
        rmsd_lb: parse(lb, "lower-bound RMSD")?,
        rmsd_ub: parse(ub, "upper-bound RMSD")?,
    })
}

#[cfg(test)]
#[allow(clippy::unwrap_used)]
mod tests {
    use super::*;
    use std::fmt::Write as _;

    /// A ligand atom line in the real column layout, as Meeko writes one.
    ///
    ///           1         2         3         4         5         6         7         8
    /// 0123456789012345678901234567890123456789012345678901234567890123456789012345678901234
    /// ATOM      1  C1  UNL     1      11.000  22.000  33.000  1.00  0.00     0.123 C
    fn line(serial: u32, name: &str, xyz: [f64; 3], charge: f64, ad: &str) -> String {
        format!(
            "ATOM  {serial:>5} {name:<4} UNL     1    {:8.3}{:8.3}{:8.3}  1.00  0.00    {charge:6.3} {ad:<2}",
            xyz[0], xyz[1], xyz[2]
        )
    }

    #[test]
    fn the_columns_are_the_ones_vina_reads() {
        let text = line(1, " C1 ", [11.0, 22.0, 33.0], 0.123, "C");
        // The table in this module's documentation, checked against the
        // string the test itself built: the x coordinate must begin at
        // column 31 and the type at column 78.
        assert_eq!(&text[30..38], "  11.000");
        assert_eq!(&text[68..76], "   0.123");
        assert_eq!(text[77..].trim(), "C");

        let models = read(&text, "fixture").unwrap();
        assert_eq!(models.len(), 1);
        let atom = &models[0].atoms[0];
        assert_eq!(atom.serial, 1);
        assert_eq!(atom.name, "C1");
        assert_eq!(atom.ad_type, "C");
        assert!((atom.charge - 0.123).abs() < 1e-9);
        assert_eq!(atom.xyz, [11.0, 22.0, 33.0]);
        assert_eq!(models[0].number, None, "a file with no MODEL record is one model");
    }

    #[test]
    fn poses_are_read_with_their_affinities() {
        let mut text = String::new();
        for (model, affinity) in [(1, -13.23), (2, -11.0)] {
            let _ = writeln!(text, "MODEL {model}");
            let _ = writeln!(text, "REMARK VINA RESULT:   {affinity:9.3}      0.000      0.000");
            text.push_str(&line(1, " C1 ", [1.0, 2.0, 3.0], 0.1, "C"));
            text.push('\n');
            text.push_str("TORSDOF 4\nENDMDL\n");
        }
        let models = read(&text, "out.pdbqt").unwrap();
        assert_eq!(models.len(), 2);
        assert_eq!(models[0].number, Some(1));
        assert!((models[0].result.unwrap().affinity - (-13.23)).abs() < 1e-9);
        assert!((models[1].result.unwrap().affinity - (-11.0)).abs() < 1e-9);
        assert_eq!(models[0].torsdof, Some(4));
    }

    /// Vina writes the three numbers with a fixed width and no separator
    /// beyond spaces, and a negative affinity wide enough to touch the colon
    /// is the shape that breaks a naive split.
    #[test]
    fn a_wide_affinity_still_parses() {
        let text = format!(
            "MODEL 1\nREMARK VINA RESULT: {:9.3}  {:9.3}  {:9.3}\n{}\nENDMDL\n",
            -1234.567,
            0.0,
            0.0,
            line(1, " C1 ", [0.0, 0.0, 0.0], 0.0, "C")
        );
        let models = read(&text, "out.pdbqt").unwrap();
        assert!((models[0].result.unwrap().affinity - (-1234.567)).abs() < 1e-9);
    }

    /// A PDB is the file somebody will reach for, and the message has to send
    /// them to the tool that makes the one Vina needs.
    #[test]
    fn a_file_with_no_atoms_says_what_was_there_instead() {
        let error = read("HEADER    NOTHING\nEND\n", "receptor.pdbqt").unwrap_err().to_string();
        assert!(error.contains("receptor.pdbqt"), "{error}");
        assert!(error.contains("2 non-blank line(s)"), "{error}");
    }

    #[test]
    fn an_empty_file_says_it_is_empty() {
        let error = read("", "ligand.pdbqt").unwrap_err().to_string();
        assert!(error.contains("The file is empty"), "{error}");
    }

    /// An atom with nothing in the coordinate columns is an error naming the
    /// preparation tools, because the usual cause is a file that was never
    /// prepared.
    #[test]
    fn a_truncated_atom_line_is_refused_and_points_at_the_preparation_tools() {
        let error = read("ATOM      1  C1  UNL     1\n", "ligand.pdbqt").unwrap_err().to_string();
        assert!(error.contains("no x coordinate in columns 31-38"), "{error}");
        assert!(error.contains("mk_prepare_ligand.py"), "{error}");
        assert!(error.contains("prepare_receptor"), "{error}");
    }

    /// A dropped atom is worse than a refused file: it would let a pose be
    /// compared, atom for atom, against a molecule it is not.
    #[test]
    fn an_unparseable_coordinate_is_not_skipped() {
        let bad = "ATOM      1  C1  UNL     1       NaN.0   2.000   3.000  1.00  0.00     0.000 C";
        let error = read(bad, "ligand.pdbqt").unwrap_err().to_string();
        assert!(error.contains("is not a number"), "{error}");
        assert!(error.contains("line 1"), "{error}");
    }

    #[test]
    fn a_malformed_vina_remark_is_refused() {
        let text = format!(
            "MODEL 1\nREMARK VINA RESULT:   -13.23\n{}\nENDMDL\n",
            line(1, " C1 ", [0.0, 0.0, 0.0], 0.0, "C")
        );
        let error = read(&text, "out.pdbqt").unwrap_err().to_string();
        assert!(error.contains("three numbers"), "{error}");
        assert!(error.contains("found 1"), "{error}");
    }

    /// A run killed part-way writes MODEL blocks and no final ENDMDL. The
    /// poses it did finish are still poses.
    #[test]
    fn a_truncated_file_keeps_the_models_it_wrote() {
        let text = format!(
            "MODEL 1\n{}\nENDMDL\nMODEL 2\n{}\n",
            line(1, " C1 ", [0.0, 0.0, 0.0], 0.0, "C"),
            line(1, " C1 ", [1.0, 1.0, 1.0], 0.0, "C")
        );
        let models = read(&text, "out.pdbqt").unwrap();
        assert_eq!(models.len(), 2);
        assert_eq!(models[1].number, Some(2));
    }

    #[test]
    fn the_centroid_is_the_mean_of_the_coordinates() {
        let text = format!(
            "{}\n{}\n",
            line(1, " C1 ", [0.0, 0.0, 0.0], 0.0, "C"),
            line(2, " C2 ", [2.0, 4.0, 6.0], 0.0, "C")
        );
        let models = read(&text, "l.pdbqt").unwrap();
        assert_eq!(models[0].centroid().unwrap(), [1.0, 2.0, 3.0]);
        assert_eq!(models[0].types(), ["C", "C"]);
    }

    /// A blank charge field reads as zero, which is what Vina does with it.
    #[test]
    fn a_blank_charge_is_zero_as_vina_reads_it() {
        let text = "ATOM      1  C1  UNL     1       1.000   2.000   3.000  1.00  0.00           C";
        let models = read(text, "l.pdbqt").unwrap();
        assert_eq!(models[0].atoms[0].charge, 0.0);
        assert_eq!(models[0].atoms[0].ad_type, "C");
    }
}
