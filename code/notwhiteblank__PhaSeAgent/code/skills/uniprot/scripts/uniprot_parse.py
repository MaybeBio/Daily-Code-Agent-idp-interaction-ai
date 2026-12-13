import argparse
import json
import sys
from pathlib import Path

_SITES = {"Active site", "Binding site", "Site"}
_PTM_FEATURES = {
    "Chain",
    "Peptide",
    "Propeptide",
    "Signal",
    "Transit peptide",
    "Modified residue",
    "Lipidation",
    "Glycosylation",
    "Disulfide bond",
    "Cross-link",
    "Non-standard residue",
    "Initiator methionine",
}
_STRUCTURE_FEATURES = {"Helix", "Beta strand", "Turn"}
_FAMILY_FEATURES = {
    "Domain",
    "Region",
    "Motif",
    "Zinc finger",
    "Coiled coil",
    "Repeat",
    "Compositional bias",
    "DNA binding",
    "Calcium binding",
    "Transmembrane",
    "Topological domain",
    "Intramembrane",
}
_PATHOLOGY_FEATURES = {
    "Natural variant",
    "Mutagenesis",
    "Frameshift",
    "Non-consecutive residues",
    "Erroneous gene model prediction",
    "Erroneous initiation",
    "Erroneous termination",
    "Erroneous translation",
}
_SEQ_FEATURES = {
    "Alternative sequence",
    "Sequence conflict",
    "Sequence uncertainty",
    "Non-terminal residue",
    "Non-adjacent residues",
}
_KNOWN_FEATURES = (
    _SITES
    | _PTM_FEATURES
    | _STRUCTURE_FEATURES
    | _FAMILY_FEATURES
    | _PATHOLOGY_FEATURES
    | _SEQ_FEATURES
)
_KNOWN_COMMENT_TOPICS = {
    "ALLERGEN",
    "ALTERNATIVE PRODUCTS",
    "BIOPHYSICOCHEMICAL PROPERTIES",
    "BIOTECHNOLOGY",
    "CATALYTIC ACTIVITY",
    "CAUTION",
    "COFACTOR",
    "DEVELOPMENTAL STAGE",
    "DISEASE",
    "DISRUPTION PHENOTYPE",
    "DOMAIN",
    "ACTIVITY REGULATION",
    "FUNCTION",
    "INDUCTION",
    "INTERACTION",
    "MASS SPECTROMETRY",
    "MISCELLANEOUS",
    "PATHWAY",
    "PHARMACEUTICAL",
    "POLYMORPHISM",
    "PTM",
    "RNA EDITING",
    "SEQUENCE CAUTION",
    "SIMILARITY",
    "SUBCELLULAR LOCATION",
    "SUBUNIT",
    "TISSUE SPECIFICITY",
    "TOXIC DOSE",
    "WEB RESOURCE",
}
_COMMENT_LABELS = {
    "ALLERGEN": "Allergen",
    "BIOTECHNOLOGY": "Biotechnology",
    "PHARMACEUTICAL": "Pharmaceutical",
    "TOXIC DOSE": "Toxic dose",
    "DEVELOPMENTAL STAGE": "Developmental stage",
    "DISRUPTION PHENOTYPE": "Disruption phenotype",
    "POLYMORPHISM": "Polymorphism",
    "MASS SPECTROMETRY": "Mass spectrometry",
    "RNA EDITING": "RNA editing",
    "SEQUENCE CAUTION": "Sequence caution",
    "BIOPHYSICOCHEMICAL PROPERTIES": "Biophysicochemical properties",
}


def _name(data):
    pd = data.get("proteinDescription") or {}
    rec = (pd.get("recommendedName") or {}).get("fullName") or {}
    if rec.get("value"):
        return rec["value"]
    for s in pd.get("submittedNames") or []:
        fn = (s.get("fullName") or {}).get("value")
        if fn:
            return fn
    return None


def _status(entry_type):
    if "reviewed (Swiss-Prot)" in entry_type:
        return "Reviewed (Swiss-Prot)"
    if "unreviewed" in entry_type:
        return "Unreviewed (TrEMBL)"
    if entry_type == "Inactive":
        return "Inactive"
    return None


def _status_label(data):
    status = _status(data.get("entryType") or "")
    if not status:
        return None
    reason = data.get("inactiveReason") or {}
    reason_type = reason.get("inactiveReasonType")
    details = [str(v) for k, v in reason.items() if k != "inactiveReasonType" and v]
    if reason_type or details:
        parts = ([str(reason_type)] if reason_type else []) + details
        status += " (" + "; ".join(parts) + ")"
    return status


def _side(value, modifier, leading=False):
    if value is None or modifier == "UNKNOWN":
        return "?"
    if modifier == "BEYOND":
        return ("<" if leading else ">") + str(value)
    return str(value)


def _position(feature):
    loc = feature.get("location") or {}
    s = loc.get("start") or {}
    p1 = _side(s.get("value"), s.get("modifier"), True)
    if not loc.get("end"):
        return p1
    e = loc.get("end") or {}
    p2 = _side(e.get("value"), e.get("modifier"), False)
    if p1 == p2:
        return p1
    return f"{p1}-{p2}"


def _alt_suffix(feature):
    alt = feature.get("alternativeSequence")
    if not alt:
        return None
    original = alt.get("originalSequence")
    alternatives = [str(a) for a in alt.get("alternativeSequences") or []]
    if original and alternatives:
        return f"{original} -> {', '.join(alternatives)}"
    if alternatives:
        return ", ".join(alternatives)
    return None


def _description_cell(feature):
    desc = feature.get("description") or ""
    if feature.get("type") in ("Natural variant", "Mutagenesis", "Alternative sequence"):
        suffix = _alt_suffix(feature)
        if suffix:
            if desc:
                return f"{desc} ({suffix})"
            return f"({suffix})"
    return desc if desc else "-"


def _evidence_parts(feature):
    parts = []
    for ev in feature.get("evidences") or []:
        src = ev.get("source")
        eid = ev.get("id")
        if src and eid:
            parts.append(f"{src}:{eid}")
        elif eid:
            parts.append(eid)
        elif src:
            parts.append(src)
    return parts


def _evidence_cell(feature):
    parts = _evidence_parts(feature)
    return "; ".join(parts) if parts else "-"


def _sort_value(feature):
    loc = feature.get("location") or {}
    st = loc.get("start") or {}
    v = st.get("value")
    return v if isinstance(v, int) else 0


def _feature_table(features):
    rows = []
    for f in features:
        rows.append(
            (
                f.get("type"),
                _sort_value(f),
                f"| {f.get('type')} | {_position(f)} | {_description_cell(f)} | {f.get('featureId') or '-'} | {_evidence_cell(f)} |",
            )
        )
    rows.sort(key=lambda r: (r[0], r[1]))
    out = [
        "| Type | Position | Description | Feature ID | Evidence |",
        "| --- | --- | --- | --- | --- |",
    ]
    for _, _, line in rows:
        out.append(line)
    return "\n".join(out)


def _subsection_text(title, comments):
    blocks = []
    for c in comments:
        mol = c.get("molecule")
        for t in c.get("texts") or []:
            value = t.get("value")
            if value is None:
                continue
            prefix = f"**[{mol}]** " if mol else ""
            blocks.append(f"{prefix}{value}")
    if not blocks:
        return None
    return f"**{title}**\n\n" + "\n\n".join(blocks)


def _inline_label(label, comments):
    blocks = []
    for c in comments:
        for t in c.get("texts") or []:
            value = t.get("value")
            if value is None:
                continue
            blocks.append(f"**{label}:** {value}")
    return "\n\n".join(blocks) if blocks else None


def _mass_spectrometry_block(comments):
    lines = []
    for c in comments:
        mol = c.get("molecule")
        fragments = []
        mw = c.get("molWeight")
        if mw is not None:
            frag = f"Molecular weight: {mw} Da"
            if c.get("molWeightError") is not None:
                frag += f" (±{c['molWeightError']} Da)"
            fragments.append(frag)
        if c.get("method"):
            fragments.append(f"method: {c['method']}")
        if fragments:
            line = "- " + ", ".join(fragments)
        else:
            line = "- Mass spectrometry"
        if mol:
            line += f" ({mol})"
        lines.append(line)
        for t in (c.get("note") or {}).get("texts") or []:
            if t.get("value") is not None:
                lines.append(f"Note: {t['value']}")
    if not lines:
        return None
    return "**Mass spectrometry**\n\n" + "\n".join(lines)


def _joined_texts(node):
    return " ".join(t.get("value") for t in (node or {}).get("texts") or [] if t.get("value"))


def _biophysicochemical_block(comments):
    lines = []
    for c in comments:
        kp = c.get("kineticParameters") or {}
        for m in kp.get("michaelisConstants") or []:
            line = "- Km"
            if m.get("constant") is not None:
                line += f": {m['constant']}"
                if m.get("unit"):
                    line += f" {m['unit']}"
            if m.get("substrate"):
                line += f" ({m['substrate']})"
            lines.append(line)
        for v in kp.get("maximumVelocities") or []:
            line = "- Vmax"
            if v.get("velocity") is not None:
                line += f": {v['velocity']}"
                if v.get("unit"):
                    line += f" {v['unit']}"
            if v.get("enzyme"):
                line += f" ({v['enzyme']})"
            lines.append(line)
        absorption = c.get("absorption") or {}
        if absorption:
            a_line = "- Absorption max"
            if absorption.get("max") is not None:
                a_line += f": {absorption['max']}"
            absorbed = [t.get("value") for t in absorption.get("texts") or [] if t.get("value")]
            if absorbed:
                joined = " ".join(absorbed)
                a_line += f" {joined}" if ":" in a_line else f": {joined}"
            lines.append(a_line)
        ph = _joined_texts(c.get("phDependence"))
        if ph:
            lines.append(f"- pH dependence: {ph}")
        redox = _joined_texts(c.get("redoxPotential"))
        if redox:
            lines.append(f"- Redox potential: {redox}")
        temp = _joined_texts(c.get("temperatureDependence"))
        if temp:
            lines.append(f"- Temperature dependence: {temp}")
    if not lines:
        return None
    return "**Biophysicochemical properties**\n\n" + "\n".join(lines)


def _rna_editing_block(comments):
    lines = []
    for c in comments:
        positions = [str(p.get("position")) for p in c.get("positions") or [] if p.get("position") is not None]
        loc = c.get("locationType")
        if positions:
            line = "- Positions: " + ", ".join(positions)
            if loc:
                line += f" (location: {loc})"
            lines.append(line)
        elif loc:
            lines.append(f"- Positions (location: {loc})")
        else:
            lines.append("- Positions")
        for t in (c.get("note") or {}).get("texts") or []:
            if t.get("value") is not None:
                lines.append(f"Note: {t['value']}")
    if not lines:
        return None
    return "**RNA editing**\n\n" + "\n".join(lines)


def _sequence_caution_block(comments):
    lines = []
    for c in comments:
        line = "- " + str(c.get("sequenceCautionType") or "")
        if c.get("sequence"):
            line += f" (sequence: {c['sequence']})"
        lines.append(line)
        for t in (c.get("note") or {}).get("texts") or []:
            if t.get("value") is not None:
                lines.append(f"Note: {t['value']}")
    if not lines:
        return None
    return "**Sequence caution**\n\n" + "\n".join(lines)


def _unknown_topic_block(topic, comments):
    title = topic.title()
    if any(c.get("texts") for c in comments):
        return _subsection_text(title, comments)
    lines = []
    for c in comments:
        for k, v in c.items():
            if k == "commentType":
                continue
            lines.append(f"- {k}: {json.dumps(v, ensure_ascii=False)}")
    if not lines:
        return None
    return f"**{title}**\n\n" + "\n".join(lines)


def _title_block(data):
    name = _name(data) or data.get("primaryAccession") or ""
    lines = [f"# {name}", "", "| Field | Value |", "| --- | --- |"]
    rows = []
    acc = data.get("primaryAccession")
    if acc:
        rows.append(("Accession", acc))
    secondary = data.get("secondaryAccessions") or []
    if secondary:
        rows.append(("Secondary accessions", ", ".join(str(x) for x in secondary)))
    if data.get("uniProtkbId"):
        rows.append(("Entry name", data["uniProtkbId"]))
    status = _status_label(data)
    if status:
        rows.append(("Status", status))
    org = data.get("organism") or {}
    if org.get("scientificName"):
        label = org["scientificName"]
        if org.get("commonName"):
            label += f" ({org['commonName']})"
        label += f" (taxon: {org.get('taxonId')})"
        rows.append(("Organism", label))
    gene_parts = []
    for g in data.get("genes") or []:
        gn = (g.get("geneName") or {}).get("value")
        syns = [s.get("value") for s in g.get("synonyms") or [] if s.get("value")]
        part = gn or ""
        if syns:
            part += f" (synonyms: {', '.join(syns)})"
        if part:
            gene_parts.append(part)
    if gene_parts:
        rows.append(("Genes", "; ".join(gene_parts)))
    if data.get("proteinExistence"):
        rows.append(("Protein existence", data["proteinExistence"]))
    if data.get("annotationScore") is not None:
        rows.append(("Annotation score", str(data["annotationScore"])))
    for k, v in rows:
        lines.append(f"| {k} | {v} |")
    return "\n".join(lines)


def _section_function(data):
    comments = data.get("comments") or []
    parts = []
    fn = _subsection_text("Function", [c for c in comments if c.get("commentType") == "FUNCTION"])
    if fn:
        parts.append(fn)
    catalytic = [c for c in comments if c.get("commentType") == "CATALYTIC ACTIVITY"]
    if catalytic:
        lines = []
        for c in catalytic:
            reaction = c.get("reaction")
            if not reaction:
                continue
            line = f"- {reaction.get('name')}"
            if reaction.get("ecNumber"):
                line += f" (EC:{reaction['ecNumber']})"
            for cr in reaction.get("reactionCrossReferences") or []:
                if cr.get("database") == "Rhea":
                    line += f" [Rhea:{cr.get('id')}]"
            lines.append(line)
        if lines:
            parts.append("**Catalytic activity**\n\n" + "\n".join(lines))
    cofactor = [c for c in comments if c.get("commentType") == "COFACTOR"]
    if cofactor:
        lines = []
        notes = []
        for c in cofactor:
            for cf in c.get("cofactors") or []:
                line = f"- {cf.get('name')}"
                xr = cf.get("cofactorCrossReference")
                if xr:
                    line += f" ({xr.get('database')}:{xr.get('id')})"
                lines.append(line)
            for t in (c.get("note") or {}).get("texts") or []:
                if t.get("value") is not None:
                    notes.append(f"Note: {t['value']}")
        block = ["**Cofactor**", "\n".join(lines)]
        if notes:
            block.append("\n".join(notes))
        parts.append("\n\n".join(block))
    ar = _subsection_text(
        "Activity regulation", [c for c in comments if c.get("commentType") == "ACTIVITY REGULATION"]
    )
    if ar:
        parts.append(ar)
    pw = _subsection_text("Pathway", [c for c in comments if c.get("commentType") == "PATHWAY"])
    if pw:
        parts.append(pw)
    bc = _biophysicochemical_block(
        [c for c in comments if c.get("commentType") == "BIOPHYSICOCHEMICAL PROPERTIES"]
    )
    if bc:
        parts.append(bc)
    sites = [f for f in data.get("features") or [] if f.get("type") in _SITES]
    if sites:
        parts.append("**Sites**\n\n" + _feature_table(sites))
    if not parts:
        return None
    return "## Function\n\n" + "\n\n".join(parts)


def _section_names(data):
    lines = []
    pd = data.get("proteinDescription") or {}
    rec = pd.get("recommendedName")
    if rec:
        name = (rec.get("fullName") or {}).get("value")
        bits = []
        if name:
            bits.append(name)
        short = [s.get("value") for s in rec.get("shortNames") or [] if s.get("value")]
        if short:
            bits.append(f"({'; '.join(short)})")
        if rec.get("ecNumber"):
            bits.append(f"(EC:{rec['ecNumber']})")
        if bits:
            lines.append("**Recommended name:** " + " ".join(bits))
    alt = []
    for a in pd.get("alternativeNames") or []:
        v = (a.get("fullName") or {}).get("value")
        if v:
            alt.append(v)
    if alt:
        lines.append("**Alternative names:** " + "; ".join(alt))
    orf = [o.get("value") for o in pd.get("orfNames") or [] if o.get("value")]
    if orf:
        lines.append("**ORF names:** " + "; ".join(orf))
    sub = []
    for s in pd.get("submittedNames") or []:
        v = (s.get("fullName") or {}).get("value")
        if v:
            sub.append(v)
    if sub:
        lines.append("**Submitted names:** " + "; ".join(sub))
    gene_parts = []
    for g in data.get("genes") or []:
        gn = (g.get("geneName") or {}).get("value")
        syns = [s.get("value") for s in g.get("synonyms") or [] if s.get("value")]
        part = gn or ""
        if syns:
            part += f" (synonyms: {', '.join(syns)})"
        if part:
            gene_parts.append(part)
    if gene_parts:
        lines.append("**Gene names:** " + "; ".join(gene_parts))
    org = data.get("organism") or {}
    if org.get("scientificName"):
        label = org["scientificName"]
        if org.get("commonName"):
            label += f" ({org['commonName']})"
        lines.append("**Organism:** " + label)
    lineage = org.get("lineage") or []
    if lineage:
        lines.append("**Lineage:** " + " > ".join(str(x) for x in lineage))
    if org.get("taxonId") is not None:
        lines.append("**Taxon ID:** " + str(org["taxonId"]))
    if not lines:
        return None
    return "## Names & Taxonomy\n\n" + "\n".join(lines)


def _section_subcellular(data):
    comments = [c for c in data.get("comments") or [] if c.get("commentType") == "SUBCELLULAR LOCATION"]
    if not comments:
        return None
    blocks = []
    for c in comments:
        lines = []
        for el in c.get("subcellularLocations") or []:
            bits = []
            loc = el.get("location") or {}
            if loc.get("value"):
                bits.append(loc["value"])
            topology = el.get("topology") or {}
            if topology.get("value"):
                bits.append(topology["value"])
            orientation = el.get("orientation") or {}
            if orientation.get("value"):
                bits.append(orientation["value"])
            if bits:
                lines.append("- " + "; ".join(bits))
        for t in (c.get("note") or {}).get("texts") or []:
            if t.get("value") is not None:
                lines.append("Note: " + t["value"])
        if lines:
            blocks.append("\n".join(lines))
    return "## Subcellular location\n\n" + "\n\n".join(blocks)


def _section_ptm(data):
    comments = data.get("comments") or []
    parts = []
    ptm = _subsection_text("PTM", [c for c in comments if c.get("commentType") == "PTM"])
    if ptm:
        parts.append(ptm)
    ms = _mass_spectrometry_block([c for c in comments if c.get("commentType") == "MASS SPECTROMETRY"])
    if ms:
        parts.append(ms)
    feats = [f for f in data.get("features") or [] if f.get("type") in _PTM_FEATURES]
    if feats:
        parts.append(_feature_table(feats))
    if not parts:
        return None
    return "## PTM/Processing\n\n" + "\n\n".join(parts)


def _section_expression(data):
    comments = data.get("comments") or []
    parts = []
    ts = _inline_label(
        "Tissue specificity",
        [c for c in comments if c.get("commentType") == "TISSUE SPECIFICITY"],
    )
    if ts:
        parts.append(ts)
    ind = _inline_label(
        "Induction",
        [c for c in comments if c.get("commentType") == "INDUCTION"],
    )
    if ind:
        parts.append(ind)
    dev = _subsection_text(
        "Developmental stage",
        [c for c in comments if c.get("commentType") == "DEVELOPMENTAL STAGE"],
    )
    if dev:
        parts.append(dev)
    if not parts:
        return None
    return "## Expression\n\n" + "\n\n".join(parts)


def _section_interaction(data):
    parts = []
    subunit = _subsection_text(
        "Subunit", [c for c in data.get("comments") or [] if c.get("commentType") == "SUBUNIT"]
    )
    if subunit:
        parts.append(subunit)
    interactions = [c for c in data.get("comments") or [] if c.get("commentType") == "INTERACTION"]
    if interactions:
        rows = []
        for c in interactions:
            for it in c.get("interactions") or []:
                two = it.get("interactantTwo") or {}
                acc = two.get("uniProtKBAccession") or "-"
                gene = two.get("geneName") or "-"
                intact = two.get("intActId") or "-"
                count = it.get("numberOfExperiments")
                if count is None:
                    count = "-"
                diff = "yes" if it.get("organismDiffer") else "no"
                rows.append(f"| {acc} | {gene} | {intact} | {count} | {diff} |")
        block = [
            "**Binary interactions**",
            "",
            "| Interactor | Gene | IntAct ID | Experiments | Organism differs |",
            "| --- | --- | --- | --- | --- |",
        ]
        block.extend(rows)
        parts.append("\n".join(block))
    if not parts:
        return None
    return "## Interaction\n\n" + "\n\n".join(parts)


def _section_structure(data):
    feats = [f for f in data.get("features") or [] if f.get("type") in _STRUCTURE_FEATURES]
    if not feats:
        return None
    return "## Structure\n\n" + _feature_table(feats)


def _section_family(data):
    comments = data.get("comments") or []
    parts = []
    dom = _subsection_text("Domain", [c for c in comments if c.get("commentType") == "DOMAIN"])
    if dom:
        parts.append(dom)
    sim = _subsection_text("Similarity", [c for c in comments if c.get("commentType") == "SIMILARITY"])
    if sim:
        parts.append(sim)
    feats = [f for f in data.get("features") or [] if f.get("type") in _FAMILY_FEATURES]
    if feats:
        parts.append(_feature_table(feats))
    if not parts:
        return None
    return "## Family & Domains\n\n" + "\n\n".join(parts)


def _diseases_block(data):
    comments = data.get("comments") or []
    disease_comments = [c for c in comments if c.get("commentType") == "DISEASE"]
    if not disease_comments:
        return None
    blocks = []
    for c in disease_comments:
        db = _disease_block(c)
        if db:
            blocks.append(db)
        else:
            for t in (c.get("note") or {}).get("texts") or []:
                if t.get("value") is not None:
                    blocks.append("Note: " + t["value"])
    if not blocks:
        return None
    return "**Diseases**\n\n" + "\n\n".join(blocks)


def _disease_block(comment):
    d = comment.get("disease")
    if not d:
        return None
    head = f"**{d.get('diseaseId')}"
    tokens = []
    if d.get("acronym"):
        tokens.append(d["acronym"])
    if d.get("diseaseAccession"):
        tokens.append(d["diseaseAccession"])
    if tokens:
        head += " (" + ", ".join(tokens) + ")"
    head += "**"
    xr = d.get("diseaseCrossReference")
    if xr:
        head += f" [{xr.get('database')}:{xr.get('id')}]"
    block = [head]
    if d.get("description"):
        block.append(d["description"])
    for t in (comment.get("note") or {}).get("texts") or []:
        if t.get("value") is not None:
            block.append("Note: " + t["value"])
    return "\n\n".join(block)


def _section_pathology(data):
    comments = data.get("comments") or []
    parts = []
    disease = _diseases_block(data)
    if disease:
        parts.append(disease)
    disp = _subsection_text(
        "Disruption phenotype",
        [c for c in comments if c.get("commentType") == "DISRUPTION PHENOTYPE"],
    )
    if disp:
        parts.append(disp)
    poly = _subsection_text(
        "Polymorphism",
        [c for c in comments if c.get("commentType") == "POLYMORPHISM"],
    )
    if poly:
        parts.append(poly)
    feats = [f for f in data.get("features") or [] if f.get("type") in _PATHOLOGY_FEATURES]
    if feats:
        parts.append(_feature_table(feats))
    if not parts:
        return None
    return "## Pathology\n\n" + "\n\n".join(parts)


def _section_misc(data):
    comments = data.get("comments") or []
    parts = []
    misc_blocks = []
    for c in comments:
        if c.get("commentType") != "MISCELLANEOUS":
            continue
        mol = c.get("molecule")
        for t in c.get("texts") or []:
            value = t.get("value")
            if value is None:
                continue
            prefix = f"**[{mol}]** " if mol else ""
            misc_blocks.append(f"{prefix}{value}")
    if misc_blocks:
        parts.append("\n\n".join(misc_blocks))
    caution_blocks = []
    for c in comments:
        if c.get("commentType") != "CAUTION":
            continue
        for t in c.get("texts") or []:
            if t.get("value") is not None:
                caution_blocks.append(t["value"])
    if caution_blocks:
        parts.append("**Caution**\n\n" + "\n\n".join(caution_blocks))
    for topic in ("ALLERGEN", "BIOTECHNOLOGY", "PHARMACEUTICAL", "TOXIC DOSE"):
        block = _subsection_text(
            _COMMENT_LABELS[topic], [c for c in comments if c.get("commentType") == topic]
        )
        if block:
            parts.append(block)
    unknown_groups = {}
    for c in comments:
        ct = c.get("commentType")
        if ct and ct not in _KNOWN_COMMENT_TOPICS:
            unknown_groups.setdefault(ct, []).append(c)
    for topic, items in unknown_groups.items():
        block = _unknown_topic_block(topic, items)
        if block:
            parts.append(block)
    web = [c for c in comments if c.get("commentType") == "WEB RESOURCE"]
    if web:
        lines = []
        for c in web:
            if c.get("resourceName") and c.get("resourceUrl"):
                lines.append(f"- [{c['resourceName']}]({c['resourceUrl']})")
        if lines:
            parts.append("**Web resources**\n\n" + "\n".join(lines))
    if not parts:
        return None
    return "## Miscellaneous\n\n" + "\n\n".join(parts)


def _section_other(data):
    feats = [
        f
        for f in data.get("features") or []
        if f.get("type") not in _KNOWN_FEATURES and f.get("type") is not None
    ]
    if not feats:
        return None
    return "## Other features\n\n" + _feature_table(feats)


def _sequence_header(data):
    seq = data.get("sequence") or {}
    bits = []
    if seq.get("length") is not None:
        bits.append(f"Length: {seq['length']} aa")
    if seq.get("molWeight") is not None:
        bits.append(f"Mass: {seq['molWeight']} Da")
    if seq.get("crc64"):
        bits.append(f"CRC64: {seq['crc64']}")
    return " | ".join(bits) if bits else None


def _isoform_parts(data):
    out = []
    for c in data.get("comments") or []:
        if c.get("commentType") != "ALTERNATIVE PRODUCTS":
            continue
        blocks = []
        events = c.get("events") or []
        if events:
            blocks.append("Events: " + "; ".join(str(e) for e in events))
        isoforms = c.get("isoforms") or []
        if isoforms:
            rows = []
            for iso in isoforms:
                name = (iso.get("name") or {}).get("value") or "-"
                iso_ids = ", ".join(str(i) for i in iso.get("isoformIds") or []) or "-"
                syns = [s.get("value") for s in iso.get("synonyms") or [] if s.get("value")]
                syn_cell = ", ".join(syns) if syns else "-"
                status = iso.get("isoformSequenceStatus") or "-"
                seq_ids = ", ".join(str(s) for s in iso.get("sequenceIds") or []) or "-"
                rows.append(f"| {name} | {iso_ids} | {syn_cell} | {status} | {seq_ids} |")
            table = (
                "**Isoforms**\n\n"
                + "| Name | Isoform ID(s) | Synonyms | Sequence status | Sequence features |\n"
                + "| --- | --- | --- | --- | --- |\n"
                + "\n".join(rows)
            )
            blocks.append(table)
        if blocks:
            out.append("\n\n".join(blocks))
    return out


def _section_sequence(data):
    seq = data.get("sequence") or {}
    comments = data.get("comments") or []
    parts = []
    header = _sequence_header(data)
    if header:
        parts.append(header)
    parts.extend(_isoform_parts(data))
    feats = [f for f in data.get("features") or [] if f.get("type") in _SEQ_FEATURES]
    if feats:
        parts.append(_feature_table(feats))
    rna = _rna_editing_block([c for c in comments if c.get("commentType") == "RNA EDITING"])
    if rna:
        parts.append(rna)
    sc = _sequence_caution_block([c for c in comments if c.get("commentType") == "SEQUENCE CAUTION"])
    if sc:
        parts.append(sc)
    seq_value = seq.get("value")
    if seq_value:
        wrapped = "\n".join(seq_value[i : i + 60] for i in range(0, len(seq_value), 60))
        parts.append("```\n" + wrapped + "\n```")
    if not parts:
        return None
    return "## Sequence\n\n" + "\n\n".join(parts)


def _section_keywords(data):
    groups = {}
    for k in data.get("keywords") or []:
        cat = k.get("category")
        name = k.get("name")
        if not cat or not name:
            continue
        groups.setdefault(cat, []).append(name)
    if not groups:
        return None
    lines = []
    for cat, names in groups.items():
        lines.append(f"**{cat}:** " + ", ".join(names))
    return "## Keywords\n\n" + "\n".join(lines)


def _section_publications(data):
    refs = data.get("references") or []
    total = 0
    blocks = []
    for r in refs:
        citation = r.get("citation") or {}
        title = citation.get("title") or "(no title)"
        lines = [f"**{r.get('referenceNumber')}. {title}**"]
        authors = citation.get("authors") or []
        if authors:
            lines.append(", ".join(str(a) for a in authors))
        journal = citation.get("journal") or citation.get("submissionDatabase")
        volume = citation.get("volume")
        first = citation.get("firstPage")
        last = citation.get("lastPage")
        date = citation.get("publicationDate")
        pub = ""
        if journal:
            pub += journal
        if first is not None and last is not None:
            prefix = f"{volume}:" if volume else ""
            pub += f" {prefix}{first}-{last}"
        if date:
            pub += f" ({date})."
        pubmed = None
        doi = None
        for x in citation.get("citationCrossReferences") or []:
            if x.get("database") == "PubMed":
                pubmed = x.get("id")
            elif x.get("database") == "DOI":
                doi = x.get("id")
        if pubmed:
            pub += f" PubMed:{pubmed}"
        if doi:
            pub += f" DOI:{doi}"
        if pub:
            lines.append(pub)
        positions = r.get("referencePositions") or []
        if positions:
            lines.append("Scope: " + "; ".join(str(p) for p in positions))
        blocks.append("\n\n".join(lines))
        total += 1
    if not blocks:
        return None
    return "## Publications\n\n" + "\n\n".join(blocks)


def _section_xrefs(data):
    groups = {}
    for x in data.get("uniProtKBCrossReferences") or []:
        db = x.get("database")
        if not db:
            continue
        groups.setdefault(db, []).append(x)
    if not groups:
        return None
    outs = []
    for db, items in groups.items():
        lines = [f"### {db}"]
        for x in items:
            line = f"- {x.get('id') or '?'}"
            props = []
            for p in x.get("properties") or []:
                if p.get("value") == "-":
                    continue
                if p.get("key") is not None and p.get("value") is not None:
                    props.append(f"{p['key']}={p['value']}")
            if props:
                line += "; " + "; ".join(props)
            if x.get("isoformId"):
                line += f" (isoform {x['isoformId']})"
            lines.append(line)
        outs.append("\n".join(lines))
    return "## Cross-references\n\n" + "\n\n".join(outs)


def _section_entry_info(data):
    lines = []
    if data.get("uniProtkbId"):
        lines.append(f"- **Entry name:** {data['uniProtkbId']}")
    if data.get("primaryAccession"):
        lines.append(f"- **Accession:** {data['primaryAccession']}")
    secondary = data.get("secondaryAccessions") or []
    if secondary:
        lines.append("- **Secondary accessions:** " + ", ".join(str(x) for x in secondary))
    status = _status_label(data)
    if status:
        lines.append(f"- **Status:** {status}")
    audit = data.get("entryAudit") or {}
    if audit.get("firstPublicDate"):
        lines.append(f"- **First public:** {audit['firstPublicDate']}")
    if audit.get("lastAnnotationUpdateDate"):
        lines.append(f"- **Last annotation update:** {audit['lastAnnotationUpdateDate']}")
    if audit.get("lastSequenceUpdateDate"):
        lines.append(f"- **Last sequence update:** {audit['lastSequenceUpdateDate']}")
    if audit.get("entryVersion") is not None:
        lines.append(f"- **Entry version:** {audit['entryVersion']}")
    if audit.get("sequenceVersion") is not None:
        lines.append(f"- **Sequence version:** {audit['sequenceVersion']}")
    if data.get("proteinExistence"):
        lines.append(f"- **Protein existence:** {data['proteinExistence']}")
    if not lines:
        return None
    return "## Entry information\n\n" + "\n".join(lines)


_SECTIONS = [
    _section_function,
    _section_names,
    _section_subcellular,
    _section_ptm,
    _section_expression,
    _section_interaction,
    _section_structure,
    _section_family,
    _section_pathology,
    _section_misc,
    _section_other,
    _section_sequence,
    _section_keywords,
    _section_publications,
    _section_xrefs,
    _section_entry_info,
]


def render_markdown(data):
    parts = [_title_block(data)]
    for fn in _SECTIONS:
        section = fn(data)
        if section:
            parts.append(section)
    return "\n\n".join(parts) + "\n"


def render_fasta(data):
    entry_type = data.get("entryType") or ""
    prefix = "sp" if "reviewed (Swiss-Prot)" in entry_type else "tr"
    acc = data.get("primaryAccession") or "?"
    entry_name = data.get("uniProtkbId") or ""
    name = _name(data) or ""
    org = data.get("organism") or {}
    genes = data.get("genes") or []
    gene = None
    if genes:
        gene = (genes[0].get("geneName") or {}).get("value")
    pe = None
    if data.get("proteinExistence"):
        pe = str(data["proteinExistence"]).split(":")[0].strip()
    sv = None
    audit = data.get("entryAudit") or {}
    if audit.get("sequenceVersion") is not None:
        sv = str(audit["sequenceVersion"])
    header = f">{prefix}|{acc}|{entry_name}"
    if name:
        header += " " + name
    if org.get("scientificName"):
        header += f" OS={org['scientificName']}"
    if org.get("taxonId") is not None:
        header += f" OX={org['taxonId']}"
    if gene:
        header += f" GN={gene}"
    if pe:
        header += f" PE={pe}"
    if sv:
        header += f" SV={sv}"
    seq = (data.get("sequence") or {}).get("value") or ""
    wrapped = "\n".join(seq[i : i + 60] for i in range(0, len(seq), 60))
    if wrapped:
        return header + "\n" + wrapped + "\n"
    return header + "\n"


def build_summary(data):
    entry_type = data.get("entryType") or ""
    gene_names = []
    for g in data.get("genes") or []:
        gn = (g.get("geneName") or {}).get("value")
        if gn:
            gene_names.append(gn)
        for s in g.get("synonyms") or []:
            if s.get("value"):
                gene_names.append(s["value"])
    function = ""
    for c in data.get("comments") or []:
        if c.get("commentType") == "FUNCTION":
            texts = c.get("texts") or []
            if texts and texts[0].get("value"):
                function = texts[0]["value"]
            break
    diseases = []
    locations = []
    n_isoforms = 0
    for c in data.get("comments") or []:
        comment_type = c.get("commentType")
        if comment_type == "DISEASE":
            d = c.get("disease")
            if d and d.get("diseaseId"):
                diseases.append(d["diseaseId"])
        elif comment_type == "SUBCELLULAR LOCATION":
            for sub in c.get("subcellularLocations") or []:
                loc = (sub.get("location") or {}).get("value")
                if loc and loc not in locations:
                    locations.append(loc)
        elif comment_type == "ALTERNATIVE PRODUCTS":
            n_isoforms += len(c.get("isoforms") or [])
    keywords = [k.get("name") for k in data.get("keywords") or [] if k.get("name")]
    seq = data.get("sequence") or {}
    return {
        "accession": data.get("primaryAccession"),
        "entry_name": data.get("uniProtkbId"),
        "reviewed": "reviewed (Swiss-Prot)" in entry_type,
        "recommended_name": _name(data),
        "organism": (data.get("organism") or {}).get("scientificName"),
        "taxon_id": (data.get("organism") or {}).get("taxonId"),
        "gene_names": gene_names,
        "sequence_length": seq.get("length"),
        "mol_weight": seq.get("molWeight"),
        "function": function[:400],
        "keywords": keywords,
        "diseases": diseases,
        "subcellular_locations": locations,
        "number_of_publications": len(data.get("references") or []),
        "number_of_isoforms": n_isoforms,
    }


def _comments_of(data, comment_type):
    return [c for c in data.get("comments") or [] if c.get("commentType") == comment_type]


def _text_items(comment):
    mol = comment.get("molecule")
    return [
        {"value": t.get("value"), "molecule": mol}
        for t in comment.get("texts") or []
        if t.get("value") is not None
    ]


def _comment_texts(data, comment_type):
    out = []
    for c in _comments_of(data, comment_type):
        out.extend(_text_items(c))
    return out


def _standard_feature(feature):
    loc = feature.get("location") or {}
    alt = feature.get("alternativeSequence") or {}
    ligand = feature.get("ligand")
    return {
        "type": feature.get("type"),
        "start": (loc.get("start") or {}).get("value"),
        "end": (loc.get("end") or {}).get("value"),
        "position": _position(feature),
        "description": feature.get("description") or "",
        "feature_id": feature.get("featureId"),
        "evidences": _evidence_parts(feature),
        "original": alt.get("originalSequence"),
        "alternatives": [str(a) for a in alt.get("alternativeSequences") or []] or None,
        "ligand": {"name": ligand.get("name"), "id": ligand.get("id")} if ligand else None,
    }


def _feature_list(data, feature_types):
    return [_standard_feature(f) for f in data.get("features") or [] if f.get("type") in feature_types]


def _gene_names(data):
    out = []
    for g in data.get("genes") or []:
        out.append(
            {
                "name": (g.get("geneName") or {}).get("value"),
                "synonyms": [s.get("value") for s in g.get("synonyms") or [] if s.get("value")],
            }
        )
    return out


def _joined_note(comment):
    return _joined_texts(comment.get("note")) or None


def _misc_section(comment_type):
    if comment_type == "MISCELLANEOUS":
        return "Miscellaneous"
    if comment_type == "CAUTION":
        return "Caution"
    if comment_type in ("ALLERGEN", "BIOTECHNOLOGY", "PHARMACEUTICAL", "TOXIC DOSE"):
        return _COMMENT_LABELS[comment_type]
    if comment_type and comment_type not in _KNOWN_COMMENT_TOPICS:
        return comment_type.title()
    return None


def extract_overview(data):
    org = data.get("organism") or {}
    return {
        "accession": data.get("primaryAccession"),
        "secondary_accessions": data.get("secondaryAccessions") or [],
        "entry_name": data.get("uniProtkbId"),
        "status": _status_label(data),
        "organism": org.get("scientificName"),
        "common_name": org.get("commonName"),
        "taxon_id": org.get("taxonId"),
        "genes": _gene_names(data),
        "protein_existence": data.get("proteinExistence"),
        "annotation_score": data.get("annotationScore"),
    }


def extract_names(data):
    pd = data.get("proteinDescription") or {}
    rec = pd.get("recommendedName") or {}
    ec_numbers = []
    if rec.get("ecNumber"):
        ec_numbers.append(rec["ecNumber"])
    ec_numbers.extend(rec.get("ecNumbers") or [])
    org = data.get("organism") or {}
    return {
        "recommended_name": (rec.get("fullName") or {}).get("value"),
        "short_names": [s.get("value") for s in rec.get("shortNames") or [] if s.get("value")],
        "ec_numbers": ec_numbers,
        "alternative_names": [
            (a.get("fullName") or {}).get("value")
            for a in pd.get("alternativeNames") or []
            if (a.get("fullName") or {}).get("value")
        ],
        "orf_names": [o.get("value") for o in pd.get("orfNames") or [] if o.get("value")],
        "submitted_names": [
            (s.get("fullName") or {}).get("value")
            for s in pd.get("submittedNames") or []
            if (s.get("fullName") or {}).get("value")
        ],
        "genes": _gene_names(data),
        "organism": org.get("scientificName"),
        "common_name": org.get("commonName"),
        "lineage": org.get("lineage") or [],
        "taxon_id": org.get("taxonId"),
    }


def extract_function(data):
    catalytic = []
    for c in _comments_of(data, "CATALYTIC ACTIVITY"):
        reaction = c.get("reaction") or {}
        catalytic.append(
            {
                "name": reaction.get("name"),
                "ec": reaction.get("ecNumber"),
                "rhea": [
                    cr.get("id")
                    for cr in reaction.get("reactionCrossReferences") or []
                    if cr.get("database") == "Rhea"
                ],
            }
        )
    cofactors = []
    cofactor_notes = []
    for c in _comments_of(data, "COFACTOR"):
        for cf in c.get("cofactors") or []:
            xr = cf.get("cofactorCrossReference") or {}
            cofactors.append({"name": cf.get("name"), "database": xr.get("database"), "id": xr.get("id")})
        for t in (c.get("note") or {}).get("texts") or []:
            if t.get("value") is not None:
                cofactor_notes.append(t["value"])
    biophysicochemical = None
    bio_comments = _comments_of(data, "BIOPHYSICOCHEMICAL PROPERTIES")
    if bio_comments:
        km = []
        vmax = []
        absorption = None
        ph_dependence = []
        redox_potential = []
        temperature_dependence = []
        for c in bio_comments:
            kp = c.get("kineticParameters") or {}
            for m in kp.get("michaelisConstants") or []:
                km.append({"value": m.get("constant"), "unit": m.get("unit"), "substrate": m.get("substrate")})
            for v in kp.get("maximumVelocities") or []:
                vmax.append({"value": v.get("velocity"), "unit": v.get("unit"), "enzyme": v.get("enzyme")})
            ab = c.get("absorption") or {}
            if ab:
                absorption = {
                    "max": ab.get("max"),
                    "texts": [t.get("value") for t in ab.get("texts") or [] if t.get("value")],
                }
            ph = _joined_texts(c.get("phDependence"))
            if ph:
                ph_dependence.append(ph)
            redox = _joined_texts(c.get("redoxPotential"))
            if redox:
                redox_potential.append(redox)
            temp = _joined_texts(c.get("temperatureDependence"))
            if temp:
                temperature_dependence.append(temp)
        biophysicochemical = {
            "km": km,
            "vmax": vmax,
            "absorption": absorption,
            "ph_dependence": ph_dependence,
            "redox_potential": redox_potential,
            "temperature_dependence": temperature_dependence,
        }
    return {
        "texts": _comment_texts(data, "FUNCTION"),
        "activity_regulation": _comment_texts(data, "ACTIVITY REGULATION"),
        "pathway": _comment_texts(data, "PATHWAY"),
        "catalytic_activity": catalytic,
        "cofactors": cofactors,
        "cofactor_notes": cofactor_notes,
        "biophysicochemical": biophysicochemical,
        "sites": _feature_list(data, _SITES),
    }


def extract_subcellular_location(data):
    locations = []
    notes = []
    for c in _comments_of(data, "SUBCELLULAR LOCATION"):
        for el in c.get("subcellularLocations") or []:
            bits = []
            loc = el.get("location") or {}
            if loc.get("value"):
                bits.append(loc["value"])
            topology = el.get("topology") or {}
            if topology.get("value"):
                bits.append(topology["value"])
            orientation = el.get("orientation") or {}
            if orientation.get("value"):
                bits.append(orientation["value"])
            if bits:
                locations.append("; ".join(bits))
        for t in (c.get("note") or {}).get("texts") or []:
            if t.get("value") is not None:
                notes.append(t["value"])
    return {"locations": locations, "notes": notes}


def extract_ptm(data):
    mass_spectrometry = []
    for c in _comments_of(data, "MASS SPECTROMETRY"):
        mass_spectrometry.append(
            {
                "mol_weight": c.get("molWeight"),
                "mol_weight_error": c.get("molWeightError"),
                "method": c.get("method"),
                "molecule": c.get("molecule"),
                "note": _joined_note(c),
            }
        )
    return {
        "texts": _comment_texts(data, "PTM"),
        "mass_spectrometry": mass_spectrometry,
        "features": _feature_list(data, _PTM_FEATURES),
    }


def extract_expression(data):
    return {
        "tissue_specificity": _comment_texts(data, "TISSUE SPECIFICITY"),
        "induction": _comment_texts(data, "INDUCTION"),
        "developmental_stage": _comment_texts(data, "DEVELOPMENTAL STAGE"),
    }


def extract_interaction(data):
    interactions = []
    for c in _comments_of(data, "INTERACTION"):
        for it in c.get("interactions") or []:
            two = it.get("interactantTwo") or {}
            interactions.append(
                {
                    "interactor": two.get("uniProtKBAccession"),
                    "gene": two.get("geneName"),
                    "intact_id": two.get("intActId"),
                    "experiments": it.get("numberOfExperiments"),
                    "organism_differ": it.get("organismDiffer"),
                }
            )
    return {"subunit": _comment_texts(data, "SUBUNIT"), "interactions": interactions}


def extract_structure(data):
    return {"features": _feature_list(data, _STRUCTURE_FEATURES)}


def extract_domains(data):
    texts = []
    for comment_type, section in (("DOMAIN", "Domain"), ("SIMILARITY", "Similarity")):
        for c in _comments_of(data, comment_type):
            texts.extend(
                {"section": section, "value": t.get("value"), "molecule": c.get("molecule")}
                for t in c.get("texts") or []
                if t.get("value") is not None
            )
    return {"texts": texts, "features": _feature_list(data, _FAMILY_FEATURES)}


def extract_diseases(data):
    diseases = []
    general_notes = []
    for c in _comments_of(data, "DISEASE"):
        d = c.get("disease")
        if not d:
            for t in (c.get("note") or {}).get("texts") or []:
                if t.get("value") is not None:
                    general_notes.append(t["value"])
            continue
        xr = d.get("diseaseCrossReference") or {}
        note_parts = [t["value"] for t in (c.get("note") or {}).get("texts") or [] if t.get("value") is not None]
        diseases.append(
            {
                "name": d.get("diseaseId"),
                "acronym": d.get("acronym"),
                "accession": d.get("diseaseAccession"),
                "description": d.get("description"),
                "mim": xr.get("id"),
                "note": "; ".join(note_parts) if note_parts else None,
            }
        )
    return {"diseases": diseases, "general_notes": general_notes}


def extract_variants(data):
    return {"features": _feature_list(data, _PATHOLOGY_FEATURES)}


def extract_disruption_phenotype(data):
    return {"texts": _comment_texts(data, "DISRUPTION PHENOTYPE")}


def extract_polymorphism(data):
    return {"texts": _comment_texts(data, "POLYMORPHISM")}


def extract_disordered_regions(data):
    features = [
        _standard_feature(f)
        for f in data.get("features") or []
        if f.get("type") == "Region" and "disordered" in (f.get("description") or "").lower()
    ]
    return {"features": features}


def _extract_feature_types(data, feature_types):
    return {"features": _feature_list(data, feature_types)}


def extract_transmembrane(data):
    return _extract_feature_types(data, {"Transmembrane"})


def extract_signal_peptide(data):
    return _extract_feature_types(data, {"Signal"})


def extract_topological_domains(data):
    return _extract_feature_types(data, {"Topological domain"})


def extract_coiled_coil(data):
    return _extract_feature_types(data, {"Coiled coil"})


def extract_compositional_bias(data):
    return _extract_feature_types(data, {"Compositional bias"})


def extract_isoforms(data):
    events = []
    isoforms = []
    for c in _comments_of(data, "ALTERNATIVE PRODUCTS"):
        events.extend(str(e) for e in c.get("events") or [])
        for iso in c.get("isoforms") or []:
            isoforms.append(
                {
                    "name": (iso.get("name") or {}).get("value"),
                    "synonyms": [s.get("value") for s in iso.get("synonyms") or [] if s.get("value")],
                    "isoform_ids": iso.get("isoformIds") or [],
                    "sequence_ids": iso.get("sequenceIds") or [],
                    "sequence_status": iso.get("isoformSequenceStatus"),
                }
            )
    return {"events": events, "isoforms": isoforms}


def extract_sequence(data):
    seq = data.get("sequence") or {}
    rna_editing = []
    for c in _comments_of(data, "RNA EDITING"):
        positions = [str(p.get("position")) for p in c.get("positions") or [] if p.get("position") is not None]
        rna_editing.append({"positions": positions, "location_type": c.get("locationType"), "note": _joined_note(c)})
    sequence_cautions = []
    for c in _comments_of(data, "SEQUENCE CAUTION"):
        sequence_cautions.append(
            {"type": c.get("sequenceCautionType"), "sequence": c.get("sequence"), "note": _joined_note(c)}
        )
    return {
        "length": seq.get("length"),
        "mol_weight": seq.get("molWeight"),
        "crc64": seq.get("crc64"),
        "sequence": seq.get("value"),
        "features": _feature_list(data, _SEQ_FEATURES),
        "rna_editing": rna_editing,
        "sequence_cautions": sequence_cautions,
    }


def extract_keywords(data):
    groups = {}
    order = []
    for k in data.get("keywords") or []:
        cat = k.get("category")
        name = k.get("name")
        if not cat or not name:
            continue
        if cat not in groups:
            groups[cat] = []
            order.append(cat)
        groups[cat].append(name)
    return {"groups": [{"category": cat, "names": groups[cat]} for cat in order]}


def extract_publications(data):
    references = []
    for r in data.get("references") or []:
        citation = r.get("citation") or {}
        pubmed = None
        doi = None
        for x in citation.get("citationCrossReferences") or []:
            if x.get("database") == "PubMed":
                pubmed = x.get("id")
            elif x.get("database") == "DOI":
                doi = x.get("id")
        references.append(
            {
                "number": r.get("referenceNumber"),
                "title": citation.get("title"),
                "citation_type": citation.get("citationType"),
                "authors": [str(a) for a in citation.get("authors") or []],
                "journal": citation.get("journal") or citation.get("submissionDatabase"),
                "volume": citation.get("volume"),
                "first_page": citation.get("firstPage"),
                "last_page": citation.get("lastPage"),
                "date": citation.get("publicationDate"),
                "pubmed": pubmed,
                "doi": doi,
                "scope": [str(p) for p in r.get("referencePositions") or []],
            }
        )
    return {"references": references}


def extract_xrefs(data):
    groups = {}
    order = []
    for x in data.get("uniProtKBCrossReferences") or []:
        db = x.get("database")
        if not db:
            continue
        if db not in groups:
            groups[db] = []
            order.append(db)
        props = {}
        for p in x.get("properties") or []:
            key = p.get("key")
            value = p.get("value")
            if key is not None and value is not None and value != "-":
                props[key] = value
        groups[db].append({"id": x.get("id"), "properties": props, "isoform_id": x.get("isoformId")})
    return {"databases": [{"database": db, "entries": groups[db]} for db in order]}


def extract_entry_info(data):
    audit = data.get("entryAudit") or {}
    return {
        "entry_name": data.get("uniProtkbId"),
        "accession": data.get("primaryAccession"),
        "secondary_accessions": data.get("secondaryAccessions") or [],
        "status": _status_label(data),
        "first_public": audit.get("firstPublicDate"),
        "last_annotation_update": audit.get("lastAnnotationUpdateDate"),
        "last_sequence_update": audit.get("lastSequenceUpdateDate"),
        "entry_version": audit.get("entryVersion"),
        "sequence_version": audit.get("sequenceVersion"),
        "protein_existence": data.get("proteinExistence"),
        "annotation_score": data.get("annotationScore"),
    }


def extract_miscellaneous(data):
    texts = []
    for c in data.get("comments") or []:
        section = _misc_section(c.get("commentType"))
        if section is None:
            continue
        for t in c.get("texts") or []:
            if t.get("value") is not None:
                texts.append({"section": section, "value": t["value"], "molecule": c.get("molecule")})
    web_resources = []
    for c in _comments_of(data, "WEB RESOURCE"):
        if c.get("resourceName") and c.get("resourceUrl"):
            web_resources.append({"name": c["resourceName"], "url": c["resourceUrl"]})
    return {"texts": texts, "web_resources": web_resources}


_FIELD_SPECS = [
    ("overview", "条目概览：主次存取号、状态、物种与基因名等", extract_overview),
    ("names", "名称与分类：推荐名、别名、ORF 名、基因名、物种与谱系", extract_names),
    ("function", "功能：功能文本、催化活性、辅助因子、酶动力学与活性位点", extract_function),
    ("subcellular_location", "亚细胞定位：位置、拓扑、朝向与注释", extract_subcellular_location),
    ("ptm", "翻译后修饰：PTM 文本、质谱数据与修饰特征", extract_ptm),
    ("expression", "表达：组织特异性、诱导与发育阶段", extract_expression),
    ("interaction", "相互作用：亚基组成与二元相互作用列表", extract_interaction),
    ("structure", "结构：二级结构特征（螺旋、折叠、转角）", extract_structure),
    ("domains", "结构域与家族：Domain/Similarity 文本与家族特征", extract_domains),
    ("diseases", "疾病：疾病条目、MIM 编号与相关注释", extract_diseases),
    ("variants", "变异：致病性/功能性变异与缺失突变特征", extract_variants),
    ("disruption_phenotype", "破坏表型：基因敲除等实验的表型描述", extract_disruption_phenotype),
    ("polymorphism", "多态性：自然多态的描述文本", extract_polymorphism),
    ("disordered_regions", "无序区域：描述含 Disordered 的区域特征", extract_disordered_regions),
    ("transmembrane", "跨膜区：Transmembrane 特征", extract_transmembrane),
    ("signal_peptide", "信号肽：Signal 特征", extract_signal_peptide),
    ("topological_domains", "拓扑域：Topological domain 特征", extract_topological_domains),
    ("coiled_coil", "卷曲螺旋：Coiled coil 特征", extract_coiled_coil),
    ("compositional_bias", "组成偏倚区：Compositional bias 特征", extract_compositional_bias),
    ("isoforms", "异构体：选择性剪接/启动子事件与异构体列表", extract_isoforms),
    ("sequence", "序列信息：长度、分子量、CRC64、序列特征与 RNA 编辑", extract_sequence),
    ("keywords", "关键词：按类别分组的 UniProt 关键词", extract_keywords),
    ("publications", "文献：引用条目、作者、期刊与 PubMed/DOI", extract_publications),
    ("xrefs", "交叉引用：外部数据库 ID 与属性", extract_xrefs),
    ("entry_info", "条目信息：版本、日期、蛋白存在性与注释评分", extract_entry_info),
    ("miscellaneous", "杂项：说明、警告、变应原、生物技术应用与网页资源", extract_miscellaneous),
]


def _field_md_diseases(data):
    block = _diseases_block(data)
    if not block:
        return ""
    return "## Pathology\n\n" + block


def _field_md_variants(data):
    feats = [f for f in data.get("features") or [] if f.get("type") in _PATHOLOGY_FEATURES]
    if not feats:
        return ""
    return "## Pathology\n\n**Variants**\n\n" + _feature_table(feats)


def _field_md_disruption_phenotype(data):
    block = _subsection_text(
        "Disruption phenotype",
        [c for c in data.get("comments") or [] if c.get("commentType") == "DISRUPTION PHENOTYPE"],
    )
    if not block:
        return ""
    return "## Pathology\n\n" + block


def _field_md_polymorphism(data):
    block = _subsection_text(
        "Polymorphism",
        [c for c in data.get("comments") or [] if c.get("commentType") == "POLYMORPHISM"],
    )
    if not block:
        return ""
    return "## Pathology\n\n" + block


def _field_md_disordered_regions(data):
    feats = [
        f
        for f in data.get("features") or []
        if f.get("type") == "Region" and "disordered" in (f.get("description") or "").lower()
    ]
    if not feats:
        return ""
    return "## Family & Domains\n\n**Disordered regions**\n\n" + _feature_table(feats)


def _feature_types_md_renderer(feature_types, title):
    def renderer(data):
        feats = [f for f in data.get("features") or [] if f.get("type") in feature_types]
        if not feats:
            return ""
        return f"## Family & Domains\n\n**{title}**\n\n" + _feature_table(feats)

    return renderer


_field_md_transmembrane = _feature_types_md_renderer({"Transmembrane"}, "Transmembrane")
_field_md_signal_peptide = _feature_types_md_renderer({"Signal"}, "Signal peptide")
_field_md_topological_domains = _feature_types_md_renderer(
    {"Topological domain"}, "Topological domains"
)
_field_md_coiled_coil = _feature_types_md_renderer({"Coiled coil"}, "Coiled coil")
_field_md_compositional_bias = _feature_types_md_renderer(
    {"Compositional bias"}, "Compositional bias"
)


def _field_md_isoforms(data):
    parts = _isoform_parts(data)
    if not parts:
        return ""
    return "## Sequence\n\n" + "\n\n".join(parts)


def _field_md_sequence(data):
    seq = data.get("sequence") or {}
    comments = data.get("comments") or []
    parts = []
    header = _sequence_header(data)
    if header:
        parts.append(header)
    feats = [f for f in data.get("features") or [] if f.get("type") in _SEQ_FEATURES]
    if feats:
        parts.append(_feature_table(feats))
    rna = _rna_editing_block([c for c in comments if c.get("commentType") == "RNA EDITING"])
    if rna:
        parts.append(rna)
    sc = _sequence_caution_block([c for c in comments if c.get("commentType") == "SEQUENCE CAUTION"])
    if sc:
        parts.append(sc)
    seq_value = seq.get("value")
    if seq_value:
        wrapped = "\n".join(seq_value[i : i + 60] for i in range(0, len(seq_value), 60))
        parts.append("```\n" + wrapped + "\n```")
    if not parts:
        return ""
    return "## Sequence\n\n" + "\n\n".join(parts)


_FIELD_MD_RENDERERS = {
    "overview": _title_block,
    "names": _section_names,
    "function": _section_function,
    "subcellular_location": _section_subcellular,
    "ptm": _section_ptm,
    "expression": _section_expression,
    "interaction": _section_interaction,
    "structure": _section_structure,
    "domains": _section_family,
    "keywords": _section_keywords,
    "publications": _section_publications,
    "xrefs": _section_xrefs,
    "entry_info": _section_entry_info,
    "miscellaneous": _section_misc,
    "diseases": _field_md_diseases,
    "variants": _field_md_variants,
    "disruption_phenotype": _field_md_disruption_phenotype,
    "polymorphism": _field_md_polymorphism,
    "disordered_regions": _field_md_disordered_regions,
    "transmembrane": _field_md_transmembrane,
    "signal_peptide": _field_md_signal_peptide,
    "topological_domains": _field_md_topological_domains,
    "coiled_coil": _field_md_coiled_coil,
    "compositional_bias": _field_md_compositional_bias,
    "isoforms": _field_md_isoforms,
    "sequence": _field_md_sequence,
}


def render_field_markdown(data, field):
    renderer = _FIELD_MD_RENDERERS[field]
    return renderer(data) or ""


def _emit_error(code, message):
    print(json.dumps({"ok": False, "error": {"code": code, "message": message}}, ensure_ascii=False))


def main(argv=None):
    parser = argparse.ArgumentParser(prog="uniprot_parse")
    parser.add_argument("raw_json", nargs="?")
    parser.add_argument("--out", default="./uniprot")
    parser.add_argument("--fields")
    parser.add_argument("--list-fields", action="store_true")
    parser.add_argument("--format", default="json")
    args = parser.parse_args(argv)
    if args.list_fields and args.fields:
        _emit_error("conflicting_args", "--list-fields 与 --fields 不能同时使用")
        return 2
    if args.list_fields:
        print(
            json.dumps(
                {
                    "ok": True,
                    "fields": [
                        {"name": name, "description": description} for name, description, _ in _FIELD_SPECS
                    ],
                },
                ensure_ascii=False,
            )
        )
        return 0
    if args.fields:
        if args.format not in ("json", "md"):
            _emit_error("unsupported_format", f"暂不支持输出格式: {args.format}")
            return 2
        names = [x.strip() for x in args.fields.split(",") if x.strip()]
        available = [name for name, _, _ in _FIELD_SPECS]
        unknown = [n for n in names if n not in available]
        if unknown:
            _emit_error(
                "unknown_field",
                "未知字段: " + ", ".join(unknown) + "。可用字段: " + ", ".join(available),
            )
            return 2
        raw = Path(args.raw_json) if args.raw_json else None
        if raw is None:
            _emit_error("file_not_found", "未指定输入文件")
            return 2
        try:
            with open(raw, encoding="utf-8") as handle:
                data = json.load(handle)
        except FileNotFoundError:
            _emit_error("file_not_found", f"File not found: {raw}")
            return 2
        except (json.JSONDecodeError, UnicodeDecodeError, OSError) as exc:
            _emit_error("invalid_json", str(exc))
            return 2
        if not data.get("primaryAccession"):
            _emit_error("invalid_entry", "Missing primaryAccession field")
            return 2
        extractors = {name: func for name, _, func in _FIELD_SPECS}
        if args.format == "md":
            fragments = [render_field_markdown(data, name) for name in names]
            sys.stdout.write("\n\n".join(f for f in fragments if f))
            return 0
        fields = {name: extractors[name](data) for name in names}
        print(
            json.dumps(
                {
                    "ok": True,
                    "accession": data["primaryAccession"],
                    "mode": "fields",
                    "fields": fields,
                },
                ensure_ascii=False,
            )
        )
        return 0
    raw = Path(args.raw_json) if args.raw_json else None
    if raw is None:
        _emit_error("file_not_found", "未指定输入文件")
        return 2
    try:
        with open(raw, encoding="utf-8") as handle:
            data = json.load(handle)
    except FileNotFoundError:
        _emit_error("file_not_found", f"File not found: {raw}")
        return 2
    except (json.JSONDecodeError, UnicodeDecodeError, OSError) as exc:
        _emit_error("invalid_json", str(exc))
        return 2
    if not data.get("primaryAccession"):
        _emit_error("invalid_entry", "Missing primaryAccession field")
        return 2
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)
    acc = data["primaryAccession"]
    md_path = out_dir / f"{acc}.md"
    fasta_path = out_dir / f"{acc}.fasta"
    md_path.write_text(render_markdown(data), encoding="utf-8")
    fasta_path.write_text(render_fasta(data), encoding="utf-8")
    result = {
        "ok": True,
        "accession": acc,
        "entry_name": data.get("uniProtkbId"),
        "md_path": str(md_path.resolve()),
        "fasta_path": str(fasta_path.resolve()),
        "summary": build_summary(data),
    }
    print(json.dumps(result, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())