import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import pathway_parse

FIND_FIXTURE = """hsa:2521\tFUS, ALS6, FUS1, TLS; FUS RNA binding protein
hsa:2522\tFUT1, ...; fucosyltransferase 1
mmu:14363\tFus, ...; FUS RNA binding protein
hsa:8243\tFUS1, ...; some other gene
"""

LINK_FIXTURE = """hsa:2521\tpath:hsa03015
hsa:2521\tpath:hsa03040
hsa:2521\tpath:hsa05014
hsa:2521\tpath:hsa03015
"""

NAMES_FIXTURE = """hsa03015\tmRNA surveillance pathway - Homo sapiens (human)
hsa03040\tSpliceosome - Homo sapiens (human)
hsa05014\tAmyotrophic lateral sclerosis - Homo sapiens (human)
"""

REACTOME_FIXTURE = json.dumps(
    [
        {
            "dbId": 72163,
            "displayName": "mRNA Splicing - Major Pathway",
            "stId": "R-HSA-72163",
            "isInDisease": False,
            "isInferred": False,
            "maxDepth": 2,
            "speciesName": "Homo sapiens",
        },
        {
            "dbId": 9918481,
            "displayName": "Dengue Virus-Host Interactions",
            "stId": "R-HSA-9918481",
            "isInDisease": True,
            "isInferred": False,
            "maxDepth": 1,
            "speciesName": "Homo sapiens",
        },
        {
            "dbId": 72163,
            "displayName": "mRNA Splicing - Major Pathway",
            "stId": "R-HSA-72163",
            "isInDisease": False,
            "isInferred": False,
            "maxDepth": 2,
            "speciesName": "Homo sapiens",
        },
    ]
)

REACTIONS_FIXTURE = json.dumps(
    [
        {"dbId": 1, "displayName": "Reaction B", "stId": "R-HSA-2", "isInDisease": False},
        {"dbId": 2, "displayName": "Reaction A", "stId": "R-HSA-1", "isInDisease": True},
    ]
)


def _write(tmp_path, name, content):
    path = tmp_path / name
    path.write_text(content, encoding="utf-8")
    return path


def test_resolve_kegg_exact_first_and_hsa_only(tmp_path):
    path = _write(tmp_path, "find.tsv", FIND_FIXTURE)
    candidates = pathway_parse.resolve_kegg("FUS", path)
    assert all(c["gene_id"].startswith("hsa:") for c in candidates)
    assert candidates[0]["gene_id"] == "hsa:2521"
    assert candidates[0]["exact"] is True
    assert candidates[0]["symbols"] == ["FUS", "ALS6", "FUS1", "TLS"]
    assert not any(c["exact"] for c in candidates[1:])


def test_parse_kegg_link_dedup_sort_strip(tmp_path):
    path = _write(tmp_path, "link.tsv", LINK_FIXTURE)
    assert pathway_parse.parse_kegg_link(path) == ["hsa03015", "hsa03040", "hsa05014"]


def test_parse_kegg_names_strips_suffix(tmp_path):
    path = _write(tmp_path, "names.tsv", NAMES_FIXTURE)
    names = pathway_parse.parse_kegg_names(path)
    assert names["hsa03040"] == "Spliceosome"
    assert names["hsa05014"] == "Amyotrophic lateral sclerosis"


def test_parse_reactome_pathways_dedup_flags_sort(tmp_path):
    path = _write(tmp_path, "r.json", REACTOME_FIXTURE)
    entries = pathway_parse.parse_reactome_pathways(path)
    assert [e["st_id"] for e in entries] == ["R-HSA-9918481", "R-HSA-72163"]
    assert entries[0]["is_in_disease"] is True
    assert entries[1]["name"] == "mRNA Splicing - Major Pathway"


def test_parse_reactome_reactions_sorted(tmp_path):
    path = _write(tmp_path, "rx.json", REACTIONS_FIXTURE)
    entries = pathway_parse.parse_reactome_reactions(path)
    assert [e["name"] for e in entries] == ["Reaction A", "Reaction B"]
    assert entries[0]["is_in_disease"] is True


def test_cli_resolve_mode(tmp_path, capsys):
    path = _write(tmp_path, "find.tsv", FIND_FIXTURE)
    rc = pathway_parse.main(["--gene", "FUS", "--resolve-kegg", str(path)])
    assert rc == 0
    out = json.loads(capsys.readouterr().out)
    assert out["candidates"][0]["gene_id"] == "hsa:2521"


def test_cli_resolve_requires_gene(tmp_path, capsys):
    path = _write(tmp_path, "find.tsv", FIND_FIXTURE)
    rc = pathway_parse.main(["--resolve-kegg", str(path)])
    assert rc == 2
    assert json.loads(capsys.readouterr().out)["error"]["code"] == "missing_gene"


def test_cli_no_input_errors(capsys):
    rc = pathway_parse.main(["--gene", "FUS"])
    assert rc == 2
    assert json.loads(capsys.readouterr().out)["error"]["code"] == "no_input"


def test_cli_assemble_json(tmp_path, capsys):
    link = _write(tmp_path, "link.tsv", LINK_FIXTURE)
    names = _write(tmp_path, "names.tsv", NAMES_FIXTURE)
    rp = _write(tmp_path, "r.json", REACTOME_FIXTURE)
    rc = pathway_parse.main(
        [
            "--gene", "FUS",
            "--kegg-link", str(link),
            "--kegg-names", str(names),
            "--kegg-gene-id", "hsa:2521",
            "--reactome-pathways", str(rp),
        ]
    )
    assert rc == 0
    out = json.loads(capsys.readouterr().out)
    assert out["kegg"]["gene_id"] == "hsa:2521"
    assert out["kegg"]["pathways"][0] == {"pathway_id": "hsa03015", "name": "mRNA surveillance pathway"}
    assert len(out["reactome"]["pathways"]) == 2


def test_cli_assemble_md(tmp_path, capsys):
    link = _write(tmp_path, "link.tsv", LINK_FIXTURE)
    rp = _write(tmp_path, "r.json", REACTOME_FIXTURE)
    rc = pathway_parse.main(
        ["--gene", "FUS", "--kegg-link", str(link), "--reactome-pathways", str(rp), "--format", "md"]
    )
    assert rc == 0
    md = capsys.readouterr().out
    assert "# Pathway Annotation: FUS" in md
    assert "## KEGG Pathways (3)" in md
    assert "## Reactome Pathways (2)" in md


def test_cli_out_writes_md_and_summary(tmp_path, capsys):
    link = _write(tmp_path, "link.tsv", LINK_FIXTURE)
    names = _write(tmp_path, "names.tsv", NAMES_FIXTURE)
    rp = _write(tmp_path, "r.json", REACTOME_FIXTURE)
    rx = _write(tmp_path, "rx.json", REACTIONS_FIXTURE)
    rc = pathway_parse.main(
        [
            "--gene", "FUS",
            "--kegg-link", str(link),
            "--kegg-names", str(names),
            "--kegg-gene-id", "hsa:2521",
            "--reactome-pathways", str(rp),
            "--reactome-reactions", str(rx),
            "--out", str(tmp_path / "out"),
        ]
    )
    assert rc == 0
    out = json.loads(capsys.readouterr().out)
    md_path = Path(out["md_path"])
    assert md_path.exists()
    content = md_path.read_text(encoding="utf-8")
    assert "## Reactome Reactions (2)" in content
    assert out["summary"]["kegg_pathway_count"] == 3
    assert out["summary"]["reactome_disease_pathway_count"] == 1


def test_cli_invalid_reactome_json(tmp_path, capsys):
    bad = _write(tmp_path, "r.json", "not json at all")
    rc = pathway_parse.main(["--gene", "FUS", "--reactome-pathways", str(bad)])
    assert rc == 2
    assert json.loads(capsys.readouterr().out)["error"]["code"] == "invalid_input"
