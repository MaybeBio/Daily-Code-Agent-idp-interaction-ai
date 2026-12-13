import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import hpa_parse


def make_json_entry(**overrides):
    entry = {
        "Gene": "TP53",
        "Gene synonym": ["LFS1", "p53"],
        "Ensembl": "ENSG00000141510",
        "Gene description": "Tumor protein p53",
        "Uniprot": ["P04637"],
        "Chromosome": "17",
        "Position": "7661779-7687538",
        "Protein class": ["Cancer-related genes", "Transcription factors"],
        "Biological process": ["Apoptosis", "Cell cycle"],
        "Molecular function": ["DNA-binding"],
        "Disease involvement": ["Li-Fraumeni syndrome"],
        "Evidence": "Evidence at protein level",
        "HPA evidence": "Evidence at protein level",
        "UniProt evidence": "Evidence at protein level",
        "NeXtProt evidence": "Evidence at protein level",
        "RNA tissue specificity": "Low tissue specificity",
        "RNA tissue distribution": "Detected in all",
        "RNA tissue specificity score": None,
        "RNA tissue specific nTPM": None,
        "Protein tissue specificity": None,
        "Protein tissue distribution": None,
        "Reliability (IF)": "Enhanced",
        "Subcellular location": ["Nucleoplasm", "Vesicles", "Cytosol"],
        "Subcellular main location": ["Nucleoplasm"],
        "Subcellular additional location": ["Vesicles", "Cytosol"],
        "Interactions": 154,
        "Antibody": ["CAB002973"],
        "Antibody RRID": {"CAB002973": None},
        "Cancer prognostics - Liver Hepatocellular Carcinoma (TCGA)": {
            "prognostic type": "unfavourable",
            "prognostic": "potential prognostic",
            "is_prognostic": True,
            "p_val": "1.5e-4",
        },
        "Cancer prognostics - Pancreatic Adenocarcinoma (TCGA)": {
            "prognostic type": "unfavourable",
            "prognostic": "not prognostic",
            "is_prognostic": False,
            "p_val": "0.12",
        },
    }
    entry.update(overrides)
    return entry


XML_FIXTURE = """<?xml version="1.0" encoding="UTF-8"?>
<proteinAtlas schemaVersion="3.0">
  <entry version="25" url="https://v25.proteinatlas.org/ENSG00000141510">
    <name>TP53</name>
    <synonym>LFS1</synonym>
    <synonym>p53</synonym>
    <identifier>
      <xref id="P04637" db="Uniprot/SWISSPROT"/>
      <xref id="7157" db="NCBI GeneID"/>
    </identifier>
    <proteinClasses>
      <proteinClass source="HPA" id="Za" name="Predicted intracellular proteins"/>
      <proteinClass source="HPA" id="Ri" name="Transcription factors"/>
    </proteinClasses>
    <proteinEvidence evidence="Evidence at protein level">
      <evidence source="HPA" evidence="Evidence at protein level"/>
      <evidence source="UniProt" evidence="Evidence at protein level"/>
    </proteinEvidence>
    <predictedLocation>Intracellular</predictedLocation>
    <tissueExpression>
      <summary>Fractions of cells showed weak nuclear expression.</summary>
      <verification>enhanced</verification>
      <data>
        <tissue>Liver</tissue>
        <level>low</level>
        <tissueCell>
          <cellType>Hepatocytes</cellType>
          <level>low</level>
        </tissueCell>
      </data>
    </tissueExpression>
    <cellExpression>
      <summary>Mainly localized to the nucleoplasm.</summary>
      <verification>enhanced</verification>
      <image>
        <imageUrl>https://images.proteinatlas.org/x.jpg</imageUrl>
      </image>
      <data>
        <location status="main" GOId="GO:0005654">nucleoplasm</location>
        <location status="additional">cytosol</location>
      </data>
    </cellExpression>
    <rnaExpression source="HPA" technology="RNAseq" assayType="consensusTissue">
      <rnaSpecificity>Low tissue specificity</rnaSpecificity>
      <rnaDistribution>Detected in all</rnaDistribution>
      <rnaExpressionCluster>Non-specific - Ribosome</rnaExpressionCluster>
      <data>
        <tissue>Liver</tissue>
        <level type="normalizedRNAExpression" unitRNA="nTPM" expRNA="55.5"/>
        <level type="RNAExpression" unitRNA="TPM" expRNA="60.1"/>
      </data>
    </rnaExpression>
    <cellTypeExpression>
      <cellTypeSpecificity>Low cell type specificity</cellTypeSpecificity>
      <cellTypeDistribution>Detected in many</cellTypeDistribution>
      <cellTypeExpressionCluster>Non-specific - Cell growth</cellTypeExpressionCluster>
    </cellTypeExpression>
  </entry>
</proteinAtlas>
"""


def _write(tmp_path, name, content):
    path = tmp_path / name
    path.write_text(content, encoding="utf-8")
    return path


def test_json_gene_info(tmp_path):
    path = _write(tmp_path, "entry.json", json.dumps(make_json_entry()))
    kind, data = hpa_parse._load(path)
    assert kind == "json"
    info = hpa_parse._j_gene_info(data)
    assert info["gene"] == "TP53"
    assert info["ensembl"] == "ENSG00000141510"
    assert info["uniprot"] == ["P04637"]


def test_json_subcellular(tmp_path):
    path = _write(tmp_path, "entry.json", json.dumps(make_json_entry()))
    _, data = hpa_parse._load(path)
    sub = hpa_parse._j_subcellular(data)
    assert sub["main_location"] == ["Nucleoplasm"]
    assert sub["reliability_if"] == "Enhanced"


def test_json_cancer_prognostics_only_significant_shape(tmp_path):
    path = _write(tmp_path, "entry.json", json.dumps(make_json_entry()))
    _, data = hpa_parse._load(path)
    prog = hpa_parse._j_cancer_prognostics(data)
    assert len(prog) == 2
    cancers = {p["cancer"] for p in prog}
    assert "Liver Hepatocellular Carcinoma (TCGA)" in cancers


def test_xml_gene_info(tmp_path):
    path = _write(tmp_path, "entry.xml", XML_FIXTURE)
    kind, entry = hpa_parse._load(path)
    assert kind == "xml"
    info = hpa_parse._x_gene_info(entry)
    assert info["gene"] == "TP53"
    assert info["ensembl"] == "ENSG00000141510"
    assert info["uniprot"] == ["P04637"]
    assert info["ncbi_gene_id"] == ["7157"]


def test_xml_tissue_protein(tmp_path):
    path = _write(tmp_path, "entry.xml", XML_FIXTURE)
    _, entry = hpa_parse._load(path)
    tp = hpa_parse._x_tissue_protein(entry)
    assert tp["verification"] == "enhanced"
    assert tp["tissues"][0]["tissue"] == "Liver"
    assert tp["tissues"][0]["level"] == "low"
    assert tp["tissues"][0]["cell_types"][0]["cell_type"] == "Hepatocytes"


def test_xml_subcellular_detail(tmp_path):
    path = _write(tmp_path, "entry.xml", XML_FIXTURE)
    _, entry = hpa_parse._load(path)
    sub = hpa_parse._x_subcellular_detail(entry)
    assert sub["verification"] == "enhanced"
    locations = {loc["location"]: loc["status"] for loc in sub["locations"]}
    assert locations["nucleoplasm"] == "main"
    assert locations["cytosol"] == "additional"


def test_xml_tissue_rna_picks_ntpm(tmp_path):
    path = _write(tmp_path, "entry.xml", XML_FIXTURE)
    _, entry = hpa_parse._load(path)
    rna = hpa_parse._x_tissue_rna(entry)
    assert rna["tissues"][0]["ntpm"] == "55.5"
    assert rna["cluster"] == "Non-specific - Ribosome"


def test_xml_evidence_and_class(tmp_path):
    path = _write(tmp_path, "entry.xml", XML_FIXTURE)
    _, entry = hpa_parse._load(path)
    assert hpa_parse._x_evidence(entry)["summary"] == "Evidence at protein level"
    assert "Transcription factors" in hpa_parse._x_protein_class(entry)


def test_load_rejects_non_entry_json(tmp_path):
    path = _write(tmp_path, "bad.json", json.dumps({"foo": 1}))
    try:
        hpa_parse._load(path)
        assert False, "expected ValueError"
    except ValueError:
        pass


def test_md_subcellular_fragment(tmp_path):
    path = _write(tmp_path, "entry.json", json.dumps(make_json_entry()))
    _, data = hpa_parse._load(path)
    md = hpa_parse._MD_RENDERERS["subcellular"](hpa_parse._j_subcellular(data))
    assert md.startswith("## Subcellular Location")
    assert "Nucleoplasm" in md


def test_main_list_fields(capsys):
    rc = hpa_parse.main(["--list-fields"])
    assert rc == 0
    out = json.loads(capsys.readouterr().out)
    names = {f["name"] for f in out["fields"]}
    assert {"gene_info", "subcellular", "tissue_protein"} <= names


def test_main_fields_json(tmp_path, capsys):
    path = _write(tmp_path, "entry.json", json.dumps(make_json_entry()))
    rc = hpa_parse.main([str(path), "--fields", "gene_info,subcellular"])
    assert rc == 0
    out = json.loads(capsys.readouterr().out)
    assert out["ok"] and out["gene"] == "TP53"
    assert out["fields"]["subcellular"]["main_location"] == ["Nucleoplasm"]


def test_main_warns_on_source_mismatch(tmp_path, capsys):
    path = _write(tmp_path, "entry.json", json.dumps(make_json_entry()))
    rc = hpa_parse.main([str(path), "--fields", "tissue_protein"])
    assert rc == 0
    out = json.loads(capsys.readouterr().out)
    assert out["fields"] == {}
    assert any("XML" in w for w in out["warnings"])


def test_main_unknown_field(tmp_path, capsys):
    path = _write(tmp_path, "entry.json", json.dumps(make_json_entry()))
    rc = hpa_parse.main([str(path), "--fields", "nope"])
    assert rc == 2
    out = json.loads(capsys.readouterr().out)
    assert out["error"]["code"] == "unknown_field"


def test_main_full_file_writes_md(tmp_path, capsys):
    path = _write(tmp_path, "entry.xml", XML_FIXTURE)
    rc = hpa_parse.main([str(path), "--out", str(tmp_path / "out")])
    assert rc == 0
    out = json.loads(capsys.readouterr().out)
    md_path = Path(out["md_path"])
    assert md_path.exists()
    content = md_path.read_text(encoding="utf-8")
    assert "## Gene Information" in content
    assert "## Tissue Protein Expression (IHC)" in content
    assert out["summary"]["predicted_location"] == "Intracellular"
