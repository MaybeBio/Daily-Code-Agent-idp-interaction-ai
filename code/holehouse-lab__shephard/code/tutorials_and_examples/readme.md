# SHEPHARD tutorials and examples

Often the best way to learn is by doing, and this directory contains short, worked examples of using SHEPHARD to do different things. Every notebook is saved with its outputs, so you can read through it on GitHub without running anything, and every notebook can be run from top to bottom using only the data files that sit next to it (or that ship with SHEPHARD itself).

* [`examples/`](https://github.com/holehouse-lab/shephard/blob/HEAD/tutorials_and_examples/examples) contains short, focussed notebooks that each show how to do one specific thing.
* [`tutorials/`](https://github.com/holehouse-lab/shephard/blob/HEAD/tutorials_and_examples/tutorials) contains slightly more involved worked scenarios, where a specific question is solved using SHEPHARD.

## Where to start
If you are new to SHEPHARD, we suggest working through the notebooks in roughly this order:

1. [`examples/fasta_header_parsing`](https://github.com/holehouse-lab/shephard/blob/HEAD/tutorials_and_examples/examples/fasta_header_parsing/parsing_fasta_headers.ipynb) - reading sequences into a Proteome, and choosing unique_IDs (the thing every annotation is matched on)
2. [`examples/add_domain_with_annotation`](https://github.com/holehouse-lab/shephard/blob/HEAD/tutorials_and_examples/examples/add_domain_with_annotation/add_domain_with_annotation.ipynb) - adding a Domain to a protein and attaching metadata (attributes) to it
3. [`examples/import_export_domains`](https://github.com/holehouse-lab/shephard/blob/HEAD/tutorials_and_examples/examples/import_export_domains/import_export_domains.ipynb) - saving Domains to a SHEPHARD file and reading them back in
4. [`examples/annotating_proteins_from_user_data`](https://github.com/holehouse-lab/shephard/blob/HEAD/tutorials_and_examples/examples/annotating_proteins_from_user_data/annotate_new_protein.ipynb) - turning your own data (here, phosphosites) into SHEPHARD Sites, and saving them
5. [`tutorials/uniprot`](https://github.com/holehouse-lab/shephard/blob/HEAD/tutorials_and_examples/tutorials/uniprot/annotate_gene_names_as_attributes.ipynb) - annotating a proteome with gene names as protein attributes
6. [`../demo/01_fraction_of_PTMs_in_IDRs.ipynb`](https://github.com/holehouse-lab/shephard/blob/HEAD/demo/01_fraction_of_PTMs_in_IDRs.ipynb) - a complete (small) analysis: are PTMs enriched in disordered regions?
7. [`../demo/uniprot/uniprot_api_examples.ipynb`](https://github.com/holehouse-lab/shephard/blob/HEAD/demo/uniprot/uniprot_api_examples.ipynb) - annotating proteins directly from the UniProt REST API (needs an internet connection)
8. [`../third_party_tools/domainmapper/demo_domainmapper.ipynb`](https://github.com/holehouse-lab/shephard/blob/HEAD/third_party_tools/domainmapper/demo_domainmapper.ipynb) - a proteome-scale analysis of the human proteome using precomputed annotations from the [shephard-data repository](https://github.com/holehouse-lab/shephard-data) (downloads ~30 MB the first time it is run)

## Running the notebooks
You will need SHEPHARD and Jupyter installed:

	pip install shephard jupyter

then start Jupyter from this directory (`jupyter lab` or `jupyter notebook`) and open a notebook. Note that each notebook expects to be run from its own directory, since it reads the data files that sit next to it. The demo notebook in `demo/` also uses [matplotlib](https://matplotlib.org/) for its figure.

For more information on everything used here, see the [SHEPHARD documentation](https://shephard.readthedocs.io/). Google Colab versions of several SHEPHARD notebooks (which need no local installation at all) are available in the [shephard-colab repository](https://github.com/holehouse-lab/shephard-colab).
