## UniProt tutorials
Tutorials here take advantage of UniProt-derived data to perform proteome annotations.

* [`annotate_gene_names_as_attributes.ipynb`](annotate_gene_names_as_attributes.ipynb) - annotates every protein in a UniProt-derived Proteome with its gene name (parsed from the FASTA header) as a protein attribute, writes those attributes to a SHEPHARD protein attributes file (`shprd_protein_attributes_gene_names.tsv`), and reads them back in. By default this runs on the small test set that ships with SHEPHARD; the notebook explains how to run it on the whole human proteome instead.

To pull annotations (domains, PTMs, experimental structures and more) directly from the UniProt REST API, see [`demo/uniprot/uniprot_api_examples.ipynb`](../../../demo/uniprot/uniprot_api_examples.ipynb).
