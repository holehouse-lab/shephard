This directory contains a set of demo Jupyter notebooks providing simple, well-defined examples of the types of analysis SHEPHARD makes easy. Each notebook is saved with its outputs, so it can be read without running anything.

* [`01_fraction_of_PTMs_in_IDRs.ipynb`](01_fraction_of_PTMs_in_IDRs.ipynb) — asks whether post-translational modifications are enriched in intrinsically disordered regions, using the IDRs and PTMs that ship with SHEPHARD's test data. Along the way it shows the general pattern of a SHEPHARD analysis (build a Proteome, annotate it from files, walk over Proteins, Domains and Sites) and the importance of choosing a sensible null model. Runs offline in a few seconds; the final figure needs [matplotlib](https://matplotlib.org/).
* [`uniprot/uniprot_api_examples.ipynb`](uniprot/uniprot_api_examples.ipynb) — annotating proteins and proteomes directly from the UniProt REST API (domains, sites, tracks, experimental structures, and batch annotation). Needs an internet connection.

For shorter, more focussed examples see [`tutorials_and_examples/`](../tutorials_and_examples/), which also suggests an order in which to work through all of the notebooks.
