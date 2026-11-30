# Examples
The examples directory contains short notebooks that each show how to achieve one specific outcome. Each one runs in a second or two, and only uses SHEPHARD and the data files in its own directory.

* [`fasta_header_parsing/parsing_fasta_headers.ipynb`](fasta_header_parsing/parsing_fasta_headers.ipynb) - the different ways of assigning unique_IDs when reading a FASTA file (default numbering, the whole header, the UniProt accession, or your own parser), and how to turn information in the FASTA header into protein attributes.
* [`add_domain_with_annotation/add_domain_with_annotation.ipynb`](add_domain_with_annotation/add_domain_with_annotation.ipynb) - adding a Domain to a protein, attaching attributes to it, and retrieving Domains (and their attributes) again.
* [`import_export_domains/import_export_domains.ipynb`](import_export_domains/import_export_domains.ipynb) - writing Domains to a SHEPHARD Domains file, reading them into a new Proteome, and converting attributes that come back as text into numbers.
* [`annotating_proteins_from_user_data/annotate_new_protein.ipynb`](annotating_proteins_from_user_data/annotate_new_protein.ipynb) - turning your own data (here, a list of phosphosites) into SHEPHARD Sites, saving them to a Sites file, and reading them back in.

Files such as `domains_out.tsv` and `shprd_sites_phosphosite.tsv` are written by the notebooks themselves, and are included so you can see what the output looks like.
