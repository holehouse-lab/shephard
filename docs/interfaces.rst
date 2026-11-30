Interfaces
=================

Overview
------------

Interfaces define functions that enable the reading or writing of data into or out of SHEPHARD proteomes. In particular, these functions operate by taking a **Proteome** object and then either annotating the proteins in that Proteome object with Tracks, Domains, Sites, or Attributes, OR writing Tracks, Domains, Sites or Attributes to file.

Example
------------
By way of a simple example, here we use the Domains interface package.

.. code-block:: python

	from shephard.apis import uniprot
	from shephard import interfaces
	
	# create a new Proteome from a UniProt FASTA file, using the UniProt 
	# accession of each protein as its unique_ID
	small_proteome = uniprot.uniprot_fasta_to_proteome('sequences.fasta')
	
	# use the interfaces package to annotate the Proteome object with the domains 
	# in the file `DNA_binding_domains.tsv`
	interfaces.si_domains.add_domains_from_file(small_proteome, 'DNA_binding_domains.tsv')
	
By using interfaces, we ensure that, as long as you can write your data in a format that complies with a Track, Site, Domain, or Protein_attribute file, you can be sure it will be correctly read into SHEPHARD and is then accessible within the larger framework. 

Note that annotations are matched to proteins by their unique_ID, so the unique_IDs used in the annotation file must match those used in the Proteome. In the example above we build the Proteome with :code:`uniprot.uniprot_fasta_to_proteome()`, which uses the UniProt accession as the unique_ID; had we used :code:`fasta.fasta_to_proteome()` with its defaults, the unique_IDs would instead be '0', '1', '2' and so on, and a Domains file keyed by UniProt accession would match nothing. If none of the lines in a file match a protein in the Proteome, the reader prints a warning (when :code:`verbose=True`) saying so.

Error handling
---------------
Every reader and writer checks its input before doing anything, and reports problems as a :code:`shephard.exceptions.InterfaceException` with a message that explains what went wrong. Specifically:

* A filename that does not exist, is a directory, is gzip-compressed or a zip archive (e.g. an Excel :code:`.xlsx` workbook), or cannot be read as UTF-8 text raises an :code:`InterfaceException`. A writer raises an :code:`InterfaceException` if the output directory does not exist.
* An invalid delimiter (empty, containing a newline, or - for files that carry attributes - containing a colon) raises an :code:`InterfaceException` on both read and write.
* A malformed dictionary passed to one of the :code:`add_*_from_dictionary()` functions (for example a missing :code:`'start'` key, or a single dictionary where a list of dictionaries is expected) raises an :code:`InterfaceException` before anything is added to the Proteome.
* Individual malformed lines are handled by :code:`skip_bad`, and annotations that are valid but cannot be applied (e.g. a Site outside the protein) are handled by :code:`safe`, as described in :doc:`shephard_file_types`.

Because every SHEPHARD exception inherits from :code:`shephard.exceptions.ShephardException`, you can catch any of these with :code:`except ShephardException:`.


si_sites
------------
Functions associated with the ``si_sites`` module enable the reading and writing of SHEPHARD Sites files.

.. autofunction:: shephard.interfaces.si_sites.add_sites_from_file
.. autofunction:: shephard.interfaces.si_sites.add_sites_from_dictionary
.. autofunction:: shephard.interfaces.si_sites.write_sites
.. autofunction:: shephard.interfaces.si_sites.write_sites_from_list


si_domains
------------
Functions associated with the ``si_domains`` module enable the reading and writing of SHEPHARD Domains files.


.. autofunction:: shephard.interfaces.si_domains.add_domains_from_file
.. autofunction:: shephard.interfaces.si_domains.add_domains_from_dictionary
.. autofunction:: shephard.interfaces.si_domains.add_domain_attributes_from_file
.. autofunction:: shephard.interfaces.si_domains.add_domain_attributes_from_dictionary
.. autofunction:: shephard.interfaces.si_domains.write_domains
.. autofunction:: shephard.interfaces.si_domains.write_domains_from_list


si_tracks
------------
Functions associated with the ``si_tracks`` module enable the reading and writing of SHEPHARD Tracks files.

.. autofunction:: shephard.interfaces.si_tracks.add_tracks_from_dictionary
.. autofunction:: shephard.interfaces.si_tracks.add_tracks_from_file
.. autofunction:: shephard.interfaces.si_tracks.write_all_tracks_separate_files
.. autofunction:: shephard.interfaces.si_tracks.write_all_values_tracks_single_file
.. autofunction:: shephard.interfaces.si_tracks.write_all_symbols_tracks_single_file
.. autofunction:: shephard.interfaces.si_tracks.write_tracks
.. autofunction:: shephard.interfaces.si_tracks.write_tracks_from_list


si_protein_attributes
----------------------
Functions associated with the ``si_protein_attributes`` module enable the reading and writing of SHEPHARD Protein attribute files.

.. autofunction:: shephard.interfaces.si_protein_attributes.add_protein_attributes_from_dictionary
.. autofunction:: shephard.interfaces.si_protein_attributes.add_protein_attributes_from_file
.. autofunction:: shephard.interfaces.si_protein_attributes.write_protein_attributes
.. autofunction:: shephard.interfaces.si_protein_attributes.write_protein_attributes_from_dictionary


si_proteins
----------------------
Functions associated with the ``si_proteins`` module enable the reading and writing of SHEPHARD Protein files. While we include this for completeness, our general recommendation is to use FASTA files for protein information, and then write protein attributes out as separate protein attributes files. The reason for this is that this ensures easy readability of both protein sequence information and protein annotation information.

.. autofunction:: shephard.interfaces.si_proteins.add_proteins_from_dictionary
.. autofunction:: shephard.interfaces.si_proteins.add_proteins_from_file
.. autofunction:: shephard.interfaces.si_proteins.write_proteins


