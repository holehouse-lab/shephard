SHEPHARD files
=================

SHEPHARD defines a set of well-defined files for reading in or writing out data into SHEPHARD objects.

Design rationale
----------------

SHEPHARD deliberately uses a simple, consistent, tab-separated value (TSV) schema rather than an existing structured bioinformatics format (BED, GFF) or a serialization format (JSON). Compiled or highly-structured formats have real advantages from an information-theory, metadata, or extensibility standpoint, but they share a practical weakness: they are often uninterpretable to scientists without the requisite technical expertise, and overloading a format such as BED with protein-centric data it was not designed to hold introduces its own fragility.

A core goal for SHEPHARD was that the files it reads and writes can be opened by "clicking on an icon" using software most users already have (e.g. Microsoft Excel or Google Sheets), and generated just as easily from existing bioinformatic scripts. This means that after a complex analysis pipeline, input and output data can be shared as plain supplementary information that almost anyone can open and understand, and that computational and non-computational collaborators can consistently work with the *same* data. Storing one annotation per line with fixed column definitions keeps the format both human-readable and trivially machine-parsable.

The interfaces package is a sub-package within SHEPHARD that deals with reading in **SHEPHARD** formatted input files. These are files with a specific format that were developed for SHEPHARD. The interfaces mean that, as long as you can write your data in a format that complies with a track, site, domain, or protein_attribute file, you can be sure it will be correctly read into SHEPHARD and is then accessible within the larger framework. 

Each line in an input file corresponds to a single piece of information that maps to a specific protein, but multiple lines can map to the same protein. 

The interfaces modules (:code:`si_sites`, :code:`si_domains`, :code:`si_tracks`, :code:`si_protein_attributes`, :code:`si_proteins`) contain user-facing functions that let you read data in from a file *or* from an input dictionary, and write data back out to a file. This means that sites, domains, tracks and attributes can be loaded from disk or in real-time as other pipelines are run.

Parsing behavior
----------------

The file readers are intentionally robust:

* Lines whose first non-whitespace character is ``#`` are treated as comments and skipped, so files can be self-documenting.
* Blank / whitespace-only lines are ignored, as are lines that hold nothing but delimiters (e.g. the empty rows a spreadsheet program writes as ``,,,,``).
* Any single-character (or multi-character) field delimiter can be supplied via the ``delimiter`` argument; the default is a tab. For Sites, Domains, Protein attribute and Proteins files the colon (``:``) is reserved for splitting attribute ``key:value`` pairs and therefore cannot appear in the field delimiter (this is checked when files are both read and written). Tracks files carry no attributes, so there the colon is allowed.
* Files are read (and written) as UTF-8 text. A UTF-8 byte-order mark, which spreadsheet programs such as Excel often add when saving text files, is removed automatically (from the start of any line, so files that have been joined together are read correctly too). Compressed files (e.g. ``.gz``), Excel workbooks (``.xlsx``), and files that are not valid UTF-8 are rejected with an informative ``InterfaceException``.
* Empty fields at the end of a line are ignored, so files exported from a spreadsheet program - which pads short rows with trailing delimiters - can be read directly. An empty required field in the middle of a line (a position, a value, or one of the text fields listed below) is still an error, as it would otherwise silently shift the columns; an empty attribute field is simply ignored. The same goes for a line that starts with the delimiter: its unique_ID is empty, so it is malformed.
* By default (``skip_bad=True``) malformed lines are skipped with a warning rather than aborting the whole read. Note that at most 10 malformed lines are skipped: an eleventh raises an ``InterfaceException`` and aborts the read even with ``skip_bad=True``, so that a wholly-incorrect file does not produce gigabytes of error text. With ``skip_bad=False`` the first malformed line raises an ``InterfaceException``.
* A line whose required text fields (the unique_ID, domain type, site type, track name or protein sequence) are empty is treated as malformed.
* The ``safe`` flag controls what happens for *valid* lines that cannot be applied. With ``safe=True`` an exception is raised. With ``safe=False``, an annotation that is invalid (for example a Site whose position falls outside the protein, or a Track whose length does not match the sequence) is skipped (and reported when ``verbose=True``), while an annotation that already exists (a Domain of the same type at the same position, a Track with the same name, or an attribute with the same name) is over-written.
* When reading into an existing Proteome, only lines whose ``unique_ID`` matches a protein already in the Proteome are parsed, which makes annotating a subset of a large Proteome efficient (this does not apply to Proteins files, which add new proteins). If a file contains annotation lines but none of them match a protein in the Proteome - almost always a sign that the unique_IDs in the file and the Proteome do not match - a warning is printed (when ``verbose=True``).

Attributes are written as ``key:value`` pairs, and each pair is split on the **first** colon, so a value may itself contain colons (for example ``evidence:ECO:0000269|PubMed:25732823`` or ``url:https://www.uniprot.org``). A key cannot contain a colon, so when files are written any colon in a key is replaced with a dash. Similarly, any occurrence of the field delimiter (or a newline) in a key, a value, a unique_ID, a domain type, a site type, a symbol (including the symbols in a symbols Track) or a track name is replaced when files are written, so every file SHEPHARD writes can be read back in. The one thing that cannot be written is a symbols Track with an empty (or whitespace-only) symbol. Such a Track is skipped (everything else is still written) and a warning tells you how many Tracks were left out and which; use a placeholder symbol such as ``-`` instead. A few names could never be read back in, so SHEPHARD refuses them (with an exception) when they're assigned rather than when a file is written: a unique_ID that starts with ``#`` (the line would be read as a comment) or that starts or ends with whitespace, and an attribute name that is empty or that starts or ends with whitespace. An attribute entry with no colon, or with an empty key, is treated as malformed. If the same key appears more than once on a line the last value is kept.

.. note::

   Versions of SHEPHARD before 0.2.5 split attributes on every colon (so ``url:https://www.uniprot.org`` was read as ``url:https``), and replaced colons in attribute values with dashes when writing. Files written by 0.2.5 or later that contain colons in attribute values will therefore be read incorrectly by older versions.


Sites files
------------

Sites files are tab-separated files where each line represents a different site. Sites represent position-specific information, and are useful for things like mutations, PTMs, binding sites etc.

Each line has five or more columns and uses the following format:

.. code-block:: 
		   
   Unique_ID    position    site type    symbol    value    [   key1:value1    key2:value2     ...keyn:valuen   ]

Note each entry is separated by a tab character.

Here:

* :code:`Unique_ID` is a unique identifier for a protein that will be used to cross reference this site to a specific protein in the Proteome. We recommend uniprot IDs for naturally occurring proteins.
* :code:`position` is the position in the protein this site is found (noting that the first position in a protein is position 1)
* :code:`site type` is a free-form string that describes the type of the site. This can be anything, and is used for site selection in SHEPHARD
* :code:`symbol` is some kind of symbolic information that is ascribed to the site. Because this is a required field, if no symbolic information makes sense write ``None`` here, which is read in as ``None`` (i.e. no symbol).
* :code:`value` is some kind of numerical information that is ascribed to the site. Because this is a required field, if no numerical information makes sense write ``None`` here, which is read in as ``None`` (i.e. no value).
* Note that a Site whose symbol or value is unset (``None``) is written out as the literal string ``None`` in that column, and is read back in as ``None`` again, so Sites round-trip through a Sites file unchanged.
* :code:`key:value` the remainder of the file is made up of key:value pairs which allow arbitrary metadata to be associated with each site. The colon ':' character splits two strings, where the first is a key and second a value. These become accessible via the site's :code:`attributes` properties.


Domain files
------------

Domain files are tab-separated files where each line represents a different domain. Domains represent contiguous regions along the sequence and are useful for defining folded regions, disordered regions, or any other kind of annotation where a discrete region can be assigned.

Each line has four or more columns and uses the following format:

.. code-block:: 
		   
   Unique_ID     start    end    domain_type    [   key1:value1    key2:value2     ...keyn:valuen  ]

Here:

* :code:`Unique_ID` is a unique identifier for a protein that will be used to cross reference this domain to a specific protein in the Proteome. We recommend uniprot IDs for naturally occurring proteins.
* :code:`start` is the start position in the protein where the domain is found (noting that the first position in a protein is position 1)
* :code:`end` is the end position in the protein where the domain is found (noting that the first position in a protein is position 1)
* :code:`domain_type` is a free-form string that describes the type of the domain. This can be anything, and is used for domain selection in SHEPHARD
* :code:`key:value` the remainder of the file is made up of key:value pairs which allow arbitrary metadata to be associated with each domain. The colon ':' character splits two strings, where the first is a key and the second a value. These become accessible via the domain's :code:`attributes` properties. key:value attributes are OPTIONAL


Track files
------------

Track files are tab-separated files where each line represents a distinct track. Tracks represent vectorial information that maps a specific number or symbol to a protein sequence on a per-residue basis. Each track has a variable number of columns, that corresponds to 2 + the number of residues in the protein. Tracks are useful where some type of analysis reveals a continuous output that can be projected along the sequence. If, on the other hand, your analysis reveals discrete regions or positions, Domains or Sites might be more appropriate, respectively.

The format of a track file is as follows: 

.. code-block:: 
		   
   Unique_ID     track_name    v1     v2     v3    ...   vn

Here:

* :code:`Unique_ID` is a unique identifier for a protein that will be used to cross reference this track to a specific protein in the Proteome. We recommend uniprot IDs for naturally occurring proteins. 
* :code:`track_name` is a free-form string that describes the type of the track. This can be anything, and is used for track selection in SHEPHARD


The remainder of the file (:code:`v1`, :code:`v2`, :code:`vn`) are values or symbols that should map to each residue, such that each residue has a value or symbol in the track file. When reading in a track file, an error will occur if the number of symbols/values does not match the protein length.

Tracks must be EITHER all numerical or all symbolic, and when read in the user has to specify which they are. This reflects the fact that Track objects are either symbolic- or value-based.

Note that, unlike Sites, Domains, and Proteins, Track files do not carry attributes. Track objects *can* hold attributes in memory (see ``Track.add_attribute()``), but these are not written to (or read from) a Tracks file — if you need per-Track metadata to persist, store it as a Protein attribute instead.



Protein attribute files
-------------------------

Protein attribute files are tab-separated files where each line represents a collection of attributes that can be assigned to a given protein. Protein attributes are useful for metadata that has no specific sequence-positional relevance, such as sub-cellular localization, GO annotation, concentration etc.

The format of a protein attribute file is as follows: 

.. code-block:: 
		   
   Unique_ID    key1:value1   [ key2:value2     ...keyn:valuen   ]

Here:

* :code:`Unique_ID` is a unique identifier for a protein that will be used to cross reference this set of attributes to a specific protein in the Proteome. We recommend uniprot IDs for naturally occurring proteins. 
* :code:`key:value` the remainder of the file is made up of key:value pairs which allow arbitrary metadata to be associated with each protein. The colon ':' character splits two strings, where the first is a key and second a value. These become accessible via the Protein's :code:`attributes` properties. A line with a unique_ID but no attributes is ignored.


Protein files
-------------------------

For consistency, SHEPHARD also allows entire proteins to be read/written via Protein files which follows the same structure as the other SHEPHARD interface files. In general our suggested workflow for analysis/annotation involves keep protein sequence information within FASTA files and then storing protein annotations in the various SHEPHARD files listed above. However, it can be useful to distribute sequence information with attributes and other identifying information directly connected in a single file, so the Protein file read/write functions enable this.


The format of a protein file is as follows: 

.. code-block:: 
		   
   Unique_ID    name    sequence    [key1:value1     ...keyn:valuen   ]

Here:

* :code:`Unique_ID` is a unique identifier for a protein that will be used to cross reference this set of attributes to a specific protein in the Proteome. We recommend uniprot IDs for naturally occurring proteins.
* :code:`name` is the protein name (i.e. information associated with the name field in the Protein object)
* :code:`sequence` is the amino acid sequence of the protein		
* :code:`key:value` the remainder of the file is made up of key:value pairs which allow arbitrary metadata to be associated with each protein. The colon ':' character splits two strings, where the first is a key and second a value. These become accessible via the Protein's :code:`attributes` properties.

Note that each unique_ID can appear only once in a Proteins file; a duplicate unique_ID raises an ``InterfaceException`` that is not covered by ``skip_bad``.


Domain attribute files
-------------------------

The ``si_domains.add_domain_attributes_from_file()`` function does not use a separate file format; instead it reads a standard Domains file (see above). Each domain in the file is matched to an existing Domain in the Proteome by its unique_ID, start, end, and domain type. The attributes of a matched domain are added to the existing Domain, while a domain that does not match an existing Domain is added as a new Domain (unless ``add_new=False``).
