# SHEPHARD package data

This directory holds data files that ship with SHEPHARD, and which can be located from an installed copy of SHEPHARD using `shephard.get_data()`, e.g.

```python
import shephard
fasta_file = shephard.get_data('test_data/testset_1.fasta')
```

## Manifest

* `test_data/` - the test set used by the SHEPHARD test suite and in the documentation examples. `testset_1.fasta` is a small set of human proteins (downloaded from UniProt), and the `TS1_*.tsv` files are SHEPHARD-compliant Domains, Sites, Tracks, Protein attribute and Proteins files that annotate them. The `ts1_bonus_sites_bad*.tsv` files are deliberately malformed, and are used to test error handling.
* `look_and_say.dat` - first entries of the "Look and Say" integer series (sequence [A005150](https://oeis.org/A005150)). This is a leftover from the template the SHEPHARD repository was created from, and is not used by SHEPHARD.

Note that everything in this directory is included in every SHEPHARD installation, so please do not add large files here.
