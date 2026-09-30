# Compiling SHEPHARD's documentation

The docs for this project are built with [Sphinx](http://www.sphinx-doc.org/en/master/) and are hosted on [Read the Docs](https://shephard.readthedocs.io/). To compile the docs locally, first install SHEPHARD itself (so autodoc can import it) along with the documentation requirements. From the root of the repository run:

```bash
pip install -e .
pip install -r docs/requirements.txt
```

(or, if you prefer conda, `conda install sphinx sphinx_rtd_theme`).

Once installed, you can use the `Makefile` in this directory to compile static HTML pages by running:

```bash
make html
```

The compiled docs will be in the `_build` directory and can be viewed by opening `index.html` (which may itself be inside a directory called `html/` depending on what version of Sphinx is installed).

To check the docs build cleanly (treating warnings as errors, as you should before pushing) run the following from the root of the repository:

```bash
python -m sphinx -b html -W --keep-going docs docs/_build/html
```
