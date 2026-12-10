# soxspipe



[![](https://zenodo.org/badge/DOI/10.5281/zenodo.8038264.svg)](https://zenodo.org/doi/10.5281/zenodo.8038264) 




<!-- INFO BADGES -->  

[![](https://img.shields.io/pypi/pyversions/soxspipe)](https://pypi.org/project/soxspipe/)
[![](https://img.shields.io/pypi/v/soxspipe)](https://pypi.org/project/soxspipe/)
[![](https://img.shields.io/conda/vn/conda-forge/soxspipe)](https://anaconda.org/conda-forge/soxspipe)
[![](https://static.pepy.tech/badge/soxspipe/month)](https://pepy.tech/project/soxspipe)
[![](https://img.shields.io/github/license/thespacedoctor/soxspipe)](https://github.com/thespacedoctor/soxspipe)

<!-- STATUS BADGES -->  

[![Required tests](https://github.com/thespacedoctor/soxspipe/actions/workflows/tests.yml/badge.svg?branch=develop)](https://github.com/thespacedoctor/soxspipe/actions/workflows/tests.yml)
[![](https://readthedocs.org/projects/soxspipe/badge/?version=main)](https://soxspipe.readthedocs.io/en/main/)
[![](https://img.shields.io/github/issues/thespacedoctor/soxspipe/type:%20bug?label=bug%20issues)](https://github.com/thespacedoctor/soxspipe/issues?q=is%3Aissue+is%3Aopen+label%3A%22type%3A+bug%22+)

*The data-reduction pipeline for the SOXS instrument* (a python package with command-line tools).

Documentation for soxspipe is hosted by [Read the Docs](https://soxspipe.readthedocs.io/en/main/) ([development version](https://soxspipe.readthedocs.io/en/develop/) and [main version](https://soxspipe.readthedocs.io/en/main/)). The code lives on [github](https://github.com/thespacedoctor/soxspipe). Please report any issues you find [here](https://github.com/thespacedoctor/soxspipe/issues).

## Installation

The best way to install or upgrade soxspipe is to use `conda` to install the package in its own isolated environment, as shown here:

``` bash
conda create -n soxspipe python=3.12 soxspipe -c conda-forge
conda activate soxspipe
```

If you have previously installed soxspipe, a warning will be issued stating that a conda environment already exists; select 'y' when asked to remove the existing environment.

To check the installation was successful run `soxspipe -v`. This should return the version number of the install.

## Testing

Install the test dependencies and run the required offline suite with Python 3.12:

```bash
python -m pip install -e ".[tests]"
python -m pytest tests/unit tests/integration -m "not slow"
```

The real-data acceptance test is opt-in. The `Real-data tests` GitHub Actions workflow runs on pull requests into `main` and on manual dispatch. It is not a required check, so read its result on the release pull request before you merge. It downloads the immutable archive named by `tests/real_data/manifest.json`, verifies it, creates a disposable workspace, and runs the NIR offset reduction and the VIS and NIR stare reductions. To run the acceptance assertions locally after preparing that workspace, set `SOXSPIPE_REAL_DATA_DIR` to its absolute path:

```bash
SOXSPIPE_REAL_DATA_DIR=/absolute/path/to/workspace python -m pytest tests/real_data
```

### Checking products with fitsverify

Every FITS file that the pipeline writes must pass `fitsverify` with no warnings and no errors. To check the products of a reduction, install `fitsverify` (it comes with CFITSIO, for example `brew install cfitsio`) and run:

```bash
python tools/fitsverify_products.py /path/to/workspace
```

The tool checks the `*.fits` files in the `reduced` and `qc` folders of the workspace. When the folder has neither, it checks every `*.fits` file below it. It always skips folders named `raw`. It prints each file that has a warning or an error, with the messages, and then a summary line. The exit status is 0 when all files pass, 1 when a file has a warning or an error, and 2 when the check cannot run. CI does not run this check, because `fitsverify` is an external program.

## How to cite soxspipe

If you use `soxspipe` in your work, please cite using the following BibTeX entry: 

```bibtex
@software{Young_soxspipe,
    author = {Young, David R. & Landoni, Marco},
    doi = {10.5281/zenodo.8038264},
    license = {GPL-3.0-only},
    title = {{soxspipe. The SOXS data-reduction pipeline}},
    url = {https://zenodo.org/doi/10.5281/zenodo.8038264}
}
```
