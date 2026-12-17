# Transition probabilities on orthocomplemented projective planes

Alastair Hewitt (antÉ – Institute for Research in Anticipatory Systems), version 2.2, December 2026.

This repository holds the paper and the scripts that accompany it:

- `chain_law_projective_planes.tex`: the LaTeX source, a single file with no external figures;
- `chain_law_projective_planes.pdf`: the compiled paper;
- `anc/`: the ancillary scripts and their recorded runs; `anc/README.txt` lists what each script checks and how to run it.
- `sn/`: the same paper in the Springer Nature journal template, generated from the source by `sn/make_sn.py`; `sn/README.md` explains how.

An orthocomplemented projective plane carries a transition probability if and only if it is isomorphic to a subplane of the real, complex, quaternionic or octonionic projective plane closed under joins, meets and the orthocomplement, and every transition probability is then the restriction of the standard one. Without coordinates, the chain law makes the plane Moufang; coordinates then give the rest, with no classification of orthocomplementations. Under the second set of axioms of Cassinelli and Lahti, in finite dimension, the model at height three is that of H_3(K) with K the real, complex, quaternionic or octonionic numbers, and on test spaces with finite tests the same conditions leave only these planes as factors of height three.

The companion paper, *Transition probabilities with the chain law fix the scalars of a Hermitian space*, is at [ajhewitt/chain-law-hermitian](https://github.com/ajhewitt/chain-law-hermitian) and on Zenodo, [doi:10.5281/zenodo.25033266](https://doi.org/10.5281/zenodo.25033266); the two papers cite each other, and this version cites the companion paper's version 2.1. Version 2.1 of this paper also treated the maximum in place of the sum; version 2.2 leaves it out.

## Building the PDF

Run `pdflatex chain_law_projective_planes.tex` three times, for the references. The source uses the class `amsart` and the packages `amsmath`, `amssymb`, `amsthm`, `fontenc`, `inputenc`, `lmodern`, `tikz`, `geometry` and `hyperref`, all part of the standard LaTeX distributions.

## Running the checks

The scripts check identities on planes where they must hold; they do not test the proofs. The scripts need Python 3; `chain_law_additions_check.py` also needs SymPy. All arithmetic is exact. For example:

```
cd anc
python3 -I -B moufang_polarity_check.py
```

Each script ends by reporting whether its checks passed, and the `*_run.txt` files hold the recorded runs. `anc/README.txt` gives the command for each run.

## Versions

This is version 2.2, which leaves out the maximum in place of the sum. Version 2.1, which contains it and which version 2.1 of the companion paper cites, stays on Zenodo, where [doi:10.5281/zenodo.25033319](https://doi.org/10.5281/zenodo.25033319) refers to all versions. [`CHANGES.md`](CHANGES.md) lists what has changed since version 2.1, with the old and new numbers, and what changed in the earlier versions.

## Licence

The paper and the scripts are licensed under the [Creative Commons Attribution 4.0 International licence](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0); see [`LICENSE.md`](LICENSE.md).

The class file `sn/sn-jnl.cls` is Springer Nature's and is distributed under the LaTeX Project Public License 1.3c; it is not covered by this licence.

## Contact

Alastair Hewitt, hewitt@ante.institute, ORCID [0009-0005-0373-993X](https://orcid.org/0009-0005-0373-993X).
