# Transition probabilities on orthocomplemented projective planes

Alastair Hewitt (antÉ – Institute for Research in Anticipatory Systems), version 2.1, December 2026.

This repository holds the paper and the scripts that accompany it:

- `chain_law_projective_planes.tex`: the LaTeX source, a single file with no external figures;
- `chain_law_projective_planes.pdf`: the compiled paper;
- `anc/`: the ancillary scripts and their recorded runs; `anc/README.txt` lists what each script checks and how to run it.
- `sn/`: the same paper in the Springer Nature journal template, generated from the source by `sn/make_sn.py`; `sn/README.md` explains how.

An orthocomplemented projective plane carries a transition probability if and only if it is isomorphic to a subplane of the real, complex, quaternionic or octonionic projective plane closed under joins, meets and the orthocomplement, and every transition probability is then the restriction of the standard one. Without coordinates, the chain law makes the plane Moufang; coordinates then give the rest, with no classification of orthocomplementations. With the maximum in place of the sum, the chain law no longer forces the Moufang property: triangle buildings with a polarity give orthocomplemented planes that are not Moufang and carry symmetric transition possibilities other than the trivial one. Such buildings can have finite residues: when the polarity reverses an edge without fixing a chamber, the transition possibilities read from the two ends of the edge are transposes of each other, their weighted geometric means form a segment whose midpoint is the only symmetric one, and an exotic triangle building of order 3 has such a polarity and a plane at infinity that is not Moufang.

The companion paper, *Transition probabilities with the chain law fix the scalars of a Hermitian space*, is at [ajhewitt/chain-law-hermitian](https://github.com/ajhewitt/chain-law-hermitian) and on Zenodo, [doi:10.5281/zenodo.25033266](https://doi.org/10.5281/zenodo.25033266); the two papers cite each other.

## Building the PDF

Run `pdflatex chain_law_projective_planes.tex` three times, for the references. The source uses the class `amsart` and the packages `amsmath`, `amssymb`, `amsthm`, `fontenc`, `inputenc`, `lmodern`, `tikz`, `geometry` and `hyperref`, all part of the standard LaTeX distributions.

## Running the checks

The scripts check identities on planes where they must hold, the steps of one construction, and one explicit example; they do not test the proofs. The scripts need Python 3; `chain_law_additions_check.py` and `pappus_identity_check.py` also need SymPy. All arithmetic is exact. For example:

```
cd anc
python3 -I -B exotic_building_check.py
```

Each script ends by reporting whether its checks passed, and the `*_run.txt` files hold the recorded runs. Some scripts also take the option `--mutate`, which alters the claims they check; they must then report failures. `anc/README.txt` names these scripts and gives the command for each run.

## Versions

This branch, `next`, holds the work toward version 2.2. It may change before the release and is not archived; the released version 2.1 is on `main` and on Zenodo, where [doi:10.5281/zenodo.25033319](https://doi.org/10.5281/zenodo.25033319) refers to all versions. [`CHANGES.md`](CHANGES.md) lists what has changed since version 2.1, and what changed in the earlier versions.

## Licence

The paper and the scripts are licensed under the [Creative Commons Attribution 4.0 International licence](https://creativecommons.org/licenses/by/4.0/) (CC BY 4.0); see [`LICENSE.md`](LICENSE.md).

The class file `sn/sn-jnl.cls` is Springer Nature's and is distributed under the LaTeX Project Public License 1.3c; it is not covered by this licence.

## Contact

Alastair Hewitt, hewitt@ante.institute, ORCID [0009-0005-0373-993X](https://orcid.org/0009-0005-0373-993X).
