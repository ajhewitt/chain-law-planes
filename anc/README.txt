Ancillary files for
A. Hewitt, Transition probabilities on orthocomplemented projective planes (2026).

Appendix D of the paper says what each script checks. Each script's docstring gives the details and
the arguments of the recorded runs.

  chain_law_additions_check.py    Section 3 and Appendix A: Proposition 3.1, Remark 3.2 and part (a)
                                  of Theorem 2 (Parts O and H). Its Part G concerns the companion paper,
                                  "Transition probabilities with the chain law fix the scalars of a
                                  Hermitian space".
  moufang_polarity_check.py       Appendix B: Lemmas B.3-B.6 and B.8.
  moufang_frames_check.py         Definition 3.3 and Theorems 2 and 3.
  planes_symmetry_check.py        Appendix C: Lemmas C.2-C.5, Proposition C.6 and the proof of
                                  Theorem 5.
  planes_charts_check.py          Appendix C: Lemma C.8(a) and (b), Propositions C.9 and C.11, equations
                                  (6)-(9), and step (iii) of the proof of Theorem 6.
  planes_translations_check.py    Appendix C: Lemmas C.2(b), C.3 and C.8(c), Proposition C.9(a) and
                                  (c), and steps (B1), (B2) and (B5) of the proof of Theorem 6.
  *_run.txt                       the recorded output of each script.

chain_law_additions_check.py needs Python 3 and the library SymPy; the other five need only the
Python 3 standard library. All arithmetic is exact. Run them from this folder:

  python3 -I -B chain_law_additions_check.py
  python3 -I -B moufang_polarity_check.py
  python3 -I -B moufang_frames_check.py
  python3 -I -B planes_symmetry_check.py SEED TRIALS
  python3 -I -B planes_charts_check.py SEED TRIALS SUB          (SUB is C, H or O)
  python3 -I -B planes_translations_check.py SEED TRIALS SUB

Four of the scripts load moufang_polarity_check.py from this folder, directly or through
planes_charts_check.py, so keep the files together.

The scripts check identities on planes where they must hold. They do not test the proofs. The
scripts for the maximum in place of the sum, which version 2.1 of this paper included, are not
part of version 2.2; the record of version 2.1 on Zenodo keeps them.
