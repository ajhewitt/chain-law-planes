Ancillary files for
A. Hewitt, Transition probabilities on orthocomplemented projective planes (2026).

Appendix E of the paper says what each script checks. Each script's docstring gives the details and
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
  possibility_building_check.py   Section 5 and Appendix D: the steps of the proof of Lemma D.1 on
                                  PG(2, 101), and (D3), (K1), (K2), (T2'), (T3) and |q(w)| = N(w)^2 for the
                                  depth at the standard lattice of PG(2, Q((t))) (Remark 5.3(a)).
  gauge_edge_check.py             Remark 5.3(b): the gauges of Example 4.4 of the companion paper as
                                  norms on an edge of the building of PGL_3(Q_3).
  edge_polarity_check.py          Propositions 5.4 and 5.5 and Lemma D.3 on the lattice model of
                                  Remark 5.3(b): the edge that the polarity reverses, its four chambers,
                                  the condition (E_v), Pi_v = Pi_{N_3} and Pi_w = Pi_{N_1/3}, (T2') for the
                                  segment, Corollary 4.3.10 of Van Maldeghem, and the printed form of (APP).
  exotic_building_check.py        Proposition 5.6 and Appendix D: the triangle presentation, the polarity
                                  and its edge, the structure V_2(1), and Pappus hexagons of V_2(1) that do
                                  not close, one for each flag of R(1); controls over Z/9 and F3[t]/(t^2).
  exotic_building_certificate.txt the recorded failing hexagons, written by exotic_building_check.py.
  pappus_lemma_check.py           Lemmas D.4 and D.5: the Pappus hexagons of PG(2, 3), the formulas of the
                                  closing step over Z/9 and F3[t]/(t^2) and their failure over a skew ring,
                                  and the steps of Lemmas D.4 and D.5 on the building of PGL_3(Q) at 3.
  pappus_identity_check.py        Lemma D.5: the rational function of the closing step is 0.
  apartment_lemma_check.py        Lemma D.6, and the distance formula in the proof of Lemma 4.3.6 of
                                  Van Maldeghem given in Appendix D.
  *_run.txt                       the recorded output of each script.

chain_law_additions_check.py and pappus_identity_check.py need Python 3 and the library SymPy; the
other eleven need only the Python 3 standard library. All arithmetic is exact. Run them from this
folder:

  python3 -I -B chain_law_additions_check.py
  python3 -I -B moufang_polarity_check.py
  python3 -I -B moufang_frames_check.py
  python3 -I -B planes_symmetry_check.py SEED TRIALS
  python3 -I -B planes_charts_check.py SEED TRIALS SUB          (SUB is C, H or O)
  python3 -I -B planes_translations_check.py SEED TRIALS SUB
  python3 -I -B possibility_building_check.py
  python3 -I -B gauge_edge_check.py
  python3 -I -B edge_polarity_check.py
  python3 -I -B exotic_building_check.py
  python3 -I -B pappus_lemma_check.py
  python3 -I -B pappus_identity_check.py
  python3 -I -B apartment_lemma_check.py

possibility_building_check.py, gauge_edge_check.py and edge_polarity_check.py also take the option
--mutate, which alters the claims they check; they must then report failures.

Four of the scripts load moufang_polarity_check.py from this folder, directly or through
planes_charts_check.py, so keep the files together.

The scripts check identities on planes where they must hold, the steps of one construction, and one
explicit example. They do not test the proofs.
