# Changes

## Version 2.2 (in preparation)

Every theorem, lemma, proposition, example, remark, appendix and equation that version 2.1 numbered keeps its number.

- Section 8, *Test spaces and the projection postulate*: Zhong's transition probability spaces, which have the chain law among their axioms and whose representation needs four mutually orthogonal states, are named beside Guz's axiomatics; the question he leaves open on the division ring has the same answer. Bibliography: Zhong (2015).
- `.zenodo.json`: the description gives a link to the PDF, the current abstract and the companion paper's DOI.

## Version 2.1 (December 2026)

Every theorem, lemma, proposition, example, remark, appendix and equation that version 2 numbered keeps its number.

- Remark 4.1(b): the transition possibilities on planes that are not Moufang do not come from transition probabilities on the plane, as limits or as orders of magnitude, since the plane carries none; on the plane of an anisotropic Hermitian space of dimension 3 the symmetric ones are the absolute values of q(v)⁻¹q(v_P), and over ℚ(t), for forms whose coefficients have positive lowest terms, the transition possibility of the t-adic absolute value is a limit of transition probabilities (Proposition 4.11 of the companion paper and the discussion after it).
- Appendix D, (D1): the proof now rests on Van Maldeghem's Proposition 4.1.3, 4.3.1 and Lemma 4.3.5 instead of his inverse-limit theorem (Theorem 4.4 with Corollary 5.2.2), whose printed proof leaves two steps brief. The statement of (D1) is unchanged.
- Appendix D: the definition of a triangle presentation is also cited to §1 of Cartwright, Młotkowski and Steger.
- Title page: the affiliation gives the city, Boston, MA, USA; the Mathematics Subject Classification (2020) and keywords are added.
- Abstract: shortened to at most 250 words, for journal submission.
- A section *Statements and Declarations* before the bibliography: funding, competing interests, data and code availability, and the use of AI tools.
- Bibliography and *Code availability*: the companion paper and this repository are cited by the DOIs of their Zenodo records for all versions, 10.5281/zenodo.25033266 and 10.5281/zenodo.25033319.
- `anc/`: `moufang_frames_check.py`, `planes_charts_check.py`, `planes_symmetry_check.py` and `planes_translations_check.py` find the scripts they import by `os.path.abspath`; their output is unchanged.
- `sn/`: the paper in Springer Nature's journal template, generated from the source by `sn/make_sn.py`, with the class file `sn-jnl.cls` from Springer Nature's template package of December 2024.

## Version 2 (December 2026)

Every theorem, lemma, proposition, example, remark, appendix and equation that version 1 numbered keeps its number.

- Section 5, after Remark 5.3: Proposition 5.4 (a vertex that the polarity moves, under a condition on its residue, gives a transition possibility whose transpose comes from the image vertex), Proposition 5.5 (at an edge that the polarity reverses without fixing a chamber, the weighted geometric means of the transition possibilities of the two ends form a segment of transition possibilities whose midpoint is the only symmetric one; on the building of PGL₃(ℚ₃) this segment is the family of gauges of the companion paper's Example 4.4), and Proposition 5.6 (a locally finite triangle building with residues PG(2, 3) and such a polarity, whose plane at infinity is not Moufang). Remark 5.3(c), the abstract, the introduction and the conclusions point to them.
- Appendix D: the proofs of Propositions 5.4–5.6, with Lemma D.3 (an edge reversed by the polarity), Lemma D.4 (coordinates at a vertex), Lemma D.5 (if the residues are PG(2, 3) and the plane at infinity is Moufang, Pappus's theorem holds among the vertices at distance 2 from a vertex), the example (a triangle presentation of order 3, its polarity, and a Pappus hexagon at distance 2 that does not close), Lemma D.6 (walls in the Coxeter complex of type Ã₂) and Lemma D.7 (a vertex lies in the apartment of a triangle at infinity when the traces of its points there are not collinear). From Lemma D.7 come proofs of Van Maldeghem's Lemmas 4.1.4 and 4.3.6, on which the facts (D1)–(D3) about the depth rest.
- The proof of Theorem 7 now coordinatizes the residue through Lemma D.4, at any vertex.
- Appendix E and `anc/`: five new scripts, `edge_polarity_check.py`, `exotic_building_check.py` (with `exotic_building_certificate.txt`), `pappus_lemma_check.py`, `pappus_identity_check.py` and `apartment_lemma_check.py`, with their recorded runs.
- Bibliography: Cartwright, Mantero, Steger and Zappa (1993); Cartwright, Młotkowski and Steger (1994); Garrett (1997); Rousseau's lecture notes on Euclidean buildings. The entry for the companion paper gives the address of its repository.
- Small changes of wording elsewhere.
