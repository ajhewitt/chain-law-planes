# Changes

## Version 2.3 (in preparation)

No statement and no proof has changed, and all numbers are those of version 2.2.

- Section 7, *Symmetry and interference*: symmetry gives the chain law at every rank, if every pure state has a filter; and if the transition probabilities of a projective state space are symmetric, it has the covering law and no third-order interference (*Filters leave pure states pure*).
- Bibliography: Hewitt (*Filters leave pure states pure*). The companion paper is cited by its version 2.2, with the DOI of that version and the DOI for all versions.
- Nine references that were only named are left out: Bugajska (1974), Bugajska and Bugajski (1973), Deliyannis (1976), Greechie (1978), Mączyński (1973, 1974), Niestegge (*Bit symmetry entails the symmetry of the quantum transition probability*), Pool (*Semimodularity and the logic of quantum mechanics*, 1968) and Zabey (1975).
- `.zenodo.json`: the description is the abstract alone; the link to the PDF and the contents of the record are in the notes, and the companion paper is listed as a cited work.

## Version 2.2 (December 2026)

The maximum in place of the sum is left out: Section 5 and Appendix D of version 2.1, with Theorem 7 and Corollary 8, are removed, and the paper no longer refers to them. Version 2.1 on Zenodo keeps them. Theorems 1–6, Sections 1–4, Appendices A–C and all equations keep their numbers.

- Section 5 and Appendix D are removed, and so are the passages on the maximum in the abstract, the introduction, Remark 4.1(b) and Section 9 (now 8). Triangle buildings no longer occur, so the keyword and MSC 51E24 are dropped.
- `anc/`: the scripts `possibility_building_check.py`, `gauge_edge_check.py`, `edge_polarity_check.py`, `exotic_building_check.py`, `pappus_lemma_check.py`, `pappus_identity_check.py` and `apartment_lemma_check.py`, with their recorded runs and `exotic_building_certificate.txt`, are removed.
- The paper on Hermitian spaces is cited, as before, by the numbers of its version 2.1; its Theorem 4, Definition 4.2, Example 4.4 and Proposition 4.11, which version 2.1 of this paper cited for the maximum, are no longer cited.
- Bibliography: Cartwright, Mantero, Steger and Zappa (1993), Cartwright, Młotkowski and Steger (1994), Garrett (1997), Meierfrankenfeld and Hall (2006), Norledge (2021), Ronan (1989), Rousseau (2004), Struyve and Van Maldeghem (2011), Tits (1981) and Van Maldeghem (1988), cited only in Section 5 and Appendix D, are removed.

Old and new numbers:

| Version 2.1 | Version 2.2 |
|---|---|
| Section 5, Appendix D | removed |
| Section 6, Theorem 9, Corollary 10 | Section 5, Theorem 7, Corollary 8 |
| Section 7, Definition 7.1, Theorem 11, Lemmas 7.2–7.5, Remark 7.6 | Section 6, Definition 6.1, Theorem 9, Lemmas 6.2–6.5, Remark 6.6 |
| Sections 8 and 9 | Sections 7 and 8 |
| Appendix E | Appendix D |

Since version 2.1, also:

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
