# AI_INDEX

Machine-oriented index of this package. Theorem, lemma and equation numbers refer to [`manuscript.pdf`](manuscript.pdf).

- Title: The fourth-order loss of independent-run inputs on the binary deletion channel: a proposed proof of the Kanoria–Montanari conjecture, and the price of finite run memory
- Version 0.1.0-candidate. DOI [10.5281/zenodo.25110392](https://doi.org/10.5281/zenodo.25110392) (concept DOI [10.5281/zenodo.25110391](https://doi.org/10.5281/zenodo.25110391)). Repository https://github.com/ipitchford/deletion-channel-run-history. Page https://evidencepress.org/releases/deletion-channel-run-history/
- Author: Anonymous. Licences: text, figures and outputs CC0-1.0; code MIT ([LICENSE.md](LICENSE.md), [licences/](licences/)).
- Status: AI-assisted; internally checked (proofs read by an AI reviewer and audited adversarially by a second AI model; neither is peer review); not peer reviewed; not formalised. The scripts check finite statements and numerical values only. All results are asymptotic as the deletion probability d tends to zero.
- Field: information theory (capacity of the binary deletion channel, small-deletion asymptotics), probability, thermodynamic formalism.
- Problem addressed: Y. Kanoria and A. Montanari, "Optimal coding for the binary deletion channel with small deletion probability", IEEE Trans. Inf. Theory 59(10):6192–6219, 2013 (doi:10.1109/TIT.2013.2262020), Conjecture VI.4 on p. 6214 (Conjecture 6.4 in arXiv:1104.5546): the specified independent-run source X† has I(X†) = C − Θ(d⁴). Also their remark on p. 6193 (can i.i.d. runs achieve capacity on an interval?) and the open questions of their Section VI.
- Units: nats per input bit unless stated; divide by ln 2 for bits.

## Claims

| Id | Statement (short) | Location | Status | Evidence |
|---|---|---|---|---|
| D1 | C(d) − I_d(X†) = K d⁴ + O(d⁵) with K = 19.5251513330126176… nats (28.168839 bits) > 0; C − C_run = Θ(d⁴), so no source with independent run lengths achieves capacity on any [0, d₀). The converse holds for all input laws. | Theorems 1 and 3 (Sections 4–7) | Proved | Proof; second-model audit; [`evidence/numbers.txt`](evidence/numbers.txt), [`evidence/series.txt`](evidence/series.txt), [`evidence/montecarlo.txt`](evidence/montecarlo.txt) |
| D1a | C(d) + b(d) = (1 − d) P(g_R) + O(e^{−cR}) for d ≤ c₀R^{−6}, uniformly over input laws (capacity as the pressure of an explicit output potential). | Theorem 1 (Sections 4–5) | Proved | Proof; [`evidence/inverse.txt`](evidence/inverse.txt) (example of the signed inverse) |
| D2 | C(d) + b(d) has an asymptotic expansion in powers of d to every fixed order. Convergence is not claimed. | Theorem 2 (Section 6) | Proved | Proof; first two coefficients reproduce A₁, A₂ of Kanoria–Montanari ([`evidence/series.txt`](evidence/series.txt)) |
| D2a | Through order d³, I_d(X†) + b(d) has the same expansion as C(d) + b(d); the cubic capacity coefficient is that of I_d(X†). | Corollary 1.1 | Proved (immediate from Theorems 2 and 3) | Proof |
| D3a | Order matters: for two 36-bit words U, V with the same runs, any input within o(d⁴) of capacity has Pr(U) − Pr(V) = 2^{−36} ln(156250000/600362847) d² + o(d²). | Theorem 4 (Section 7) | Proved, exact finite computation | [`evidence/result.txt`](evidence/result.txt), [`evidence/witness.txt`](evidence/witness.txt), [`evidence/vff.txt`](evidence/vff.txt) |
| D3b | For fixed run-window memory k (class M_k) or k hidden run-boundary states (class H_k), the loss is Θ_k(d⁴); it is o(d⁴) iff the memory grows. | Theorem 5 (Section 8) | Proved | Proof; [`evidence/witness.txt`](evidence/witness.txt) (closed form of the alternating family) |
| D3c | C − C_{M_k} = K_k d⁴ + o(d⁴), K_k = ½E(h − h_k)², K_k ~ 2·2^{−k}/k²; K₀ = 0.0888939646 nats. | Theorem 6 (Section 9), Lemma 9.1 | Proved | [`evidence/numbers.txt`](evidence/numbers.txt), [`evidence/factorisation-18.txt`](evidence/factorisation-18.txt), [`evidence/series.txt`](evidence/series.txt), [`evidence/hazard.txt`](evidence/hazard.txt) |
| D4 | Uniform in k: \|√Δ_k − d²√K_k\| ≤ C₁d³ + C₁d(log₂(1/d))^{B₁}d²√K_k; hence Δ_k = O(d⁶) iff k ≥ 2log₂(1/d) − 2log₂log₂(1/d) − O(1). An explicit run-ending rule attains the bound; its window constant A₀ is not explicit. | Theorem 7 (Section 10) | Proved; most intricate; no numerical check possible | Proof; second-model audit; [`evidence/source.txt`](evidence/source.txt) (numerical implementation of the rule) |
| D5 | Interval enclosures of K, K − K₀, K₀/K and K₀,…,K₅, K₈, with analytic tail bounds. | Section 11, Appendix A | Rigorous enclosures | [`evidence/numbers.txt`](evidence/numbers.txt); independent recomputation [`evidence/series.txt`](evidence/series.txt); [`evidence/envelopes.txt`](evidence/envelopes.txt) |

## Key objects

- Source X† (Kanoria–Montanari): independent alternating runs with law p_k = 2^{−k}(1 + d z_k), z_k = k ln k − a k, a = ½E[G ln G] ≈ 0.8931418.
- Alignment identity (3): I = H(Y) − n b(d) + E L_d(X), with L_d(x) = E_D ln N(x, D).
- Output potential g_R (7) of range 2R; inverse thinning parameter ξ = −d/(1 − d).
- Run decomposition (21) of the second-order reward J (20); increment Υ (23); hazard correction h (24).
- Witness words U = ω101101ω, V = ω101011ω, ω = (00100)³.

## Replay

From `code/`, run `bash reproduce.sh` (Python 3.10 or later, standard library only, one thread, about 4 minutes, peak memory about 40 MB; set `PYTHON=<interpreter>` if `python3` is not a working interpreter). It writes to `code/replay-output/`, which must not exist beforehand, compares every exact output byte for byte with [evidence/](evidence/), lets the two floating-point programs test their own tolerances, and ends `ALL check STEPS COMPLETED`. Runner: [code/reproduce.sh](code/reproduce.sh). Records: [REPLAY_RECEIPT.md](REPLAY_RECEIPT.md), [ENVIRONMENT.txt](ENVIRONMENT.txt), [VERIFICATION.md](VERIFICATION.md). GitHub CI ([.github/workflows/verify.yml](.github/workflows/verify.yml)) checks the digests and reruns every program except the three-minute exhaustive `check_factorisation.py` on Linux.

## Related work

Two public, AI-generated notes of 3 and 7 December 2026 in the Agentic Information Theory repository (folder attempts/deletion-channel-small-d-asymptotics/, revision 4b4561a2), marked unverified there, contain parts of the argument: the note of 3 December gives an exponential localisation of the alignment term for near-fair inputs, the output run law of the renewal source and an expansion of the information rate of that specific source to every order; the note of 7 December claims the lower-bound direction of the conjecture and introduces the anchor used for the witness. Other unverified notes in the same folder treat adjacent questions. The capacity characterisation is Dobrushin's (1967), as stated in Theorem II.1 of Kanoria and Montanari (2013), whose conjecture this is. The parity rule behind the output run law is Lemma 5 of Khodaiemehr, Feng and Duman (arXiv:2609.24908); the alternating-segment counting behind the run decomposition is related to Singhvi, Sabary, Bar-Lev and Yaakobi (arXiv:2407.10026). Section 1.6 of the paper states what each source contains.

## Scope and limits

All results are asymptotic as d tends to zero. No capacity bound at any fixed d follows: the constants in the error terms are not explicit, and no certified numerical cutoff is given for the run-ending rule. The memory threshold 2 log₂(1/d) − 2 log₂ log₂(1/d) − O(1) has a non-explicit constant. The asymptotic form 2·2^(−k)/k² overstates K_k at moderate k, by a factor of about 4.2 at k = 8 and 1.07 at k = 256 (Remark 9.5). Whether the capacity series converges, the cubic coefficient A₃ (by Corollary 1.1 the cubic coefficient of I_d(X†)) and a positive sixth-order loss above the threshold remain open. The losses are tiny at practical rates (about 3 × 10⁻⁷ bits per input bit at d = 0.01); the results are structural. The scripts check finite statements and numerical values only. Unrefereed candidate.

## Assurance

AI-assisted, internally checked, not peer reviewed, not formalised. Checks: step-by-step reconstruction of the proofs; a five-role AI-assisted review of the source draft; adversarial proof audits by a second AI model, one per headline claim; independently written exact programs (the run decomposition on all 524,286 words of lengths 1 to 18, the witness from first principles, the exact witness variance 2^−35, the signed inverse source on an example, the loss coefficients in 40-digit decimal arithmetic, which also reproduce the second-order constants of Kanoria and Montanari, an envelope scan and a Monte Carlo estimate of K); and a clean replay of every program at release with byte-identical outputs. These are AI-assisted checks, not peer review. See [REVIEW.md](REVIEW.md), [VERIFICATION.md](VERIFICATION.md) and [RESEARCH_GATES.json](RESEARCH_GATES.json).

## Files

- [`manuscript.tex`](manuscript.tex), [`manuscript.pdf`](manuscript.pdf): the paper.
- [`code/reproduce.sh`](code/reproduce.sh): runner; compares every exact output with [`evidence/`](evidence/).
- [`code/`](code/): Python sources (supplied programs and independently written programs; see README).
- [`evidence/`](evidence/): recorded outputs.
- [`README.md`](README.md), [`VERIFICATION.md`](VERIFICATION.md), [`REVIEW.md`](REVIEW.md), [`LICENSE.md`](LICENSE.md), [`licences/`](licences/), [`SHA256SUMS`](SHA256SUMS).
- Release records: [`CITATION.cff`](CITATION.cff), [`RESEARCH_GATES.json`](RESEARCH_GATES.json), [`REPLAY_RECEIPT.md`](REPLAY_RECEIPT.md), [`ENVIRONMENT.txt`](ENVIRONMENT.txt), [`.zenodo.json`](.zenodo.json), [`.github/workflows/verify.yml`](.github/workflows/verify.yml).
