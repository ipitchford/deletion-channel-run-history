# Record of AI-assisted checking

This file records how the manuscript was checked. All of the checking was AI-assisted: the proofs were read by an AI reviewer and audited adversarially by a second AI model; neither is peer review. No human referee has assessed the paper. The file lists the objections that were raised and what was done about each.

## What was done

1. **Attempts to break the main claim.** The conjecture was read at its source: Kanoria and Montanari, IEEE Trans. Inf. Theory 59(10), 2013, Conjecture VI.4 on p. 6214 (Conjecture 6.4 in arXiv:1104.5546), together with the remarks on p. 6193, Remark I.2, Theorem VI.1 and the open questions of their Section VI. The definition of their source was compared between the theorem statement and the later sections; the natural-logarithm form is the one that normalises, and it is the one used. The unrestricted converse (the part that must hold for every input law) was reconstructed step by step: the posterior-entropy form of the alignment term, the cover and forest count, the uniform localisation, the penalty moment, the signed inverse of deletion and its positivity, and the shrinking-disc interpolation. A literature search, including works citing the 2013 paper, found no earlier resolution.
2. **Clean replay.** The five programs supplied with the original proposal were rerun in a fresh copy and reproduced their recorded outputs byte for byte.
3. **Structured multi-role review** of the original proposal. Five roles were covered: editor, methodology (rigour and reproducibility), domain specialist (information theory and the deletion-channel literature), a cross-disciplinary perspective (thermodynamic formalism and dynamics) and a devil's advocate. No step of any proof was found to be false, and no critical issue was raised. The main requests were for lemma-level structure, context and attribution.
4. **Independent code.** Eight programs were written separately from the supplied ones (see `VERIFICATION.md`). They recheck the run decomposition on all words of length at most 18 (the supplied check stopped at 12), the witness from first principles, the exact asymptotic variance of the witness indicator, the inverse source on an example with negative matrix entries, all loss coefficients in high-precision decimal arithmetic, the second-order constants of Kanoria and Montanari, the tail envelopes and a Monte Carlo estimate of K.
5. **Independent proof audits by a second AI model,** one prompt per headline claim (the conjecture with its unrestricted converse; the expansion to every order; positivity and the variance formulas; the uniform memory theorem; the numerical enclosures). Each prompt gave the definitions and full proof text and asked only for counterexamples and gaps, with no desired verdict.
6. **Sources and attribution.** Bibliographic records were checked against Crossref. The two public notes of 3 and 7 December 2026 were read at the cited revision, and the paper states what each already contains.

## Objections and dispositions

### Correctness and verification

| Objection | Disposition |
|---|---|
| The unrestricted converse was correct as far as could be reconstructed, but its load-bearing steps were interleaved in prose, and mask-dependent and mask-independent objects were not separated. | Section 4 now has separate lemmas for fixed survivors, the cover, the bad-word count and uniform localisation, and Section 5 for the penalty moment, the upper bound, block reset and thinning. Marking and selection are stated to depend on the input word only. |
| The uniform memory theorem (now Theorem 7) is the least-checked claim, and its threshold depends on a cubic error with no polynomial loss in the range. | Section 10 is now lemma-structured (second derivative near zero, test transfer, conditional prediction with the coefficient tracking stated as a display, conditional error), with the rule in a box and the windows tabulated. The claims table marks it as the most intricate result. The second-model audit found no gap and three routine omissions, all now written out (see below). |
| The bridge from the definition of K to the computable formulas was a sketch. | It is now Lemma 9.3 with three explicit steps (limit potential, sum over a word, boundary control). An independent Monte Carlo estimate agrees with K. |
| The tail bounds behind the interval enclosures were asserted. | Appendix A now derives each envelope, and a numerical scan confirms them with margin. |
| The forward-difference step needs a step-size condition. | Stated in Lemma 6.6, which also covers order zero and the extra Taylor order needed at the end. |
| The analytic pressure, block reset and interpolation hypotheses were implicit. | Each is a numbered lemma with its hypotheses (Lemmas 6.4, 5.5, 6.6). |
| Is the run decomposition (21) right for all words, including constant and alternating ones? | Its proof now covers both cases explicitly. It was checked on all 524,286 words of lengths 1 to 18 and on 300 random words of lengths 40 to 80. It also reproduces the second-order constant A₂ of Kanoria and Montanari to all printed digits, which is an independent check at second order. |
| Audit of the conjecture claim: the witness gives a lower bound on K once the asymptotic variance of the witness indicator is known. | This variance equals 2^-35 exactly (all nonzero lags cancel), so the witness alone gives K ≥ 2^-38 Δ² ≈ 6.6 × 10^-12. Added to Section 7. |
| Audit of the expansion: specify the common disc, treat order zero, and use coefficient convergence through order j + 1. | All three are in Lemma 6.6. |
| Audit of the memory theorems: an explicit form of the alternating-family reward was offered. | Lemma 8.3 now gives the constant exactly: J_ℓ = φ(2ℓ+4) − (2ℓ−1)φ(2) + 64 ln 2 − 30 ln 3, confirmed by exact computation for ℓ ≤ 20. |
| Audit of the uniform theorem: (i) a partial block of the conditioning history needs its own row bound; (ii) the density change in the identification step needs the bound O(d²) on the difference of predictions, not only the sup bound; (iii) the case k > R needs monotonicity and A₀ > 2/ln 2. | All three are written out in Section 10. |
| The convergence of k²2^k K_k to 2 is slow; the asymptotic overstates K_k at practical memory sizes. | A remark after Theorem 6 gives the factors (about 4.2 at k = 8, 2.4 at k = 16, 1.6 at k = 32), and Figure 4 plots K_k against the asymptotic form. |
| Uniformity in k should state that the threshold on d does not depend on k. | Theorem 7 now says so. |
| The class C_run (one law for both symbols) differs from M₀ (a law for each symbol). | Both are defined, and Theorem 6 covers both. |
| Theorem 2 of the original ("every family of inputs") should be stated along sequences d_n → 0. | Theorem 4 is now stated for every sequence. |
| Shift-consistency of the inverse-source weights should be explicit. | Stated before Lemma 5.5. |

### Context, attribution and interpretation

| Objection | Disposition |
|---|---|
| An outside reader had no explanation of the channel, of runs or of run history before the formulas, and no figure. | Section 1 now opens with the channel, a figure, what was known and what run history means; there is a plain-language summary, a claims table, a notation table, a proof roadmap figure, a figure of the witness words and a plot of K_k. |
| Credit to the December 2026 notes was not precise enough. | Section 1.6 lists what each note already contains (localisation pieces, the output run law and coupling, the expansion of the information rate of the specific source and a cubic bound in the 3 December note; the lower-bound direction, the anchor and the mixed coefficient in the 7 December note), and the roadmap figure marks those steps. The parity rule is credited to Khodaiemehr, Feng and Duman; the alternating-segment count is related to Singhvi, Sabary, Bar-Lev and Yaakobi (Lemma 4 and Theorem 4). |
| The paper did not connect its results to the other remarks of Kanoria and Montanari (p. 6193 on i.i.d. runs, Remark I.2, Theorem VI.1, the open questions). | Table 1 sets each result against those remarks and questions. |
| The reference list was thin. | It now covers the main lower- and upper-bound literature, the surveys, related synchronisation channels and the thermodynamic-formalism sources. |
| Which logarithm defines the source of Kanoria and Montanari? Read with base-2 logarithms it does not normalise. | Section 1.2 explains that the natural-logarithm form is the one that normalises and the one in their theorem statement. |
| The memory threshold could be misread as a statement about stored information. | Remark 10.1 explains that the rule with q = R depends only on a few counters (O(log R) bits) and lies in H_{O(log²(1/d))}; the threshold concerns run windows. Bit-level finite-state sources lose Ω(d²), as Kanoria and Montanari showed. |
| Does a fourth-order coefficient matter in practice? | No claim of practical value is made. Table 6 gives the leading loss at d = 0.01 (about 3 × 10^-7 bits per input bit) and the text calls the results structural. |
| Do periodic (non-stationary) codes escape the memory obstruction? | A remark after the proof of Theorem 5 notes that a periodic code with randomised phase lies in H_{pk}. |
| The dynamical language (pressure, asymptotic variance, rank obstruction) could be linked to standard sources. | The asymptotic covariance is identified with the pressure Hessian (Lemma 6.4), with references to Ruelle, Bowen, Walters, Parry–Pollicott and Kato; the rank argument cites Kronecker's theorem. |
| The original title asked what the channel needs; the answer concerns input distributions. | The title now names the result. |
| The repository holding the two cited notes contains further unverified notes on adjacent questions (finite-block analyticity, the cubic coefficient of the Kanoria–Montanari source, divergence of its expansion, a solvable model). | They were read for overlap and are now cited in Section 1.6, Table 1 and Section 13. None treats the converse or dependence between runs. Corollary 1.1 records that the capacity and the information rate of X† share their expansion through order d³, which is the passage from finite blocks to the capacity that one of those notes leaves open. |

## Second-system audit

The five audit prompts (one per headline claim) returned no claim-breaking error and no gap requiring a new argument. The routine omissions they listed are the audit rows in the tables above, and all were repaired in the text. The audits also reproduced the witness histograms, the run decomposition on all words up to length 12, the explicit alternating-family constant and the exact variance of the witness indicator. Because the repairs were local additions rather than changes to any argument, no second audit round was run.

## What remains open

- No constant in the proofs is explicit, so nothing here bounds the capacity at a fixed deletion probability, and no certified numerical cutoff R is given at, for example, d = 0.01. Producing one would require making every constant in Sections 4–6 explicit.
- Whether the capacity series converges, and its radius, are open; the shrinking-disc method gives no common disc of analyticity. Unverified notes report divergence for the information rate of X† and numerical evidence of divergence in a solvable model; neither settles the question for the capacity.
- The cubic coefficient A₃ is not computed. By Corollary 1.1 it equals the cubic coefficient of the information rate of X†, for which an unverified note gives a convergent series; evaluating it needs a three-deletion analogue of the run decomposition, which is new work rather than computation.
- The threshold in Theorem 7 has an unspecified O(1) term, and no positive sixth-order loss is claimed above it.
- Nothing has been formalised in a proof assistant, and no human specialist has checked the proofs.
