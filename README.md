# The fourth-order loss of independent-run inputs on the binary deletion channel

**A proposed proof of the Kanoria–Montanari conjecture, and the price of finite run memory**

Version 0.1.0-candidate. DOI [10.5281/zenodo.25110392](https://doi.org/10.5281/zenodo.25110392) (all versions: [10.5281/zenodo.25110391](https://doi.org/10.5281/zenodo.25110391)). Repository: https://github.com/ipitchford/deletion-channel-run-history

Start with **manuscript.pdf**.

A binary deletion channel loses each transmitted bit independently with probability d, and the receiver does not learn where the losses happened. Its capacity has no known formula. In 2013 Kanoria and Montanari found the capacity for small d up to terms of order d², showed that a source sending runs of equal bits with independent, slightly tilted geometric lengths is optimal to that order, and conjectured that this source falls short of capacity by an amount of exact order d⁴ (Conjecture VI.4, IEEE Trans. Inf. Theory 59(10), 2013, p. 6214).

Main results (rates in nats per input bit; divide by ln 2 for bits):

- **The conjecture.** C(d) − I_d(X†) = K d⁴ + O(d⁵) with K = 19.5251513330… nats (28.17 bits). The converse holds for every input law, not only for inputs close to the fair coin.
- **Capacity as a pressure.** C(d) + b(d) equals (1 − d) times the topological pressure of an explicit local potential on the output, up to an error exponentially small in its range. Consequently the capacity has an asymptotic expansion in powers of d to every fixed order (after the d log d term). Convergence is not claimed.
- **Order matters.** Two 36-bit words with the same runs in a different order must receive different probabilities, at order d², from any input within o(d⁴) of capacity. So no source with independent run lengths is optimal at order d⁴: the best such source loses K₀d⁴ with K₀ = 0.0888939646 nats, about 0.455% of K.
- **The value of run history.** A source that remembers its last k run lengths loses K_k d⁴, where K_k is an explicit conditional variance, K₁ ≈ 0.0268, K₂ ≈ 0.0050 and K_k ~ 2·2^{−k}/k². Uniformly in k, about 2 log₂(1/d) − 2 log₂ log₂(1/d) remembered lengths are necessary and sufficient for a loss of order d⁶, and an explicit run-ending rule attains this. What the transmitter needs is the length of the last run of two or more equal bits and the number of single-bit runs since.

**What is not claimed.** No numerical capacity bound at any fixed d follows: the constants in the error terms are not explicit, and no certified numerical cutoff is given for the run-ending rule. Through order d³ the capacity has the same expansion as the information rate of the single source X† (Corollary 1.1), but the cubic coefficient A₃ has not been evaluated, and convergence of the capacity series is open. The leading losses are tiny at practical deletion rates (about 3 × 10⁻⁷ bits per input bit at d = 0.01); the results are structural.

**Credit.** Two public, AI-generated notes of 3 and 7 December 2026 in the Agentic Information Theory repository (revision 4b4561a2), marked unverified there, contain parts of this argument: the fixed-survivor localisation for near-fair inputs, the output run law of the renewal source and an all-order expansion of its information rate (3 December), and the lower-bound direction of the conjecture with the anchor used for the witness (7 December). Other unverified notes in the same folder treat adjacent questions (finite-block analyticity, the cubic coefficient of X†, and divergence of the expansion of I_d(X†)); none treats the converse or dependence between runs. Section 1.6 of the paper states precisely what each note contains and what is new here.

The research, proofs, computations and drafting were carried out with AI assistance. The proofs were read by an AI reviewer and audited adversarially by a second AI model; neither is peer review. The manuscript has **not been peer reviewed**, and no part of it is formalised in a proof assistant (see `REVIEW.md` and `VERIFICATION.md`). The scripts check finite statements and numerical values only. Author: Anonymous.

## Reproduce the checks

From `code/`:

~~~sh
bash reproduce.sh    # about 4 minutes on one thread; Python 3.10+ standard library only
~~~

Set `PYTHON=/path/to/python3` to choose the interpreter. Each step writes its output to `code/replay-output/` (which must not exist beforehand; nothing is deleted) and compares it byte for byte with `evidence/`, except the two floating-point programs, which test their own tolerances. Every program raises an exception if an internal check fails.

| Step | Program | Output | Measured time |
|---|---|---|---|
| Witness, finite localisation at R = 36, 37, 41, signed inverse example, 87,376 word–mask cases | `check.py` | `result.txt` | 6 s |
| Run decomposition (21) for all words of length ≤ 12 | `factor.py` | `factor.txt` | under 1 s |
| Interval enclosures of K, K − K₀, K₀/K, K_k | `coefficients.py` | `numbers.txt` | 2 s |
| Same coefficients from bit-level hazard corrections (floating point) | `hazard.py` | `hazard.txt` | 2 s |
| Run-ending rule on 252 histories and two cutoffs (floating point) | `source.py` | `source.txt` | 7 s |
| Run decomposition (21) for all 524,286 words of lengths 1–18, and 300 random words of lengths 40–80 | `check_factorisation.py` | `factorisation-18.txt` | 173 s |
| Witness from first principles; closed form of J_ℓ | `check_witness.py` | `witness.txt` | 2 s |
| Asymptotic variance of the witness indicator, 2^−35 | `check_vff.py` | `vff.txt` | under 1 s |
| Inverse source with negative entries: positivity and exact thinning | `check_inverse.py` | `inverse.txt` | 1 s |
| K, K − K₀, K₀,…,K₂₄, λ, and the constants A₁, A₂ of Kanoria–Montanari (40-digit decimal) | `check_series.py` | `series.txt` | 41 s |
| Monte Carlo estimate of K (fixed seeds) | `check_montecarlo.py` | `montecarlo.txt` | 12 s |
| Scan of the tail envelopes of Appendix A | `check_envelopes.py` | `envelopes.txt` | 1 s |

The first five programs accompanied the original proposal; the rest were written independently for this revision. `words.py` is a library of exact word computations used by the independent programs. Times were measured with CPython 3.14 on a 2026 Apple laptop, one thread; the whole run took 246 s with peak memory 42 MB.

Notation in the supplied programs follows the original proposal: `u(j)` is σ(j) of Section 9, `C(x)` is 𝒞(x), `b0(L)` is H̄(L, 0), `lam` (or `mu`) is λ, `r(x, j)` or `residual` is ρ_j, `increment` is Υ of (23), and `B` is the flank word ω.

To rebuild the PDF from `manuscript.tex`: `latexmk -pdf manuscript.tex` (standard TeX Live packages only).

## Files

- `manuscript.tex`, `manuscript.pdf`: the paper.
- `code/`, `evidence/`: programs and recorded outputs (see the table above).
- `VERIFICATION.md`: what was checked, how, with what result, and what was not checked.
- `REVIEW.md`: the record of AI-assisted checking. It is not peer review.
- `AI_INDEX.md`: a machine-oriented index of claims and files.
- `LICENSE.md`, `licences/`: CC0 1.0 for text, figures and outputs, MIT for code, and the font licence.
- `SHA256SUMS`: digests of every other file.
