# Replay receipt (release 0.1.0-candidate)

Fresh copy of the frozen candidate (every file checked against the candidate digests first), run from `code/` on 2026-12-12T02:24:57Z (ended 2026-12-12T02:29:15Z):

    OMP_NUM_THREADS=1 PYTHON=<CPython 3.12> bash reproduce.sh

- Interpreter: CPython 3.12.11 (Homebrew), standard library only, one thread, macOS (arm64).
- Result: exit 0, ends `ALL check STEPS COMPLETED`, 258 s in total, peak resident memory 40 MB. All ten exact outputs were identical to `evidence/` (`result.txt`, `factor.txt`, `numbers.txt`, `factorisation-18.txt`, `witness.txt`, `vff.txt`, `inverse.txt`, `series.txt`, `montecarlo.txt`, `envelopes.txt`). The two floating-point programs passed their own tolerance checks, and their outputs (`hazard.txt`, `source.txt`) were also byte-identical to the recorded files. The package files were unchanged by the run.
- Negative controls: (1) in a copy of `check_witness.py`, the witness word U was replaced by ω110101ω (ω = (00100)³, as in Theorem 4), another arrangement of the same runs; the program stopped with `ArithmeticError: witness value` (exit 1). (2) A copy of `evidence/numbers.txt` with one digit of the enclosure of K changed differed from the fresh output (`cmp` exit 1).
- After the replay only the DOI line on the title page of `manuscript.tex`, the rebuilt `manuscript.pdf`, the DOI paragraph in `README.md`, `AI_INDEX.md`, `SHA256SUMS` and these release records changed; no program or recorded output changed.
- GitHub CI (Linux, CPython 3.12) checks `SHA256SUMS` and reruns every program except the exhaustive `check_factorisation.py` (about three minutes), comparing each exact output byte for byte with `evidence/`. Timing lines are not compared.
