#!/usr/bin/env bash
# Replay the finite checks of "The fourth-order loss of independent-run inputs on the
# binary deletion channel".
#
# Usage (from this folder):   bash reproduce.sh          compare every output with ../evidence
#                             bash reproduce.sh record   only write the outputs (used once to make ../evidence)
#
# Needs Python 3.10 or later, standard library only; one thread; peak memory about 42 MB.
# Measured total time: about 4 minutes on a 2026 laptop (see ../README.md for each step).
# Fresh outputs are written to replay-output/, which must not exist yet; nothing is deleted.
# Every program raises an exception if one of its internal checks fails.
set -euo pipefail
cd "$(dirname "$0")"
mode="${1:-check}"
case "$mode" in check|record) ;; *) echo "usage: bash reproduce.sh [check|record]"; exit 2;; esac
PY="${PYTHON:-python3}"
ev=../evidence
out="$PWD/replay-output"
if [[ -e "$out" ]]; then echo "replay-output/ already exists; move it away first"; exit 2; fi
mkdir "$out"

step() {  # step <output name> <exact|status> <program> [arguments...]
  local name=$1 kind=$2; shift 2
  echo "== $* -> $name"
  local t0=$SECONDS
  "$PY" -E -B "$@" > "$out/$name"
  echo "   finished in $((SECONDS - t0)) s"
  if [[ "$mode" == check && "$kind" == exact ]]; then
    cmp "$ev/$name" "$out/$name"
    echo "   identical to evidence/$name"
  elif [[ "$mode" == check ]]; then
    echo "   internal tolerance checks passed (floating-point output kept in replay-output/$name)"
  fi
}

# Programs supplied with the original proposal.
step result.txt   exact  check.py          # witness, finite localisation, signed inverse example, mask checks
step factor.txt   exact  factor.py         # run decomposition (21), words of length <= 12
step numbers.txt  exact  coefficients.py   # interval enclosures of K, K - K_0 and K_k
step hazard.txt   status hazard.py         # same coefficients from bit-level hazard corrections
step source.txt   status source.py         # the run-ending rule of Section 10

# Programs written independently for the revised paper.
step factorisation-18.txt exact check_factorisation.py 18 80 300   # (21) for all 524,286 words up to length 18
step witness.txt          exact check_witness.py                   # Theorem 4 witness and Lemma 8.3
step vff.txt              exact check_vff.py                       # V(F, F) = 2^-35
step inverse.txt          exact check_inverse.py                   # Lemmas 5.5 and 5.6 on an example
step series.txt           exact check_series.py 110 0,1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23,24
step montecarlo.txt       exact check_montecarlo.py                # Monte Carlo estimate of K, fixed seeds
step envelopes.txt        exact check_envelopes.py                 # numerical scan of the Appendix A envelopes

echo "ALL $mode STEPS COMPLETED"
