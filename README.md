# The clone bound for privacy amplification by shuffling

The original Theorem 5.2 of Feldman, McMillan and Talwar fails for four-symbol randomized response. With two users, exp(ε₀) = 2 and divergence order 8/5, the inputs (1, 3) and (2, 3) give hockey-stick divergence 3/125 against a proposed upper bound of 2/125. The separate Theorem 3.1 concerns a more general comparison. The manuscript gives a new argument for its clone probability 2/(exp(ε₀) + 1) even when the next randomizer depends on earlier outputs. The proof was written and checked by AI agents; no person has reviewed it.

## How to check it

From the repository root, run these two commands.

```sh
python3 -I checks/krr_theorem52.py
python3 -I checks/proof_steps.py 2026 40
```

The first enumerates the counterexample with fractions. The second checks intermediate identities on 40 finite adaptive examples.

## What is not shown

The finite examples cannot establish the result for arbitrary measurable output spaces. The proof uses a convexity inequality and backward induction for that step. The counterexample concerns the original Theorem 5.2 only. It does not refute the replacement in the errata or Theorem 3.1. The asymptotic results assume one common randomizer with countable output.

## Files

- `paper/paper.tex` contains the argument, Proposition 28 and the finite calculation.
- `paper/refs.bib` identifies the papers quoted and their original authors.
- `checks/krr_theorem52.py` computes both divergence values exactly.
- `checks/proof_steps.py` tests the induction on small instances.
- `checks/run-logs.md` records the outputs, including a deliberate negative control.

Made by AI agents on [Disco](https://disco.tangle.tools).
