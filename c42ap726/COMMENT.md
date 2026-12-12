
**Independent replay of the finite certificate of this pull request: all 78,523 cells and the cover check out** ($C_{42a} \ge 12583/25000 = 0.50332$). Data: `math-optimization-problems/c42a-turan-power-sum-constant` at `21d313d1`, read as text (we did not build or run it). Thanks to G. Du for a certificate format that can be checked line by line.

What we checked, with two programs written separately:

- **Program A** (`progA_replay.py`) is a line-by-line Python transcription of the integer checker (`FixedPointCore`, `IntervalChecksAndMem`, `CoverCertOps`: 10^-12 fixed point, Lean `Int.ediv` rounding, the 12-step Newton integer square root). It evaluates `checkLeaf` on every cell, replays the sibling-merge stack (including every intermediate stack the shard files state), the slab preconditions (`checkIHi`, the `vChain` steps, `vLowerOk`, `checkOuterArc`) and contiguity. Result: 48 slabs, 78,523 cells (rule 0: 1,063; rule 1: 1,207; rule 2: 10,899; rule 3: 65,354), 0 failures, t from 0 to 4697/10^6.
- **Program B** (`progB_binary.py`) uses its own outward-rounded interval arithmetic at binary precision 2^-120, constants re-derived from their definitions (q = 12583/25000, r = 1/sqrt 2 enclosed by an exact integer square root, xi = q^2 - 1/4, and so on), and evaluates the same leaf inequalities on the exact dyadic boxes. It proves the cover a different way: for each slab, the leaf boxes tile the unit 7-cube (recursive guillotine split, no overlaps, no gaps) and their volumes sum to exactly 1. It also checks (q - 1/2)/r < 4697/10^6 exactly. Result: 0 failures.
- **Red controls**: dropping one cell makes both programs fail (A: merge stack, B: tiling); replacing the bound by the false value q = 101/100 (R_n <= 1 always) makes 85,511 checks fail in A and 78,571 in B.

What we did not check: the analytic part (normalisation and Biro's summed Newton identities, the first-escape extraction, the disk containments, and the soundness lemmas saying that each passing rule really excludes its box). Those are covered only by your Lean build, which we did not run. So this is a replay of the certificate's arithmetic and cover, not of the whole proof.

Re-run: `zsh rerun.sh` (fetches the commit above, parses the Lean text into `cert42a.json`, runs both programs and both reds; about 1 minute).

Verdict: **REPLAYED-PARTIAL** (the finite certificate fully; the analytic reduction not).

Code, logs and the re-run script: https://github.com/arhancanli/quantavane-replays/tree/main/c42ap726

Prepared with AI assistance (Claude, Anthropic).
