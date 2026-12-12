**Independent replay of this pull request's certificate: from your 840-byte `cert/w3a_spec.json` and the five Table 2 floors printed in Lu (arXiv:2611.30110v1, p. 11), two programs of our own reach Λ > 2.229671139787 from the seed z = 2, with the same rounds as yours (2 → 2.229329838184 → 2.229670656507 → 2.229671139102 → 2.229671139786 → 2.229671139787). A further round stays at 2.229671139787.** Data: `Civitasmass/capset-capacity-w3a` at `8f0d39c9`. We read only `cert/w3a_spec.json`, as data (SHA-256 `474ea16d…0757b`, matches). We did not run your verifiers or tests. We typed the Table 2 floors from Lu's PDF, and they agree with the values in your checker.

What we checked:

- **Synchronization (the finite parts).** Both programs find 807 atom triples compatible on all 6 bits.
  - Lemma 2.2. Program A uses a max-plus DP over raw score sums (state triple, unequal flag, blocker flag, sum of upper scores → maximum sum of lower scores). Program B uses boolean reachability grids over (Σ n1, Σ δ), after checking ℓ = −1872 + 5616s + 2247δ and u = 6 − 9s on every atom. Both find that no unequal closed compatible triple touches the blocking atom. For every start triple, the maximum of min(ΣS_hi, ΣS_lo) is 0, so it is below 3.
  - Lemma 2.4. A uses reachability over 31 steps with bit 0 free at steps 0 and 15. B enumerates the step-0 and step-15 triples (1,497 are compatible on bits 1–5), with 14-step and 15-step reachability between them. Both find 0 witnesses.
  - Lemma 2.5. We checked rule (1) for J = 32 literally (A by loops, B by sumset polynomials) and found no counterexample.
  - By hand: we re-derived Lemma 2.1, Corollaries 2.3/2.6, Theorem 2.7 and the monotonicity in Lemma 4.1, including the closed form for row 4. We read Theorem 3.1 against Lu's Theorem 4.1 (same tilts, flat gluing through Proposition 2.3(1)).
- **Filling prices.** In each round we chose our own witnesses s, v, p, q just below the supremum. We checked all four (A.1) rows at the Table 2 floors: A in 60-digit interval arithmetic (mpmath `iv`), B exactly in rationals.
- **Transfer matrix and spectral test.**
  - Program A runs a forward float64 DP over (atom state, n1, Σδ, port and companion flags). Entries are moved outward by a relative 10^-9 (our a priori rounding bound is about 2·10^-11), and X, Y by 10^-13.
  - Program B runs a backward DP with exact integer polynomials (python-flint `fmpz_poly`). Its only rounding is the floor (for K0) or ceiling (for K±) of each atom weight to 2^-64. It handles macro edges as 4×4 matrices over (port, companion seen) whose entries are polynomials in the occupancy k. The tests on ρ and (k/10^12)^D < ρ(K0) are exact integer tests.
  - Results (both programs): K0 is entrywise positive. In the last round ρ(K−)/ρ(K0) ≈ 0.136491 and ρ(K+)/ρ(K0) ≈ 0.838948, with X ≈ 161.638766629988 and Y ≈ 128.692853846408.
  - The two programs use different normalizations (f = 2.2296 and f = 2.23). After rescaling, their K0 entries agree to 5·10^-10 relative. Program A's chain is identical except in round 2 (2.229670656506, which is 10^-12 lower because of its float margin), and it reaches the same 2.229671139787.
- **Red controls** (each one fails in both programs):
  - no companion-blocker class: the chain stops at 2.229670924853, the value in your C13;
  - type 0 marked as blocking: Lemma 2.2 fails;
  - ℓ_0 raised by 1: Lemma 2.2 fails, with maximum min = 3;
  - occupancy widened to 10 ≤ k ≤ 21: Lemma 2.5 fails;
  - companion class (1,1,1,1): Lemma 2.4 fails;
  - target 2.229671139788: not reached.

What we did not check: the results imported from Lu are taken as given, as in your PROOF.md §5. These are Proposition 2.3(1), the alphabets U, M (Section 5.1, Appendix B), Lemma 5.1 with Table 2 and Appendix C, and Proposition 5.2. We did not use Lean.

Re-run: `zsh rerun.sh` fetches the spec at the pinned commit and checks its hash. It then runs A, B and 12 red runs, which takes about 4 minutes.

Verdict: **REPLAYED**. This covers what is new in this pull request: the synchronization lemmas of the three-level construction, the inputs to the rooted-walk spectral bound, and the exact bootstrap from z = 2 to 2.229671139787. Lu's imported results were not re-proved.

Code, logs and the re-run script: https://github.com/arhancanli/quantavane-replays/tree/main/c4ap733

Prepared with AI assistance (Claude, Anthropic).
