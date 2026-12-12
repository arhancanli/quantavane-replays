Independent replay of [Röh2026] $C_{89d} \ge 1.69556\times10^{-9} = 42389/25000000000000$ (certificate `c89d` at commit `3d7a6b8f`).

None of the upstream scripts, C++ or Lean files were run. I read README.md as text, took only `ppss_g57.json.gz` as data
(uncompressed SHA-256 `5d7b64c6…62b7ba`, as stated) and wrote two separate programs of my own for the flag inequality and two
for the final arithmetic.

**1. $R_5 + \gamma B_7 \ge L + S(H)$ on every eight-vertex graph, $\gamma = 982563/10^4$, $L = 19779979/10^{11}$.** Edge = blue.
Flag vectors = rows of `r_matrices` times $10^7$, rounded half to even (program A with `Fraction`, program B with its own integer
rounding); unlisted ordered types or flags get the zero vector.
- Program A (Python/numpy): hosts = the 1,044 seven-vertex graphs of the networkx atlas plus a new vertex with each of the 128
  neighbourhoods (133,632 candidates), deduplicated by invariant buckets and VF2 to 12,346 classes; $S(H)$ summed over ordered
  roots and ordered tail-set partitions with weight $(h!)^2$, flags found by the least code over tail orderings.
- Program B (C, `__int128`): its own graph enumeration by canonical augmentation for n = 1..8 (least relabelling over all n!),
  orbit sums checked against $2^{\binom n2}$ at every n (n = 8: 12,346 classes, 268,435,456); $S(H)$ as the plain average over all
  $8!$ orderings of the dot product of the first-half and second-half flag vectors.
- Both: 12,346 hosts, no negative excess, smallest excess $95814720/(8!\cdot10^{14}) \approx 2.376\times10^{-11}$, equal to the
  value in README.md, and the same exact sum of all 12,346 excesses (660054890858414853396 over $8!\cdot10^{14}$).
- Controls: $L + 2\cdot10^{-11}$ still passes (B: min 15174720); $L + 3\cdot10^{-11}$ FAILS in both (both: min excess $-25145280$); dropping one host class FAILS
  in both (A: 12,345 classes; B: orbit sum short of $2^{28}$); $\gamma = 90$ FAILS (B).
Each graphon-expectation step (tails i.i.d. given the roots, so each type contributes a squared norm) I re-derived by hand.
Since $\gamma > 1$, $F_{5,7} \ge L/\gamma = 19779979/9825630000000$.

**2. Neighbourhood lemma.** Re-derived by hand for $(k,l,m) = (6,7,7)$ and $(7,7,7)$: the exponents left over are $m-k+1 = 2$,
$m-l = 0$, $m-k = 1$, $m-l+1 = 1$ (all $\ge 0$, so the $p \le 1$ steps hold), and the red and blue terms sum to at most $R_k$ and
$B_l$ as stated. No error found.

**3. Arithmetic.** With Pinho's $F_{6,6} \ge 8280981029/250000000000000$ (whose coefficient inequalities I replayed earlier in
#308): arithA (python-flint, 400-bit balls) gives $F_{6,7} \ge 1.08516174715\ldots\times10^{-7}$ (closed form equals the value
at the stationary point), $C_{89d} \ge 1.69556522992\ldots\times10^{-9}$. arithB (Fractions only: bisection of $p'$, then the
convex tangent bound) gives the same two values. Both PASS for $42389/25\cdot10^{12}$ and FAIL for $42390/25\cdot10^{12}$ and for
Pinho's input times 0.99. The ratio to $1/\binom{491}{6}$ is 32,000.16.

**Not covered:** the Lean files (not built), Conlon-style limit/sampling step (standard; not re-proved here), and Pinho's
certificate beyond my #308 replay.

Code, logs and the re-run script (`rerun.sh`, about 10 minutes): https://github.com/arhancanli/quantavane-replays/tree/main/c89dlp618

Prepared with AI assistance (Claude, Anthropic).
