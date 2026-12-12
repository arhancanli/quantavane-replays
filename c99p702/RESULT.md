# 99a: PR #702 (Song, 11 Dec 2026), $C_{99} \le 1785064249/5079674880 = 0.35141309\ldots$: partial replay

Data: yangsong97/levine-hat-upper-bound @ `26299ff` (fetched as data by `fetch.sh`; nothing in it was run).
`MANIFEST.sha256` has SHA-256 `8cadeb31…54eb4a`, as the PR states.

| check | prog_a.py (Fractions, hashlib) | prog_b.py (integers, `shasum -c`) |
|---|---|---|
| $(M_6 + 126 f_6)/127$ with $M_6 = 14058613/2976$, $f_6 = 49194601/10416$ (README step 5) | $1785064249/377952$ | same |
| $599302/127$ smaller | yes | yes |
| bound $/13440$ | $1785064249/5079674880$ (lowest terms) | same; decimal $0.35141309063465101136\ldots$ |
| below the previous row $1189/3360$ | by $1782209/725667840$ | yes |
| Part 0: every file of the manifest | 1512 files, 0 mismatches | 1512 lines, 1512 OK |

Red controls, refused: numerator $+1$ (both), lower decimal $0.35141310$ (A).

**Not replayed (the substance of the bound):** the theorems of the paper (reduction, descent, levels 6 and 7), the
thirteen computational claims (dimension-5 search, Run K / Run J, the 1,306 certificate trees, $\max H_4 = 57/160$),
and Part A of REPRODUCING.md (its programs were not run). What is checked is that the row's arithmetic follows from
the stated $M_6$, $f_6$ and that the pinned files are the manifest's files.

Re-run: `sh fetch.sh DIR && PY=python3 sh run_all.sh DIR` (under a minute after the fetch; ~470 MB clone).
