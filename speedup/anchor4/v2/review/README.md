# Independent reviews of A4, version 2

Nine reviews, run on 29 November 2026. None found an error in the bound or in the program. Every remark they made on the note, the checks or the code was worked into `PROOF-v2.md`, `ref/` and `a4v2.c` afterwards.

The reviews were made on the source with SHA-1 `5796b926…`. Three things changed after them: the torus chain became a ladder with one square and one product per bit (it had two squares and a word division per bit), the fixed chains divide out only the tested power of each listed prime (they divided out the whole power), and small robustness fixes asked for by the reviewers. The section "After the reviews" says how the changed program was checked again.

## Referees of the note and of the conformance of the program

| Reviewer | Result | Report |
|---|---|---|
| Codex (Astra 6.2, ultra) | Theorem′ correct and proved; every credited quantity and acceptance condition of `a4v2.c` matches the note. Eight remarks: five on wording (the base of the scalar chain after a ring chain, a sign in the ladder, the hypothesis $b_i\le v$ of Lemma C, the divisibility argument of Section 6 with torus anchors, the extra rejection of Section 7), two on eligibility in the planner, one on comments in the source | [`codex/REPORT.md`](codex/REPORT.md) |
| Neon (Gemini, xhigh) | every claim correct and proved, one gap in the same place of Section 6; program conforms. Own brute-force scripts: Lemma C on 69 configurations and 376 subgroups, Section 6 by full enumeration for $n\le600$ and by exact CRT enumeration of $H$ up to $n\le32005$, the exact adaptive probability of Section 7 on 13 composites, 32 count lines of the program reproduced | [`neon/REPORT.md`](neon/REPORT.md) |

## Seven reviewers with their own enumerations and harnesses

Each worked alone, wrote its own code and was told to look for what the author's checks miss. Their scripts and logs are in the directories named in the first column.

| Directory | What was done | Result |
|---|---|---|
| `claude-lemmaC` | Lemma C on 336 abstract configurations (233 364 pairs of configuration and subgroup); anchors of partial order in $(\mathbb Z/n)^*$ for every odd composite non-square $n<300\,000$: 62 867 cases (15 568 with $j<v$, 2 294 with Sylow subgroups of different sizes); primes: 50 million bases, none rejected; torus side: 25 076 cases; the program's own counts against the exact value of Lemma C on 247 composite plans | counts equal in every case |
| `claude-dyadic` | Section 6 by enumeration of every element of $R$: 165 pairs $(n,a)$ on 33 moduli, 371 million elements; the identity behind the program's test on 671 488 pairs $(z,f)$; set equality between `ring_accept` and the note on 114 plans | all equal; noticed that $G$ itself is always accepted, so the bound is attained |
| `claude-torus` | the ladder against direct powers in $R$ on 177 155 cases (105 028 comparable); torus anchors of partial order: 1 684 cases on 205 moduli; 939 forced fixed elements on which the program uses such an anchor, 47 plans counted | all equal |
| `claude-recount` | an independent Python implementation of the whole test, written from the two notes, reproduces all 977 + 4 count lines of `ref/logs` field by field, 419 further lines, 6 285 plans, and 66 element-by-element comparisons on moduli up to 2.5 million | no count differs; "every acceptance condition could be implemented from the notes without the C source" |
| `claude-harness` | white-box harness around `a4v2.c`: 938 846 queries to the membership functions (787 846 non-members), 30.4 million to the lifted conditions (29.3 million to be rejected), 3 417 plans with 5.2 million ring witnesses and 2.9 million scalar bases against the full definition of the rounds; 12 of 12 deliberately wrong variants detected | 0 disagreements |
| `claude-sanitize` | reading of every buffer of the new code; ASan and UBSan, integer sanitizer, pattern-initialised stack, Guard Malloc; one heap block per `pool_get` and checked wrappers around all `mpn` calls (38 billion calls) | no report |
| `claude-primefuzz` | 6 725 primes of special shapes (sizes at internal boundaries, $2^k\mid n\mp1$ up to $k=600$, prime powers above $2^{62}$, more than 48 small primes in $n\mp1$, Proth, Mersenne, factorial and primorial primes, large least non-residue): 1.56 million decisions in 18 option sets, and 2.9 million decisions on 13 980 composites | no prime rejected, no exponent below the target, no composite accepted; found the cost of inputs such as $166!-1$ (140 Miller–Rabin rounds) |

## After the reviews

- The remark of `claude-primefuzz` on $166!-1$ led to the change of the fixed chains (`PROOF-v2.md`, Section 3, first paragraph): that input now costs 23 Miller–Rabin rounds instead of 140, and $340!+1$ costs 7 instead of 50.
- The plans that the reviewers found and the author's counts had missed (nine with a torus anchor of partial order, one with two missing powers) are now part of `ref/check_counts.py`.
- The author's checks were all rerun on the final program; `ref/logs/` holds those runs.

The reviewers' own tools were then run against the final source. Logs are in `rerun-final/`.

| Tool | Run on the final program | Result |
|---|---|---|
| `claude-recount/recount.py` (independent implementation of the test) | all 991 count lines of the final program in `ref/logs` (moduli up to 17 767) | no line differs |
| `claude-harness` (membership functions, lifted conditions, ring rounds) | 938 846 membership queries; 30 360 353 queries to the lifted conditions; 5 182 284 ring witnesses and 2 859 871 scalar bases against the full definition of the rounds | 0 disagreements |
| `claude-torus/part1_harness.py` (ladder against direct powers in $R$) | 9 018 cases: 6 815 comparable as before, and 816 more that the new ladder handles (the old one refused them because it divided by $p$ or needed $h\ne0$) | all values equal |
| special-shape inputs of `claude-primefuzz` | 6 725 primes and 13 980 composites in nine option sets: 406 315 decisions | no failure |

Two adaptations were needed and are marked in the files: `claude-harness/harness_fn.c` sets the field `slot_cap`, which was added to `a4v2.c` after the review, and `claude-harness/ringref.py` accepts the order exponent that the final program stores for an anchor at a prime power above the cap (its tested level; the root, its projection and its level are compared with the definitions as before). The reviewers' directories as delivered, and the source they reviewed, are archived in `handoff-evidence/fable/a4v2-review/` of the project folder (outside this repository).
