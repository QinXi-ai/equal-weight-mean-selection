# What was checked for version 3.0

This record separates three tasks. Checking a digest establishes byte agreement. Replaying a certificate checks specified arithmetic. The mathematical arguments in the preprint and the [technical notes](NOTES_ZH.md) explain why those checks suffice. A successful run does not verify the external rounding theorem, replace those arguments, or constitute peer review or formalization.

For commands see [README](README.md). For the hypotheses and two centering corrections see the [proof guide](PROOF_GUIDE.md). The totals below refer to the **author's full computation**. This public package contains 111 of its 5,543 weight files. The checks for Appendix B and projection batch 8 can be repeated here. The proof of the general bound in Section 3.4 relies on Sun's theorem and needs none of the weight files.

## How to read the results

The release checks were run **by module** on Windows with CPython 3.12.14 and on Linux with CPython 3.12.3, with assertions enabled. The audit used SymPy 1.14.0 and mpmath 1.3.0. Several interval checks used gmpy2 2.3.2 for rational arithmetic. The high-dimensional reference comparison used the standard library's fractions. These results combine the audit across all eight families with separate fresh computations. They are not a transcript of one invocation of `reproduce.py full`.

### Compressed certificate inputs

| Collection | Files | Compressed bytes | Arithmetic check |
|---|---:|---:|---|
| Baseline | 1,029 | 24,825,361,260 | 24 rows, eight columns, ten individual pairs |
| Projected | 4,511 | 11,940,421,336 | 58 pairs in 21 batches |
| Small cases | 3 | 1,953,087 | Budget three and the large-budget rows in dimensions six and seven |
| **Total** | **5,543** | **36,767,735,683** | All three collections |

For the first two rows, each of the **5,540** planned keys was checked afresh. Linux workers received inputs in groups and ran `check_one` in [check_weights.py](verify/check_weights.py). For each key the checker reconstructed the target, verified the supplied weights and compared the result and the file digest with the planned record. The final inventory matched all keys exactly once. No optimizer was used. Six of the baseline files are directly in `verify/`. The other 5,537 inputs are listed in [weights.csv](verify/weights.csv).

- The projected files encode 15,426,984 profiles, 15,514,680 laws and 358,345,861 positive atoms. The domain checks also cover the broader family of 6,138 design rows for 73 pairs. The reconstruction of the right-hand sides and tests against direct subset averages are separate from the weight checks.
- For the small cases, [universal_base3_verify.py](verify/universal_base3_verify.py) checked 1,419 laws. [low_rows_exact.py](verify/low_rows_exact.py) checked 1,008 and 7,560 laws. The audits also expanded the target moments.
- Appendix B at $(9,4)$ was replayed separately. The 11,011 and 19,863 grouped laws and their individual-label moment calculations passed. These inputs are **already counted** in the baseline row. Try `python -B reproduce.py example`.

### Other parts of the proof

| Part | Check and result |
|---|---|
| Branches | Exact identities, onset and tie tests, and a grid of 216,000 pairs covering 20,051,975 branch evaluations. The general argument is in Section 5 and Appendix A. |
| Equality | [equality_checks.py](verify/equality_checks.py) checked 18 polynomial identities and 3,393 rational winner profiles, including five complete count enumerations. [guide_checks.py](verify/guide_checks.py) checked the example costs and all 50 dimensions of the plot. The classification uses Sun's [Theorem 1.2](https://doi.org/10.5281/zenodo.25606761). |
| Budget intervals | The fresh bridge replay ran 277 commands and matched 494 files. The identity checks covered 33,501 leaves in 44 batches. Rebuilding the raw union from 104 tables gave 1,612 intervals, including 972 infinite tails. |
| Geometry | Checked input digests, branch and split conditions, parameter guards, profiles and corners. The fresh replay covered 27 lists with 2,260 distinct pairs. All 96 tree summaries matched, with 789,822 nodes, 344,337 refinements and maximum depth 27. |
| Bounded ranges | Recomputed the 25 common-center jobs and the 52, 72 and 27 rectangles in ranges seven, eight and nine, respectively. Results matched the archived records. The shifted-center checks include cases that expose the earlier incorrect identity. |
| Large dimensions | All 33 jobs were recomputed with rational arithmetic and matched the normalized reference outputs. Separate checks covered endpoints, domain joins, 30 algebraic identities and eight centering identities. In 48 rational profiles the previous centering identity had 1,344 nonzero defects. The corrected bounds passed those tests. |
| Coverage | The bit-set check included all 728 finite rows and unbounded tails. In the middle range, 228, 1,343, eight and 56 newly covered pairs exhaust the 1,635 remaining pairs. The second check rebuilt 77,881 disjoint index rectangles by endpoint sweeps. |

The count of newly covered pairs depends on the order used in Section 6. The proof needs coverage of the entire continuum at each pair. A count of zero gaps in the integer index alone cannot supply this.

For a new run of the long interval checks, compare the geometry totals with the [tree audit](verify/universal_geom_replay_audit.py). It checks the final counts against the individual trees. The bounded-range drivers compare the mathematical output after removing timing information. The order and timing of progress messages can vary with the number of workers. An unfinished run gives no result for the missing jobs.

### Reader-facing checks

The [extended test](tools/check_answers.py) checked the printed answers as exact quadratic numbers for 6,646 pairs, including 6,509 weighted simplices and 3,619 irrational profiles. It tested the proposed masses, the loss on the optimal layers and the multiset-size test. The [offline page](lookup.html) matched the Python answers for these pairs in Edge 159. The browser tests also visited 155,762 corners of the coverage rectangles and checked all 119 links to the Chinese reference and their source files. The page worked without network access.

MiKTeX 25.12 produced the 24-page English manuscript, the 11-page Chinese guide and the 651-page indexed reference. The English PDF matched byte for byte in two clean builds with the same toolchain and build date. The reference contains 119 notes in five parts. The matching source notes were checked against the mathematical displays, and the page destinations were checked against the chapter register.

## Reference files

These SHA-256 values identify the main outputs. The [manifest](SHA256SUMS) lists the files included in the edition you extracted. The manuscript PDF is distributed separately.

~~~text
2788217e77465ce29972720074565cb6385102ac48a18564b4fe47b0a74ca5bc  equal-weight-data-selection-v3.0.pdf
925b4626bd521208aa83f2c86079b284ec18226767591772af50f67526a421a8  verify/ledger_v21.json
648546ead235fa0dc661872b2ca499346728e65461a1ab0a110b5a2a15dc1edb  verify/table_index_v21.csv
1898d51f44dd067f5d1a708e910586772313f4b3735cd1aa0c5fc05a7191887e  verify/high_fraction1.json
4717859fff0601c688fab0d43d558186bbe7d0228812e1ab6a5b037c4c05f9fa  lookup.html
efcefeeef6ed2eeb2e45c9f154139caa3c806a9e2722fae5db9beba78211818d  guide/reader-zh.pdf
bee2cf18ec9c4a33ea082e2a0e5fe2fd14523c962b90add1b3f133bd23ada976  guide/mathematical-notes-zh.pdf
~~~

For portability, local path prefixes were removed from 259 logs. The high-dimensional driver was adapted for local execution, and the low-row driver retains the replay path. Four reference files bind the corresponding release inputs and outputs. The compressed certificate inputs keep their original digests. Earlier logs document earlier runs. Use the root driver to run the checks on this edition.
