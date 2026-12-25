# From a pair of integers to its proof

[Start here](README.md) · [English paper source](paper/README.md) · [中文导读](guide/reader-zh.pdf) · [中文数学附录合订本](guide/mathematical-notes-zh.pdf) · [中文附录索引](NOTES_ZH.md) · [Checks performed](VERIFICATION.md)

## Which result do you want to check?

| Claim | Paper | What establishes it |
|---|---|---|
| Every branch is a lower bound | Sections 1–2 | A weighted simplex and two integer penalties. This calculation allows every legal repetition. |
| The maximum of those bounds is exact | Section 3.4 | Stationarity, then Qian Sun's [adjacent rounding theorem](https://doi.org/10.5281/zenodo.25606761) at the mean of a nearest law. |
| A certificate calculation without the rounding theorem | Sections 3.1–3.3, 6 and Appendix B | Appendix B gives the $(9,4)$ argument. Section 6 outlines the larger computation, for which this package supplies records and selected inputs. |
| Every extremal finite population when $d\ge4,n\ge2$ | Section 4 | The external rounding theorem, perturbation of the edge Gram matrix, two squares, and the exclusion of extra support points. |
| Which finite multiset sizes work in that range | Section 4.6 | Take the union of the multiples of the reduced tail denominators over **all** winning branches. With irrational tail mass no finite size works. |
| Regular simplex cutoff, all ties and exact search | Section 5 and Appendix A | Comparisons of the quadratic roots and a cubic in the branch index. The argument uses the value formula. |

The general proof in Sections 2–4 uses Sun's theorem and requires no weight files. For a complete example of the separate certificate method, use Section 2 of this guide. Section 3 works through one of the 21 projection batches. All checks described for the full computation refer to the author's runs. This reader package contains a subset of the weights. The mathematical notes are in Chinese. Their notation is local to each argument. The equations below use the manuscript's notation.

The [typeset reference](guide/mathematical-notes-zh.pdf) has the same 119 entries as the [Markdown index](NOTES_ZH.md). For a first pass read A06 (the example), A02 (stationarity) and A01 (the full table), in that order. Part A also includes the guide to the geometric lists and both corrections discussed below. B treats structure and comparisons. C treats fixed rows and columns. D contains the large-dimensional bounds. E collects supporting arguments and earlier sufficient conditions. The [build instructions](paper/README.md) give the source and the reproduction commands.

The [bilingual contents](lookup.html#library) connect English descriptions with the original Chinese titles, page numbers and Markdown sources. The [chapter register](tools/chapters.tsv) uses the page numbers of the archived PDF. The [builder](tools/build_lookup.py) checks the PDF and proof index by digest and regenerates the page from the register, source titles, data and [template](tools/lookup.in.html). Run the builder with no arguments to compare the result byte for byte.

## 1. What has to be certified?

The data are finitely many points $v_i$ with population frequencies $\pi_i$. Use counts $x_i=n\pi_i$, where $x_i$ is real and $\sum x_i=n$. A selection $K$ has nonnegative **integer** coordinates summing to $n$. Write $X=[v_i]$ and

$$
 Q(x)=\operatorname{diag}(x)-xx^\top/n,\qquad
 M=\mathbb E[(K-x)(K-x)^\top].
$$

Then $\operatorname{tr}(XQX^\top)=nV$, where $V$ is the population variance. If a probability law on legal selections satisfies $M\preceq bQ(x)$, averaging gives at least one selection with squared mean error at most $(b/n)V$. A **law** here is a distribution on counts. An **atom** is one possible count vector or one group of count vectors related by permutations. The law may have mean different from $x$. The squared bias is already in $M$.

Let $b_*$ be the maximum of the branches. The proof covers every positive integer pair $(d,n)$ and the continuum of possible masses at that pair. The two tasks are distinct.

1. For a fixed budget, assume there is a first dimension with $B=nC(d,n)>b_*$. Preserve the mean and minimize variance to reduce to a simplex. The proposed upper bound is nondecreasing in dimension, strictly increasing from dimension four onward. Lower-dimensional supports cannot give this violation. The reduction, compactness argument and joint stationarity are in [Section 3](paper/value.tex) and the [stationarity note](verify/REVIEW_KKT_ZH.md).
2. At such a simplex there is a probability law supported on best counts that satisfies **all stationarity conditions at once**. With $m=\mathbb E K$ it satisfies $M=BQ(x)$, $m_i\ge Bx_i$ and $4Bx_ix_j\le x_i+x_j$ for $i\ne j$, among other constraints. No multiplicity bound has been imposed on this law.
3. A region can be closed by proving that these necessary conditions cannot hold. It can also be closed by constructing a **different** law with $M'\preceq b_*Q(x)$. Taking the trace in the actual simplex geometry would give a better selection, contradicting the definition of $B$. Restricted counts such as binary coordinates are allowed in the constructed law.
4. Only after checking these implications does the coverage calculation give a bound at every pair. The index chooses one applicable proof at overlaps. It does not select the winning quadratic.

## 2. Read one proof by hand

Run the following commands from the archive root.

~~~text
python -B answer.py 9 4 --locate --cross-check
python -B reproduce.py example
~~~

The first command returns $F=7/6$, $C=1/6$, $b=2/3$ and two winners. The branch $p=3$ has an anchor of mass $1/4$, nine tails of mass $1/12$ and $\rho=1/3$. The branch $p=4$ has ten equal masses and $\rho=1$. These are two different input populations. Within either population there are also two optimal numbers of distinct tails.

For the upper bound, Appendix B works with ten targets summing to four. Pad a shorter list with zeros. A zero diagonal bound forces its selected count to vanish. There are two cases.

- **At most one coordinate exceeds $2/5$.** Keep a largest target as the anchor. For the others put $z_i=t_i/(1-2t_i)$. Tangents and the endpoint chord enclose the graph in a rational polygon. The requested raw moments are affine in each pair $(t_i,z_i)$ separately. Independent mixtures of vertices therefore cover every point of the graph. The central box uses another affine prescription with positive semidefinite slack. [verify_tail94.py](verify/verify_tail94.py) handles 11,001 outer profiles and 10 central corners.
- **At least two coordinates exceed $2/5$.** Distribute the excess among the high labels in proportions $w$. The correction in Appendix B.2 cancels self-products of the low coordinates at virtual vertices. It vanishes on the true graph. The remaining expressions have degree at most two in $w$. Taking factorial moments of a multinomial of size seven gives 19,863 more laws, verified by [verify_lift94.py](verify/verify_lift94.py). The selection budget remains four.

The first row of [tail94_laws.jsonl.gz](verify/tail94_laws.jsonl.gz), after decompression, is `[1,[[3,1]]]`. The common denominator is one. Column 3 has weight one. At this corner all nine tails have target $3/8$. Column 3 selects a uniform three-subset, so a given tail appears with probability $3/9$ and two distinct tails appear together with probability $3\cdot2/(9\cdot8)=1/12$. These are the required moments. Read [audit94.py](verify/audit94.py) for the individual-label reconstruction and [C94_PROOF_ZH.md](verify/C94_PROOF_ZH.md) for the derivation. The two compressed files are also part of the baseline replay.

To check the numerical examples in both the preprint and the Chinese guide independently of the weights, run the following command.

~~~text
python -B verify/guide_checks.py
~~~

It expands the tangency identity in Section 2, checks every displayed cost for the two populations above, verifies the eight-dimensional masses and all four rounded examples from the guide, and compares all 50 plotted dimensions at budget fourteen with the exact branch algorithm.

The [calculator test](tools/check_answers.py) reads the displayed answers back as exact quadratic numbers, including cases where two outputs use different radicals. It checks the masses and Gram parameters, computes the squared loss at both optimal layers and the two endpoints, and tests the multiset sizes. Run the extended version with

~~~text
python -B tools/check_answers.py --extended
~~~

The extended cases include both sides of selected ties and cutoff dimensions. The largest dimension in this test has 256 digits. The results test the implementation of the formula on these inputs.

## 3. Check a tie inside the table

~~~text
python -B answer.py 40 14 --locate --cross-check
python -B reproduce.py full --only projection --batches 8
~~~

The first command identifies line 806 of [table_index_v21.csv](verify/table_index_v21.csv), then line 2 of [projected_cert8.csv](verify/projected_cert8.csv). The latter records 2,690 profiles, 3,285 laws and 46,541 positive atoms for this pair. The second command also checks $(61,17)$, the other pair in that batch. The two rows together use 102 files of compressed weights.

Here $F=21/20$ and the two winning indices are $7,8$. Both give $\rho=1/5$ and the same distances. At $p=7$ each tail has mass $1/70$. At $p=8$ each has mass $1/63$. Thus the admissible original multiset sizes are the positive multiples of 70 **or** 63. The classification and this necessity statement use Section 4. The projected laws certify the upper bound on the value.

In a projected certificate one keeps a uniformly random subset of candidate labels. For a term involving one optional label, divide by its inclusion probability. For a product of two distinct optional labels, divide by their joint inclusion probability. The prescribed moments are then recovered by averaging. Omitted labels have zero counts in the conditional law. This step reduces the number of distinct profiles. It leaves the ambient dimension and budget unchanged. See [the sampling argument](verify/PROJECTED_ZH.md), [the domain audit](verify/finite_projected_domain_audit.py) and [the coefficient audit](verify/finite_projected_rhs_audit.py).

## 4. Where each integer pair goes

The main coverage calculation uses the following partition. The first applicable region has precedence in the index.

| Range | Main argument | Replay families |
|---|---|---|
| $n=1,2,3$ | One draw or the [small-budget proof](verify/universal_base3_proof_ZH.md) | `base` |
| $4\le n\le11$, all $d$ | Eight [baseline columns](verify/universal_baseline_proof_ZH.md) including infinite dimension tails | `base` |
| $n\ge12$, $d\le7$ | [Low-dimensional argument](verify/LOW_ROWS_ZH.md) and small certificates | `base` |
| $n\ge12$, $8\le d\le31$ | Twenty-four [baseline rows](verify/universal_baseline_proof_ZH.md), including unbounded budgets | `base` |
| $n\ge12$, $32\le d\le728$ | Water test, budget intervals and the remaining cases below | `high bridge bands geometry base projection` |
| $n\ge12$, $d\ge729$ | [Continuous ranges](verify/universal_high_proof_ZH.md) and [algebraic cutoff](verify/universal_high_water_ZH.md), including the ninth range | `bands high` |

### The middle range

Let $u=10(d-1)-15n$. First take the pairs satisfying $u\ge0$ and $nu^2\ge(5n^2+24n+200)^2$. Add the intervals from 104 original tables, which reach infinite budget in every remaining dimension. The raw union has 1,612 intervals including 972 with an infinite end. The finite complement has 1,635 pairs. Each entry below counts **only newly covered pairs**, in the stated order.

| Argument | Added | Still open after this step |
|---|---:|---:|
| Eighth, seventh, sixth, fourth and fifth bounded ranges | $31+59+109+7+22=228$ | 1,407 |
| Geometric inequalities and integer layers | 1,343 | 64 |
| Individual baseline certificates | 8 | 56 |
| Projected certificates | 56 | 0 |

The geometric inputs include 2,260 distinct pairs, and the projected inputs include 58 pairs in batches 1 through 21. Many individual checks overlap previously covered regions. Intermediate versions of the tables in the technical notes describe different residual sets. The counts for this release refer to [ledger version 21](verify/ledger_v21.json).

[table_audit.py](verify/table_audit.py) checks the union including infinite tails. [table_index.py](verify/table_index.py) reconstructs 77,881 disjoint rectangles and checks them by endpoint sweeps. In the [CSV](verify/table_index_v21.csv) both endpoints are inclusive. A blank upper endpoint means infinity. Locations in CSV and JSON Lines files count physical lines from one, including any header. Source paths are relative to `verify/`. A query uses the index even when a smaller special-purpose check exists, as at $(9,4)$.

### Why the unbounded pieces are finite proofs

For a fixed budget a polynomial in the nonnegative dimension increment $s$ has the finite expansion $\sum_j {s\choose j}\Delta^j P(0)$. Clearing positive denominators and certifying the coefficient systems gives nonnegative combinations for every $s$. At fixed dimension, reciprocal budget compactifies the tail. The row notes specify the domains, polygon bounds and positive normalizations needed to turn coefficient laws into actual mixtures. See [ROWS](verify/ROWS_ZH.md), [THRESHOLD_LIFT](verify/THRESHOLD_LIFT_ZH.md) and [the independent reconstruction](verify/universal_baseline_proof_ZH.md).

For growing dimension put $r=d^{1/3}$ and $z=r^2/n$. The interval argument includes $z=0$ as a limit. The adjoining large-$z$ region comes from a sufficient regular-simplex inequality checked at the largest relevant budget. Section 6 and the [high-dimensional guide](verify/universal_high_proof_ZH.md) give the exact endpoints. Decimal cutoffs in these checks are rational numbers. The finite coverage of integer pairs and the enclosures for continuous parameters serve different purposes.

## 5. What each family checks

The [driver](reproduce.py) lists the commands for each family. Use `python -B reproduce.py quick --only NAME` to check a family's records. The table also describes the author's longer runs. Full checks of the baseline files or projection batches other than batch 8 require weights outside the public deposit. See the [README](README.md) for the checks included here.

| Name | What to inspect |
|---|---|
| `formula` | [Branch search](verify/finite_branch_review.py), [second comparison](verify/envelope_exact.py), [tie arithmetic](verify/finite_branch_review_ZH.md), [equality identities](verify/equality_checks.py) and the support and stationarity checks. Finite grids test transcriptions. Appendix A proves the unbounded assertion. |
| `base` | [Planning record](verify/baseline_plan1.json), [profile counts](verify/universal_baseline_profiles.py), [coefficients](verify/universal_baseline_coefficients.py), [small rows](verify/low_rows_exact.py) and the 1,029 baseline certificates. There are 42 groups, including ten individual pairs. |
| `bridge` | [Budget intervals](verify/FINITE_BRIDGE_ZH.md), especially Section 62, the [raw provenance](verify/finite_bridge_provenance_48.csv) and [replay script](verify/finite_bridge_reproduce.py). The nested archives bind the original 277 commands to 494 files. The suffix 48 describes a cumulative stage. The 104 constituent tables are the inputs to the raw union. |
| `geometry` | [Guide to the 27 lists](verify/universal_geom_proof_guide_ZH.md), [analytic inequalities](verify/UNIVERSAL_GEOMETRY_ZH.md), [premise checks](verify/universal_geom_premise_audit.py) and [subdivision replay](verify/universal_geom_replay.py). Check the hypotheses of a terminal inequality as well as the subdivision. |
| `bands` | [Common-center construction](verify/REVIEW_CENTERED_ZH.md) and the continuous [seventh](verify/REVIEW_R7_ZH.md), [eighth](verify/REVIEW_R8_ZH.md) and [ninth](verify/REVIEW_R9_ZH.md) ranges. The seventh and eighth continuous results overlap finite coverage. |
| `high` | [Water bound](verify/universal_high_water_ZH.md), [interval dependencies](verify/universal_high_proof_ZH.md), [corrected centering](verify/universal_high_center_ZH.md) and the [33 rational jobs](verify/high_repeat.py). The ninth range also requires `bands`. |
| `projection` | [Plans](verify/projected_plan.py), [moment reconstruction](verify/finite_projected_review_ZH.md), [weights](verify/check_weights.py) and the projected checks above. The complete run covered 4,511 files in 21 batches. Use `--batches 8` for the 102 files included here. |
| `index` | [Ledger](verify/ledger_v21.json), independent coverage sweep and byte comparison of the regenerated [offline page](lookup.html). |

### Current mathematical corrections

Two distinctions matter when following older derivations in the technical notes.

1. A greedy nested sequence of exceptional subsets need not realize the partition selected by optimizing at a common final center. The proof **drops the unproved prefix improvement**. Use [REVIEW_CENTERED_ZH](verify/REVIEW_CENTERED_ZH.md) together with [RANGE_COST](verify/RANGE_COST_ZH.md). The replay uses the bounds without that improvement.
2. In the shifted-layer calculation the residual group must be centered with its own weighted mean. For the denominator in Section 7.2 of [SHIFTED_LAYERS](verify/SHIFTED_LAYERS_ZH.md), use the [corrected identity and estimates](verify/universal_high_center_ZH.md) and the [bounded-range checks](verify/REVIEW_SHIFT_CENTER_ZH.md). [The symbolic check](verify/universal_high_center_check.py) includes cases where the earlier identity fails.

The [Chinese index](NOTES_ZH.md) separates the main proof from related sufficient conditions, older special cases and diagnostic calculations. References there to previous paper equation numbers refer to the [earlier manuscript](https://doi.org/10.5281/zenodo.23590264). Run the root driver for the release. Individual technical scripts may also contain search modes, generation options or commands for older working directories. Those are outside the replay and can require other packages.

## 6. Working with the evidence

### Inputs, hashes and arithmetic

The original computation used 5,537 compressed inputs under `verify/laws/`, comprising 1,023 baseline files, 4,511 projected files and three small inputs. Six more baseline files are directly in `verify/`, including both files for Appendix B. The [weight inventory](verify/weights.csv) covers the original subdirectory. The [manifest](SHA256SUMS) lists each file in this public ZIP except the manifest itself.

This edition includes all six inputs directly in `verify/` and 105 files in `verify/laws/`, comprising the three small inputs and 102 files for batch 8. Check these with `python -B reproduce.py integrity --reader`. An unrestricted replay requires the omitted weights.

The [weight checker](verify/check_weights.py) enumerates each planned key, reconstructs its target and invokes the corresponding arithmetic check. It compares the result and file hash with the planned record. A saved log can establish that a file matches a previous computation. Only a fresh replay performs those computations again. No optimizer is needed to verify the supplied weights. Each replay still relies on the mathematical proof that the generated targets suffice.

### Environment and optional acceleration

The full local computation used the [pinned symbolic dependencies](requirements.txt). The examples in the README use the standard library. Standard-library fractions work for the rational interval code. On a compatible platform, installing `gmpy2==2.3.2` speeds up several long checks. The 33 high-dimensional jobs deliberately use Python fractions for their normalized reference comparison.

The geometry verifier optionally takes proposals from a native helper. The following Linux example builds the supplied source outside the extraction. Use only a library you have built and trust.

~~~sh
g++ -O3 -std=c++17 -fPIC -shared -fno-fast-math verify/universal_geom_hint.cpp -o ../geom_hint.so
COLT_GEOM_HINT="$(cd .. && pwd)/geom_hint.so" python -B reproduce.py full --only geometry --jobs 2
~~~

The helper proposes parameters. Acceptance still requires the rational tests in the verifier. Leaving `COLT_GEOM_HINT` unset selects the Python implementation. For large runs keep a log outside the archive, check the exit code, and retain the final success line for every requested family. If a run stops, repeat that family. A hash mismatch calls for a fresh copy of the affected file.

The human checks remain essential. In particular, read the argument transferring vertex laws to arbitrary masses, the assumptions used by each interval inequality and the treatment of overlaps. The programs do not formalize the paper or verify the external sphere theorem.
