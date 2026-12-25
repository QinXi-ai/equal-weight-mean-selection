# Equal-weight mean selection in every dimension

**Xi Qin · Wuhan University · Version 3.0 · 25 December 2026**

[Read the preprint on Zenodo](https://doi.org/10.5281/zenodo.25623809) · [Download the reader ZIP (33.4 MB)](https://github.com/QinXi-ai/equal-weight-mean-selection/releases/download/v3.0/equal-weight-data-selection-reader-v3.0.zip) · [Release and checksums](https://github.com/QinXi-ai/equal-weight-mean-selection/releases/tag/v3.0)

[中文图解导读](guide/reader-zh.pdf) · [中文数学附录合订本](guide/mathematical-notes-zh.pdf) · [附录源码索引](NOTES_ZH.md) · [Proof guide](PROOF_GUIDE.md) · [Verification record](VERIFICATION.md) · [License and citation](LICENSE.md)

Select exactly $n$ points, allowing repetitions, and predict their average. How bad can the best selection be compared with the full mean? For four selections in nine dimensions the answer is **7/6**. Two different populations attain it. One has ten equally likely vertices. In the other, one vertex is three times as frequent as each of the other nine. In eight dimensions the bound is irrational and every finite multiset does strictly better.

The proof for all dimensions and budgets is in Sections 2–3 of the [preprint](https://doi.org/10.5281/zenodo.25623809). The upper bound in Section 3.4 and the classification of equality cases in Section 4 use Qian Sun's [Theorem 1.2](https://doi.org/10.5281/zenodo.25606761). These arguments require no certificate files.

## Start with a pair of integers

[Download the reader ZIP](https://github.com/QinXi-ai/equal-weight-mean-selection/releases/download/v3.0/equal-weight-data-selection-reader-v3.0.zip) and extract it, or clone this repository at tag `v3.0`. In the extracted folder, open `lookup.html` in a browser. It works offline in English or Chinese. Enter the dimension, the selection budget and, if desired, the size of the original multiset. The page gives all winning indices, exact masses and the proof location. All inputs are processed locally. An index entry tells you where to look for a proof.

To read the derivation, follow the PDF link below the result. Use **Find a note** for a searchable English and Chinese contents list. You can search either language, an identifier such as A06 or a filename. The book itself is in Chinese. If the PDF viewer ignores page links, type the displayed page number into the viewer.

With Python 3.11 or later, the following commands need only the standard library. Run them from the folder containing this README. Keep assertions enabled.

~~~text
python -B reproduce.py integrity --reader
python -B answer.py 8 4 9 4 26 9 40 14 --locate
python -B answer.py 9 4 --size 60
python -B answer.py 40 14 --cross-check --json
python -B reproduce.py example
python -B reproduce.py quick
~~~

- **integrity --reader** compares the files in the archive or a clean clone with the [file manifest](SHA256SUMS).
- [answer.py](answer.py) uses exact integer signs. The two numbers in a pair always mean **dimension first, budget second**. The optional cross-check uses a second root comparison algorithm.
- The size test gives exact multiplicities of the original points. Try changing 60 to 61. At $(9,4)$ both worst populations fit the first size and neither fits the second. Outside the classification range, the program tests the two-point example only.
- **example** verifies the two parts of the $(9,4)$ upper bound from Appendix B, including 30,874 grouped probability laws. It does not require the large collection.
- **quick** checks the reference records, formulas, small examples and coverage, and rebuilds the offline page in memory. It does not recompute all the certificates.
- [The manuscript source](paper/README.md) builds the [paper on Zenodo](https://doi.org/10.5281/zenodo.25623809). [The proof guide](PROOF_GUIDE.md) maps each part of the mathematical argument to its hypotheses, technical notes and code.
- In the [indexed mathematical notes](guide/mathematical-notes-zh.pdf), A06 on page 27 follows the example in Appendix B. The five parts and their bookmarks cover all 119 technical notes. Blue file references lead to the index at the back.

The answer reports the **total** loss $F=1+C$, its **excess** $C$ and the count-scale value $b=nC$. For $d\ge4,n\ge2$, take the anchor at zero and the $d$ other vertices at
$v_i=e_i+[(\sqrt{1+d\rho}-1)/d]\mathbf 1$, where $e_i$ are the standard basis vectors and $\mathbf 1$ is the all-ones vector. Use the reported mass on each vertex. The best selections take $p-1$ or $p$ distinct nonanchor vertices and fill the other slots with the anchor. For the scalar and one-draw cases the calculator gives a two-point example only.

## Replay an entire projection batch

The following commands identify the two tied branches for $(40,14)$ and the unique winner for $(61,17)$, then check all 102 weight files for the two pairs. They require only the Python standard library.

~~~text
python -B answer.py 40 14 61 17 --locate --cross-check
python -B reproduce.py full --only projection --batches 8
~~~

For $(40,14)$, the total loss is $21/20$. The proof index points to batch 8. [Note A09](guide/mathematical-notes-zh.pdf#page=39) explains why the moment checks work. See [Section 3 of the proof guide](PROOF_GUIDE.md) for the arithmetic.

## What the package contains

Section 6 describes a separate computation. The [verification record](VERIFICATION.md) covers the computation performed by the author. The public ZIP contains the mathematical notes, programs, check records and 111 of the 5,543 compressed weight files. Those 111 include six in `verify/`, three small inputs and 102 files for projection batch 8. Both parts of Appendix B are included. Most of the weights used in the full computation are omitted.

The [weight inventory](verify/weights.csv) records the names, sizes and digests of all 5,537 inputs in the original `verify/laws/` collection. This package contains 105 of those files. The inventory allows a comparison with the recorded checks. The omitted weights would be needed to replay every batch. Use the commands above for this edition. Unrestricted `audit` and `full` runs, as well as `integrity` without `--reader`, require the larger local collection. The extraction utility `unpack.py` is for that collection and is unnecessary here.

## Scope

This preprint addresses **Question 1** of the COLT 2025 open problem on data selection for regression. Mingyuan Gao [obtains the same value](https://doi.org/10.5281/zenodo.25588802) by slope induction and moment bounds. Qian Sun [obtains it](https://doi.org/10.5281/zenodo.25606761) by rounding on the sphere. For the relation to the earlier adjacent-count examples, see Section 1.2 of the paper. The preprint has not been formally verified in a proof assistant.
