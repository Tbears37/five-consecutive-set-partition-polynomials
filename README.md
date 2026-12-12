# Joint Galois groups of five consecutive set-partition polynomials

**xiongxiongtang** · Research preprint · Second revision · 13 December 2026

[Read the revised paper (PDF)](joint-five.pdf) · [LaTeX source](joint-five.tex) · [Finite certificates](verify_joint_five.py) · [Independent checks](independent_checks.py)

## Main result

Let $P_n(t)$ count partitions of a labelled $n$-element set by the number of blocks of size at least five. Write $K_j$ for the splitting field of $P_{5m+j}$ over the rationals, for $0\le j\le4$.

Theorem 1.1 gives infinitely many degrees $m$ for which all five indices are composite, all five polynomials are irreducible, and the joint Galois group is the full direct product

$$
\operatorname{Gal}(K_0 K_1 K_2 K_3 K_4 / \mathbb{Q}) \cong S_m^5.
$$

For sufficiently large $X$, the number of such $m$ with $5m+4\le X$ is at least a positive constant times $X/\log X$. Section 8 gives a separate finite example for the five indices 285 through 289, with joint group $S_{57}^5$.

## Related work

[Jack Zhan](https://kurser.math.su.se/pluginfile.php/16103/mod_folder/content/0/2023/2023_K17_report.pdf?forcedownload=1) studied the counting recurrences. [Chengyi Fang](https://hexagonmath.org/2611.01129v4) studied real zeros and interlacing for the same statistic.

The passage from independent discriminant square classes to linearly disjoint symmetric extensions is a known criterion. See [Lior Bary-Soroker, Lemma 3.4](https://arxiv.org/pdf/1206.3930#page=5). Sections 6 and 7 of this preprint construct and distinguish the five square classes for the particular family above.

## Reproduce the calculations

Run both scripts from the repository directory with Python 3.8 or later. They use only the standard library.

```sh
python -B verify_joint_five.py
python -B independent_checks.py
```

The first script checks the finite tables, congruences and local factorizations, including the nonsplit quadratic at index 289 modulo 283. The second uses a different counting recurrence and Sylvester determinants to check all twenty discriminant valuations in Section 8. The scripts raise an exception on a failed comparison. The analytic estimates in Section 5 require the mathematical argument in the paper.

To build the PDF, run `tectonic joint-five.tex` or run `pdflatex joint-five.tex` twice.

## Version history and disclosure

The [original preprint](five-consecutive-partitions.pdf) established the individual symmetric groups and at least eight pairwise disjointness results in unbounded degree. The revised manuscript addresses the joint group in unbounded degree. The [original source](five-consecutive-partitions.tex) and [original verification program](verify_five_rows.py) remain available.

AI assistance was used to develop and review the mathematical arguments, prepare the manuscript and write the verification programs. This preprint has not undergone external peer review or formal proof verification.
