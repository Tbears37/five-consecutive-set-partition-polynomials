# Symmetric Galois groups for five consecutive set-partition polynomials

**xiongxiongtang** · Research preprint · December 2026

[Read the paper (PDF)](five-consecutive-partitions.pdf) · [LaTeX source](five-consecutive-partitions.tex) · [Verification program](verify_five_rows.py)

Let $P_n(t)$ count the partitions of a labelled $n$-element set by their number of blocks of size at least five. The paper constructs infinitely many degrees $m$ for which all five polynomials $P_{5m},\ldots,P_{5m+4}$ have full symmetric Galois group $S_m$ over the rationals. All five indices can be chosen composite. At least eight of the ten pairs of splitting fields are linearly disjoint in the constructed family. In the degree-five example, the joint group is $S_5^5$.

## Reproducing the finite calculations

From the repository directory, run the following command with Python 3.8 or later. The program uses only the standard library.

```sh
python verify_five_rows.py
```

A successful run ends with `All finite certificates passed.` The program reconstructs the five quintics and checks their finite-field factorizations, the local coefficient calculations, and the discriminant table. The arguments for unbounded degree appear in the paper.

To build the PDF, run `tectonic five-consecutive-partitions.tex` or compile the source twice with pdfLaTeX.
