# Prime determinant signatures for transfer-matrix path products on rooted trees

©™🌾🇺🇸 Scott M. Foltz · SMF SI · Elizabethtown PA

**Status:** Preprint, not peer reviewed; posted 2026-12-13

## Abstract

Let T be a rooted tree whose edges carry square matrices M_e over a semiring, and let U_P = M_{e_1}...M_{e_k} be the ordered product along a root path. Over the integers we attach to each edge its own prime p_e through the diagonal kernel K_e = diag(p_e, 1, ..., 1) and use the absolute value of the determinant of the kernel-decorated path product as a route signature. We prove that the signature separates all routes provided the primes are distinct, every det M_e is nonzero, and no p_e divides any det M_e'; the unimodular case is a corollary. We show by explicit examples that each hypothesis is needed, so the unconditioned statement does not hold. With prime edge labels, the weighted matrix-tree total of a complete graph is a sum of pairwise distinct squarefree tree identifiers; we tabulate these totals. We also record the standard fact that weight conservation along a path is a property of the product, not of the factors. The main theorem is an elementary consequence of the multiplicativity of the determinant and unique factorization; the contribution is a clean statement with sharp hypotheses and exact computations. Benchmarks for routing queries and physical timing are not addressed and are listed as future work.

## Files

| File | Description |
|---|---|
| `transfer-matrix-route-prime-signatures.pdf` | The paper (PDF, 7 pages) |
| `transfer-matrix-route-prime-signatures.tex` | LaTeX source (amsart) |
| `paper_checks.py` | Exact integer/rational checks for the paper's computations |
| `paper_checks_output.txt` | Output of `paper_checks.py` |
| `SHA256SUMS` | SHA-256 fingerprints of the files above |
| `LICENSE` | Creative Commons Attribution 4.0 International (CC BY 4.0) |

## How to rerun the checks

`paper_checks.py` uses exact integer and `Fraction` arithmetic and needs Python 3 with SymPy:

```
pip install sympy
PYTHONDONTWRITEBYTECODE=1 python3 paper_checks.py
```

The output should match `paper_checks_output.txt` exactly.

To rebuild the PDF from the source: `pdflatex transfer-matrix-route-prime-signatures.tex` (run twice).

## Fingerprints

The files are SHA-256 fingerprinted. Check them with:

```
sha256sum -c SHA256SUMS
```

## How to cite

Scott M. Foltz, "Prime determinant signatures for transfer-matrix path products on rooted trees," 2026, https://github.com/Foltz-S/transfer-matrix-route-prime-signatures

## License

The paper and all files in this repository are licensed under the Creative Commons Attribution 4.0 International License (CC BY 4.0). See `LICENSE`.

©™🌾🇺🇸 Scott M. Foltz · SMF SI · Elizabethtown PA
