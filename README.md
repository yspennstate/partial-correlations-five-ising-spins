# Partial correlations of five Ising spins

Zenodo: [doi:10.5281/zenodo.25627177](https://doi.org/10.5281/zenodo.25627177) (all versions).

Yitzchak Shmalo, December 2026.

Take a ferromagnetic Ising model with pair interactions and no external field on a finite graph, and any five of its spins. The paper proves that the inverse of their correlation matrix has nonpositive off-diagonal entries: the linear partial correlation of two spins given at most three others is nonnegative, whatever the rest of the graph is. This answers, for five spins, a question posed by Sokal in 1982, who knew the sign for Ising models of up to three sites. The partial covariance is a sum of an average conditional covariance, nonnegative by the Fortuin-Kasteleyn-Ginibre inequality, and a term that comes from the nonlinear part of the conditional means. That term vanishes for at most two conditioning spins. For three it is a product of two cubic coefficients, which the paper shows to be nonpositive. The statement fails for spin-one models with the same interactions.

- [`main.pdf`](main.pdf) the paper.
- `main.tex` its LaTeX source (one file, no bibliography file).
- `check_note.py` checks the formula for the cubic coefficient and the sign of the theorem by exact enumeration on random graphs with seven vertices, and evaluates the spin-one example of Remark 5.2(a). It needs Python 3 and NumPy: `python check_note.py`.
