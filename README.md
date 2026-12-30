# SolveBench

**Direct and iterative linear solvers on 927 sparse matrices, and a preprocessing pipeline that lets Jacobi, Gauss-Seidel and SOR solve many systems they otherwise cannot.**

Course project for CSE 402 (Numerical Analysis, Simulation and Modeling Sessional), Department of CSE, BUET. Section A2, Group 03, September 2026.

[Report (PDF)](Report/finalreport.pdf) · [Slides (PDF)](Presentation/SolveBench_Final_Presentation.pdf) · [All measured results](RESULTS.md) · [Guide to the code](docs/GUIDE.md)

![Systems solved with and without the pipeline](results/figures/01_pipeline_scoreboard.png)

## Contents

- [The question](#the-question)
- [Main findings](#main-findings)
- [Dataset](#dataset)
- [The 16 solvers](#the-16-solvers)
- [How a solve is judged](#how-a-solve-is-judged)
- [Our pipeline](#our-pipeline)
- [Results](#results)
- [Why the solvers fail](#why-the-solvers-fail)
- [Corrections and limits](#corrections-and-limits)
- [Repository layout](#repository-layout)
- [Running it](#running-it)
- [Team](#team)
- [References](#references)

## The question

Circuit simulation, structural analysis and power-flow studies all end up solving a linear system $Ax = b$, where $A$ is large and mostly zeros.

Our base paper, by Khrapov and Volkov (2024), works out exactly when the Jacobi and Gauss-Seidel methods converge for systems of 2 and 3 unknowns. It then checks the theory on random matrices with up to 5 unknowns. It never tests a matrix from a real engineering problem.

So we asked three things:

1. Do those conclusions hold on real matrices with up to 10,000 unknowns?
2. How do Jacobi and Gauss-Seidel compare with the solvers people use in practice?
3. When they fail, can we fix it by changing how the matrix is presented, without touching the solver?

## Main findings

- **53% of the matrices cannot be given to Jacobi, Gauss-Seidel or SOR at all.** These methods divide by the diagonal, and 491 of the 927 matrices have a zero on it.
- **Reordering the rows recovers 199 solves and loses none.** The count is over (matrix, method) pairs for the three methods.
- **Most of that gain is applicability.** In 182 of the 199 cases (91%) the method was undefined before reordering. Only 17 had a usable diagonal and were made to converge.
- **A sparse direct solver is still the most reliable choice.** SuperLU's `spsolve` solves 874 of 927. The best iterative setup in the main benchmark solves 617.
- **Convergence theory predicts the outcome well.** Checking whether the spectral radius is below 1 matches what we observed for 99.3% of matrices with Jacobi and 98.2% with Gauss-Seidel.

## Dataset

The corpus has 927 unique square matrices from 26 domains, with $n$ from 5 to 10,000 and about 53 million nonzeros in total. Most come from the [SuiteSparse Matrix Collection](https://sparse.tamu.edu/). We generated 100 random ones ourselves to repeat the base paper's experiment at larger sizes.

![Domain composition](results/figures/22_domain_composition.png)

We downloaded 930 files. Three were exact duplicates and were dropped. Six more were truncated downloads that never load, and they stay in the count as load failures.

The matrices themselves are too large for this repository. [`dataset_manifest.csv`](results/tables/dataset_manifest.csv) lists all 930 files, and [`tools/download_corpus.py`](tools/download_corpus.py) fetches matrices from SuiteSparse.

## The 16 solvers

| Family | Methods |
|---|---|
| Direct, written by hand | Gauss elimination, Gauss-Jordan, LU, Cholesky |
| Direct, library | `spsolve` and `splu` (SuperLU) |
| Stationary | Jacobi, Gauss-Seidel, SOR (ω = 1.25) |
| Krylov | Conjugate Gradient, BiCGSTAB, GMRES(30) |
| Preconditioned | ILU only, ILU-BiCGSTAB, ILU-GMRES(30), ILU-Krylov (dispatched) |

The base paper covers only Jacobi and Gauss-Seidel. The rest are there to give those two something to be compared with.

## How a solve is judged

We pick a known solution, build $b$ from it, run the solver, and measure the answer ourselves. A solve counts only if the relative residual $\|Ax-b\| / \|b\|$ is at most $10^{-8}$. The solver's own "converged" flag is recorded but never trusted.

Two rates are reported separately:

- **Applicability** is the share of the corpus on which a method is defined.
- **Conditional success** is the share of those matrices it solves.

Mixing them is misleading. Conjugate Gradient is defined on only 11.7% of the corpus, but it solves 84.3% of what it is defined on.

Cost is counted in matrix-vector products, because run times on shared cloud machines are not reproducible.

## Our pipeline

Row order in a real matrix is usually an accident of the software that wrote it. Swapping rows changes neither the equations nor the solution, but it does change which entries land on the diagonal:

```
[ 0  5 ]                      [ 3  1 ]
[ 3  1 ]   swap the rows →    [ 0  5 ]

a zero on the diagonal,       usable by
Jacobi is undefined           every method
```

We also checked the alternatives. Scaling rows leaves Jacobi's iteration matrix unchanged, scaling columns leaves its spectral radius unchanged, and symmetric permutation barely moves the spectral radius. That leaves row permutation as the useful option.

```mermaid
flowchart LR
    A["A, b"] --> B["Step 1<br/>Choose the diagonal<br/>(row permutation)"]
    B --> C["Step 2, SOR only<br/>Choose ω for this matrix"]
    C --> D["Original solver,<br/>unmodified"]
    D --> E["x"]
```

**Step 1: choose the diagonal.** Picking one entry per row and column is an assignment problem. We compute several candidates and keep the one with the smallest estimated spectral radius for Gauss-Seidel:

| Candidate | What it optimises |
|---|---|
| `none` | Leaves the matrix alone |
| `mc64` | Largest product of diagonal entries (Duff and Koster, the standard tool) |
| `minsum` | Smallest total log row ratio, which we showed is equivalent to MC64 |
| `bottleneck` | Smallest *worst* row ratio, **our objective** |

The row ratio is $\sum_{j \ne i} |a_{ij}| \,/\, |a_{ii}|$. If it is below 1 in every row, the matrix is strictly diagonally dominant, and both Jacobi and Gauss-Seidel are guaranteed to converge.

**Step 2: choose ω.** For SOR, we estimate the Jacobi spectral radius with 60 power iterations and use Young's formula, $\omega = 2 / (1 + \sqrt{1 - \rho^2})$, in place of a fixed 1.25.

## Results

### The pipeline

| Method | As given | Step 1 | Steps 1 and 2 |
|---|---:|---:|---:|
| Jacobi | 76 | **124** (+63%) | n/a |
| Gauss-Seidel | 122 | **208** (+70%) | n/a |
| SOR | 119 | 184 (+55%) | **208** (+75%) |

Step 1 lost no solves in this study. Step 2 has a cost: compared with step 1 alone, it gains 36 systems and loses 12.

### All 16 methods, without the pipeline

| Method | Applicable | Solved | Applicability | Conditional success |
|---|---:|---:|---:|---:|
| spsolve (SuperLU) | 901 | 874 | 97.2% | 97.0% |
| splu (SuperLU) | 885 | 874 | 95.5% | 98.8% |
| ILU-Krylov (dispatched) | 736 | 617 | 79.4% | 83.8% |
| ILU-BiCGSTAB | 736 | 616 | 79.4% | 83.7% |
| ILU-GMRES(30) | 736 | 602 | 79.4% | 81.8% |
| Gauss elimination | 596 | 593 | 64.3% | 99.5% |
| LU | 596 | 593 | 64.3% | 99.5% |
| Gauss-Jordan | 594 | 537 | 64.1% | 90.4% |
| BiCGSTAB | 902 | 341 | 97.3% | 37.8% |
| GMRES(30) | 902 | 240 | 97.3% | 26.6% |
| Gauss-Seidel | 411 | 121 | 44.3% | 29.4% |
| SOR (ω = 1.25) | 411 | 119 | 44.3% | 29.0% |
| Conjugate Gradient | 108 | 91 | 11.7% | 84.3% |
| ILU only | 736 | 79 | 79.4% | 10.7% |
| Jacobi | 411 | 75 | 44.3% | 18.2% |
| Cholesky | 60 | 58 | 6.5% | 96.7% |

Our hand-written direct solvers are capped at $n = 2000$, which is why they apply to fewer matrices. Jacobi and Gauss-Seidel are each one lower here than in the pipeline table because this run used a stricter divergence cutoff.

### The base paper's comparison, on our corpus

Both methods are defined on 411 matrices:

| Outcome | Matrices |
|---|---:|
| Both converge | 75 |
| Only Gauss-Seidel converges | 46 |
| Only Jacobi converges | 0 |
| Neither converges | 290 |

The base paper found 1,095 "only Jacobi" cases among its small random matrices. We found none. On our 100 larger random matrices, neither method solved a single one, while the direct solvers solved all 100.

## Why the solvers fail

**The method is undefined.** This is the zero-diagonal problem, and step 1 addresses it.

**No theorem covers the matrix.** Success follows the classical convergence conditions closely. Where none of them applies, Gauss-Seidel solves about 3% of matrices.

![Gauss-Seidel success by matrix class](results/figures/30_theorem_wall.png)

**Convergence is guaranteed but far too slow.** Theory guarantees Gauss-Seidel on symmetric positive definite matrices. Of the 104 we analysed, 54 have a spectral radius so close to 1 that they would typically need over a million iterations. Our limit was 10,000.

**Our own objective has a ceiling.** On the worst row ratio, `bottleneck` beats MC64 on 367 matrices, ties on 506 and never loses. That turns into only 2 more solves. The guarantee needs a ratio below 1: 43 matrices already had it, and reordering brought no others under. The ratio improved, but nowhere near enough to matter.

![Where the 199 recovered solves came from](results/figures/29_decomposition.png)

## Corrections and limits

- **The report's "ILU hole" claim is retracted.** It says no incomplete LU factorization can be built for 166 matrices, and that reordering makes 150 of them possible. [Our audit](docs/AUDIT_2026-09-16.md) found that the cause was our own retry settings. With better settings, 150 of the 166 factor with no reordering. The code is fixed, but the ILU results here were measured before the fix and are probably too low.
- **One table in the report has a counting slip.** It lists 293 matrices where neither method converges. The correct number after removing duplicates is 290, as shown above.
- **Our first idea was not new.** We proposed choosing the Krylov solver by checking symmetry. That rule is already standard, and it gained one matrix out of 736. It remains in the benchmark as ILU-Krylov (dispatched).
- **We do not claim to beat MC64 in practice.** Nearly all of the recovery comes from reordering itself, whichever objective is used.
- **The corpus is a sample.** It includes 830 of the 1,184 SuiteSparse matrices that fit our size rule.

## Repository layout

```
src/solvebench/     the library: solvers, reordering, scoring, spectral analysis
tests/              unit tests
tools/              scripts for notebooks, figures, downloads and side studies
notebooks/          Kaggle notebooks, generated from the library
results/
  tables/           raw CSV output of every run
  figures/          all figures, described in index.md
  logs/             run metadata
Report/             final report (PDF and LaTeX)
Presentation/       final slides (PDF), and the LaTeX of an earlier version
docs/
  GUIDE.md          explains every method, file and figure
  AUDIT_2026-09-16.md
  explainers_bangla/   step-by-step slide decks in Bangla
  proposal/         proposal slides and early notes, now outdated
RESULTS.md          every measured number
SCOPE.md            what the project covers and what it leaves out
```

Good places to start in the code are [`reordering.py`](src/solvebench/reordering.py) for the pipeline, [`iterative_solvers.py`](src/solvebench/iterative_solvers.py) for the solvers, and [`metrics.py`](src/solvebench/metrics.py) for the success test.

## Running it

```bash
git clone https://github.com/Himadri-Biswas/CSE-402-Project.git
cd CSE-402-Project
pip install -r requirements.txt pytest

python -m pytest tests/           # run the tests
python tools/make_figures.py      # redraw the main figures from the saved tables
```

Neither command needs the matrix files.

To try the pipeline on the 2×2 example above, save this as `demo.py` in the project root and run it:

```python
import sys
sys.path.insert(0, "src")

import numpy as np
import scipy.sparse as sp
from solvebench import iterative_solvers as it, reordering

A = sp.csr_matrix([[0.0, 5.0], [3.0, 1.0]])   # zero on the diagonal
b = np.array([5.0, 4.0])                      # true solution is [1, 1]

solve = reordering.make_solver(it.gauss_seidel, objective="best")
x, iterations, converged, work = solve(A, b)
print(x, converged)
```

The full runs were done on Kaggle CPUs and took about 18 hours in total. The notebooks are generated by `tools/build_notebooks.py`, so change the library and regenerate them instead of editing them by hand.

## Team

Anuron Maitro, Md. Asif Ali, Md. Maruf Hasan Rubab, Himadri Gobinda Biswas and Md. Rafat Kabir.

Supervisor: Ishrat Jahan, Department of CSE, BUET.

This is a cleaned-up copy of our group's work. The original repository, with the full commit history, is [NOOBIJS/SolveBench](https://github.com/NOOBIJS/SolveBench).

## References

1. P. Khrapov and N. Volkov, "Comparative Analysis of Jacobi and Gauss-Seidel Iterative Methods," *International Journal of Open Information Technologies*, 12(2), 23–34, 2024. **(base paper)**
2. I. S. Duff and J. Koster, "The Design and Use of Algorithms for Permuting Large Entries to the Diagonal of Sparse Matrices," *SIAM J. Matrix Anal. Appl.*, 20(4), 889–901, 1999.
3. R. Barrett et al., *Templates for the Solution of Linear Systems*, SIAM, 1994.
4. D. M. Young, "Iterative Methods for Solving Partial Difference Equations of Elliptic Type," Ph.D. thesis, Harvard University, 1950.
5. T. A. Davis and Y. Hu, "The University of Florida Sparse Matrix Collection," *ACM Trans. Math. Softw.*, 38(1), 2011.

The report has the full reference list.
