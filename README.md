# A mass and motion alternative at the first singularity of planar parabolic–parabolic Keller–Segel flow

**Peiwei Wu and Qian Peng** · v1.0.0 · December 28, 2026  
For correspondence, contact [Qian Peng](mailto:qianpeng@student.unimelb.edu.au).

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Verification program](verify.py) · [Repository](https://github.com/zxcipo753/keller-segel-all-multiplicity-diffusing-mass-dichotomy)

## The mass dichotomy

Consider a first finite singularity at time $T$ for the planar system with a diffusing signal and fixed $\tau>0$. On disks of radius $r=o(\sqrt{T-t})$, measure the mass when $r^2 u$ stays bounded on a fixed enlargement of the disk. For each enlargement factor $1+\sigma>1$, let $\mathcal B_\sigma$ be the supremum of the limiting upper masses over such sequences. The height bound may vary between sequences.

Under the predecessor condition **(P)**, exactly one of the following holds.

| Value | Consequence |
| --- | --- |
| $\mathcal B_\sigma=8\pi$ | The density resolves in $L^1$ into separated profiles of mass $8\pi$ and a fixed remainder of positive mass. There is no prescribed upper bound on multiplicity. |
| $\mathcal B_\sigma\ge24\pi$ | Strong resolution fails. On an open time interval, a smaller-scale limit is smooth and has total mass $8\pi k$ for an integer $k\ge3$. |

Condition (P) compares the snapshots at $t$ and $t-r^2$ in the same coordinates. If the later limit has an atom of mass at least $32\pi$ at the origin, the earlier limit must have infinite upper linear density there. This condition is automatic for total mass at most $32\pi$. Strong resolution holds without either test for total mass at most $24\pi$.

The paper leaves open whether (P) holds at arbitrary mass and whether the second branch occurs. A violation of (P) obstructs stationarity at shrinking scales. Its effect on the spatial expansion alone is open.

## Reading guide

- **Section 1** states the solution class, the two tests, Theorems A and B, and the profile expansion (2).
- **Sections 2–13** develop the energy and transport estimates and prove resolution through the second quantum.
- **Sections 14–20** establish transport under (P), exclude smooth mass $16\pi$, and prove the criterion for every multiplicity.
- **Section 21** proves local finiteness of the action and simplicity of all atoms at the least obstructing mass. **Appendix A** supplies the analytic estimates.

## Run the checks

From the release directory, run

```sh
python3 -I -B verify.py
```

The program uses only the Python 3 standard library. A successful run prints 20 `PASS` lines and exits with status 0. The verifier is unchanged from the source version. Its docstring refers to `main.tex`, now typeset in `main.tex` with the same equation numbers. No input files are required.

The checks use exact arithmetic for profile identities, energy coefficients, selected transport and cutoff inequalities, finite configurations and multiplicity counts. For example, `branch_counts` enumerates ordered compositions through 16 and tests selected larger indices. These computations do not verify PDE estimates, compactness, limiting arguments or the full-time resolution theorem.

## Build the paper

Use pdfLaTeX with the packages in the preamble of `main.tex`. The release was built with TeX Live 2026. The references are included in the source. Three passes resolve the internal links and citations.

```sh
mkdir -p build
for pass in 1 2 3
do
  pdflatex -interaction=nonstopmode -halt-on-error -file-line-error -output-directory=build main.tex || exit 1
done
```

The rebuilt paper is `build/main.pdf`. Different TeX distributions may produce different PDF bytes.

## Citation and integrity

[`CITATION.cff`](CITATION.cff) and [`.zenodo.json`](.zenodo.json) give the release metadata. [`SHA256SUMS.txt`](SHA256SUMS.txt) covers all six other distributed files, including the hidden metadata file. Check the distributed copies from this directory with

```sh
shasum -a 256 -c SHA256SUMS.txt
```

On systems with GNU Coreutils, use `sha256sum -c SHA256SUMS.txt`.
