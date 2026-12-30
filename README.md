# A mass and motion alternative at the first singularity of planar parabolic–parabolic Keller–Segel flow

**Peiwei Wu and Qian Peng** · First release v1.0.0 · December 28, 2026

For correspondence, contact [Qian Peng](mailto:qianpeng@student.unimelb.edu.au).

[Revised LaTeX source](main.tex) · [Original PDF](main.pdf) · [Arithmetic checks](verify.py) · [First release](https://github.com/zxcipo753/keller-segel-all-multiplicity-diffusing-mass-dichotomy/releases/tag/v1.0.0)

The revised manuscript is in **main.tex**. The PDF and release identifiers refer to the first edition. The source adds quantization without a height hypothesis, an exact disk-mass formula, and a subsequential expansion when smooth obstructions are allowed.

## What the two tests distinguish

Assume a first finite singularity at time $T$ for a classical planar flow of conserved finite mass $M$ with a diffusing signal, fixed $\tau>0$ and the strip bounds in Section 1. Write $m=8\pi$. Condition (P) compares the density measures at $t$ and $t-r^2$ in the same rescaled coordinates, for shrinking $r=O(\sqrt{T-t})$. If a joint limit has an atom of mass at least $4m$ at the later origin, the earlier measure must have infinite upper linear density there.

Under (P), every terminal atom has mass in $m\mathbb N$ and the regular part has positive mass. The parabolic limit at each terminal atom is a single stationary pole. A smaller-scale limit that ever contains a multiple atom is a stationary sum of point masses.

| Total mass | Conclusion without additional tests |
| --- | --- |
| $M\le24\pi$ | Full-time strong $L^1$ resolution into separated profiles of mass $8\pi$ and a fixed positive-mass remainder. A terminal point can have one or two profiles. |
| $24\pi<M\le32\pi$ | Condition (P) is automatic. The terminal masses are quantized. Only a smooth interval of total mass $24\pi$ in a smaller-scale limit could obstruct resolution. |

## The exact disk criterion

Take disks of radius $r=o(\sqrt{T-t})$ with bounded $r^2u$ on the disk or on any fixed enlargement by $1+\sigma$, $\sigma\ge0$. Let $\mathcal B_\sigma$ be the supremum of the limiting upper disk masses over these sequences, allowing the height bound to vary between sequences. Under (P) the following alternatives hold.

- **Resolution.** $\mathcal B_\sigma=8\pi$. With height bound fixed at $A>0$, the sharp supremum is $8\pi A/(8+A)$.
- **Failure of resolution.** $\mathcal B_\sigma$ equals the largest total mass of a smaller-scale limit with a smooth open time interval of mass at least $24\pi$. It is an integer multiple of $8\pi$. Section 21 gives a subsequential expansion that retains the diffuse density of such a limit when necessary.

At fixed height bound $A>0$ the maximum over sequences is attained in both cases. It is strictly below $\mathcal B_\sigma$ and varies with $A$ with optimal Lipschitz constant $\pi$.

In particular a single threshold $p\in[8\pi,24\pi)$ suffices. Under (P), resolution is equivalent to divergence of the rescaled maximum on every sequence of shrinking disks of radius $o(\sqrt{T-t})$ carrying at least $p$. Whether the second alternative occurs, whether (P) always holds, and whether the spatial expansion alone forces (P) remain unsettled here.

## Relation to the earlier paper

For the same plane system, [the earlier paper, Theorems A, B and E](https://doi.org/10.5281/zenodo.25654049) treats a local gap below $16\pi$, selected scales under a logarithmic action bound, and symmetry. Its [subsequent revision](https://github.com/zxcipo753/planar-keller-segel-first-singularity-resolution/releases/tag/v2.0.1) includes the one-peak endpoint $M=16\pi$. Here a local gap below $24\pi$ allows two peaks at a single point. The general criterion places no prescribed bound on multiplicity. The earlier Newtonian collision and rate results concern a different signal equation.

## Reading guide

- Section 1 states Theorems A–C and the base theorem.
- Sections 2–13 prove the energy estimates, two-point transport and resolution through the second quantum.
- Sections 14–17 establish transport under (P), rigidity of the past of a pure slice and the gap in the smooth mass spectrum.
- Sections 18–19 count all masses using a one-sided comparison of enclosing radii. Section 20 gives full resolution in the absence of obstructions and proves the disk criterion.
- Section 21 proves local finiteness of action for families with diffuse mass, characterizes (P) by the positions of large concentrations and gives the expansion on arbitrary sequences. Appendix A supplies the analytic estimates.

## Run the checks

From this directory run

```sh
python3 -I -B verify.py
```

The program uses only the Python 3 standard library. A successful run prints 23 `PASS` lines and exits with status 0. The three additional groups check arithmetic in the forward radius comparison, the annulus estimate for off-center profiles and the accounting of masses at successive scales.

The checks use exact arithmetic for profile identities, energy coefficients, selected transport and cutoff inequalities, finite configurations and multiplicity counts. For example, `branch_counts` enumerates ordered compositions through 16 and tests selected larger indices. These computations do not verify PDE estimates, compactness, limiting arguments or the full-time resolution theorem.

## Build the paper

Use pdfLaTeX with the packages in the preamble of `main.tex`. The first edition was built with TeX Live 2026. The references are included in the source. Three passes resolve the internal links and citations.

```sh
mkdir -p build
for pass in 1 2 3
do
  pdflatex -interaction=nonstopmode -halt-on-error -file-line-error -output-directory=build main.tex || exit 1
done
```

The resulting paper is `build/main.pdf`. Different TeX distributions may produce different PDF bytes.

## Citation and integrity

[`CITATION.cff`](CITATION.cff) and [`.zenodo.json`](.zenodo.json) give the release metadata. [`SHA256SUMS.txt`](SHA256SUMS.txt) covers all six other files here, including the original PDF and the hidden metadata file. Check the distributed copies from this directory with

```sh
shasum -a 256 -c SHA256SUMS.txt
```

On systems with GNU Coreutils, use `sha256sum -c SHA256SUMS.txt`.
