# Normal Curvature Bounds, Partial Scalar Curvature, and Conformal Obstructions

Preprints and exact rational/symbolic verification suite on immersions with small normal curvature in Euclidean balls and Riemannian manifolds, conformal comparison for partial scalar curvature, and dual obstruction measures for conformal curvature improvement.

- **Web & PDF Index (GitHub Pages):** https://yzhi51161-cmd.github.io/normal-curvature-immersions/

## Disclosure of Computational and AI Assistance

OpenAI Codex was used as a research and editing assistant during proof exploration, literature cross-checking, and manuscript drafting. All mathematical arguments were independently audited line by line, external theorem citations were verified against primary sources, and the pointwise algebraic identities, curvature tensors, quartic bounds, and explicit immersion models are independently checked by the offline exact rational/symbolic script in `verification/verify_all.py`.

## Summary of Manuscripts

This repository contains three self-contained manuscripts together with an offline zero-dependency Python 3 verification suite covering their pointwise algebraic identities, curvature formulas, and explicit geometric models.

### 1. Normal Curvature Bounds, Fundamental Groups of Four-Manifolds, and Conformal Bi-Ricci Curvature
`papers/01-four-manifolds-virtually-free/four_manifolds_normal_curvature.pdf` (22 pages)

Let $f \colon M^4 \looparrowright \overline{B}_R(o) \subset \R^N$ be a smooth immersion of a closed connected four-manifold into a Euclidean ball of radius $R > 0$ in arbitrary codimension, with maximal normal curvature $\kappa(f) = \max_{x,\,|v|_g=1}|A_x(v,v)|$.

- **Theorem A (Uniform gap beyond $7/4$).** There exists a universal constant $\varepsilon_0 > 0$, independent of $M$, $f$, and $N$, such that $R^2 \kappa(f)^2 \le 7/4 + \varepsilon_0$ implies $\pi_1(M)$ is virtually free (allowing non-orientable manifolds and self-intersections). In particular,
  $$\frac{7}{4} + \varepsilon_0 \le C_N(S^2 \times T^2)^2 \le \frac{9}{5} \qquad (N \ge 24).$$
- **Theorem B (Splitting regime below $9/5$).** If the universal Riemannian cover $(\widetilde{M}, \widetilde{g})$ splits isometrically as $Y^3 \times \R$ and $R^2 \kappa(f)^2 < 9/5$, then $Y$ is compact and $\pi_1(M)$ is virtually cyclic.
- **Theorem C (Low first normal dimension).** If the pointwise first normal space $\mathcal{N}_x^1 = \operatorname{span}\{A_x(v,w)\}$ has dimension at most $3$ everywhere (automatic when $N \le 7$) and $R^2 \kappa(f)^2 \le 7/4$ (in fact $R \kappa(f) \le 700/529$), then the radial conformal metric $\exp\!\bigl(-\frac{7\sqrt{7}}{8}\frac{|f-o|^2}{R^2}\bigr)g$ has strictly positive bi-Ricci curvature everywhere, resolving Chodosh--Li Conjecture 17 in codimension at most three.

### 2. Conformal Comparison for Partial Scalar Curvature and Critical Normal Curvature Rigidity
`papers/02-partial-scalar-curvature-rigidity/partial_scalar_curvature_comparison.pdf` (10 pages)

For $2 \le q \le n$, let $S_q(E) = \sum_{1 \le i < j \le q} K(e_i, e_j)$ be the $q$-dimensional partial scalar curvature of a $q$-plane $E \subset T_x M$.

- **Theorems A and B (Space forms and variable-curvature normal balls).** For a closed immersion $M^n \looparrowright \overline{B}_R(o)$ into a space form of curvature $K$ in arbitrary codimension, $(k^2 + K)s_K(R)^2 \le \frac{3q}{q+2}$ ensures that an explicit radial conformal metric $\widetilde{g} = e^{-2c_* u(r)}g$ satisfies $S_q^{\widetilde{g}} \ge 0$ (strictly positive under strict inequality), with a general extension to variable-curvature normal geodesic balls ($\overline{K}_{\mathrm{rad}} \le b$, $\overline{S}_q \ge \frac{q(q-1)}{2}a$, $a \le b$).
- **Corollary (Four-dimensional Chodosh--Li Conjecture 18).** Taking $n = 4, q = 3$ in the Euclidean unit ball shows that $k^2 < 9/5$ yields a conformal metric whose ordered Ricci eigenvalues obey $\lambda_4 < \lambda_1 + \lambda_2 + \lambda_3$ in arbitrary codimension.
- **Quantitative remainder, criticality, and sharpness.** Includes pointwise remainder estimates, global minimality in $\partial B_R(o)$ when $q = n$ at equality, and sharpness of $\frac{3q}{q+2}$ via Gromov's flat tori.
- **Theorem C (Critical $\sqrt{3/2}$ immersion classification).** Classifies all closed connected $(m+1)$-manifolds ($m \ge 2$) with infinite $\pi_1(M)$ immersed in $\overline{B}_1^N(0)$ with $k \le \sqrt{3/2}$ in arbitrary codimension: every such immersion has $N \ge 2m+4$, $\pi_1(M) \cong \Z$, and factors as a $j$-fold covering ($j \ge 1$) of an explicit embedding into $\mathbb{S}^{2m+3}(1) \subset \R^{2m+4}$ ($j = 2$ recovers the Chodosh--Li immersion of $\mathbb{S}^m \times \mathbb{S}^1$).

### 3. Dual Obstruction Measures for Conformal Improvement of Nonnegative Partial Scalar Curvature
`papers/03-conformal-improvement-obstructions/conformal_improvement_obstructions.pdf` (10 pages)

- **Theorem A (Linearization and duality).** On a closed Riemannian $n$-manifold with $S_q^g \ge 0$ ($2 \le q \le n$), existence of a conformal metric with $S_q > 0$ is equivalent to arbitrarily small smooth conformal improvement, to existence of $h \in C^\infty(M)$ with $\operatorname{tr}_E \nabla_g^2 h > 0$ on the zero locus $\mathcal{Z}_q(g)$, and to the absence of a gradient-balanced Radon probability measure on $\mathcal{Z}_q(g)$.
- **Theorem B (Hausdorff measure obstruction).** Every projected obstruction measure satisfies $\nu(B_\rho(p)) \le C \rho^q$, so $\mathcal{H}_g^q(Z_q(g)) = 0$ suffices for arbitrarily small conformal improvement for all $2 \le q \le n$, extending the $q = 2$ theorem of Liu and Qian.
- **Theorem C (Finite unions of closed $q$-submanifolds).** When $Z_q(g)$ lies in finitely many closed embedded $q$-submanifolds with finite pairwise intersections, classifies all obstruction measures completely as convex combinations of normalized volume measures on the minimal, everywhere $S_q$-degenerate components.
- **Theorem D & Counterexample.** Applies the duality to critical Euclidean-ball immersions at $k^2 = \frac{3q}{q+2}$ (barycenter, second-moment identities, partial Ricci vanishing $\operatorname{Ric}_E^g = 0$, and $\mathcal{H}_g^q(\{|f|=1\}) > 0$) and constructs an explicit gradient-balanced measure on flat $\mathbb{T}^3$ that is not a stationary varifold.

## Repository Structure

| Directory | Contents |
| --- | --- |
| `papers/01-four-manifolds-virtually-free/` | Compiled PDF, standalone LaTeX source, and vector figures (`separator.pdf`, `ray.pdf`) for Manuscript 1. |
| `papers/02-partial-scalar-curvature-rigidity/` | Compiled PDF and standalone LaTeX source for Manuscript 2. |
| `papers/03-conformal-improvement-obstructions/` | Compiled PDF and standalone LaTeX source for Manuscript 3. |
| `docs/` | Static academic landing pages (with Highwire Press / Google Scholar metadata), direct static PDFs, `sitemap.xml`, and `robots.txt` served via GitHub Pages. |
| `verification/` | Offline Python 3 standard-library exact rational and symbolic verification suite (`verify_all.py`). |
| `timestamps/` | SHA-256 checksums (`SHA256SUMS.txt`), authorship commitment hash (`AUTHOR_COMMITMENT.txt`), and OpenTimestamps (`.ots`) proofs. |

## Reproducing the Exact Algebraic Checks

All algebraic identities, spherical moment formulas, pointwise curvature and Euler-density calculations, low-codimension quartic positivity proofs, $q$-dimensional conformal coefficients, and the explicit $\sqrt{3/2}$ rigid immersion model are verified with exact integer and `fractions.Fraction` arithmetic using only the Python 3 standard library:

```bash
cd verification
python3 verify_all.py
```

## License

Verification scripts are released under the MIT License (`LICENSE`).
