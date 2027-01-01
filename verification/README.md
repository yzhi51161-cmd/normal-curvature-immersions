# Exact Algebraic Verification Suite

`verify_all.py` checks the pointwise algebraic and symbolic cores of the three manuscripts using only the Python 3 standard library (`fractions.Fraction` and an exact multivariate polynomial ring over $\mathbb{Q}$, with zero floating-point inequalities or third-party dependencies).

## Usage

```bash
python3 verify_all.py
```

## What Is Checked

1. **Manuscript 1 (Spherical moments & weighted bi-Ricci):** Exact symbolic verification over $\mathbb{Q}$ of the 4th- and 6th-order Gaussian moment identities in $\mathbb{R}^4$, optimization of $S(\alpha)$ at $\alpha = 3/5, p = 7$, the six-term nonnegative remainder identity $5\mathcal{R}_{h_0} = 49 - 28s + Q$ (valid in arbitrary codimension $N$ by coordinate additivity), and the weighted $\mu$-bubble spectral coefficient $56/33 < 2$.
2. **Manuscript 1 (Endpoint curvature & Euler density):** Exact rational Gram-matrix verification of the $Q = 0, \nabla^2\rho = 0$ curvature tensor $\operatorname{Ric} = \operatorname{diag}(0, 7/10, 7/5, 7/5)$, the Euler density lower bound $\mathcal{E} \ge 49/40$, the single-point sharpness model at $s = 7/4$, Bellman logarithmic weight cancellation ($4k/5 = 3/5$), and the splitting threshold $27/15 = 9/5$.
3. **Manuscript 1 (Low first normal dimension $\dim \mathcal{N}_x^1 \le 3$):** Exact rational verification of Case 1 ($d < 0$, discriminant $-239/810$), Case 2 ($d \ge 0$, radical inequality $\sqrt{5} + 6 < 5\sqrt{3}$), the shifted quartics $57600 P_*(\ell)$ and $57600 Q_*(\ell)$ and their quadratic lower bounds (discriminants $-978\,171\,840$ and $-7\,149\,680\,640$), the $z \le 2$ margin $91/960$, and the endpoint margin $k_* = 700/529$ ($k_*^2 - 7/4 = 1113/1\,119\,364$).
4. **Manuscript 2 ($q$-dimensional partial scalar curvature & $\sqrt{3/2}$ model):** Exact dimensional identities for $2 \le q \le 10$ and exact symbolic verification of the critical immersion $F(x, \theta) = (R\cos\theta\,x, R\sin\theta\,x, b\cos 2\theta, b\sin 2\theta)$ ($R^2 = 2/3, b^2 = 1/3$): $|F|^2 = 1$, induced metric $R^2 g_{\mathbb{S}^m} + 2\,d\theta^2$, orthogonality of $F''$ to the tangent space, $\langle F, A(v,v)\rangle = -1$, and $|A(v,v)|^2 = 3/2$ identically across all unit tangent directions.
5. **Manuscript 3 (Conformal improvement of $S_q \ge 0$):** Exact rational verification of the conformal gradient quadratic form $Q_E(\varphi) = \frac{q-2}{2}|\nabla_E\varphi|^2 + \frac{q}{2}|\nabla_{E^\perp}\varphi|^2$ and the critical remainder factorization $(k^2 - k)(1 - r^2)$ for $2 \le q \le 9$.
