# When a Quartic's Turning Points Solve Ferrari's Resolvent

**Author:** Mohamed Mahmoud Mohamed Elsayed (*Muhammad M. El-Sayed*) · Asyut STEM School, Egypt  
**Status:** Submitted to *The College Mathematics Journal* (Dec 2026) · **[Full Manuscript (PDF)](PAPER_Ferrari_Derivative_Self_Dual_Quartics.pdf)** · **[Academic Portfolio](https://mohai1922.github.io)**

![Elliptic Curve Real-Root Dichotomy](elliptic_curve_ER.png)

## Main Results
For a depressed quartic $f(x) = x^4 + px^2 + qx + r$, let $C_1(x) = \frac{1}{4}f'(x)$ be its turning-point cubic and $R_f(z) = z^3 - pz^2 - 4rz + (4pr - q^2)$ be Ferrari's 1545 resolvent cubic. We classify all quartics obeying $R_f(\lambda x + p/3) = \lambda^3 C_1(x)$ ($\lambda \neq 0$):
1. **Elliptic-Curve Parameterization:** Completely parameterized by points $(u, y)$ on $E: y^2 = 81 - 27u^2 - 3u^3$ with $u = 8p/\lambda^2$.
2. **Exact Discriminant Lock & Factorization:** $\Delta(f) = \frac{\lambda^6}{256}\Delta(f')$, and any single turning point splits $f(x)$ directly into two quadratics.
3. **Sharp Real-Root Dichotomy ($\Delta(f') > 0$):** $f$ has **4 distinct real roots** iff $(u,y) \in E_\infty$ ($u < -3$), and **0 real roots** iff $(u,y)$ lies on the upper-left arc of the bounded oval $E_{\mathrm{oval}}$ ($u < 0, y > 0$).

## Reproducible Verification
```bash
python verify_ferrari_duality.py
```
