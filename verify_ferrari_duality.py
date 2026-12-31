"""Symbolic & numerical verification for:
When a Quartic's Turning Points Solve Ferrari's Resolvent (Muhammad M. El-Sayed, 2026).
"""
import sympy as sp

def verify():
    x, z, p, q, r, lam = sp.symbols("x z p q r lam", real=True)
    # Depressed quartic f(x) = x^4 + p x^2 + q x + r
    f = x**4 + p*x**2 + q*x + r
    C1 = sp.expand(sp.diff(f, x) / 4)
    Rf = z**3 - p*z**2 - 4*r*z + (4*p*r - q**2)

    # Check Theorem 1 parameterization: r = -p(3 lam^2 + 2p)/24, u = 8p/lam^2
    u, y = sp.symbols("u y", real=True)
    p_sub = u * lam**2 / 8
    r_sub = sp.simplify(-p_sub * (3*lam**2 + 2*p_sub) / 24)
    q_sub = (lam**3 / 72) * (-9 + y)
    diff_poly = sp.expand(Rf.subs({z: lam*x + p_sub/3, p: p_sub, q: q_sub, r: r_sub}) - lam**3 * C1.subs({p: p_sub, q: q_sub}))
    # Constant term must vanish identically modulo y^2 = 81 - 27 u^2 - 3 u^3
    rem = sp.simplify(diff_poly.subs(y**2, 81 - 27*u**2 - 3*u**3))
    assert rem == 0, f"Parameterization mismatch: {rem}"
    print("[PASS] Theorem 1: R_f(lam*x + p/3) == lam^3 C_1(x) identically on E: y^2 = 81 - 27u^2 - 3u^3")

    # Check Concrete Example 1: (u=-9, y=-9, lam=4) -> f(x) = x^4 - 18x^2 - 16x + 9
    f1 = x**4 - 18*x**2 - 16*x + 9
    fp1 = sp.diff(f1, x)
    D_f1 = sp.discriminant(f1, x)
    D_fp1 = sp.discriminant(fp1, x)
    assert D_f1 == (4**6 // 256) * D_fp1 == 10174464
    roots1 = [rt.evalf() for rt in sp.nroots(f1)]
    assert all(abs(sp.im(rt)) < 1e-10 for rt in roots1) and len(roots1) == 4
    print(f"[PASS] Example 1: Delta(f) = {D_f1} = 16 * Delta(f'), 4 distinct real roots verified.")

    # Check Concrete Example 2: x^4 - 414x^2 + 4104x - 10971 = (x^2 - 18x + 69)(x^2 + 18x - 159)
    f2 = x**4 - 414*x**2 + 4104*x - 10971
    assert sp.expand((x**2 - 18*x + 69)*(x**2 + 18*x - 159) - f2) == 0
    assert sp.diff(f2, x).subs(x, 6) == 0
    print("[PASS] Example 2: Turning point x0 = 6 splits f(x) cleanly into two integer quadratics.")

    # Check Theorem 3: Oval upper-left arc point (u=-1, y=+sqrt(57), lam=4) -> 3 real turning pts, 0 real roots
    p_o = -2
    r_o = sp.Rational(11, 3)
    q_o = sp.Rational(64, 72) * (-9 + sp.sqrt(57))
    f_o = x**4 + p_o*x**2 + q_o*x + r_o
    fp_o = sp.diff(f_o, x)
    r_fo = [rt for rt in sp.nroots(f_o) if abs(sp.im(rt)) < 1e-8]
    r_fpo = [rt for rt in sp.nroots(fp_o) if abs(sp.im(rt)) < 1e-8]
    assert len(r_fpo) == 3 and len(r_fo) == 0
    print("[PASS] Theorem 3: Point (-1, +sqrt(57)) on red E_oval arc has 3 real turning points and 0 real roots.")
    print("ALL FERRARI-DERIVATIVE DUALITY CHECKS PASSED.")

if __name__ == "__main__":
    verify()
