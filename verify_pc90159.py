#!/usr/bin/env python3
"""Symbolic and Lean 4.35.0 verification suite for PC-90159.

Verifies the projection/meridian identities, cutoff-profile bounds, componentwise
Bochner divergence and rounded-boundary algebra, and exponential trial quotients in SymPy,
then compiles PC90159.lean and Tail.lean (11 theorems, standard axioms only) with Lean 4.35.0.
"""
import sys
sys.dont_write_bytecode = True

from fractions import Fraction as F
from math import factorial
import os
from pathlib import Path
import re
import subprocess

import sympy as sp

BASE = Path(__file__).resolve().parent
N, e, t, z, r, J, H = sp.symbols("N e t z r J H", positive=True)
s = e - 1


def check(truth, label):
    if not truth:
        raise AssertionError(label)


def equal(a, b, label):
    d = sp.cancel(sp.together(a - b))
    if d != 0:
        raise AssertionError(f"{label}: residual {d}")


def nonnegative_coefficients(p, *variables):
    """A polynomial with nonnegative coefficients is nonnegative on an orthant."""
    poly = sp.Poly(sp.expand(p), *variables, domain=sp.QQ)
    check(all(c >= 0 for c in poly.coeffs()), str(p))


def projection():
    # Generic contractions in the basis {1, z-1, h}. Only the two hard
    # moments and the definitions of H and J are used. The last unknown
    # entry stands for sum h_j^2, with no sign or distribution assumption.
    h2, h, delta, b = sp.symbols("h2 h delta b")
    gram = sp.Matrix([[N, 0, H], [0, N*s, J+s*H], [H, J+s*H, h2]])
    P = sp.eye(3) - sp.diag(1/N, 1/(N*s), 0) * gram
    for a in list(P*P-P) + list(P.T*gram-gram*P):
        equal(a, 0, "orthogonal projection")
    Y = P[:, 2] / J
    for a in (gram * Y)[:2]:
        equal(a, 0, "tangency")
    Yj = (sp.Matrix([[1, z-1, h]]) * Y)[0]
    equal(Yj, (h-z*H/N)/J-(z-1)/(N*s), "(8) identity")
    equal((Y.T*gram*Y)[0], (h2-H**2/N-(J+s*H)**2/(N*s))/J**2, "(8) norm")
    Pij = delta - 1/N - (t-1)*(z-1)/(N*s)
    Xij = (-Pij+t*Yj)/e
    equal(Xij, 1/(N*s)-delta/e+(t*(h-z*H/N)/J-z/(N*s))/e, "(9)")
    equal(Xij.subs({z: 0, h: 0}), 1/(N*s)-delta/e, "wall flux")
    # P_ii is obtained without switching to a different metric.
    equal(Pij.subs({z: t, delta: 1, e: 2}), 1-(1+(t-1)**2)/N, "critical diffusivity")
    # Derivative of P_i along a tangent vector of i-th component b.
    # Its projection removes the term proportional to the radial vector.
    u = sp.symbols("u")
    equal(sp.diff(-(t+u*b-1)/(N*s), u), -b/(N*s), "radial derivative")
    # Meridian and two-pole construction.
    m = (N-t)/(N-1)
    rho2 = N*(s-(t-1)**2/(N-1))
    equal(t**2+(N-1)*m**2+rho2, N*e, "meridian energy")
    equal(sp.diff(m,t)/m-sp.diff(rho2,t)/(2*rho2),
          (N-1)*(t-e)/((N-t)*((N-1)*s-(t-1)**2)), "meridian positivity")
    a = sp.symbols("a")
    b = -2*a/(N-2)
    equal(2*a+(N-2)*b, 0, "pair tie sum")
    equal(sp.expand(2*a**2+(N-2)*b**2).subs(a**2,s*(N-2)/2), N*s, "pair tie radius")
    print("01  tangent projection, flux, critical diffusivity and meridians passed")


def profile():
    k = (1+(z/r)**16)**(-sp.Rational(1,16))
    w = z*(z-e)
    equal(sp.diff(k,z)*z/k, k**16-1, "cutoff derivative")
    # Certificate for 1-k^16 <= 16(1-k) on [0,1].
    y = sp.symbols("y")
    equal((1-y)*sum(y**i for i in range(16)), 1-y**16, "geometric identity")
    def summed(p):
        p = sp.Poly(p, z)
        check(p.degree() <= 2, "two supplied moments suffice")
        return N*(p.nth(0)+p.nth(1)+e*p.nth(2))
    equal(summed(sp.diff(w,z)-w), N*(2-e), "baseline D")
    equal(summed((z-e)**2), N*e*s, "bound for J0")
    v = w*k/(2*(1+z))
    G = v-sp.diff(v,z)
    equal(G.subs(z,0), e/2, "interpolation at zero")
    equal(G.subs(z,e), -e*k.subs(z,e)/(2*(1+e)), "interpolation at e")
    ell = G.subs(z,0)*(1-z/e)+G.subs(z,e)*z/e
    equal(summed(ell), N*(s/2-k.subs(z,e)/(2*(1+e))), "small J gain")
    check(F(3,8)-F(2,11) > F(1,6), "strict interpolation margin")
    # For z=80+b, e=2-a, w-w'-16(z-e)-z²/2 is increasing in a
    # since its slope is z-17. This also checks the constants at 80.
    a, b = sp.symbols("a b")
    nonnegative_coefficients((w-sp.diff(w,z)-16*(z-e)-z**2/2).subs(
        {e: 2-a, z: 80+b}), a,b)
    # (11) at both zeros and a factored version of the projected derivative.
    # Treat k and k' as free jets, k(0)=1, so neither zero uses cancellation
    # between high powers of the small denominator J.
    K, Kp, alpha = sp.symbols("K Kp alpha")
    f = w*K*(1-alpha/(2*(1+z)))
    B = (z-e)*f
    dB = sp.diff(B,z)+sp.diff(B,K)*Kp
    rem = dB-dB.subs({z:0,K:1})*(1-z/e)
    equal(rem.subs({z:0,K:1}),0,"projected derivative at zero")
    equal(rem.subs(z,e),0,"projected derivative at e")
    # In h²/J the factor left after cancelling z(z-e)² k times
    # the same positive multiplier is precisely z k times that multiplier.
    equal(f**2, B*z*K*(1-alpha/(2*(1+z))), "squared profile")
    equal((r**8)*r**(-16), 1/(r**8), "D cutoff scale")
    equal(r**3/(r**8), 1/r**5, "critical remainder")
    print("02  cutoff derivative, polynomial signs, small-denominator gain and scale passed")


def interior_and_boundary():
    D, L, T, G, E, y, W, p = sp.symbols("D L T G E y W p")
    divPh = D+H-L-T-(N-2)*(J+s*H)/(N*s)
    divY = divPh/J-G/J**2
    err = 2*H/N-L-T-G/J
    equal(divY, -(N-2)/(N*s)+(D+err)/J, "(10)")
    divX = ((N-2)*(t-1)/(N*s)+y+t*(-(N-2)/(N*s)+(D+E)/J))/e
    value = (N-4)/(N*s)+divX-(p-2*t*y+t**2*W)/e**2
    base = s/e**2-(4-2/e)/(N*s)
    equal(value,base+(1-p)/e**2+t*(D+E)/(e*J)+(e+2*t)*y/e**2-t**2*W/e**2,"(12)")
    # Worst allowed linear terms with common constant C>=1.
    C, a, b = sp.symbols("C a b")
    worst = value.subs({p:1,E:-C*r,y:-C*r*t/J,W:r/J})
    margin = sp.cancel((worst-(base+t*(D-3*C*r*(1+t))/(e*J)))*e**2*J)
    nonnegative_coefficients(margin.subs({e:1+a,C:1+b}),a,b,t,r)
    equal((s/e**2).subs(e,2),sp.Rational(1,4),"critical baseline")
    # Boundary calculation after multiplication by |A|, with a = sum a_i b_i²,
    # b = |b|². Positive margin survives the extra diagonal term.
    tau, g = sp.symbols("tau g", positive=True)
    equal(a/tau-b/(N*s)+(1+g)*(b/(N*s)-a/e-C*tau*b),
          (1/tau-(1+g)/e)*a+(g/(N*s)-(1+g)*C*tau)*b,"(14) and (2)")
    print("03  divergence, curvature, componentwise losses and rounded boundary passed")


def trial_and_slices():
    def ex(p):
        return sum(c*factorial(j) for (j,), c in sp.Poly(p,z).terms())
    U = [z-1, z**2-2]
    cov = sp.Matrix(2,2,lambda i,j: ex(U[i]*U[j]))
    check(cov == sp.Matrix([[1,4],[4,20]]) and cov.det()==4, "covariance")
    V = U[1]-4*U[0]
    check([ex(V), ex(z*V), ex(V**2), ex(V**3)] == [0,0,4,80], "residual moments")
    poly = z**3-9*z**2+18*z-6
    check([ex(z**i*poly) for i in range(3)]==[0,0,0], "cubic cancellation")
    equal(ex(poly**2),36,"conditional cubic variance coefficient")
    equal(9*(ex(z**4)-4-(ex(z**3)-2)**2),36,"cubic energy coefficient")
    a = sp.symbols("a")
    quot = sp.cancel((a**2/(1-2*a))/(1/(1-2*a)-1/(1-a)**2))
    equal(quot,(1-a)**2,"limiting trial")
    equal(quot.subs(a,sp.Rational(1,2)),sp.Rational(1,4),"continuous extension only")
    n = N-1
    m = (N-t)/n
    energy = (2*N-t**2)/(n*m**2)
    equal((energy-2)*(N-t)**2,-N*t**2+4*N*t-2*N-t**2,"slice shift")
    equal(m**2*(energy-1),N*(n-(t-1)**2)/n**2,"slice variance")
    equal(sp.diff(energy,t),-2*(t/m-energy)/(n*m),"slice derivative")
    equal(energy.subs({N:r**2,t:r})-1,2/(r-1),"endpoint residual energy")
    equal((n*m**2*(energy-1)).subs({N:r**2,t:r}),2*r**2/(r+1),"endpoint excess")
    # Taylor coefficients in the optional tail note, with x=N^(-1/3).
    x,c=sp.symbols("x c",positive=True)
    b=x/4+5*x**2/8
    equal(sp.series(4*b-40*b**2,x,0,3).removeO(),x,"tilt inverse")
    d=sp.series(2-energy.subs({N:x**-3,t:c/x}),x,0,3).removeO()
    equal(d,c**2*x-4*c*x**2,"critical slice expansion")
    cost=sp.series((x**-3-1)*(d**2/8+5*d**3/24),x,0,1).removeO()
    equal(cost,c**4/(8*x)-c**3+5*c**6/24,"critical slice cost")
    print("04  one-site quotient, conditional moments, cubic trial and slice coefficients passed")


def lean():
    default_bin = Path.home() / ".elan/toolchains/leanprover--lean4---v4.35.0/bin/lean"
    compiler = Path(os.environ.get("LEAN_BIN", os.environ.get("PC90159_LEAN", default_bin)))
    if not compiler.is_file():
        which_lean = subprocess.run(["which", "lean"], capture_output=True, text=True)
        if which_lean.returncode == 0 and which_lean.stdout.strip():
            compiler = Path(which_lean.stdout.strip())
    compiler = compiler.resolve()
    paths = []
    if os.environ.get("MATHLIB_CACHE"):
        mc = Path(os.environ["MATHLIB_CACHE"]).resolve()
        if (mc / "build/lib/lean").is_dir():
            paths.append(mc / "build/lib/lean")
        paths.extend(sorted((mc / "packages").glob("*/.lake/build/lib/lean")))
    elif os.environ.get("PC90159_PACKAGES"):
        paths.extend(sorted(Path(os.environ["PC90159_PACKAGES"]).resolve().glob("*/.lake/build/lib/lean")))
    elif (BASE / ".lake/packages").is_dir():
        if (BASE / ".lake/build/lib/lean").is_dir():
            paths.append(BASE / ".lake/build/lib/lean")
        paths.extend(sorted((BASE / ".lake/packages").glob("*/.lake/build/lib/lean")))
    check(compiler.is_file() and paths, "Need Lean 4.35.0 and Mathlib .olean cache (set MATHLIB_CACHE or run `lake exe cache get && lake build`)")
    env = dict(os.environ, LEAN_PATH=os.pathsep.join(map(str, paths)), TMPDIR=os.environ.get("TMPDIR", "/tmp"),
               LEAN_NUM_THREADS="1")
    version = subprocess.check_output([str(compiler), "--version"], text=True, env=env)
    check(re.search(r"\b4\.35\.0\b", version), f"Unexpected compiler {version}")
    for step, source in enumerate(["PC90159.lean", "Tail.lean"], 5):
        data = (BASE / source).read_text(encoding="utf-8")
        check(not re.search(r"\b(sorry|admit|axiom|unsafe|native_decide)\b", data), source)
        names = re.findall(r"^theorem\s+(\w+)", data, re.M)
        ax_src = data + "\n" + "".join(f"#print axioms PC90159.{n}\n" for n in names)
        result = subprocess.run([str(compiler), "-j1", "--stdin"], input=ax_src, cwd=BASE, env=env,
                                capture_output=True, text=True)
        if result.stdout or result.stderr:
            print(result.stdout, result.stderr, sep="", end="")
        check(result.returncode == 0 and "warning:" not in result.stdout + result.stderr, source)
        check(result.stdout.count("[propext, Classical.choice, Quot.sound]") == len(names), f"Axiom check failed in {source}")
        print(f"{step:02d}  Lean 4.35.0 checked {source} ({len(names)}/{len(names)} standard-axiom theorems)", flush=True)


if __name__ == "__main__":
    projection()
    profile()
    interior_and_boundary()
    trial_and_slices()
    lean()
    print("ALL VERIFICATION CHECKS PASSED")

