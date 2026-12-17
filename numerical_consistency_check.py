#!/usr/bin/env python3
"""Numerical consistency and finite-difference curvature/divergence checks for PC-90159.

Run with `python3 -B numerical_consistency_check.py`. Tests geodesic finite-difference
divergences across 68 configurations, multi-wall rounded corner curvature up to k = 499
active walls, 85-digit mpmath asymptotics up to N = 2^96, and finite-N critical Rayleigh quotients.
"""
import math
from mpmath import mp
import numpy as np
from scipy.special import expit
from scipy.linalg import eigh
from numpy.polynomial import legendre as leg

SEED = 90159
ETA = 1e-4
SIZES = (6, 20, 100, 1000)


def require(test, message):
    if not np.all(test):
        raise AssertionError(message)


def dot(a, b):
    return np.sum(a*b, axis=-1, keepdims=True)


def proj(x, y, r2):
    return y - y.mean(axis=-1, keepdims=True) - x*dot(x, y)/r2


def projector(q, e):
    x = q-1
    return np.eye(q.size)-1/q.size-np.outer(x, x)/(q.size*(e-1))


def constraints(q, e):
    require(q.min() > 0, "point outside orthant")
    require(abs(q.mean()-1) < 1e-13 and abs((q*q).mean()-e) < 1e-13, "moments")


def switch(y):
    # Smooth step from 1 to 0. With B=k/(1+z), |B'|<=1, |G-ell|<=2|w|,
    # so ETA satisfies the proof's smallness requirement.
    t = (y-ETA)/ETA
    a = np.clip(t, 1e-8, 1-1e-8)
    w = expit(1/a - 1/(1-a))
    slope = -w*(1-w)*(a**-2+(1-a)**-2)/ETA
    return np.where(t <= 0, 1., np.where(t >= 1, 0., w)), slope


def profile_values(q, e):
    # Values only. Used for displaced points, with fresh theta AND J each time.
    n = q.shape[-1]
    u = (q-e)*q/(1+q**16/n**2)**(1/16)
    theta, _ = switch(dot(q-e, u)/n)
    h = u*(1-theta/(2+2*q))
    return h, dot(q-e, h)


def fields(q, e):
    h, J = profile_values(q, e)
    Y = proj(q-1, h, q.size*(e-1))/J
    return (q[:, None]*Y-projector(q, e))/e


def analytic(q, e):
    """Differentiate the numerator and quotient, then check (10) and (12)."""
    n = q.size
    R, r2 = n**.125, n*(e-1)
    x, P = q-1, projector(q, e)
    p = P.diagonal()
    k = (1+(q/R)**16)**(-1/16)
    dk = -(q**15/R**16)*k**17
    u, du = q*(q-e)*k, (2*q-e)*k+q*(q-e)*dk
    v = u/(2+2*q)
    dv = (du-2*v)/(2+2*q)
    J0, Jv = (q-e)@u, (q-e)@v
    a, ap = switch(J0/n)
    da = proj(x, u+(q-e)*du, r2)*ap/n
    h, dh = u-a*v, du-a*dv
    J = (q-e)@h
    dJ = proj(x, h+(q-e)*dh, r2)-Jv*da
    ph, pv = proj(x, h, r2), proj(x, v, r2)
    Y = ph/J
    tr = (n-2)/r2
    divY = (p@dh-da@pv-tr*(x@h))/J-ph@dJ/J**2
    divX = (tr*x+Y+q*divY)/e
    X = fields(q, e)
    X2 = (X**2).sum(axis=1)
    B = (n-4)/r2+divX-X2
    H, D = h.sum(), (dh-h).sum()
    E = 2*H/n-(1-p)@dh-da@pv-ph@dJ/J
    base = (e-1)/e**2-(4-2/e)/r2
    first = base+q*(D+E)/(e*J)+(e+2*q)*Y/e**2-q*q*R/(e*e*J)
    recovered = first+(1-p)/e**2+q*q*(R/J-Y@Y)/e**2
    require(np.allclose(divY, -tr+(D+E)/J, atol=1e-8, rtol=1e-10), "div Y")
    require(np.allclose(B, recovered, atol=1e-8, rtol=1e-10), "expansion")
    require(B >= first-1e-8*(1+abs(B)), "first line (12)")
    require(J0/2 <= J*(1+1e-12) and J <= J0*(1+1e-12), "J bounds")
    require(Y@Y <= R/J*(1+1e-12), "projected norm")
    # Negative controls. Remove differentiation of J, or freeze theta everywhere.
    noJ = divX+q*(ph@dJ)/(e*J**2)
    noTheta = divX+q*(da@pv/J-Jv*(ph@da)/J**2)/e
    return X, divX, B, float(a), noJ, noTheta


def shift(q, d, r2, t):
    # Geodesic starting at q, initial velocity d (one row per direction).
    angle = t*np.sqrt(dot(d, d)/r2)
    return q-2*np.sin(angle/2)**2*(q-1)+t*np.sinc(angle/np.pi)*d


def fd_trace(q, e, ell, c, step):
    """Full trace, using sum_j (P e_j)(P e_j)^T=P. No analytic field derivatives.

    Also compute the two divergence traces for W=(Delta f)V-Hess(f)V and
    Z=sum_i V_i^2 X_i, with f=ell.q+sum_i c_i q_i^2/2.
    """
    n, r2 = len(q), len(q)*(e-1)
    P = projector(q, e)

    def evaluate(d, t):
        z = shift(q, d, r2, t)
        require(z > 0, "displaced point left the orthant")
        x = z-1
        h, J = profile_values(z, e)
        pd = proj(x, d, r2)
        # Each row gives every <X_i(z),d> with the original velocity held fixed.
        flux = (z*dot(pd, h)/J-pd)/e
        df = ell+c*z
        V = proj(x, df, r2)
        a = dot(df, x)/r2
        lap = np.sum(c*(1-1/n-x*x/r2), axis=1, keepdims=True)-(n-2)*a
        Wd = lap*dot(V, d)-dot(pd, (c-a)*V)
        Zd = dot(flux, V*V)
        return np.concatenate([flux, Wd, Zd], axis=1)

    acc = np.zeros(n+2)
    for start in range(0, n, 64):
        d = P[start:start+64]
        coarse = evaluate(d, step)-evaluate(d, -step)
        fine = evaluate(d, step/2)-evaluate(d, -step/2)
        acc += np.sum((8*fine-coarse)/(6*step), axis=0)
    return acc[:-2], acc[-2], acc[-1]


def residual(a, b):
    return np.max(np.abs(a-b)/(1+np.abs(b)))


def bulk_point(q, e, rng):
    constraints(q, e)
    n, x, r2 = q.size, q-1, q.size*(e-1)
    ell, c = rng.normal(size=(2, n))/np.sqrt(n)
    X, divX, B, theta, noJ, noTheta = analytic(q, e)
    step = min(5e-4, .75*q.min())
    fd, divW, divZ = fd_trace(q, e, ell, c, step)
    P = projector(q, e)
    df = ell+c*q
    V = proj(x, df, r2)
    Hess = proj(x, P*c, r2)-(df@x/r2)*P
    DV = Hess-np.outer(x, V)/r2   # row i = gradient of ambient V_i
    lap2 = Hess.trace()**2
    h2 = np.sum(Hess**2)
    require(abs(np.sum(DV**2)-h2-V@V/r2) < 2e-12, "component correction")
    boch = residual(divW, lap2-h2-(n-3)*(V@V)/r2)
    squares = np.sum((DV+V[:, None]*X)**2)
    completion = abs(lap2-divW+divZ-squares-B@(V*V))/(1+lap2+abs(divW)+abs(divZ)+squares)
    fd_err = residual(fd, divX)
    fd_B = (n-4)/r2+fd-np.sum(X*X, axis=1)
    require(max(boch, completion, fd_err, residual(fd_B, B)) < 2e-6,
            (n, e, step, boch, completion, fd_err, residual(fd_B, B)))
    if .05 < theta < .95:
        require(min(residual(fd, noTheta), residual(fd, noJ)) > 100*fd_err, "negative control")
    return [B.min(), B.max(), fd_err, residual(fd_B, B), boch, completion,
            theta, residual(fd, noTheta), residual(fd, noJ)]


def random_shell(n, e, t, rng):
    # Random directions, not intended as area samples. Optionally fix q_1.
    m = n if t is None else n-1
    S, T = (n, n*e) if t is None else (n-t, n*e-t*t)
    for _ in range(10000):
        v = rng.exponential(size=m)
        v -= v.mean()
        z = S/m+v*math.sqrt((T-S*S/m)/(v@v))
        if z.min() > 5e-6:
            return z if t is None else np.r_[t, z]
    raise RuntimeError("no positive direction")


def almost_binary(n, rho, rng, critical=False):
    m = n//2
    e = 2. if critical else 2-rho
    z = rng.uniform(.65, 1.35, m)
    z *= .8*rho/z.mean()
    v = rng.normal(size=m)
    v -= v.mean()
    avg = 2-z.mean()
    # Avoid subtracting two numbers of size 2N at the critical corner.
    dev = n*(e-2)+4*z.sum()-z@z-m*z.mean()**2
    q = np.r_[z, avg+v*math.sqrt(dev/(v@v))]
    return q, e


def check_bulk():
    rng = np.random.default_rng(SEED)
    print("Bulk: N family min_B max_B FD_divX FD_B Bochner square theta frozen_theta frozen_J")
    for n in SIZES:
        e = 2-.65/n
        groups = {}
        for label, t in [('random', None), ('sqrt', math.sqrt(n)), ('cbrt', n**(1/3))]:
            groups[label] = [(random_shell(n, e, t, rng), e) for _ in range(4)]
        groups['smallJ'] = [almost_binary(n, r, rng) for r in (2e-5, 5e-6)]
        groups['switch'] = [almost_binary(n, r, rng) for r in (5.6e-5, 6.1e-5)]
        groups['e2'] = [almost_binary(n, 2e-5, rng, True)]
        for name, pts in groups.items():
            mat = np.array([bulk_point(q, energy, rng) for q, energy in pts])
            vals = mat.max(axis=0)
            vals[0] = mat[:, 0].min()
            if name == 'switch':
                require((mat[:, 6] > .05) & (mat[:, 6] < .95), "switch missed")
                vals[7:] = mat[:, 7:].min(axis=0)
            print(f"{n:4} {name:7}", *(f"{u:.6g}" for u in vals), flush=True)


def wall_point(n, e, weights, tau):
    # Prescribe the first k coordinates and match both constraints on the rest.
    small = -tau*np.log(weights)
    m = n-len(weights)
    avg = (n-small.sum())/m
    dev = n*e-small@small-m*avg**2
    require(dev > 0, "infeasible corner")
    r = np.sqrt(dev/(m*(m-1)))
    q = np.r_[small, avg+(m-1)*r, np.full(m-1, avg-r)]
    require(q[len(weights):].min() > 800*tau, "omitted weights must be below roundoff")
    return q


def normal_derivative(q, b, r2, tau, normA):
    # Differentiate the *unit* normal of the F foliation with a geodesic stencil.
    # Work with displacements to retain tiny perturbations of large occupations.
    x = q-1
    a = np.exp(-q/tau)

    def flux(t):
        angle = t/math.sqrt(r2)
        delta = -2*math.sin(angle/2)**2*x + math.sqrt(r2)*math.sin(angle)*b
        normal = -proj(x+delta, a*np.exp(-delta/tau), r2)
        return (normal@b)/np.linalg.norm(normal)

    scale = math.sqrt(np.sum((b*a)**2))
    h = min(1e-4, .002*tau*min(1., normA/max(1e-30, scale))/max(abs(b)))
    if scale == 0:  # Contrast of two repeated large coordinates
        h = min(1e-5, .0005*math.sqrt(tau*r2))
        # Large-coordinate weights are below underflow, even at the displaced sites.
        def flux(t):
            z = shift(q, b, r2, t)
            normal = -proj(z-1, np.exp(-z/tau), r2)
            return (normal@b)/np.linalg.norm(normal)
    return (8*(flux(h/2)-flux(-h/2))-flux(h)+flux(-h))/(6*h)


def check_boundary():
    rng = np.random.default_rng(SEED+1)
    gamma = .1
    print("Boundary: N k type tau |A| min_scaled_diagonal worst_scaled_II_error")
    for n in SIZES:
        e0 = 2-.65/n
        # Flat wall, sign and exceptional diagonal.
        q = wall_point(n, e0, np.ones(1), 1e-9)
        P, X = projector(q, e0), fields(q, e0)
        A = P[0]
        require(np.allclose(X@A, 1/(n*(e0-1))-np.eye(n)[0]/e0, atol=2e-12, rtol=0), "flat flux")
        require(abs(q@q-n*e0) < 2e-11 and abs(q.sum()-n) < 2e-11, "flat constraints")
        cases = [(k, e0, skew, 1e-8) for k in sorted({2, n//2-1}) for skew in [False, True]]
        if n >= 20:
            # Approach the adjacent nonregular energy from above.
            cases.append((n//2-1, n/(n//2+1)+1e-7, False, 1e-10))
        for k, e, skew, tau in cases:
            a = np.geomspace(1., 20., k) if skew else np.ones(k)
            q = wall_point(n, e, a/a.sum(), tau)
            constraints(q, e)
            a, x, r2 = np.exp(-q/tau), q-1, n*(e-1)
            require(abs(a.sum()-1) < 1e-14, "level set")
            A = proj(x, a, r2)
            L = np.linalg.norm(A)
            require(L > 0, "singular normal")
            require(abs(L*L-(a@a-a.sum()**2/n-(a@x)**2/r2)) < 2e-15, "Gram")
            nu = -A/L
            X = fields(q, e)
            # The scaled defect is diagonal as a quadratic form RESTRICTED to
            # the tangent space. Positive entries suffice for every direction.
            d = a/tau+(a@x)/r2-(1+gamma)*L*(X@nu)
            require(d.min() > 0, (n, e, k, tau, d.min()))
            # Independent componentwise prediction of the entire diagonal.
            h, J = profile_values(q, e)
            Q = a@q
            T = a@(h-q*h.mean())
            pred = (1/tau-(1+gamma)/e)*a+(gamma+Q*(1-(1+gamma)/e))/r2+(1+gamma)*q*T/(e*J)
            require(residual(pred, d) < 1e-11, "boundary remainder")
            tests = [np.eye(1, n, n-1)[0]-np.eye(1, n, n-2)[0]]
            if not skew:
                tests.append(np.eye(1, n, 0)[0]-np.eye(1, n, 1)[0])
            for _ in range(6):
                b = proj(x, rng.normal(size=n), r2)
                b -= nu*(b@nu)
                b = proj(x, b, r2)
                b -= nu*(b@nu)
                tests.append(b)
            err = 0.
            for b in tests:
                b = b/np.linalg.norm(b)
                require(max(abs(b.sum()), abs(b@x), abs(b@nu)) < 2e-9, "boundary tangency")
                ii = a@(b*b)/tau+(a@x)/r2
                test_ii = L*normal_derivative(q, b, r2, tau, L)
                err = max(err, residual(test_ii, ii))
                require(test_ii-(1+gamma)*L*((X@nu)@(b*b)) > 0, "numerical boundary flux")
            print(n, k, "skew" if skew else "equal", tau, *(f"{u:.7g}" for u in (L, d.min(), err)))
            require(err < 2e-6, "curvature derivative")


def check_integrated():
    """Independent, deterministic check of the *integrated* step in (2)-(3).

    Use a smooth spherical cap inside U_e with a Neumann polynomial. For this
    extra check only, use X_i=a grad(c.x), all i, a<0, hence positive outward
    flux. The actual component fields are tested separately above.
    """
    print("Integrated: N signed_identity_error boundary_defect inf_B lap2_over_energy")
    t, weights = leg.leggauss(128)
    for n in SIZES:
        d, e = n-2, 2-.65/n
        r = np.sqrt(n*(e-1))
        # Unit c points to a pole, l is any perpendicular unit in the zero-sum
        # space. y=c.x/r, z=l.x/r. The cap y>=y0 stays inside the orthant.
        y0, a = np.sqrt(1-(.30/r)**2), -.30
        require(r*np.sqrt(2*(1-y0)) < 1-r/np.sqrt(n*(n-1)), "cap inclusion")
        w0 = 1-y0*y0
        b = w0/y0-y0
        require(abs(w0-y0*(y0+b)) < 2e-15, "Neumann condition")
        # f=r z(y+b). Average over latitude first, using E[z^2|y]=(1-y^2)/d.
        h = (1-y0)/2
        y = y0+h*(t+1)
        w = 1-y*y
        wt = weights*h*(w/w0)**((d-2)/2)
        def avg(v):
            return wt@v/wt.sum()
        z2 = w/d
        p = 2*y+b
        energy = (y+b)**2+z2*(1-p*p)
        lap2 = z2*(d*b+2*(d+1)*y)**2/r**2
        hess2 = (2*((1-z2)*w+z2*y*y)+4*z2*p*y+d*z2*p*p)/r**2
        cross = a/r*(w*(2*(y+b)-4*z2*p)-2*y*z2*(1-p*p))
        squares = hess2+energy/r**2+cross+a*a*w*energy
        bulk = (d-2)/r**2-a*d*y/r-a*a*w
        inf_B = (d-2)/r**2-a*d*y0/r-a*a*w0
        # Area/volume ratio after cancelling w0^((d-2)/2).
        area = np.sqrt(w0)/(r*wt.sum())
        E0 = (y0+b)**2+w0/d*(1-(2*y0+b)**2)
        defect = y0/(r*np.sqrt(w0))+a*np.sqrt(w0)
        bd = area*defect*E0
        error = (avg(lap2)-avg(squares+bulk*energy)-bd)/avg(lap2)
        require(abs(error) < 2e-8 and defect > 0 and avg(squares) > 0, "integrated identity")
        require(avg(lap2) >= inf_B*avg(energy), "integrated inequality")
        print(n, *(f"{u:.7g}" for u in (error, defect, inf_B, avg(lap2)/avg(energy))))


@mp.workdps(85)
def check_large():
    """Compress exchangeable sites to blocks. Use scalar differentiation for
    the jets and weighted inner products for the ambient geometry. No FD here.
    """
    print("Large: log2(N) family R theta min_B (base-min_B)*N^(5/8)")
    eta = mp.mpf('0.0001')
    for power in (48, 64, 96):
        n = 2**power
        R = mp.root(n, 8)
        for kind in ("bounded", "sqrt", "cbrt", "smallJ", "switch"):
            if kind in ("bounded", "sqrt", "cbrt"):
                e = 2-mp.mpf(1)/n
                t = mp.mpf(3) if kind == "bounded" else mp.root(n, 2 if kind == "sqrt" else 3)
                m = [1, n//4, 3*n//4-1]
                avg = (n-t)/(n-1)
                sd = mp.sqrt((n*e-t*t)/(n-1)-avg**2)
                q = [t, avg+sd*mp.sqrt(mp.mpf(m[2])/m[1]), avg-sd*mp.sqrt(mp.mpf(m[1])/m[2])]
            else:
                rho = mp.mpf('5.4e-5') if kind == "switch" else mp.mpf('1e-18')
                e = 2-rho
                low = 4*rho/5
                sd = mp.sqrt(2*e-low**2-(2-low)**2)
                m = [n//2, n//4, n//4]
                q = [low, 2-low+sd, 2-low-sd]
            r2 = n*(e-1)
            x = [z-1 for z in q]
            def inner(a, b):
                return mp.fsum(k*i*j for k,i,j in zip(m, a, b))
            def project(a):
                return [v-inner(a, [1]*3)/n-y*inner(a,x)/r2 for v,y in zip(a,x)]
            require(min(q)>0 and abs(inner(q,q)/n-e)<mp.mpf('1e-70')
                    and abs(inner(q,[1]*3)/n-1)<mp.mpf('1e-70'), "large moments")
            def u(z):
                return z*(z-e)/mp.root(1+(z/R)**16, 16)
            def v(z):
                return u(z)/(2*(1+z))
            def theta(y):
                if y <= eta or y >= 2*eta:
                    return mp.mpf(int(y <= eta))
                t = y/eta-1
                return 1/(1+mp.exp(1/(1-t)-1/t))
            def jets(f):
                return [mp.diff(f,z) for z in q]
            w = [z-e for z in q]
            y = inner(w, list(map(u, q)))/n
            a = theta(y)
            da = [val*mp.diff(theta,y)/n for val in project(jets(lambda z:(z-e)*u(z)))]
            def h(z):
                return u(z)-a*v(z)
            H = list(map(h,q))
            J, Jv = inner(w,H), inner(w,list(map(v,q)))
            dJ = [p-Jv*b for p,b in zip(project(jets(lambda z:(z-e)*h(z))),da)]
            Y = [p/J for p in project(H)]
            pii = [1-mp.mpf(1)/n-z*z/r2 for z in x]
            tr = (n-2)/r2
            divY = (inner(pii,jets(h))-inner(da,list(map(v,q)))-tr*inner(x,H)-inner(Y,dJ))/J
            B = [(n-4)/r2+(tr*(z-1)+b+z*divY)/e-(p-2*z*b+z*z*inner(Y,Y))/e**2
                 for z,b,p in zip(q,Y,pii)]
            loss = ((e-1)/e**2-min(B))*R**5
            print(power, kind, int(R), *(mp.nstr(z, 12) for z in (a,min(B),loss)))
            require((0 < a < 1) == (kind == "switch"), "large switch")
            require(min(B) > 0, "nonpositive sampled large-N bound")


def surface_sample(n, count, rng):
    """IID sphere points retained in the open orthant, with no boundary weights."""
    accepted = []
    missing = count
    while missing:
        x = rng.normal(size=(65536, n))
        x -= x.mean(axis=1, keepdims=True)
        x *= np.sqrt(n/dot(x, x))
        good = x[x.min(axis=1) > -1][:missing]
        missing -= len(good)
        accepted.append(1+good)
    return np.vstack(accepted)


def features(q, degree=10, extra=5):
    # Antisymmetric trial f=F_1-F_2, F_i=A(q_i)+C(q) B(q_i), C=mean(q^3)-5.
    # Build values and the coefficients of e_1, e_2, grad C in the gradient.
    n = q.shape[1]
    scale = 2/(1+np.sqrt(n-1))
    t = q[:, :2]*scale-1
    a = leg.legvander(t, degree)[:, :, 1:]
    da = scale*(leg.legvander(t, degree-1)@leg.legder(np.eye(degree+1))[:, 1:])
    C = (q**3).mean(axis=1, keepdims=True)-5
    val = a[:, 0]-a[:, 1]
    v = np.hstack([val, C*val[:, :extra]])
    u = np.hstack([da[:, 0], C*da[:, 0, :extra]])
    w = -np.hstack([da[:, 1], C*da[:, 1, :extra]])
    z = np.hstack([np.zeros_like(val), val[:, :extra]])
    return v, u, w, z


def fit_trial(q, degree=10, extra=5):
    n = q.shape[1]
    v, u, w, z = features(q, degree, extra)
    G = z[:, :, None]*(3/n*q[:, None, :]**2)
    G[:, :, 0] += u
    G[:, :, 1] += w
    G = proj(q[:, None, :]-1, G, n)
    g = G.transpose(0, 2, 1).reshape(-1, degree+extra)
    ev, co = eigh(g.T@g, v.T@v)
    return ev[0], np.r_[0, co[:degree, 0]], np.r_[0, co[degree:, 0]]


def permutation_stats(q, A, B):
    """Conditional sums of energies and variances over all label pairs.

    The pair average equals 2/(n-1) times a centered sum. This factor cancels.
    Exact population mean of a difference is zero by symmetry.
    """
    n, x = q.shape[1], q-1
    scale = 2/(1+np.sqrt(n-1))
    t = q*scale-1
    C = (q**3).mean(axis=1, keepdims=True)-5
    r = proj(x, 3*q*q/n, n)
    b = leg.legval(t, B)
    F = leg.legval(t, A)+C*b
    d = scale*(leg.legval(t, leg.legder(A))+C*leg.legval(t, leg.legder(B)))
    b -= b.mean(axis=1, keepdims=True)
    F -= F.mean(axis=1, keepdims=True)
    energy = dot(d*d, 1-1/n-x*x/n)-dot(d, proj(x, d, n))/n+2*dot(b*d, r)+dot(b,b)*dot(r,r)
    return energy.ravel(), dot(F, F).ravel()


def check_rayleigh():
    print("Rayleigh: N train(40000) validation(120000) conditional_SE linear")
    for n in (5, 6, 7, 8):
        rng = np.random.default_rng(SEED+10+n)
        train = surface_sample(n, 40000, rng)
        train_rq, A, B = fit_trial(train)
        # Check the averaged formula against direct projected gradients for all pairs.
        tiny = train[:20]
        all_e, all_v = permutation_stats(tiny, A, B)
        es, vs = np.zeros(len(tiny)), np.zeros(len(tiny))
        coeff = np.r_[A[1:], B[1:]]
        for i in range(n):
            for j in range(i):
                q = tiny[:, [i, j]+[k for k in range(n) if k not in (i,j)]]
                val, u, w, z = features(q)
                g = (z@coeff)[:, None]*(3*q*q/n)
                g[:, 0] += u@coeff
                g[:, 1] += w@coeff
                g = proj(q-1, g, n)
                es += (g*g).sum(axis=1)
                vs += (val@coeff)**2
        require(np.allclose(es, n*all_e, rtol=1e-10, atol=1e-15), "pair energies")
        require(np.allclose(vs, n*all_v, rtol=1e-10, atol=1e-15), "pair variances")
        valid = surface_sample(n, 120000, rng)
        num, den = permutation_stats(valid, A, B)
        ratio = num.mean()/den.mean()
        se = np.std(num-ratio*den, ddof=1)/np.sqrt(len(num))/den.mean()
        en, var = permutation_stats(valid[:1000], [0., 1.], [0.])
        linear = (n-2)/n
        require(np.allclose(en/var, linear, atol=1e-13, rtol=0), "linear trial")
        print(n, *(f"{u:.8f}" for u in (train_rq, ratio, se, linear)), flush=True)


if __name__ == "__main__":
    check_bulk()
    check_boundary()
    check_integrated()
    check_large()
    check_rayleigh()
    print("All independent numerical consistency checks passed.")
