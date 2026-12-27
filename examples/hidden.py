"""Same MetaD settings, two choices of coordinate, on a C/E/F model whose free energy is known.

D plays the role of a Pb-Pb distance in A and N of a midpoint iodide count.
Most of the barrier lies along N, so pushing D alone leaves a hidden slow variable.
"""
import numpy as np

KT = 8.617333262e-5*300                         # eV
GAMMA, W0, PACE = 15., .02, 200                 # bias factor, eV, steps
MOVE_D, MOVE_N = 2e-3, 2.5e-4                   # diffusion constant times time step, in A^2 and 1

def center(N):
    return 6.1 - (N-1) - .05*(N-1)*(N-2)        # 6.1, 5.1, 4.0 A in C, E, F

def energy(D, N):
    w = (N-1)*(N-2)*(N-3)
    return .6*(D-center(N))**2 + 2.43*w*w + .05*(N-1) - .035*(N-1)*(N-2)

def slope(D, N):
    r, w = D-center(N), (N-1)*(N-2)*(N-3)
    return 1.2*r, 1.2*r*(1+.05*(2*N-3)) + 4.86*w*(3*N*N-12*N+11) + .05 - .035*(2*N-3)

def distance(D, N):
    return D, np.ones_like(D), np.zeros_like(D)

def count(D, N):
    return N, np.zeros_like(N), np.ones_like(N)

def rct(V):
    """Eq. (37), one bias per row."""
    m = V.max(-1, keepdims=True)
    a = 1/(GAMMA-1)/KT
    return m[:, 0] + KT*np.log(np.exp(GAMMA*a*(V-m)).sum(-1)/np.exp(a*(V-m)).sum(-1))

def metad(cv, sigma, lo, hi, nstep=400000, start=(1, 1, 1, 1, 3, 3, 3, 3), seed=1, stride=50):
    """Overdamped dynamics, one bias per copy. Returns D, N, V-c with shape (frames, 3, copies)."""
    rng = np.random.default_rng(seed)
    N = np.array(start, float)
    D = center(N)
    r, z = np.arange(len(N)), np.arange(lo, hi, sigma/8)
    dz = z[1]-z[0]
    V, G, c = np.zeros((len(N), len(z))), np.zeros((len(N), len(z))), np.zeros(len(N))
    kick = np.sqrt(2*np.array([[MOVE_D], [MOVE_N]]))
    log = []
    for k in range(nstep+1):
        s, sD, sN = cv(D, N)
        i = ((s-lo)/dz).astype(int)
        x = (s-z[i])/dz
        v, g = V[r, i]*(1-x)+V[r, i+1]*x, G[r, i]*(1-x)+G[r, i+1]*x
        if k % stride == 0:
            log.append((D, N, v-c))
        if k and k % PACE == 0:
            h = W0*np.exp(-v/(KT*(GAMMA-1)))                    # eq. (25)
            u = (z-s[:, None])/sigma
            e = h[:, None]*np.exp(-u*u/2)
            V += e
            G -= e*u/sigma
            c = rct(V)
        gD, gN = slope(D, N)
        noise = kick*rng.standard_normal((2, len(N)))
        D = D - MOVE_D*(gD+g*sD)/KT + noise[0]                  # chain rule, eq. (14)
        N = N - MOVE_N*(gN+g*sN)/KT + noise[1]
    return np.array(log)

def project(N, D, rbias, n_edges, d_edges, T=300):
    """Eq. (38), copied from section 6.3."""
    kT = 8.617333262e-5*T
    logw = np.asarray(rbias)/kT
    w = np.exp(logw-logw.max())
    hist = lambda x: np.histogram2d(N, D, bins=(n_edges, d_edges), weights=x)[0]
    H, H2 = hist(w), hist(w*w)
    area = np.diff(n_edges)[:, None]*np.diff(d_edges)[None, :]
    ok = H > 0
    F = np.full_like(H, np.nan)
    F[ok] = -kT*np.log(H[ok]/area[ok])
    F -= np.nanmin(F)
    ess = np.divide(H*H, H2, out=np.zeros_like(H), where=H2 > 0)
    return F, hist(np.ones_like(w)), ess

def basins(N, rb):
    """F(E)-F(C) and F(F)-F(C) of each copy, basins separated at N = 1.5 and 2.5."""
    w = np.exp((rb-rb.max(0))/KT)
    p = [(w*((N >= a) & (N < b))).sum(0) for a, b in ((-9, 1.5), (1.5, 2.5), (2.5, 9))]
    with np.errstate(divide="ignore", invalid="ignore"):
        return -KT*np.log(p[1]/p[0]), -KT*np.log(p[2]/p[0])

def passes(x, a, b):
    """Number of complete passages between x < a and x > b."""
    out = []
    for y in x.T:
        s = np.where(y < a, -1, np.where(y > b, 1, 0))
        out.append(int((np.diff(s[s != 0]) != 0).sum()))
    return np.array(out)

def exact(d=np.arange(2.4, 7.8, .01), n=np.arange(.4, 3.6, .01)):
    P = np.exp(-energy(d[None, :], n[:, None])/KT)
    f = lambda p: -KT*np.log(p/p.max())
    return d, n, P/P.sum(), f(P.sum(0)), f(P.sum(1))

if __name__ == "__main__":
    d, n, P, FD, FN = exact()
    top = lambda x, F, a, b: F[(x > a) & (x < b)].max()
    pC, pE, pF = P[n < 1.5].sum(), P[(n >= 1.5) & (n < 2.5)].sum(), P[n >= 2.5].sum()
    print("exact  C to E barrier: %.2f eV in F(D), %.2f eV in F(N)" % (top(d, FD, 5.2, 6.), top(n, FN, 1.2, 1.8)))
    print("exact  F(E)-F(C) %.3f, F(F)-F(C) %.3f eV" % (-KT*np.log(pE/pC), -KT*np.log(pF/pC)))
    for cv, sigma, lo, hi in ((distance, .07, 2., 8.2), (count, .03, .2, 3.8)):
        D, N, rb = metad(cv, sigma, lo, hi).transpose(1, 0, 2)
        m = len(D)*3//10
        e, f = basins(N[m:], rb[m:])
        print("\nbias on", cv.__name__)
        print("  D passes 5.3-5.9 A ", passes(D, 5.3, 5.9))
        print("  N changes basin    ", passes(N, 1.3, 1.7) + passes(N, 2.3, 2.7))
        show = lambda y: " ".join("%6.3f" % x if np.isfinite(x) else "    --" for x in y)
        print("  F(E)-F(C) / eV     ", show(e))
        print("  F(F)-F(C) / eV     ", show(f))
        if not np.isfinite([e, f]).all():
            print("  -- marks a basin that was never visited in the analysed part")
    F, frames, ess = project(N[m:].ravel(), D[m:].ravel(), rb[m:].ravel(), np.linspace(.8, 3.2, 25), np.linspace(3.4, 6.7, 34))
    mid = lambda x: (x[1:]+x[:-1])/2
    ref = energy(mid(np.linspace(3.4, 6.7, 34))[None, :], mid(np.linspace(.8, 3.2, 25))[:, None])
    ok = (ref < .45) & (frames > 0)
    x = (F-ref)[ok]
    print("\ntwo-dimensional surface from the count bias, median |error| %.3f eV over %d cells" % (np.median(abs(x-np.median(x))), ok.sum()))
