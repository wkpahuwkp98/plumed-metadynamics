"""Well-tempered MetaD on U = 6(x^2-1)^2 + 2y^2 with kT = 1, the model of well.dat, without PLUMED.

python well.py         16 independent runs, compared with the exact profile
python well.py check   audit LANDSCAPE and cv.dat written by plumed pesmd
"""
import sys
from pathlib import Path
import numpy as np

GAMMA, SIGMA, W0, PACE = 6., .12, .25, 100      # the METAD line of well.dat
DT, TAU = .005, 2.                              # md.in. pesmd uses "friction" as a relaxation time
grid = np.linspace(-3, 3, 601)
H = grid[1] - grid[0]
LEFT, TOP, RIGHT = 200, 300, 400                # grid indices of x = -1, 0, 1

def exact(x):
    return 6*(x*x-1)**2

def rct(V):
    """Eq. (37), one bias per row."""
    m = V.max(-1, keepdims=True)
    a = 1/(GAMMA-1)
    return m[:, 0] + np.log(np.exp(GAMMA*a*(V-m)).sum(-1)/np.exp(a*(V-m)).sum(-1))

def run(nstep, copies=16, seed=1, w0=W0, stride=20, times=()):
    """Independent copies, each with its own bias.

    Returns x, y, V-c at every stride, hill heights, and the bias at the requested times.
    """
    rng = np.random.default_rng(seed)
    r = np.arange(copies)
    q = np.tile([[-1.], [0.]], copies)
    p = rng.standard_normal(q.shape)
    V, G, c = np.zeros((copies, 601)), np.zeros((copies, 601)), np.zeros(copies)
    keep, kick = np.exp(-.5*DT/TAU), np.sqrt(1-np.exp(-DT/TAU))
    wanted = {round(t/DT): t for t in times}
    traj, heights, snaps = [], [], {}

    def force(q):
        i = ((q[0]+3)/H).astype(int)
        w = (q[0]-grid[i])/H
        f = -4*q
        f[0] = -24*q[0]*(q[0]**2-1) - G[r, i]*(1-w) - G[r, i+1]*w
        return f, V[r, i]*(1-w) + V[r, i+1]*w

    f, v = force(q)
    for k in range(nstep+1):
        if k % stride == 0:
            traj.append((q[0], q[1], v-c))
        if w0 and k and k % PACE == 0:
            h = w0*np.exp(-v/(GAMMA-1))                         # eq. (25)
            u = (grid-q[0][:, None])/SIGMA
            g = h[:, None]*np.exp(-u*u/2)
            V += g
            G -= g*u/SIGMA
            c = rct(V)
            heights.append(h)
        if k in wanted:
            snaps[wanted[k]] = V.copy()
        # half thermostat, velocity Verlet, half thermostat
        p = keep*p + kick*rng.standard_normal(p.shape) + .5*DT*f
        q = q + DT*p
        f, v = force(q)
        p = keep*(p + .5*DT*f) + kick*rng.standard_normal(p.shape)
    return np.array(traj), np.array(heights), snaps

def profile(V):
    F = -GAMMA/(GAMMA-1)*V                                      # eq. (30)
    return F - F.min(-1, keepdims=True)

def reweight(x, rb, edges=np.linspace(-1.6, 1.6, 41)):
    P = np.histogram(x, edges, weights=np.exp(rb-rb.max()))[0]
    with np.errstate(divide="ignore"):
        F = -np.log(P)
    return (edges[1:]+edges[:-1])/2, F - F.min()

def rms(s, F, top=6.5):
    """Deviation from exact(s) where exact(s) < top. The additive constant is removed first."""
    ok = exact(s) < top
    d = (F-exact(s))[ok]
    return np.sqrt(((d-d.mean())**2).mean())

def read(name):
    lines = Path(name).read_text().splitlines()
    head = next(l for l in lines if l.startswith("#! FIELDS")).split()[2:]
    data = np.array([l.split() for l in lines if l.strip() and l[0] != "#"], float)
    return dict(zip(head, data.T))

if sys.argv[1:] == ["check"]:
    hill, cv = read("LANDSCAPE"), read("cv.dat")
    u = (grid-hill["d.x"][:, None])/SIGMA
    F = -(hill["height"][:, None]*np.exp(-u*u/2)).sum(0)        # heights in the file already carry g/(g-1)
    n = len(cv["time"])//2
    print("hills", len(hill["time"]), "frames", len(cv["time"]))
    print("barrier from left, from right: %.2f %.2f   exact 6, 6" % (F[TOP]-F[LEFT], F[TOP]-F[RIGHT]))
    print("rms error, sum of hills %.2f, reweighted second half %.2f"
          % (rms(grid, F), rms(*reweight(cv["d.x"][n:], cv["m.rbias"][n:]))))
elif __name__ == "__main__":
    times = (100, 200, 500, 1000, 2000)
    traj, heights, snaps = run(400000, times=times)
    print("     t   F(0)-F(-1)      F(1)-F(-1)      rms error     exact 6, 0, 0")
    for t in times:
        F = profile(snaps[t])
        a, b = F[:, TOP]-F[:, LEFT], F[:, RIGHT]-F[:, LEFT]
        print("%6d  %5.2f +- %4.2f   %5.2f +- %4.2f     %4.2f"
              % (t, a.mean(), a.std(), b.mean(), b.std(), np.mean([rms(grid, f) for f in F])))
    n = len(traj)//5
    print("reweighted F(x) without the first fifth, rms error %.2f"
          % np.mean([rms(*reweight(traj[n:, 0, k], traj[n:, 2, k])) for k in range(16)]))
    assert abs(a.mean()-6) < .3 and abs(b.mean()) < .3
