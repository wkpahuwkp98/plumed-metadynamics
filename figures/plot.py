"""Redraw every figure of MetaD.md from the scripts in ../examples. Needs numpy and matplotlib.

python plot.py [force well converge hidden]
"""
import sys
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager, patheffects

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"examples"))
INK, BLUE, RUST, TEAL, GREY, SOFT = "#142f49", "#345cae", "#c54b1d", "#087f78", "#9fb0c0", "#e8edf3"

have = {f.name for f in font_manager.fontManager.ttflist}
font = next((f for f in ("Microsoft YaHei", "PingFang SC", "Noto Sans CJK SC", "Noto Sans CJK JP",
                         "Source Han Sans SC", "SimHei") if f in have), "DejaVu Sans")
plt.rcParams.update({
    "font.family": [font, "DejaVu Sans"], "font.size": 11.5, "axes.unicode_minus": False, "mathtext.fontset": "dejavusans",
    "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": "#bdccdc", "xtick.color": "#436079", "ytick.color": "#436079",
    "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "axes.grid.axis": "y", "grid.color": SOFT,
    "axes.axisbelow": True, "legend.frameon": False, "lines.linewidth": 2.2, "lines.solid_capstyle": "round"})

def panels(n, height=3.9, width=10.8, **kw):
    fig, ax = plt.subplots(1, n, figsize=(width, height), layout="constrained", **kw)
    fig.get_layout_engine().set(wspace=.06)
    return fig, ax

def title(ax, letter, text):
    ax.set_title(f"{letter}  {text}", loc="left", fontweight="bold", fontsize=13.5, pad=12)

def save(fig, name):
    fig.savefig(HERE/f"{name}.png", dpi=200, facecolor="white")
    plt.close(fig)
    print(name + ".png")

def force():
    s = np.linspace(-4, 4, 401)
    g = 5*np.exp(-s*s/2)
    fig, ax = panels(3)
    for a, y, c, name, unit in ((ax[0], g, BLUE, "一个高斯的能量", "偏置能 (meV)"), (ax[1], g*s/.1, TEAL, "偏置力", "沿距离方向的力 (meV/Å)")):
        a.plot(s, y, color=c)
        a.axvline(0, color=GREY, lw=1, ls="--")
        a.set(xlabel=r"$(s-s_1)/\sigma$", ylabel=unit, xticks=range(-4, 5, 2))
        title(a, "A" if a is ax[0] else "B", name)
    ax[1].axhline(0, color=GREY, lw=1)
    ax[0].plot([-1, 1], [5*np.exp(-.5)]*2, "o", color=RUST)
    ax[1].plot([-1, 1], [-50*np.exp(-.5), 50*np.exp(-.5)], "o", color=RUST)
    ax[1].annotate("中心处\n力为零", (0, 0), (-3.7, 17), ha="left", arrowprops=dict(arrowstyle="-", color=GREY))
    x = np.linspace(-3.2, 5.2, 421)
    one, far = np.exp(-x*x/2), np.exp(-(x-2)**2/2)
    ax[2].fill_between(x, one, color=BLUE, alpha=.16, lw=0)
    ax[2].fill_between(x, one, 2*one, color=BLUE, alpha=.3, lw=0)
    ax[2].fill_between(x, far, color=RUST, alpha=.22, lw=0)
    ax[2].plot(x, 2*one+far, color=INK)
    for v in (0, 1, 2):
        y = 2*np.exp(-v*v/2)+np.exp(-(v-2)**2/2)
        ax[2].plot(v, y, "o", color=RUST)
        ax[2].annotate("%.4f" % y, (v, y), (7, 5), textcoords="offset points", fontsize=10.5)
    ax[2].set(xlabel="s", ylabel="三次沉积后的 V", ylim=(0, 2.6), xticks=range(-2, 5, 2))
    title(ax[2], "C", "中心在 0、0、2 的三个高斯")
    save(fig, "force")

def halo(width=3.5):
    return [patheffects.withStroke(linewidth=width, foreground="white")]

def well():
    import well as w
    times = (2, 10, 30, 100, 2000)
    traj, heights, snaps = w.run(400000, copies=16, times=times)
    k = 3
    x, F = w.grid, w.exact(w.grid)
    ok = abs(x) < 1.62
    fig, ax = panels(2, 4.3, gridspec_kw=dict(width_ratios=(1.15, 1)))
    ax[0].plot(x[ok], F[ok], color=INK, label="F，没有偏置")
    shade = plt.get_cmap("Blues")(np.linspace(.42, .95, len(times)))
    for t, c in zip(times, shade):
        y = F+snaps[t][k]
        ax[0].plot(x[ok], y[ok], color=c, lw=1.9)
        ax[0].text(-.98, y[np.argmin(abs(x+1))]+(.18 if t < 2000 else .5), f"t = {t}", color=c, ha="center", va="bottom", fontsize=10.5, path_effects=halo())
    last = F+snaps[2000][k]
    base = (last-F/w.GAMMA)[abs(x) < 1.2].mean()
    ax[0].plot(x[ok], (F/w.GAMMA+base)[ok], color=RUST, ls="--", lw=1.8, label=r"理想极限 $F/\gamma$ + 常数")
    ax[0].set(xlabel="x", ylabel=r"F + V  ($k_{\rm B}T$)", ylim=(-.4, base+6), xlim=(-1.62, 1.62), yticks=range(0, 21, 5))
    ax[0].legend(loc="upper center", ncols=2, fontsize=11)
    title(ax[0], "A", "偏置从谷底往上填")
    step = w.PACE*w.DT
    t = np.arange(1, len(heights)+1)*step
    ax[1].loglog(t, heights[:, k], ".", ms=4, color=TEAL, alpha=.4, mec="none")
    # V grows by (g-1) kT / t everywhere. At the well bottom the visiting density is 1/span.
    span = np.trapezoid(np.exp(-F/w.GAMMA), x)/np.exp(-F/w.GAMMA).max()
    low = (w.GAMMA-1)*step*span/(w.SIGMA*np.sqrt(2*np.pi))
    late = np.array([350, 2300])
    ax[1].plot(late, low/late, color=RUST, ls="--", lw=2)
    ax[1].text(330, low/600, "势阱底部的高度\n" + r"趋近 $1/t$", color=RUST, ha="right", va="center", fontsize=11)
    ax[1].axhline(w.W0, color=GREY, lw=1)
    ax[1].text(.5, w.W0*1.1, "输入的 HEIGHT = 0.25", fontsize=10.5, va="bottom")
    first = np.argmax(traj[:, 0, k] > .8)*20*w.DT
    ax[1].annotate("第一次进入\n右侧势阱", (first, .235), (2.2, .055), ha="center", fontsize=10.5,
                   arrowprops=dict(arrowstyle="->", color=INK, lw=1, shrinkB=4))
    ax[1].set(xlabel="沉积时刻 t", ylabel=r"实际沉积的高度 ($k_{\rm B}T$)", ylim=(4e-3, .5), xlim=(.4, 2600))
    title(ax[1], "B", "高斯越加越矮，进入新区域又变高")
    print("first arrival in the right well at t = %.1f, h = %.3f" % (first, heights[int(first/step), k]))
    save(fig, "well")

def converge():
    import well as w
    times = tuple(range(20, 2001, 20))
    traj, _, snaps = w.run(400000, times=times)
    free, _, _ = w.run(400000, w0=0, seed=4)
    def passes(x):
        s = np.where(x < -.7, -1, np.where(x > .7, 1, 0))
        return [int((np.diff(y[y != 0]) != 0).sum()) for y in s.T]
    print("passages per copy up to t = 2000: free %.1f, biased %.1f" % (np.mean(passes(free[:, 0])), np.mean(passes(traj[:, 0]))))
    fig = plt.figure(figsize=(10.8, 3.9), layout="constrained")
    fig.get_layout_engine().set(wspace=.06)
    g = fig.add_gridspec(2, 3)
    strip = [fig.add_subplot(g[0, 0]), fig.add_subplot(g[1, 0])]
    ax = [strip[0], fig.add_subplot(g[:, 1]), fig.add_subplot(g[:, 2])]
    n = 300*50//20*4+1
    t = np.arange(n)*20*w.DT
    for a, y, c, text in ((strip[0], free, "#6f8296", "无偏"), (strip[1], traj, BLUE, "加偏置")):
        a.plot(t, y[:n, 0, 3], color=c, lw=.6)
        a.set(ylabel="x", ylim=(-1.9, 2.6), yticks=(-1, 1), xlim=(0, 300))
        a.text(6, 1.85, text, color=c, fontweight="bold", va="center")
    strip[0].set_xticklabels([])
    strip[1].set_xlabel("t")
    title(ax[0], "A", "同样从左阱出发")
    x, ref = w.grid, w.exact(w.grid)
    ok = abs(x) < 1.45
    for T, c, z in ((200, RUST, 1), (2000, BLUE, 2)):
        F = w.profile(snaps[T])
        F = F-(F-ref)[:, ref < 6.5].mean(1)[:, None]
        ax[1].fill_between(x[ok], F.min(0)[ok], F.max(0)[ok], color=c, alpha=.22 if T == 200 else .45, lw=0, zorder=z, label=f"t = {T}，16 次的范围")
    ax[1].plot(x[ok], ref[ok], color=INK, lw=1.8, zorder=3, label="精确值")
    ax[1].set(xlabel="x", ylabel=r"F ($k_{\rm B}T$)", ylim=(-1.5, 12.5))
    ax[1].legend(loc="upper center", fontsize=10.5)
    title(ax[1], "B", "由偏置求出的自由能")
    d = np.array([[f[w.RIGHT]-f[w.LEFT] for f in w.profile(snaps[T])] for T in times])
    ax[2].axhline(0, color=INK, lw=1.6)
    ax[2].plot(times, d, color=BLUE, lw=.7, alpha=.35)
    sd = np.sqrt((d*d).mean(1))
    ax[2].plot(times, sd, color=RUST)
    ax[2].plot(times, -sd, color=RUST)
    ax[2].text(1150, 1.25, "16 次的标准差", color=RUST, fontsize=11)
    ax[2].set(xlabel="t", ylabel=r"F(1) − F(−1) ($k_{\rm B}T$)", ylim=(-3.2, 3.2), xlim=(0, 2000), xticks=(0, 500, 1000, 1500, 2000))
    title(ax[2], "C", "左右两阱之差应当为零")
    save(fig, "converge")

def hidden():
    import hidden as h
    d, n, P, FD, FN = h.exact()
    runs = {}
    for cv, sigma, lo, hi in ((h.distance, .07, 2., 8.2), (h.count, .03, .2, 3.8)):
        runs[cv.__name__] = h.metad(cv, sigma, lo, hi).transpose(1, 0, 2)
    D, N, rb = runs["distance"]
    k = 0
    fig, ax = panels(3, 4.1)
    F = h.energy(d[None, :], n[:, None])
    levels = np.arange(0, .61, .06)
    im = ax[0].contourf(d, n, F, levels, cmap="Blues_r", alpha=.9)
    ax[0].contour(d, n, F, levels, colors="white", linewidths=.5)
    hop = np.argmax(abs(N[:, k]-N[0, k]) > .8)
    a = slice(max(hop-900, 0), hop-2, 3)
    ax[0].plot(D[a, k], N[a, k], ".", ms=2.8, color=RUST, alpha=.75, mec="none")
    for name, y in (("C", 1), ("E", 2), ("F", 3)):
        ax[0].text(h.center(y), y, name, ha="center", va="center", fontweight="bold", fontsize=14, color="white")
    ax[0].annotate("距离到了 E 的位置\n碘还没有换桥", (5.08, 1.0), (3.3, 1.36), fontsize=10.5, color=RUST, va="center",
                   arrowprops=dict(arrowstyle="->", color=RUST, lw=1.1, shrinkB=3), path_effects=halo())
    ax[0].grid(False)
    ax[0].set(xlabel="D (Å)", ylabel="N", xlim=(3.2, 6.9), ylim=(.55, 3.5), yticks=(1, 2, 3))
    bar = fig.colorbar(im, cax=ax[0].inset_axes([.57, .9, .38, .035]), orientation="horizontal", ticks=(0, .3, .6))
    bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=9.5, length=2)
    bar.set_label("自由能 (eV)", fontsize=10)
    title(ax[0], "A", "只偏置 D，第一次换桥之前")
    t = np.arange(len(D))*50/1e4
    ax[1].plot(t, D[:, k], color=GREY, lw=.5)
    ax[1].plot(t, N[:, k], color=RUST, lw=1.1)
    ax[1].text(.6, 7.35, "D (Å)", color="#6f8296", fontweight="bold")
    ax[1].text(.6, 1.35, "N", color=RUST, fontweight="bold")
    ax[1].set(xlabel=r"步数 / $10^4$", ylim=(0, 8), xlim=(0, 40), yticks=range(0, 9, 2))
    title(ax[1], "B", "D 频繁往返，N 很少换态")
    edges = np.linspace(3.45, 6.65, 33)
    mid = (edges[1:]+edges[:-1])/2
    names = {"distance": (RUST, "只偏置 D，8 次"), "count": (TEAL, "偏置 N，8 次")}
    for name, (c, text) in names.items():
        D, N, rb = runs[name]
        m = len(D)*3//10
        for q in range(8):
            w = np.exp((rb[m:, q]-rb[m:, q].max())/h.KT)
            H = np.histogram(D[m:, q], edges, weights=w)[0]
            with np.errstate(divide="ignore"):
                y = -h.KT*np.log(H/H.max())
            ax[2].plot(mid, np.where(y < .39, y, np.nan), color=c, lw=1.2, alpha=.75, label=text if q == 0 else None)
    ax[2].plot(d, FD, color=INK, lw=2.6, label="精确值")
    ax[2].set(xlabel="D (Å)", ylabel="重加权后的 F(D) (eV)", ylim=(-.01, .56), xlim=(3.4, 6.7), yticks=(0, .1, .2, .3, .4))
    leg = ax[2].legend(loc="upper center", fontsize=10.5, borderaxespad=0)
    for q in leg.get_lines():
        q.set_linewidth(2.6)
    title(ax[2], "C", "投影到同一个 D 上比较")
    save(fig, "hidden")

if __name__ == "__main__":
    for name in sys.argv[1:] or ("force", "well", "converge", "hidden"):
        globals()[name]()
