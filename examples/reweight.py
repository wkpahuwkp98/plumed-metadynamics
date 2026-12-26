"""A deterministic importance-sampling test, independent of PLUMED."""
import math
import csv
from pathlib import Path

K = 8.617333262e-5 * 300
def reweight(samples):
    # (observable category, log weight). A single global shift preserves ratios.
    s = max(v for key,v in samples)
    w = [math.exp(v-s) for key,v in samples]
    hist = {}
    for (key,_), a in zip(samples,w):
        hist[key] = hist.get(key,0.) + a
    return {key:v/sum(w) for key,v in hist.items()},sum(w)**2/sum(a*a for a in w)

if __name__ == "__main__":
    # 90:10 at equilibrium becomes 1:1 if A is raised by kT log(9)
    items = [("A", math.log(9)), ("B", 0.)]*50
    p, ess = reweight(items)
    assert abs(p["A"]-.9) < 1e-10
    print("P(A), P(B), ESS, F(B)-F(A) / eV",p["A"],p["B"],ess,K*math.log(p["A"]/p["B"]))
    # Equal-width bins. This table is an analytic illustration, not simulation output.
    with Path("double_well.csv").open("w",newline="") as f:
        w=csv.writer(f)
        w.writerow(["s","F_eV","WT_bias_plus_constant_eV","F_plus_bias_eV"])
        for i in range(-150,151):
            x=i/100
            F=.2*(1-x*x)**2
            w.writerow([x,F,-.9*F,.1*F])
