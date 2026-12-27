"""A deterministic importance-sampling test, independent of PLUMED."""
import math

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
