"""Generate artificial coordinates, or audit the resulting PLUMED files."""
import math
import sys
from pathlib import Path

def distance(k):
    return 5.1 + 1.05 * math.cos(2 * math.pi * k / 400)

def read(filename):
    rows = []
    for line in Path(filename).read_text().splitlines():
        if line.startswith("#! FIELDS"):
            fields = line.split()[2:]
        elif line and not line.startswith("#"):
            parts = line.split()
            assert len(parts) == len(fields)
            rows.append(dict(zip(fields, map(float, parts))))
    return rows

if sys.argv[1:] == ["check"]:
    hills, cv = read("HILLS"), read("COLVAR")
    assert len(cv) == 801 and len(hills) == 16
    for i, r in enumerate(cv):
        assert abs(r["time"] - .001*i) < 2e-6
        assert abs(r["d"] - distance(i)) < 2e-6
        # On a deposition step some builds print the newly updated rct first.
        e = r["m.bias"] - r["m.rbias"]
        options = [r["m.rct"]]
        if i and i % 50 == 0:
            options.append(cv[i-1]["m.rct"])
        assert min(abs(e-c) for c in options) < 2e-6
    assert abs(hills[0]["height"] - .005*10/9) < 2e-6
    print("frames", len(cv), "hills", len(hills), "first hill in file",hills[0]["height"])
elif len(sys.argv)==1:
    with open("trace.xyz", "w") as f:
        for k in range(801):
            print("2", "20 20 20", "Pb 0 0 0", f"Pb {distance(k):.10f} 0 0",sep="\n",file=f)
else:
    sys.exit("python trace.py [check]")
