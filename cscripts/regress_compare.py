#!/usr/bin/env python3
"""Compare two files written by cscripts/regress_fits.do: usage regress_compare.py old.csv new.csv. Exit 1 on any difference (tolerance 0)."""
import sys
def load(p):
    return dict((l.rsplit(",", 1)[0], l.rsplit(",", 1)[1].strip()) for l in open(p) if l.strip())
a, b = load(sys.argv[1]), load(sys.argv[2])
def same(x, y):
    try: return float(x) == float(y)
    except ValueError: return x == y
bad = [k for k in a if k not in b or not same(a[k], b[k])]
miss = [k for k in b if k not in a]
print("rows old %d new %d, different %d, only in new %d" % (len(a), len(b), len(bad), len(miss)))
for k in bad[:10]: print("DIFF", k, a[k], b.get(k))
sys.exit(1 if bad or len(a) != len(b) else 0)
