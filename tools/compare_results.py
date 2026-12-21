"""Compare two .npz files made by dump_results.py: prints the largest relative difference and whether they are bit-identical."""
import sys, numpy as np
a, b = np.load(sys.argv[1]), np.load(sys.argv[2]); worst = 0.0; ident = True
assert sorted(a.files) == sorted(b.files), "different sets of arrays"
for k in a.files:
    x, y = a[k], b[k]
    if not np.array_equal(x, y):
        ident = False
        with np.errstate(all='ignore'):
            r = np.nanmax(np.abs(x / y - 1.0))
        worst = max(worst, r); print('  differs: %-28s max rel diff %.2e' % (k, r))
print('%d arrays; bit-identical: %s; largest relative difference %.2e' % (len(a.files), ident, worst))
sys.exit(0 if worst < 1e-12 else 1)
