"""Compares two bedMethyl files row by row (chrom, start, name, strand; columns 10-18).

Usage: python compare_bedmethyl.py <modkit.bedmethyl> <modsummarizer.bedmethyl>
Prints OK or DIFF with the first differing rows; exit status 1 on any difference.
"""
import sys


def load(path):
    """Returns {(chrom, start, name, strand): (valid, mod, canonical, other, delete, fail,
    diff, nocall)}."""
    rows = {}
    with open(path) as fh:
        for line in fh:
            f = line.split()
            rows[(f[0], int(f[1]), f[3], f[5])] = tuple(int(x) for x in [f[9]] + f[11:18])
    return rows


def main():
    a, b = load(sys.argv[1]), load(sys.argv[2])
    only_a, only_b = sorted(set(a) - set(b)), sorted(set(b) - set(a))
    differ = sorted(k for k in set(a) & set(b) if a[k] != b[k])
    ok = not (only_a or only_b or differ)
    print(f"{'OK  ' if ok else 'DIFF'} {sys.argv[2]}: rows {len(a)} vs {len(b)}, "
          f"only first {len(only_a)}, only second {len(only_b)}, differ {len(differ)}")
    for k in differ[:3]:
        print("  ", k, a[k], b[k])
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
