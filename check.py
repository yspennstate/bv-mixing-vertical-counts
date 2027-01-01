"""Finite tests of the integer statements used for the explicit family.

Exact integer and rational arithmetic, standard library only.
Run:  python check.py > output.txt
"""
from fractions import Fraction

MMAX = 5    # columns 4^m, 4^m+1 with m <= MMAX
JMAX = 10   # vertical parameters J = 2^j with j <= JMAX


def riesz_frequencies(digits):
    """All sums of eps_j 4^j, eps_j in {-1,0,1}, j < digits."""
    out = [0]
    for j in range(digits):
        out = [lam + eps * 4 ** j for lam in out for eps in (-1, 0, 1)]
    return sorted(out)


def fail(message):
    raise SystemExit("FAILED: " + message)


def main():
    lam = riesz_frequencies(11)
    if len(set(lam)) != 3 ** 11:
        fail("digit representation not unique")
    positive = [x for x in lam if x > 0]
    print("frequencies of the Riesz product tested:", len(lam))

    for n in range(10):
        low, high = Fraction(4 ** n - 1, 3), Fraction(2 * 4 ** n + 1, 3)
        if any(low < x < high for x in positive):
            fail("gap n=%d" % n)
    print("gaps ((4^n-1)/3, (2*4^n+1)/3) empty for n = 0..9")

    cases = 0
    shortest = {2: None, 1: None}
    farthest = {2: Fraction(0), 1: Fraction(0)}
    for m in range(1, MMAX + 1):
        for H, columns in ((4 ** m, (4 ** m, 4 ** m + 1)),
                           (2 * 4 ** m, (4 ** m + 1,))):
            for j in range(JMAX + 1):
                J = 2 ** j
                n = 0
                while 4 ** n < J:
                    n += 1
                if 4 ** n not in (J, 2 * J):
                    fail("choice of n")
                first, last = columns[-1], columns[0]
                low = Fraction(first * (4 ** n - 1), 3)
                high = Fraction(last * (2 * 4 ** n + 1), 3)
                if positive[-1] * min(columns) < high:
                    fail("frequency range too short")
                for h in columns:
                    if any(low < h * q < high for q in positive):
                        fail("atom in the interval m=%d H=%d J=%d h=%d" % (m, H, J, h))
                length = (high - low) / (H * J)
                end = high / (H * J)
                k = len(columns)
                if shortest[k] is None or length < shortest[k]:
                    shortest[k] = length
                farthest[k] = max(farthest[k], end)
                cases += 1
    if shortest[2] < Fraction(1, 4) or shortest[1] < Fraction(1, 6):
        fail("interval length")
    if max(farthest.values()) > 2:
        fail("interval outside [-2,0]")
    print("bands and scales tested:", cases)
    print("two columns: shortest length %s, largest endpoint %s" % (shortest[2], farthest[2]))
    print("one column:  shortest length %s, largest endpoint %s" % (shortest[1], farthest[1]))

    columns = [c for m in range(1, 9) for c in (4 ** m, 4 ** m + 1)]
    worst = 0
    for e in range(16):
        H = 2 ** e
        band = [h for h in columns if Fraction(H, 2) < h < 2 * H]
        # a half-open interval of length H holds at most ceil(H/h) multiples of h
        worst = max(worst, sum(-(-H // h) for h in band))
    if worst > 2:
        fail("population count")
    print("largest population of a vertical interval of length H: %d (H = 1..2^15)" % worst)
    print("all tests passed")


if __name__ == "__main__":
    main()
