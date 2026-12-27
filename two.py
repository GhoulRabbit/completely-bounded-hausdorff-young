"""Exact two-by-two certificate. Run with Python 3.9+ and no dependencies."""
from fractions import Fraction as Q
from math import comb

b, c, gain = Q(62, 63), Q(10, 11), Q(421, 400)
v = c**8 - b*b
assert v < 0
assert gain**8 * Q(4, 3)**3/4 > Q(985, 1000)**8


def moment(k):
    return sum(comb(k, j)*c**(4*k - (k-2*j)**2)
               for j in range(k+1)) / 2**k


def power_moment(k, t):
    return sum(comb(k, j)*moment(j)*(-b*t)**(k-j)
               for j in range(k+1))


def polynomial(t):
    w = 1-t*t
    return ((1+t*t)**2 * (8*power_moment(4, t)
                           - 8*v*w*power_moment(2, t) + (v*w)**2)
            - Q(313**3, 63**4)*gain**4*w**4)


def coefficients(l, r):
    # Homogenized polynomial has degree at most 8. Recover it
    # from values at nine integers by Newton forward differences.
    vals = [(1+z)**8*polynomial((l+r*z)/(1+z)) for z in range(9)]
    out, basis = [Q(0)]*9, [Q(1)]
    for k in range(9):
        for i, x in enumerate(basis):
            out[i] += x*vals[0]
        vals = [y-x for x, y in zip(vals, vals[1:])]
        basis = [(y-k*x)/(k+1) for x, y in zip(basis+[Q(0)], [Q(0)]+basis)]
    return out


for lo, hi in [(Q(-1), Q(9, 20)), (Q(9, 20), Q(1))]:
    a = coefficients(lo, hi)
    ratios = [value/comb(8, j) for j, value in enumerate(a)]
    assert min(ratios) > Q(1, 3000)
    print(f"[{lo},{hi}] minimum normalized coefficient = {min(ratios)}")
print("All 18 polynomial coefficient comparisons and the final scalar bound passed.")
