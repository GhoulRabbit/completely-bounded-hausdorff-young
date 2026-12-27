"""Independent exact checks for the completely bounded Hausdorff--Young constant.

Run with Python 3.9 or later. Only the standard library is used. All comparisons
and all the power series calculations use rational arithmetic. Decimals are
shown for orientation. These computations check examples and coefficients;
the analytic estimates are proved in the paper.
"""
from fractions import Fraction as Q
from math import factorial


def atan_interval(d, terms=24):
    # Alternating series at 1/d. The last retained term is negative.
    assert terms % 2 == 0 and d > 1
    lo = sum(Q((-1) ** j, (2*j+1)*d**(2*j+1)) for j in range(terms))
    return lo, lo + Q(1, (2*terms+1)*d**(2*terms+1))


a0, a1 = atan_interval(5)
b0, b1 = atan_interval(239)
PI0, PI1 = 16*a0 - 4*b1, 16*a1 - 4*b0   # Machin's identity
assert Q(333, 106) < PI0 < PI1 < Q(355, 113)


def beta(n):
    # Sum the squared-sinc overlaps by multiplicity and by a recurrence.
    s = sum(Q(n-k, n*k*k) for k in range(1, n))
    g = h = Q(0)
    for k in range(1, n):
        h += Q(1, k)
        g += h / (k*(k+1))
    assert g == s
    return Q(2, 3) + 2*s/PI1**2, Q(2, 3) + 2*s/PI0**2


def cos_squared(n):
    # cos^2(pi/(2(n+1))) = (1+cos(pi/(n+1)))/2.
    # For n >= 2 the alternating-series estimates apply directly.
    assert n >= 2
    def partial(x, m):
        return sum((-1)**j * x**(2*j)/factorial(2*j) for j in range(m+1))
    return (1+partial(PI1/(n+1), 9))/2, (1+partial(PI0/(n+1), 10))/2


def compare_bound(p, bound, n):
    a, b = p.numerator, p.denominator
    q = p / (p-1)
    classical = p**b / q**(a-b)       # B_p raised to the power 2a
    lo, hi = bound(n)
    assert bound(n-1)[1]**(2*a) < classical < lo**(2*a)
    assert hi-lo < Q(1, 10**16)
    print(f"p={p}, {bound.__name__} crosses B_p at N={n}, value {float(lo):.12f}")


# Polynomials in the small parameter t and the frequency xi, modulo t^5.
# Each monomial has exponent pair (degree of t, degree of xi).
one = {(0, 0): Q(1)}
zero = {}
T = {(1, 0): Q(1)}
TX = {(1, 1): Q(1)}


def add(*xs):
    out = {}
    for x in xs:
        for m, c in x.items():
            out[m] = out.get(m, 0) + c
    return {m: c for m, c in out.items() if c}


def scale(x, s):
    return {m: s*c for m, c in x.items() if s*c}


def prod(*xs):
    out = one
    for x in xs:
        out = add(*({(i+k, j+l): a*b}
                    for (i, j), a in out.items() for (k, l), b in x.items()
                    if i+k <= 4))
    return out


def exp0(x):
    assert (0, 0) not in x
    return add(*(scale(prod(*([x]*k)), Q(1, factorial(k))) for k in range(5)))


def choose(r, k):
    z = Q(1)
    for j in range(k):
        z = z * (r-j) / (j+1)
    return z


def power1(x, r):
    assert x[0, 0] == 1
    y = add(x, scale(one, -1))
    return add(*(scale(prod(*([y]*k)), choose(r, k)) for k in range(5)))


def matrix_prod(x, y):
    return [[add(*(prod(x[i][k], y[k][j]) for k in range(2)))
             for j in range(2)] for i in range(2)]


def gauss(x, q):
    # Even moments of a centered real Gaussian with variance 1/q.
    def moment(j):
        return Q(factorial(j), (2**(j//2))*factorial(j//2)) / q**(j//2)
    return add(*({(i, 0): a*moment(j)} for (i, j), a in x.items() if j % 2 == 0))


def mixed_coefficient(q):
    # Expand the original 2x2 matrix powers at a=b=t, independently of
    # the divided-difference calculation. The minimizing h has the form
    # slope*t + O(t^3). A change of order t^3 affects the value at order 6.
    p, r = q/(q-1), q/(q-2)
    slope = q/(2*(r+q))
    h = scale(T, slope)
    ch = scale(add(exp0(h), exp0(scale(h, -1))), Q(1, 2))
    ms = scale(add(exp0(scale(h, -1)), scale(exp0(h), -1)), Q(1, 2))
    E = [[ch, ms], [ms, ch]]
    neg = scale(prod(T, T), Q(-1, 2))
    M = [[exp0(add(TX, neg)), T], [T, exp0(add(scale(TX, -1), neg))]]
    Z = matrix_prod(matrix_prod(E, M), E)
    for j in range(2):
        Z[j][j] = add(Z[j][j], scale(one, -1))
    cur = [[one, zero], [zero, one]]
    trace = zero
    for j in range(5):
        trace = add(trace, scale(add(cur[0][0], cur[1][1]), choose(q, j)/2))
        cur = matrix_prod(cur, Z)
    c = scale(add(exp0(scale(h, 2*r)), exp0(scale(h, -2*r))), Q(1, 2))
    average = gauss(trace, q)
    alpha = scale(add(power1(add(one, T), p),
                      power1(add(one, scale(T, -1)), p)), Q(1, 2))
    ratio = prod(power1(c, 1/r), power1(average, 1/q), power1(alpha, -1/p))
    assert ratio == {(0, 0): 1, (4, 0): (2-p)/3}, (p, ratio)




def explicit_certificate():
    """Independent expansion in homogeneous coordinates, without interpolation."""
    def times(*ps):
        c = [Q(1)]
        for a in ps:
            d = [Q(0)]*(len(a)+len(c)-1)
            for i, x in enumerate(c):
                for j, y in enumerate(a):
                    d[i+j] += x*y
            c = d
        return c

    def linear_combination(*terms):
        assert len({len(a) for c, a in terms}) == 1
        return [sum(c*a[i] for c, a in terms) for i in range(len(terms[0][1]))]

    def fourth(lo, hi):
        b, c = Q(62, 63), Q(10, 11)
        v = c**8 - b*b
        def moment(k):
            # Expand U^k in exponentials, without Gaussian quadrature.
            exps = {0: Q(1)}
            for j in range(k):
                nxt = {}
                for sign in [-1, 1]:
                    for u, y in exps.items():
                        nxt[u+sign] = nxt.get(u+sign, 0) + c**4*y/2
                exps = nxt
            return sum(y*c**(-u*u) for u, y in exps.items())

        den, num = [Q(1), Q(1)], [lo, hi]
        plus, minus = (linear_combination((1, times(den, den)), (s, times(num, num)))
                       for s in (1, -1))
        def shifted(k):
            return linear_combination(*[(choose(k, j)*(-b)**(k-j)*moment(j),
                                          times(*([den]*j+[num]*(k-j))))
                                         for j in range(k+1)])
        main = linear_combination((8, shifted(4)), (-8*v, times(minus, shifted(2))),
                                  (v*v, times(minus, minus)))
        return linear_combination((1, times(plus, plus, main)),
                                  (-Q(313**3, 63**4)*Q(421, 400)**4,
                                   times(*([minus]*4))))

    for lo, hi in [(Q(-1), Q(9, 20)), (Q(9, 20), Q(1))]:
        margin = min(x/choose(8, j) for j, x in enumerate(fourth(lo, hi)))
        assert margin > Q(1, 3000)
        print(f"Direct expansion on [{lo},{hi}] minimum normalized coefficient = {margin}")
    assert Q(421, 400)**8 * Q(4, 3)**3/4 > Q(985, 1000)**8


if __name__ == "__main__":
    for p, first_cube, first_cosine in [
        (Q(4, 3), 14, 6), (Q(3, 2), 20, 7),
        (Q(8, 7), 12, 5), (Q(7, 4), 53, 10)
    ]:
        # These are thresholds for the two explicit lower bounds alone.
        # The second-level argument is independent of either threshold.
        compare_bound(p, beta, first_cube)
        compare_bound(p, cos_squared, first_cosine)
    orders = sorted({Q(2) + Q(a, b) for a in range(1, 19)
                     for b in (1, 2, 3, 7, 13, 100)})
    for q in orders:
        mixed_coefficient(q)
    print(f"Mixed fourth-order coefficient checked at {len(orders)} distinct orders.")
    explicit_certificate()