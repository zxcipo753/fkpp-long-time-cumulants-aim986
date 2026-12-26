#!/usr/bin/env python3
"""Finite checks for the logistic-front argument, using rational arithmetic.

Run python3 -I -S -B verify.py. No data files, network, simulation or solvers.
All SPDE, asymptotic and kernel estimates in the manuscript are analytic.
"""
import os
os.environ["OMP_NUM_THREADS"] = "1"
from fractions import Fraction as F
from itertools import product
from math import factorial, comb

if not __debug__:
    raise RuntimeError("Run with assertions enabled")


def variance_test():
    # Average m independent innovations at consecutive lags.
    # Each innovation is normalized to variance 1.  Count its weights exactly.
    for m in [2, 4, 8, 64, 128, 1024]:
        def tail(k):
            return 2 * sum((F(m-h, m*m) for h in range(k+1, m)), F())
        for k in {0, 1, m//4, m-1, m, m+2}:
            assert tail(k) == F(max(m-1-k, 0)*max(m-k, 0), m*m)
        assert F(1, m) + tail(0) == 1
        for n in [1, 2, 5, m+2, 2*m]:
            a = [min(n-1, r+m-1)-max(0, r)+1 for r in range(1-m, n)]
            assert sum(a) == m*n
            for j in range(2, 7):
                weighted = sum(F(c, m)**j for c in a)
                if n >= m:
                    assert weighted == n-m+1+2*sum(F(k, m)**j for k in range(1, m))
                if j == 2:
                    assert weighted == F(n, m)+2*sum(
                        F((n-k)*max(m-k, 0), m*m) for k in range(1, n))
    # Refresh chain in the opening example.  Treat exp(-1/m) as an indeterminate
    # evaluated at rational points after integration. Unit covariance scale.
    for m in [1, 5, 75]:
        for r in [F(1, 8), F(1, 3), F(9, 10), F(999, 1000)]:
            def variance(n):
                return 2*(m*n-m*m*(1-r**n))

            def cov(k):
                return m*m*(1-r)**2*r**(k-1)
            for n in range(1, 20):
                assert variance(n+1)+variance(n-1)-2*variance(n) == 2*cov(n)
                assert variance(1)+2*sum(cov(j) for j in range(1, n+1)) + \
                    2*m*m*(1-r)*r**n == 2*m
    print("Green-Kubo tails and finite variance sums passed")


def higher_defects():
    # Moving averages with a common innovation in every selected block.
    for m in range(1, 7):
        for j in range(2, 6):
            spread = [0]*m
            for r in product(range(1-m, m), repeat=j-1):
                lo, hi = min(0, *r), max(0, *r)
                if hi-lo < m:
                    count = m-hi+lo
                    assert count == sum(all(t-v in range(m) for t in r)
                                        for v in range(1-m, 1))
                    spread[max(-lo, hi)] += count
            assert sum(spread) == m**j
            for k in range(m):
                assert sum(spread[:k+1]) == sum(
                    (min(m-1, a+k)-max(0, a-k)+1)**(j-1) for a in range(m))
    # Rate 1/m, size b Poisson innovations, or a two-state continuous chain
    # refreshed at rate 1/m with perturbation b/m.  At m=b^q the defect at
    # order q remains.  Check the tilted eigenvalue via its characteristic
    # equation h^2+(1/m-eps*s)h-p*eps*s/m=0.
    for q in range(2, 9):
        p = F(1, 11)
        a = [0, p]
        for j in range(2, q+1):
            a.append(a[j-1]-sum(a[i]*a[j-i] for i in range(1, j)))
        assert a[2] == p*(1-p) and a[q]
        for b in [2, 3, 4, 5, 9, 16]:
            m = b**q
            eps = F(b, m)
            h = [0, p*eps]
            for j in range(2, q+1):
                assert F(1, m)*b**j == F(1, b**(q-j))
                assert F(1, m)*b**j/F(m**(j-1)) == eps**j
                h.append(m*(eps*h[j-1]-sum(h[i]*h[j-i] for i in range(1, j))))
                assert h[j] == a[j]*F(1, b**(q-j))
    print("Mixed lag counts and higher order test processes passed")


def logistic_algebra():
    grid = [F(i, 16) for i in range(17)]
    g = lambda u: u*(1-u)
    for u, v in product(grid, repeat=2):
        # Self-duality reaction plus bracket, after division by 2N.
        assert -v*g(u) + v*v*g(u) == -u*g(v)+u*u*g(v)
        for p in grid:
            # Exponential test (11), excluding its boundary atom.
            assert -p*p*u + p*u*u + p*p*g(u) == p*(1-p)*u*u
            if u <= v:
                w = v-u
                assert g(v)-g(u) == w*(1-2*u-w)
                assert g(u)+g(v)-2*u*(1-v) == g(w)
                for sigma in (0, F(3, 2)):
                    if 2*u < sigma:
                        continue
                    drift = (-w*((1-sigma)*p-p*p)+p*(g(v)-g(u))-p*p*g(w))
                    assert drift == -(2*u-sigma)*w*p-w*w*p*(1-p)
                    assert drift <= 0
    for z, x in product(grid, grid):
        # Feller clock Laplace flow at exp(s)=1+z, initial transform x.
        a = (1+z)*x/(1+z*x/2)
        derivative = (1+z)*x*(1-x/2)/(1+z*x/2)**2
        assert derivative == a-a*a/2
        if z:
            assert a == 2*(1+z)/z*(1-1/(1+x*z/2))
    print("Ordered noise, dual drift, discrepancy and branching clock passed")


def comparison_constants():
    assert 1-F(196, 100)**2/4-F(10, 4*12**2) > 0
    assert 2*F(195, 100)*F(15, 10) > 1
    assert F(180, 100)*F(99, 100) > F(175, 100)
    assert F(175-5, 100) == F(17, 10)
    assert F(205+5-170, 100) < F(1, 2)
    # Stationary and transient barriers in (29)-(30), using 9 < pi^2 < 10.
    alpha, sigma = F(11, 10), F(3, 2)
    for length in (128, 640, 1024, 10000):
        for d in range(8, length//2+1):
            r = length-d
            assert alpha*alpha+F(10, (r+3)**2) < sigma
            assert F(1, d) < alpha/2 and F(1, 2) < alpha
            gap = 9*(F(1, (r+3)**2)-F(1, length**2))
            assert gap*length**3 >= d
    assert F(40, 10**6) < F(1, 1000)
    assert F(1, 100)+F(1, 1000) < F(2, 100) < F(1, 30)
    # Backward threshold rounding and forward waits, including dyadic edges.
    for n in range(1, 4001):
        y = F(200+n, 200)
        assert 4*y/3 <= int(2*y) <= 2*y
        t, used = n, 0
        while True:
            used += t
            if t == 1:
                break
            t = (t+1)//2
        assert used <= 10*max(1, n-1)
    # Trial length proportional to n^(2/3), both exponents at least n^(1/3)
    # up to a fixed factor. Test exact integer cubes and adjacent integers.
    for k in range(1, 500):
        for n in (k**3, k**3+1, (k+1)**3-1):
            a, b = k*k, (k+1)**2
            while a < b:
                c = (a+b)//2
                if c**3 >= n*n:
                    b = c
                else:
                    a = c+1
            assert (a-1)**3 < n*n <= a**3
            assert (2*n)**3 >= n*a**3
    print("Numerical margins for return, strips, barriers and mixing passed")


def partitions(n):
    if n == 0:
        yield ()
        return
    for blocks in partitions(n-1):
        yield blocks+((n-1,),)
        for i in range(len(blocks)):
            yield blocks[:i]+(blocks[i]+(n-1,),)+blocks[i+1:]


def product_of(values):
    r = F(1)
    for x in values:
        r *= x
    return r


def polynomial_checks():
    # Finite Euler product for the centered Gamma factor. Recover its
    # logarithmic derivative via power-series division, independently of
    # the coefficient sums. The scale C is rational for these checks.
    J = 8
    for cutoff, c in [(1, F(1)), (5, F(3, 4)), (13, F(9, 10))]:
        b = [F(1)]+[F(0)]*J
        for k in range(1, cutoff+1):
            for n in range(1, J+1):
                b[n] += b[n-1]/(c*k)
        psi = [F(0)]
        for n in range(1, J+1):
            psi.append(n*b[n]-sum(psi[h]*b[n-h] for h in range(1, n)))
            assert psi[n] == sum((1/(c*k))**n for k in range(1, cutoff+1))
        psi[1] = F(-3, 5)  # arbitrary finite drift
        rates = [factorial(j)*psi[j] for j in range(J+1)]

        def moments(time):
            m = [F(1)]
            for n in range(1, J+1):
                m.append(time*sum(comb(n-1, h-1)*rates[h]*m[n-h]
                                  for h in range(1, n+1)))
            return m
        m1, m2, m3 = (moments(s) for s in [F(1, 3), F(2, 3), 1])
        for j in range(1, J+1):
            assert m3[j] == sum(comb(j, k)*m1[k]*m2[j-k] for k in range(j+1))
            single, mixed = 0, 0
            for blocks in partitions(j):
                coeff = (-1)**(len(blocks)-1)*factorial(len(blocks)-1)
                single += coeff*product_of(m3[len(b)] for b in blocks)
                mixed += coeff*product_of(m1[sum(i%2 == 0 for i in b)] *
                                          m2[sum(i%2 == 1 for i in b)] for b in blocks)
            assert single == rates[j]
            if j >= 2:
                assert mixed == 0
    for j in range(2, 7):
        for n in range(1, 5):
            count = sum(max(0, *r)-min(0, *r) == n
                        for r in product(range(-n, n+1), repeat=j-1))
            assert count == (n+1)**j-2*n**j+(n-1)**j
    assert F(2)*factorial(2)*F(1, 6) == F(2, 3)
    print("Euler coefficients, polynomial moments, lag shells and variance passed")


if __name__ == "__main__":
    variance_test()
    higher_defects()
    logistic_algebra()
    comparison_constants()
    polynomial_checks()
    print("PASS (finite checks only)")

