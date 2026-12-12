"""Verify (21) using the direct trace histograms in check.py."""
from fractions import Fraction as F
from itertools import product
from math import prod, comb
from check import runs, trace_histograms, check, expA1, hist_prod
def f(x):
    return x**x
def phi(r):
    return F(f(comb(r,2))*f(r),f(r-1)**r)
def interaction(L,t,R):
    if t<2: return F(1)
    return F(f(L+t-1+R),f(L+1)*f(R+1)*4**(t-2))
def guess(w):
    a=[l for b,l in runs(w)]
    b=[-1]+[i for i,l in enumerate(a) if l>=2]+[len(a)]
    return prod(phi(l) for l in a)*prod(interaction(a[i] if i>=0 else 0,j-i-1,a[j] if j<len(a) else 0) for i,j in zip(b,b[1:]))
def compare():
    n=0
    for m in range(1,13):
        for w in product('01',repeat=m):
            x=''.join(w)
            p,s=trace_histograms(x)
            J=F(hist_prod(p)*expA1(x),hist_prod(s))
            check(guess(x)==J,(x,J,guess(x)))
            n+=1
    print('Factorisation of the finite reward passed for',n,'words.')
if __name__=='__main__': compare()
