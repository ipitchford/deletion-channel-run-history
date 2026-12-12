"""Numerical implementation of the run-ending rule of Section 10 (Theorem 7).

All lengths are positive integers. The previous lengths are most recent first.
Call end_probability(d, age, previous, k, R) after emitting a bit. A change of
symbol starts a new run of age one. Supply the actual past or a stationary past
for the mathematical stationary interpretation. There is no universal finite-d
choice of R certified here. The computations use doubles and truncated sums.
"""
from functools import lru_cache
from math import comb, fsum, log

N=88
def mean(fn): return fsum(2.**(-g)*fn(g) for g in range(1,N+1))
def pairmean(fn): return fsum((n-1)*2.**(-n)*fn(n) for n in range(2,N+1))
def phi(n): return n*log(n) if n else 0.
a=mean(phi)/2
def z(j): return phi(j)-a*j
@lru_cache(8192)
def u(j):
    gamma=((j+1)*z(j+1)+(j-1)*z(1)-z(j)**2)/2-j*z(j)+fsum(z(i) for i in range(1,j))
    return phi(comb(j,2))+phi(j)-j*phi(j-1)-gamma

offset=mean(lambda g:phi(g+2))+phi(2)
@lru_cache(8192)
def C(x): return pairmean(lambda g:phi(x+g-1))-offset
def b0(j): return (C(j+2)-phi(j+1))/4
hbar=mean(lambda g:b0(g+1))
lam=(mean(u)+hbar/2)/2
def residual(x,j):
    if j==1: return C(x+1)-C(x)-phi(2)
    return phi(x+j-1)-phi(j+1)-C(x)
@lru_cache(65536)
def forgotten(k,j):
    if k>=2:
        return pairmean(lambda n:residual(k+n,j))
    return ((1 if j==1 else -1)*(2**k)*hbar+forgotten(k+1,j))/2

def increment(L,t,j):
    # L=None denotes t observed singleton runs and no known long run.
    if L is None:
        history=forgotten(t,j)
    elif t<2:
        history=(1 if j==1 else -1)*(2**t)*b0(L)
    else:
        history=residual(L+t,j)
    return u(j)-lam*j+(b0(j) if j>=2 else 0.)+history

@lru_cache(32768)
def adjustment(L,t,age):
    return (increment(L,t,age)-mean(lambda g:increment(L,t,age+g)))/2

def renewal(d,age):
    # Divide numerator and denominator by twice the geometric mass at age.
    return (1+d*z(age))/(2*mean(lambda g:1+d*z(age+g-1)))

def end_probability(d,age,previous,k,R):
    """Return the probability that the next bit differs from the current bit."""
    if not (0<=d<1 and type(age) is int and age>=1 and type(k) is int
            and k>=0 and type(R) is int and R>=1):
        raise ValueError('check deletion probability, age, order and window')
    prob=renewal(d,min(age,R))
    if age<=R:
        q=min(k,R)
        for t in range(q):
            if t>=len(previous): raise ValueError('missing history')
            L=previous[t]
            if type(L) is not int or L<1: raise ValueError('invalid length')
            if L>1:
                if L+t<=R: prob+=0.5*d*d*adjustment(L,t,age)
                break
        else:
            prob+=0.5*d*d*adjustment(None,q,age)
    if not 0.<prob<1.:
        raise ArithmeticError('outside the admissible small-deletion regime')
    return prob

def verify():
    import hazard
    states=0
    for L in (2,3,5,12):
        for t in (0,1,2,3,9):
            expected=hazard.hazards(L,t)
            for age in range(1,13):
                h=adjustment(L,t,age)
                if abs(h-expected[age-1])>1e-10: raise ArithmeticError('known history')
                states+=1
    d=1.e-4
    for q in (0,1,2,4):
        # Average over a fresh long run and the unobserved preceding singletons.
        for age in (1,2,5):
            def avg(n):
                return mean(lambda g:hazard.hazards(g+1,n+q-1)[age-1])
            ref=hazard.E(avg(n) for n in hazard.I)
            if abs(ref-adjustment(None,q,age))>1e-10: raise ArithmeticError('forgotten history')
            if abs(end_probability(d,age,[1]*q,q,12)-renewal(d,age)-0.5*d*d*ref)>1e-15:
                raise ArithmeticError('probability')
            states+=1
    if end_probability(d,14,[],4,12)!=renewal(d,12): raise ArithmeticError('age')
    if end_probability(d,4,[1,14],4,12)!=renewal(d,4): raise ArithmeticError('length')
    print('Run-ending rule checks passed for',states,'histories and two cutoff cases.')
if __name__=='__main__': verify()
