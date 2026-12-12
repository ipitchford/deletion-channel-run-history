"""Rigorous interval evaluation of (23), (26), (28) in nats per input bit.
Python 3.10+, standard library. All arithmetic on the bounds uses integers.
The manuscript gives the uniform tail bounds. Run with python3 -I coefficients.py.
"""
from functools import cache
from math import comb

P, N = 192, 256
Q = 1 << P
TAIL = 1 << (P - 100)  # 2^(-100), scaled by Q
orders = (0, 1, 2, 3, 4, 5, 8, 16, 32, 64, 128, 256)

class Ball:
    """Closed interval [l/Q,h/Q]. The only allowed divisors are positive integers."""
    __slots__ = ('l','h')
    def __init__(self,l,h):
        self.l,self.h=l,h
    def __add__(self,y):
        if type(y) is int:
            return Ball(self.l+y*Q,self.h+y*Q)
        return Ball(self.l+y.l,self.h+y.h)
    __radd__ = __add__
    def __neg__(self):
        return Ball(-self.h,-self.l)
    def __sub__(self,y):
        return self+(-y)
    def __rsub__(self,y):
        return -self+y
    def __mul__(self,y):
        if type(y) is int:
            a,b=self.l*y,self.h*y
            return Ball(min(a,b),max(a,b))
        p=(self.l*y.l,self.l*y.h,self.h*y.l,self.h*y.h)
        return Ball(min(p)//Q,-((-max(p))//Q))
    __rmul__=__mul__
    def __truediv__(self,y):
        if type(y) is not int or y<=0:
            raise ArithmeticError('divisor')
        return Ball(self.l//y,-((-self.h)//y))
    def display(self,places=18):
        scale=10**places
        a,b=self.l*scale//Q,-((-self.h*scale)//Q)
        def pretty(n):
            return ('-' if n<0 else '')+str(abs(n)//scale)+'.'+str(abs(n)%scale).zfill(places)
        return '['+pretty(a)+', '+pretty(b)+']'

def twice_atanh(p,q):
    if not 0<=3*p<=q or q==0: raise ArithmeticError('logarithm')
    a,b=2*Q*p,q
    s=0
    for i in range(80):
        s+=a//((2*i+1)*b)
        a*=p*p
        b*=q*q
    # 80 downward roundings. The remaining series is smaller than 1/Q.
    return Ball(s,s+81)
ln2=twice_atanh(1,3)

@cache
def phi(n):
    if n<0: raise ArithmeticError('negative input')
    if n<2: return Ball(0,0)
    e=n.bit_length()-1
    return n*(e*ln2+twice_atanh(n-(1<<e),n+(1<<e)))

def mean(func,pair=False):
    """Expectation for G, or for a sum of two independent copies."""
    l=h=0
    for n in range(2 if pair else 1,N+1):
        val=func(n)
        weight=(n-1 if pair else 1)<<(N-n)
        l+=val.l*weight
        h+=val.h*weight
    return Ball((l>>N)-TAIL,-((-h)>>N)+TAIL)

a=mean(phi)/2
@cache
def z(j): return phi(j)-a*j
@cache
def u(j):
    gamma=((j+1)*z(j+1)+(j-1)*z(1)-z(j)*z(j))/2-j*z(j)+sum(z(i) for i in range(1,j))
    return phi(comb(j,2))+phi(j)-j*phi(j-1)-gamma

offset=mean(lambda n:phi(n+2))+phi(2)
@cache
def C(x): return mean(lambda n:phi(x+n-1),True)-offset
@cache
def b0(L): return (C(L+2)-phi(L+1))/4
Hbar=mean(lambda n:b0(1+n))
lam=(mean(u)+Hbar/2)/2
B2=mean(lambda n:b0(1+n)*b0(1+n))

def r(x,j):
    if j==1: return C(x+1)-C(x)-phi(2)
    return phi(x+j-1)-phi(j+1)-C(x)

@cache
def moments(k,j):
    # E and E square of the history-dependent part of D, given t>=k and j.
    if k<2:
        a1,a2=moments(k+1,j)
        sign=1 if j==1 else -1
        return ((a1+sign*(1<<k)*Hbar)/2,(a2+(1<<(2*k))*B2)/2)
    low1=up1=low2=up2=0
    for n in range(2,N+1):
        y=r(k+n,j)
        sq=y*y
        w=(n-1)<<(N-n)
        low1+=w*y.l
        up1+=w*y.h
        low2+=w*sq.l
        up2+=w*sq.h
    def total(l,h): return Ball((l>>N)-TAIL,-((-h)>>N)+TAIL)
    return total(low1,up1),total(low2,up2)

def variance(k,j):
    first,second=moments(k,j)
    return second-first*first

def gain_term(j):
    m=u(j)-j*lam+moments(0,j)[0]+(0 if j==1 else b0(j))
    return m*m

def main():
    gain=mean(gain_term)/4
    K0=mean(lambda j:variance(0,j))/4
    K=K0+gain
    print('K             ',K.display())
    print('K - K_0       ',gain.display())
    print('K_0 / K       ',Ball((K0.l*Q)//K.h,-((-K0.h*Q)//K.l)).display())
    for k in orders:
        scaled=mean(lambda j:variance(k,j))/4
        if scaled.l<=0: raise ArithmeticError('coefficient sign')
        if k<16:
            print(f'K_{k:<12}', (scaled/(1<<k)).display())
        else:
            print(f'{k:>3}^2 2^{k} K_{k}  ',(k*k*scaled).display(14))

if __name__=='__main__': main()
