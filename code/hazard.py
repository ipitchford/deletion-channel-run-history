"""Floating-point cross-check via unfactored conditional expectations and bit hazards.
The integer enclosures in coefficients.py do not rely on this truncation.
"""
from math import comb, fsum, log
from functools import cache

N=80
I=range(1,N+1)
def phi(n): return n*log(n) if n>0 else 0.0
def E(y): return fsum(x*2.**(-j) for j,x in enumerate(y,1))
def H(l,t,r):
    if t<2: return 0.
    return phi(l+t+r-1)-phi(l+1)-phi(r+1)-(t-2)*phi(2)
a=E(phi(g) for g in I)/2
def z(j): return phi(j)-a*j

@cache
def u(j):
    # First coefficient of the run tilt, then the derivative of the thinning map.
    Z=[0]+[z(i)*2.**(-i) for i in range(1,j+2)]
    shift=(j+1)*Z[j+1]-j*Z[j]
    mixed=Z[1]*(j-1)*2.**(-j)+fsum(2.**(-i)*Z[j-i] for i in range(1,j))
    gamma=2.**j*(shift+mixed)-z(j)**2/2
    return phi(comb(j,2))+phi(j)-j*phi(j-1)-gamma

@cache
def b(l,t):
    if t>=2*N: return 0.
    return (b(l,t+1)+E(H(l,t,r+1) for r in I))/2
mu=E(u(j)+E(b(j1+1,0) for j1 in I)/2 for j in I)/2

def hazards(l,t):
    # Backward averaging compares ending the run now to continuing it.
    after=0.
    result=[0.]*N
    for j in range(2*N,0,-1):
        end=u(j)-mu*j+(b(l,t+1) if j==1 else H(l,t,j)+b(j,0))-b(l,t)
        if j<=N: result[j-1]=(end-after)/2
        after=(end+after)/2
    if abs(after)>2e-9: raise ArithmeticError(('conditional mean',l,t,after))
    return result

def main():
    # Conditional on T>=k leave the first k singletons unobserved in each variance.
    table=[[hazards(l+1,t-1) for l in I] for t in I]
    references=(19.52515133301262,0.0888939645679609,0.0267716527538113,
                0.00497148900636864,0.00202538905090856,0.000842925808108134)
    results=[]
    for k in range(5):
        h2=[E(E(row[a]**2 for row in group) for group in table[k:]) for a in range(N)]
        m=[E(E(row[a] for row in group) for group in table[k:]) for a in range(N)]
        if k==0: results.append(E(h2)/2)
        results.append(E(v-w*w for v,w in zip(h2,m))*2.**(-k-1))
    for name,v,r in zip(('K','K0','K1','K2','K3','K4'),results,references):
        if abs(v-r)>2e-11: raise ArithmeticError((name,v,r))
        print(f'{name} bit-hazard calculation {v:.12f}')
if __name__=='__main__': main()
