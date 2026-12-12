"""Independent finite checks for the binary deletion channel proof.
Python 3.10+. Integer arithmetic and fractions only. No external packages.
The checks test finite identities and the witness, not uniform asymptotics.
"""
from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, product, groupby
from math import prod, comb

def check(ok, tag):
    if not ok:
        raise ArithmeticError(tag)

B = "00100" * 3
U, V = (B + t + B for t in ("101101", "101011"))
target = F(156250000, 600362847)

def rm(word, i):
    return word[:i] + word[i+1:]

def erase_pairs(word):
    for i, j in combinations(range(len(word)), 2):
        yield rm(rm(word, j), i)

def runs(word):
    return [(key,len(list(g))) for key,g in groupby(word)]

def trace_histograms(word):
    pair = Counter(Counter(erase_pairs(word)).values())
    successive = Counter()
    for i in range(len(word)):
        sub = rm(word,i)
        successive.update(Counter(rm(sub,j) for j in range(len(sub))).values())
    return pair, successive

def hist_prod(hist):
    return prod(k**(k*v) for k,v in hist.items())

def embeddings(word, trace):
    # Independent recurrence. Row j counts embeddings of trace[:j].
    row = [1]+[0]*len(trace)
    slack = len(word) - len(trace)
    for i,b in enumerate(word, 1):
        # A prefix with more than slack omissions cannot be completed.
        for j in range(min(i,len(trace)), max(0,i-slack-1), -1):
            if b == trace[j-1]:
                row[j] += row[j-1]
    return row[-1]

@cache
def expA1(word):
    return prod(k**k for _,k in runs(word))

@cache
def expA2(word):
    # log product = sum over masks, not over distinct traces
    pair_product = prod(embeddings(word,y) for y in erase_pairs(word))
    return F(pair_product, expA1(word)**max(0,len(word)-1))

def inc(word):
    return F(expA1(word), expA1(word[1:]))

def local(w, R):
    # Exponential of (19), omitting terms with no full window.
    t = w[:R]
    result = expA2(t)/expA2(t[1:]) * inc(t)
    for j in range(1,R):
        result *= inc(t)/inc(rm(w[:R+1],j))
    return result

def check_switch():
    check(len(U)==len(V)==36 and sorted(runs(U))==sorted(runs(V)), 'runs')
    expected = [(48,42,0,42,2,8,0,22,6),(47,44,0,42,0,8,1,22,6),
                (356,162,20,120,0,4,0,2,0),(354,166,18,120,0,4,0,2,0)]
    keys = (1,2,3,4,5,6,7,8,16)
    p,s = trace_histograms(U)
    q,t = trace_histograms(V)
    for i,h in enumerate((p,q,s,t)):
        check(h==Counter(dict(zip(keys,expected[i]))),'histogram')
        check(sum(k*v for k,v in h.items())==comb(36,2)*(1+i//2),'count')
    ratio = F(hist_prod(p)*hist_prod(t),hist_prod(q)*hist_prod(s))
    check(ratio == target < 1, 'sign or ratio')
    print('Exact exp(Delta):',ratio)
    for R,left,right in [(36,'0','1'),(37,'10','01'),(41,'00110','010')]:
        # Every start whose R+1 window intersects the block, same context.
        a=(left*R)[-R:]
        b=(right*R)[:R]
        words = [a+u+b for u in (U,V)]
        totals = []
        for w in words:
            totals.append(prod(local(w[i:],R) for i in range(R+36)))
        check(totals[0]/totals[1]==ratio, 'local formula')
        print('Dynamic embedding recurrence and local formula agree at R =',R)

@cache
def classes(x):
    out=defaultdict(list)
    for k in range(len(x)+1):
        for kept in combinations(range(len(x)), k):
            out[''.join(x[i] for i in kept)].append(kept)
    return out

def count(x, I):
    return len(classes(x)[''.join(x[i] for i in I)])

def posterior_recip(x, I):
    return F(count(x,I),count(x[1:],tuple(i-1 for i in I if i)))

def check_localisation():
    splits=bad=masks=0
    for n in range(2,9):
        for w in product('01',repeat=n):
            x=''.join(w)
            for choices in classes(x).values():
                for I in choices:
                    masks+=1
                    base=posterior_recip(x,I)
                    fixed={i for j,i in enumerate(I) if all(J[j]==i for J in choices)}
                    for r in range(2,n+1):
                        if fixed.intersection(range(1,r)):
                            check(base==posterior_recip(x[:r],tuple(i for i in I if i<r)), 'fixed site')
                            splits+=1
                        else:
                            intervals=[]
                            for i in range(1,r):
                                if i not in I:
                                    intervals.append((i,i))
                                else:
                                    J=next(J for J in choices if J[I.index(i)]!=i)
                                    common={u for u,v in zip(I,J) if u==v}
                                    lo=max({-1}|{p for p in common if p<i})+1
                                    hi=min({n}|{p for p in common if p>i})-1
                                    aa=[p for p in I if lo<=p<=hi]
                                    bb=[p for p in J if lo<=p<=hi]
                                    check(len(aa)==len(bb)<hi-lo+1 and all(u!=v and x[u]==x[v] for u,v in zip(aa,bb)), 'interval')
                                    intervals.append((lo,hi))
                            end=max(r,1+max(j for _,j in intervals))
                            length=0
                            while intervals:
                                u,v=max(intervals,key=lambda e:e[1]-e[0])
                                length+=v-u+1
                                intervals=[(a,b) for a,b in intervals if b<u or a>v]
                            check(3*length>=end-1,'packing')
                            bad+=1
    print('Words with masks:',masks,'fixed-prefix checks:',splits,'other packing checks:',bad)

def check_inverse():
    # Exact two-state example. Matrices stored in row-major order.
    def mult(A,B):
        return tuple(sum(A[2*i+k]*B[2*k+j] for k in (0,1)) for i in (0,1) for j in (0,1))
    def add(A,B):
        return tuple(x+y for x,y in zip(A,B))
    def scale(a,A):
        return tuple(a*x for x in A)
    def inverse(A):
        a,b,c,d=A
        return scale(F(1,a*d-b*c),(d,-b,-c,a))
    def thin(M,d):
        T=add(*M)
        H=inverse(add((1,0,0,1),scale(-d,T)))
        return tuple(scale(1-d,mult(H,C)) for C in M)
    M=((F(51,100),0,F(49,100),0),(0,F(49,100),0,F(51,100)))
    d=F(1,100)
    N=thin(M,-d/(1-d))
    check(thin(N,d)==M,'matrix transform')
    # A two-step source to expose negative entries in the inverse.
    # Split independent fair bits by the last two appended symbols.
    states=['00','01','10','11']
    def mat(b):
        return [[F(int(row[1]+b==col),2) for col in states] for row in states]
    matrices=[mat(b) for b in '01']
    T=[[sum(A[i][j] for A in matrices) for j in range(4)] for i in range(4)]
    e=-d/(1-d)
    # T^2 is the uniform projection. H=(1-e)(I+eT)+e^2 T^2.
    H=[[(1-e)*(int(i==j)+e*T[i][j])+e**2/4 for j in range(4)] for i in range(4)]
    def step(row,C):
        return [sum(x*y for x,y in zip(row,col)) for col in zip(*C)]
    Ns=[[step(row,A) for row in H] for A in matrices]
    check(min(x for A in Ns for row in A for x in row)<0,'signed entry')
    rows=[[F(1,4)]*4]
    for j in range(1,10):
        rows=[step(row,A) for row in rows for A in Ns]
        check(all(sum(row)==F(1,2**j) for row in rows),'cylinder weights')
    print('Matrix inversion and signed example through length 9 passed')

def check_alternating():
    for s in range(1,81):
        x='10'*s+'1'
        adjacent=set()
        others=set()
        for i,j in combinations(range(len(x)),2):
            (adjacent if j==i+1 else others).add(rm(rm(x,j),i))
        check(len(adjacent)==1 and len(others)==comb(len(x)-1,2)
              and not others.intersection(adjacent),'alternating')
    print('Alternating pair uniqueness passed for s = 1 through 80')

if __name__ == '__main__':
    check_switch()
    check_inverse()
    check_alternating()
    check_localisation()
