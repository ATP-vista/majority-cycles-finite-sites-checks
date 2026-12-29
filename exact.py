"""Integer-only verifier of the two-phase metric at the algebraic limit."""
from functools import lru_cache
from pathlib import Path
from fractions import Fraction
def load(name):
    return [list(map(int,s.split())) for s in Path(__file__).with_name(name).read_text().splitlines()]
def check(test,where):
    if not test: raise ValueError(where)
def reject(label,func,*args):
    try:func(*args)
    except ValueError as e:
        check(str(e)==label,'unexpected failure')
        print('REJECT as expected',label)
    else: raise RuntimeError('bad control accepted')
def targets(L):
    h=(L-1)//2
    check(h>=2 and 2*h+1==L,'odd size')
    # base masks in interval 0
    R=[set(range(0,3*L,2))]
    for j in range(1,L):
        if j%2==0:
            S=set(range(1,j,2))|{j}
            for v in [L,2*L]:
                S.update(v+x for x in range(2,j+1,2))
        else:
            S=set(range(0,j,2))|{j}|set(range(j+3,L,2))
            for v in [L,2*L]:
                S.update(v+x for x in range(1,L,2))
        R.append(S)
    return [{(t+k*L)%(3*L) for t in s} for k in range(3) for s in R]

def compact(L):
    R=targets(L)[:L]
    for i in range(2,L,2):
        R[i]={t for t in range(1,L,2) if t!=i+1}|{i}
        for offset in (L,2*L):
            R[i].update(offset+t for t in range(2,L,2))
    return [{(x+b*L)%(3*L) for x in row} for b in range(3) for row in R]

# Columns are the six roles in the home, next and previous intervals, then the diagonal.
T=[
[ 3,36, 7,37, 9,39, 39, 9,43,12,57,22, 22,46,14,60,29,66, 3],
[16, 2,15,47,21,56, 62,25,53,18,63,26, 34, 5,41,10,48,16, 2],
[32, 4,38, 8,44,13, 33,44,13,45,19,54, 54,44,13,51,24,61, 0],
[17,46,14,52,27,64, 64,27,55,20,67,30, 35, 6,42,11,50,17, 1],
[34, 5,41,10,48,16, 40,46,14,49,25,62, 62,46,14,59,28,65, 2],
[22,46,14,60,29,66, 66,29,58,23,68,31, 39, 9,43,12,57,22, 3]]
P=(-3,7,6,3,-7,-3,0,1)
D=10**14
lo=217980300641848
hi=lo+1
Y=list(map(tuple,load('lengths.txt')))

def sign_bound(p):
    # lower bound after clearing a denominator D^(len(p)-1)
    return sum(a*(lo if a>=0 else hi)**i*D**(len(p)-1-i) for i,a in enumerate(p))

def endpoint(p,s):
    return sum(a*s**i*D**(len(p)-1-i) for i,a in enumerate(p))

def times_r(p):
    # subtract p[6] times the defining polynomial
    return tuple(x-p[6]*y for x,y in zip((0,)+p[:6],P))

def diff(p,q):
    return tuple(a-b for a,b in zip(p,q))

def lengths():
    check(endpoint(P,lo)<0<endpoint(P,hi),'bracket')
    check(sign_bound([i*P[i] for i in range(1,8)])>0,'increasing')
    check(len(Y)==69 and all(len(p)==7 for p in Y),'length table')
    check(sign_bound(Y[0])>0,'positive')
    for a,b in zip(Y,Y[1:]):
        check(sign_bound(diff(b,a))>0,'sorted')
    check(sign_bound(diff(tuple(7*x for x in Y[0]),Y[-1]))>0,'range')

def pattern(h,k):
    L=2*h+1
    def role(i):
        t=i%L
        if t<2:return t
        return 2+(t%2)+2*int(t>=2*k)
    return [[T[role(i)][18 if i==j else ((j//L-i//L)%3)*6+role(j)]
             for j in range(3*L)] for i in range(3*L)]

@lru_cache(None)
def detour(a,b,c,d):
    p=tuple(x+y+z-w for x,y,z,w in zip(Y[a],Y[b],Y[c],Y[d]))
    return not any(p) or sign_bound(p)>0

def metric(X):
    # First row index reduced by rotation, both orientations tested.
    m=len(X)
    triples=0
    for u in X[:m//3]:
        for v in X:
            edges=set(zip(u,v))
            for a,b in edges:
                for c,d in edges:
                    check(detour(a,b,c,d) and detour(a,b,d,c),'metric')
                    triples+=2
    return triples
@lru_cache(None)
def vote(a,b):
    p=diff(Y[a],times_r(Y[b]))
    return not any(p) or sign_bound(p)>0

def votes(h,k,X,skip=True):
    L=2*h+1
    R=compact(L)
    tests=0
    for i,row in enumerate(X):
        for j in R[i]:
            if skip and j%L==2*k:continue
            check(vote(row[j-1],row[j]),'vote')
            tests+=1
    return tests
if __name__=='__main__':
    check([list(row) for row in T]==load("T.txt"),"table")
    lengths()
    X=pattern(9,5)
    print('PASS signs and order of 69 lengths. Metric detours after symmetry and deduplication',metric(X))
    print('PASS votes outside the cut',votes(9,5,X))
    reject('vote',votes,9,5,X,False)
    X[0][0]=68
    X[1][0]=X[0][1]=X[1][1]=0
    reject('metric',metric,X)
