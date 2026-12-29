"""Independent verifier. Does not import recovery code."""
import itertools as it
from pathlib import Path
from functools import cache
from fractions import Fraction as Q
from collections import Counter

def require(test, reason):
    if not test:
        raise ValueError(reason)

root=Path(__file__).resolve().parent
P=(-3,7,6,3,-7,-3,0,1)
def horner(c,u):
    z=0
    for a in reversed(c): z=z*u+a
    return z
l=Q('2.17980300641848'); u=l+Q(1,10**14)
require(horner(P,l)<0<horner(P,u), 'horner(P,l)<0<horner(P,u)')
require(7*217**6-15*218**4*100**2-28*218**3*100**3+9*217**2*100**4+12*217*100**5+7*100**6>0, '7*217**6-15*218**4*100**2-28*218**3*100**3+9*217**2*100**4+12*217*100**5+7*100**6>0')
# independent rational bisection followed by a uniform error certificate
for _ in range(120):
    m=(l+u)/2
    if horner(P,m)<0: l=m
    else: u=m
den=l.denominator**6
@cache
def key(c):
    require(len(c)==7, 'len(c)==7')
    z=horner(c,l)*den
    require(z.denominator==1, 'z.denominator==1')
    return z.numerator
def combine(c,d,k=1):
    return tuple(a+k*b for a,b in zip(c,d,strict=True))
def scale(c,k):return tuple(k*a for a in c)
def shift(c):return combine((0,)+c[:-1],P[:-1],-c[-1])
@cache
def sign(c):
    if not any(c):return 0
    z=key(c)
    require(abs(z)>den*(u-l)*sum(i*abs(a)*3**(i-1) for i,a in enumerate(c) if i), 'abs(z)>den*(u-l)*sum(i*abs(a)*3**(i-1) for i,a in enumerate(c) if i)')
    return 1 if z>0 else -1
C=[tuple(map(int,row.split())) for row in (root/'lengths.txt').read_text().splitlines()]
T=[list(map(int,row.split())) for row in (root/'T_recovered.txt').read_text().splitlines()]
require(len(C)==69 and all(len(c)==7 for c in C) and len(T)==6 and all(len(row)==19 for row in T), 'len(C)==69 and all(len(c)==7 for c in C) and len(T)==6 and all(len(row)==19 for row in T)')
require(set(it.chain(*T))==set(range(69)), 'set(it.chain(*T))==set(range(69))')
require(sign(C[0])==sign(combine(scale(C[0],7),C[-1],-1))==1, 'sign(C[0])==sign(combine(scale(C[0],7),C[-1],-1))==1')
require(all(sign(combine(b,a,-1))==1 for a,b in zip(C,C[1:])), 'all(sign(combine(b,a,-1))==1 for a,b in zip(C,C[1:]))')
def check_metric(M):
    # Four-term slack error using the largest derivative of any one length.
    unique=set(it.chain(*M))
    require(all(sign(c)==1 for c in unique), 'all(sign(c)==1 for c in unique)')
    error=den*(u-l)*4*max(sum(i*abs(a)*3**(i-1) for i,a in enumerate(c) if i) for c in unique)
    slack_limit=error.numerator//error.denominator+1
    V=[[key(c) for c in row] for row in M]
    tight=0
    for i,j in it.combinations_with_replacement(range(len(M)),2):
        v,w=V[i],V[j]
        diff=[abs(x-y) for x,y in zip(v,w)]
        sums=[x+y for x,y in zip(v,w)]
        a=max(diff); b=min(sums)
        if b-a>slack_limit: continue
        # Only near-extremal indices need coefficient checks.
        require(a<=b+slack_limit, 'detour')
        eq=False
        for q,d in enumerate(diff):
            if d<b-slack_limit:continue
            for z,t in enumerate(sums):
                if t>d+slack_limit:continue
                S=combine(M[i][z],M[j][z])
                D=combine(M[i][q],M[j][q],-1)
                for k in (1,-1):
                    sg=sign(combine(S,D,k))
                    require(sg>=0, 'detour')
                    eq|=sg==0
        tight+=eq
    return tight
def pattern(h):
    L=2*h+1; n=3*L
    e=set(range(2,L,2)); o=set(range(1,L,2)); f=e|{0}
    S=[]; empty=[]
    for i in range(n):
        j=i%L; a=i-j; b=(a+L)%n; c=(a-L)%n
        if j==0: home,after,before,holes=f,o,f,set()
        elif j in e:
            home=(o-{j+1})|{j}; after=before=e
            holes={b+1,c+1}
            if j<2*h: holes|={i+2,b}
        else:
            home=(f-{j+1})|{j}; after=before=o
            holes={c,i+2 if j<2*h-1 else b}
        row={r+z for r,p in [(a,home),(b,after),(c,before)] for z in p}
        require({k for k in row if (k-1)%n in row}=={i}, '{k for k in row if (k-1)%n in row}=={i}')
        require(set(range(n))-row-{(k+1)%n for k in row}==holes, 'set(range(n))-row-{(k+1)%n for k in row}==holes')
        S.append(row);empty.append(holes)
    order=[a+j for block in (sorted(e),sorted(o),[0]) for j in block for a in (0,L,2*L)]
    w=[1]*n; done=set()
    for i in order:
        done.add(i)
        for v in empty[i]:
            require(v not in done, 'v not in done')
            w[v]+=w[i]
    H=h*(h+1)
    require(w==([H*(h+2)+1]+list(it.chain(*[(H+j,j) for j in range(1,h+1)])))*3, 'w==([H*(h+2)+1]+list(it.chain(*[(H+j,j) for j in range(1,h+1)])))*3')
    N=sum(w); s=N//2+1
    require(N==3*(H*(2*h+3)+1)==2*s-1, 'N==3*(H*(2*h+3)+1)==2*s-1')
    require(all(sum(w[i] for i in range(n) if j in S[i])==s for j in range(n)), 'all(sum(w[i] for i in range(n) if j in S[i])==s for j in range(n))')
    require(s*n>=N and (s*N+N-1)//N==s and N//s==1, 's*n>=N and (s*N+N-1)//N==s and N//s==1')
    return S,w
def matrix(h,k):
    L=2*h+1
    tags=[0,1]+[2,3]*(k-1)+[4,5]*(h-k)+[4]
    rows=[]
    for block in range(3):
        for i,t in enumerate(tags):
            row=[C[T[t][6*((b-block)%3)+tag]] for b in range(3) for tag in tags]
            row[block*L+i]=C[T[t][18]]
            rows.append(row)
    return rows
def audit(h):
    S,w=pattern(h)
    if h==2:
        print('h=2 counts only',sum(w),sum(w)//2+1)
        return
    L=2*h+1;n=3*L
    total=[[(0,)*7]*n for _ in range(n)]
    tests=Counter(); marks=set()
    for k in range(2,h+1):
        M=matrix(h,k)
        if h<=9 or k in (2,h):check_metric(M)
        for i,row in enumerate(M):
            for j,c in enumerate(row):total[i][j]=combine(total[i][j],c)
            for j in S[i]:
                outcome=sign(combine(row[j-1],shift(row[j]),-1))
                tests[outcome]+=1
                if outcome<0:
                    require(j%L==2*k and (i,j) not in marks, 'j%L==2*k and (i,j) not in marks')
                    marks.add((i,j))
        if (h,k)==(9,5):
            print('universal test h=9 cut=5 tight unordered row pairs',check_metric(M))
            print('required comparisons by local target [bad,equal,strict]')
            for z in range(L):
                counts=Counter(sign(combine(row[j-1],shift(row[j]),-1)) for i,row in enumerate(M) for j in S[i] if j%L==z)
                print(z,[counts[a] for a in (-1,0,1)])
            require(any(j%L==10 for i,j in marks), 'any(j%L==10 for i,j in marks)')
            d=[r[:] for r in M]; d[0][0]=scale(C[-1],4)
            try:check_metric(d)
            except ValueError as ex:require(str(ex)=='detour', "str(ex)=='detour'")
            else:raise RuntimeError('missed corruption')
    require(marks and tests[-1]==len(marks), 'marks and tests[-1]==len(marks)')
    check_metric(total)
    # Prove a strict rational factor within 2e-8 of the least required ratio
    B=10**8
    A=min(B*key(row[j-1])//key(row[j]) for i,row in enumerate(total) for j in S[i])-1
    require(A>B, 'A>B')
    for i,row in enumerate(total):
        for j in S[i]:
            require(sign(combine(scale(row[j-1],B),row[j],-A))==1, 'sign(combine(scale(row[j-1],B),row[j],-A))==1')
            require(sign(combine(scale(row[j-1],h-1),shift(row[j]),8-h))>=0, 'sign(combine(scale(row[j-1],h-1),shift(row[j]),8-h))>=0')
    require(any(sign(combine(scale(row[j-1],B),row[j],-A-2))<=0 for i,row in enumerate(total) for j in S[i]), 'any(sign(combine(scale(row[j-1],B),row[j],-A-2))<=0 for i,row in enumerate(total) for j in S[i])')
    print('h N s comparisons(-,0,+) strict factor',h,sum(w),sum(w)//2+1,[tests[i] for i in (-1,0,1)],f'{A//B}.{A%B:08}')
if __name__=='__main__':
    for h in (2,3,4,5,7,9,12,16):audit(h)
    print('PASS, including rejecting detour corruption and unmasked cut failures')
