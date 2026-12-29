"""Integer-polynomial replay of the five-role metric at the algebraic root."""
from fractions import Fraction as F
from itertools import combinations,product

N=10**15
lo,hi=F(2293799982029938,N),F(2293799982029939,N)
def poly(u):return u*u*(u-1)*(u-2)-2
if not poly(lo)<0<poly(hi):
    raise ValueError('quartic root')
class Number(tuple):
    def __new__(cls,data):
        if isinstance(data,int):data=[data]
        c=list(data)+[0]*4
        for k in range(len(c)-1,3,-1):
            z=c[k]
            c[k-1]+=3*z;c[k-2]-=2*z;c[k-4]+=2*z
        return tuple.__new__(cls,c[:4])
    def __add__(s,t):return Number([u+v for u,v in zip(s,Number(t))])
    __radd__=__add__
    def __neg__(s):return Number([-u for u in s])
    def __sub__(s,t):return s+-Number(t)
    def __mul__(s,t):
        c=[0]*7
        for i,u in enumerate(s):
            for j,v in enumerate(Number(t)):c[i+j]+=u*v
        return Number(c)
    __rmul__=__mul__
    def sign(s):
        if not any(s):return 0
        lb=sum(v*(lo if v>0 else hi)**k for k,v in enumerate(s))
        ub=sum(v*(hi if v>0 else lo)**k for k,v in enumerate(s))
        if lb>0:return 1
        if ub<0:return -1
        raise ValueError('increase precision')
a=Number([0,1]); b=a-1;x=b*b-1;y=a*x;L=1+y
M=[[2*y,x+y,L,L,y*y],[None,None,x+b,x+1,2*y],[None,None,Number(2),b,L],[None,None,None,Number(2),L],[None]*4+[2*y]]
def check(k,q,drop=True,corrupt=False):
    roles=[0,1]+[2,3]*k+[4,0]*q+[4]
    m=len(roles);cut=2+2*k
    def d(i,j):
        if i%m==j%m:return Number(0)
        s,t=sorted([roles[i],roles[j]])
        if corrupt and (s,t)==(1,3):return x+1+1
        return M[s][t]
    for i,j in combinations(range(m),2):
        if d(i,j).sign()<=0:return 'distance'
        for h in range(m):
            if (d(i,h)+d(h,j)-d(i,j)).sign()<0:return 'triangle'
    def row(S,u,den=Number(1)):
        for i,j in product(S,repeat=2):
            if (10*u[i]-3*den).sign()<0 or (2*den-u[i]).sign()<0:return 'range'
            if (u[i]+u[j]-d(i,j)*den).sign()<0:return 'sum'
            if (u[j]+den*d(j,i-1)-a*u[i]).sign()<0:return 'vote'
    J=[0,*range(1,m,2)]
    err=row(J,{i:[y,x,None,Number(1),None][roles[i]] for i in J})
    if err:return err
    for i,j in combinations(range(m),2):
        S={i,j}
        if drop:S.discard(cut)
        if len(S)==2 and (i-j)%m in (1,m-1):
            if (i-j)%m==1:i,j=j,i
            D=d(i,j)
            err=row(S,{i:a*D,j:D},a+1)
        else:
            err=row(S,{t:y if roles[t] in (0,1,4) else Number(1) for t in S})
        if err:return err
    return 'pass'
if __name__=='__main__':
    for k,q in product(range(1,4),repeat=2):
        ans=check(k,q)
        if ans!='pass': raise ValueError((k,q,ans))
        print('PASS k,q',k,q,'m',2*k+2*q+3)
    for name,opts in [('include cut',dict(drop=False)),('increase BD',dict(corrupt=True))]:
        ans=check(2,2,**opts)
        if ans!=('vote' if name=='include cut' else 'sum'): raise ValueError((name,ans))
        print('REJECT as expected',name,ans)
