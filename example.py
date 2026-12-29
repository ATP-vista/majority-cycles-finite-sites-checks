"""Read the literal 75 entries, test all four-index detours and exact ballots."""
from pathlib import Path
from itertools import product

def require(test, reason):
    if not test:
        raise ValueError(reason)

base=Path(__file__).resolve().parent
raw=(base/'example.txt').read_text()
U=[list(map(int,s.split())) for s in raw.strip().splitlines()]
require(len(U)==5 and all(len(v)==15 and min(v)>0 for v in U), 'len(U)==5 and all(len(v)==15 and min(v)>0 for v in U)')
rows=[[U[i%5][(j-5*(i//5))%15] for j in range(15)] for i in range(15)]
pop=[25,7,1,8,2]*3
def detours(M):
    worst=[[min(a[b]+c[b]+c[d]-a[d] for b,d in product(range(15),repeat=2)) for c in M] for a in M]
    require(min(map(min,worst))>=0, 'metric')
    return worst
def votes(M,p):
    diff=[[25*v[j-1]-54*v[j] for j in range(15)] for v in M]
    counts=[[sum(p[i] for i in range(a,a+5) if diff[i][j]>0) for j in range(15)] for a in (0,5,10)]
    require(sum(p)==129 and list(map(sum,zip(*counts)))==[65]*15, 'count')
    return diff,counts
def matrix(title,M):
    print(title)
    for row in M:print(' '.join(str(x).rjust(6) for x in row))
worst=detours(rows)
require(all(min(row)==0 for row in worst), 'all(min(row)==0 for row in worst)')
matrix('min three-edge surplus, fixed direct row then intermediate row',worst[:5])
def margin(u,v):
    return min(x+y for x,y in zip(u,v))-max(abs(x-y) for x,y in zip(u,v))
margins=[[margin(u,v) for v in rows] for u in rows[:5]]
require(all(min(row)==0 for row in margins), 'all(min(row)==0 for row in margins)')
matrix('symmetric margins in (4)',margins)
diff,counts=votes(rows,pop)
matrix('25 previous - 54 target',diff[:5])
matrix('support per block',counts)
require(max(map(max,rows))==506 and 65*129==8385 and 65*15==975, 'max(map(max,rows))==506 and 65*129==8385 and 65*15==975')
from fractions import Fraction
print('min ratio, type, target',min((Fraction(rows[i][j-1],rows[i][j]),i,j) for i,j in product(range(15),repeat=2) if diff[i][j]>0))
for test in ['metric','count']:
    M=[row[:] for row in rows]
    if test=='metric':M[0][0]=2000
    else:M[4][4]+=1
    try:
        if test=='metric':detours(M)
        else:votes(M,pop)
    except ValueError as e:
        require(str(e)==test,'unexpected control failure')
        print('correctly rejected',test)
    else:raise RuntimeError('failed control')
print('PASS 50625 directed detours, 225 ballots, 15 strict majorities')
