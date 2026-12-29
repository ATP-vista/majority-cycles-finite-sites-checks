"""Check the ten moves of Supplement S4 using exact integer distances."""
from itertools import combinations, product
from pathlib import Path
import sys

def require(test, reason):
    if not test:
        raise ValueError(reason)

def check(rows, p, q):
    # The last column and the last site row have Python index -1.
    targets = range(10)
    sites = range(-1, 10)
    require(len(rows) == 21 and all(len(r) == 11 for r in rows), 'shape')
    D, distances = rows[:11], rows[11:]
    for i,j in product(sites, repeat=2):
        require(D[i][j] == D[j][i], 'symmetry')
        require(D[i][j] > 0 if i != j else D[i][j] == 0, 'site distance')
        for k in sites:
            require(D[i][j] <= D[i][k] + D[k][j], 'site triangle')
    for i in targets:
        length = (4*D[i][i-1]-1)//5
        require(length > 0, 'pendant length')
        distances.append([length + d for d in D[i]])
    pop = [9*w for w in (1,3,20,7,6,26,1,17,16,32)] + [1]*10
    require(len(pop) == len(distances) and sum(pop) == 1171, 'population')
    votes = []
    for r,u in enumerate(distances):
        require(min(u) > 0, 'voter distance')
        for i,j in combinations(sites, 2):
            require(abs(u[i]-u[j]) <= D[i][j] <= u[i]+u[j], 'row triangle')
        S = {i for i in targets if q*u[i-1] > p*u[i]}
        if r >= 10:
            require(S == {r-10}, 'additional voter')
        require(not any({i+1,i+2} <= S for i in S), 'consecutive triple')
        votes.append(S)
    counts = [sum(w for w,S in zip(pop,votes) if i in S) for i in targets]
    require(counts == [586]*10 and 2*min(counts) > sum(pop), 'majorities')
    marks = {i for S in votes for i in S if {i-3,i-2} <= S}
    require(marks == {8} and any({5,6,8} <= S for S in votes), 'marks')
    for i in targets:
        R = max(u[i] for u,S in zip(distances,votes) if i in S)
        require((p-q)*R < q*D[i-1][i], 'one step')
        require((p-q)*max(D[i]) < (p+q)*R, 'eccentricity')
        if i:
            require(q*D[i-2][i] > (p-q)*D[i-1][i], 'two steps')
    print('voters', sum(pop), 'counts', counts)
    print('marked', sorted(marks), 'length', D[7][8])
    print('PASS site triangles, voter rows, votes and radii at 9/4')

if __name__ == '__main__':
    if sys.argv[1:]:
        raise SystemExit('usage: path.py')
    data = Path(__file__).with_name('path.txt').read_text()
    check([list(map(int,x.split())) for x in data.splitlines()], 9, 4)
