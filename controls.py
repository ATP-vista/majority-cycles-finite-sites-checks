"""Check intermediate arithmetic, a failed proof and damaged inputs."""
import subprocess
import sys
from fractions import Fraction as Q
from pathlib import Path
from path import check

def require(test, reason):
    if not test:
        raise ValueError(reason)

def quartic(x):
    return x*x*(x-1)*(x-2)-2

def data(name):
    text = Path(__file__).with_name(name).read_text()
    return [list(map(int,row.split())) for row in text.splitlines()]

require(quartic(Q('2.293799982029938')) < 0 < quartic(Q('2.293799982029939')), 'quartic')
c, N, H = Q(113,50), 396900, 815000
require(c*c*(c-1)**2 > 2*(c+1), 'three votes')
require((c+1)*N/(c-1)**2 == H, 'radius')
require((c*H+N)/(c**3-1) < 213000, 'first question x')
require((213000+N)/c < 270000, 'first question y')
require(213000+270000 == 483000 < (c-1)*N == 500094, 'contradiction')
print('quartic, three votes, scale and first exclusion OK')
require((Q(9,4)+1)*N/(Q(9,4)-1)**2 == 825552, 'control radius')
from verify import excluded, questions
from itertools import combinations
live = [[(5,6,8)]]
for word in questions.split()[:3]:
    need = len(word)//2 + 1
    Qset = tuple(map(int,word))
    new, carried, trials = [], 0, 0
    for rows in live:
        if any(len(set(row).intersection(Qset)) >= need for row in rows):
            carried += 1
            new.append(rows)
        else:
            for group in combinations(Qset,need):
                if any(i+1 in group and i+2 in group for i in group): continue
                trials += 1
                if not excluded(rows+[group],113,50): new.append(rows+[group])
    if word == '3489':
        require((len(live),carried,trials,len(new)) == (10,5,20,5),word)
        print('3489: 10 enter, 5 unchanged, 20 rejected, 5 leave')
    live = new
print('H at 9/4 = 825552')
T, R = data('T.txt'), data('T_recovered.txt')
require(len(T)==len(R)==6 and all(len(r)==19 for r in T+R), 'shape')
require([(i,j) for i in range(6) for j in range(19) if T[i][j]!=R[i][j]]
        == [(0,0),(1,1)], 'table differences')
print('the two tables agree at all used positions')
for r, reason in [(0, 'symmetry'), (11, 'row triangle')]:
    rows = data('path.txt')
    rows[r][1] = 1000000
    try:
        check(rows, 9, 4)
    except ValueError as exc:
        require(str(exc)==reason, 'unexpected path failure')
        print('REJECT as expected', reason)
    else:
        raise RuntimeError('damaged path accepted')
result = subprocess.run([sys.executable, '-B', '-O', 'verify.py', '--control'],
                        cwd=Path(__file__).resolve().parent, capture_output=True, text=True)
require(result.returncode == 1, 'control exit status')
require(result.stderr.strip() == '36 branches remain at 9/4', 'wrong control failure')
require(result.stdout == Path(__file__).with_name('control.out').read_text(), 'control counts')
print('REJECT as expected under -O, exit 1,', result.stderr.strip())
