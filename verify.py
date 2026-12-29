from itertools import combinations
import sys
questions = '4567 0123456789 3489 2389 3789 234578 01236789 12345678'
pairs = list(combinations(range(10), 2))

def excluded(rows, p, q):
    N = 396900
    H = -(-N*q*(p+q) // (p-q)**2)
    sites = range(-1, 10)
    U = {(i,j): 0 if i == j else H if 8 in (i,j) else 2*H
         for i in sites for j in sites}
    for S in rows:
        for i in S:
            if i-3 in S and i-2 in S:
                U[i-1,i] = U[i,i-1] = N
    voters = [(S, {i: 2*H for i in S}) for S in pairs + rows]
    for step in range(1, 41):
        for S, u in voters:
            for i in S:
                for j in S:
                    z = q*(u[j] + U[j,i-1])
                    u[i] = min(u[i], (z+p-1)//p)
            for i,j in combinations(S, 2):
                U[i,j] = U[j,i] = min(U[i,j], u[i]+u[j])
        if U[7,8] < N: return step
    return 0

def verify(p, q):
    if not (p > 2*q > 0 and p*p*(p-q)**2 > 2*(p+q)*q**3):
        raise ValueError('three-vote test')
    live, tried, left, last = [[(5,6,8)]], [], [], 0
    for word in questions.split():
        Q = tuple(map(int, word))
        if sorted(set(Q)) != list(Q) or len(Q) % 2 or len(Q) < 4:
            raise ValueError(word)
        need, new, count = len(Q)//2 + 1, [], 0
        for rows in live:
            if any(len(set(S).intersection(Q)) >= need for S in rows):
                new.append(rows)
                continue
            for S in combinations(Q, need):
                if any(i+1 in S and i+2 in S for i in S):
                    continue
                count += 1
                step = excluded(rows+[S], p, q)
                last = max(last, step)
                if not step: new.append(rows+[S])
        if word == '4567' and p == 113 and new != [[(5,6,8), (4,6,7)]]:
            raise ValueError('first question')
        live = new
        tried.append(count)
        left.append(len(live))
    print('tested', tried, 'total', sum(tried))
    print('left  ', left, 'last exclusion pass', last)
    if live: raise SystemExit(f'{len(live)} branches remain at {p}/{q}')
    if (p,q) != (113,50) or tried != [2,45,20,8,6,20,24,32] or (
            left != [1,10,5,3,3,2,2,0] or last != 32):
        raise ValueError('unexpected result')
    print('PASS at 113/50')

if __name__ == '__main__':
    if sys.argv[1:] == ['--control']: verify(9, 4)
    elif len(sys.argv) == 1: verify(113, 50)
    else: raise SystemExit('usage: verify.py [--control]')
