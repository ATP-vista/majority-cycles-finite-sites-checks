"""Exact strict vote counts for the uniform averages of Section 5."""
from fractions import Fraction as F
from exact import check, lengths, pattern, Y, D, lo, hi, compact

# Bound the 69 lengths separately, all in units of D^(-6).
def bound(row, upper):
    return sum(c * (hi if (c > 0) == upper else lo)**i * D**(6-i)
               for i, c in enumerate(row))

def election(h):
    L = 2*h+1
    size = 3*L
    H = h*(h+1)
    w = [(h+2)*H+1]+[i//2 if i%2==0 else H+(i+1)//2 for i in range(1,L)]
    w *= 3
    n = sum(w)
    check(n == 3*((2*h+3)*H+1), 'population')
    # Sum all h-1 tables before comparing. The common denominator cancels.
    low, high = ([bound(y, upper) for y in Y] for upper in [False, True])
    A = [[0]*size for _ in w]
    B = [[0]*size for _ in w]
    for s in range(2,h+1):
        for a,b,row in zip(A,B,pattern(h,s),strict=True):
            for j,t in enumerate(row):
                a[j] += low[t]
                b[j] += high[t]
    votes = [0]*size
    required = compact(L)
    prescribed = [0]*size
    for i,(a,b) in enumerate(zip(A,B,strict=True)):
        for j in range(size):
            if j in required[i]:
                prescribed[j] += w[i]
            if h == 26 and j in required[i]:
                check(23*a[j-1] > 50*b[j], 'required comparison at h=26')
            if 23*a[j-1] > 50*b[j]:
                votes[j] += w[i]
            else:
                check(23*b[j-1] <= 50*a[j], ('ambiguous',h,i,j))
    check(set(prescribed) == {(n+1)//2}, 'prescribed totals')
    print(h, size, n, min(votes), max(votes), sum(2*v>n for v in votes))
    if h == 26:
        check((size,n,min(votes),max(votes)) == (159,115833,57917,57917),'witness')
    return min(votes)*2>n

if __name__ == '__main__':
    lengths()
    # 1 - 1/(1+sqrt(2)) = 2 - sqrt(2).
    check(F('1.41421')**2 < 2 < F('1.41422')**2, 'old upper')
    print('Old upper saving between 58.578% and 58.579%')
    for x in [F(21508,10000),F(lo,D),F(hi,D),F(113,50)]:
        print('saving %.6f%%' % float(100*(1-1/x)))
    check(F(50,23)<F(lo,D)<F(hi,D)<F(20,9)<F(113,50)<F(25,11),'factors')
    print('h sites voters least most winning_moves')
    for h in range(3,27):
        if election(h):
            check(h==26, 'earlier success')
            print('First strict majority on every successor move at h =', h)
            break
    else:
        raise ValueError('no example')
