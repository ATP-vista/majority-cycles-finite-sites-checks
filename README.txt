How much must a majority save to stop cycles on a finite list of sites?
Computational supplement

Extract all files into one directory. Use Python 3.10 or later with the
standard library. Tests were run with Python 3.13.5 in ordinary mode and
with -O. No packages, solvers, network access or random inputs are needed.
Each program below has a matching .out file for its successful run.

Section 3 and Supplement S1
    python3 verify.py
The entire input is in the program. Each digit of a question denotes one
move, including any leading zero. Each branch starts from the 45 pairs,
568 and the previous and new answers. The integer bounds are updated in
place, with division rounded upward. Only a strict upper bound below
396900 on the distance between sites 7 and 8 eliminates a tested branch.
Expected output
    tested [2, 45, 20, 8, 6, 20, 24, 32] total 157
    left   [1, 10, 5, 3, 3, 2, 2, 0] last exclusion pass 32
    PASS at 113/50

Deliberate failure
    python3 -O verify.py --control
This runs the same eight questions at 9/4 with the same unit of length.
It must exit with status 1. The two standard output lines are in
control.out. Standard error must say "36 branches remain at 9/4".
An unexcluded branch alone does not guarantee a feasible metric.

Supplement S4
    python3 path.py
The first eleven rows of path.txt give site distances and the last ten
give distances for the voter types. The starting site -1 comes last in
the table. The program adds the ten single voters and checks all triangles
needed for the construction, majorities, marks and radius bounds at 9/4.
The resulting ten moves form an open path. No return move is required.

Sections 4 and 5 and Supplement S2
    python3 example.py
    python3 exact.py
    python3 lower.py
The first program reads example.txt, checks every vote and detour for
the 15-site example and rejects two corruptions. T.txt gives the indices
in Table S1, ordered by home, next and previous block, then the override.
The coefficients of S2 are in lengths.txt, constant term first. The
second program checks the integer signs and the universal case h=9, s=5.
The third uses a separate implementation with rational bisection and
T_recovered.txt. Only the two unused entries shown as dashes differ.
For the universal case, summing the counts outside local target 10 gives
1236 equalities and 252 strict inequalities. Section 5 explains why this
one finite test suffices for every permitted length.

Section 5 and Supplement S2
    python3 savings.py
For each h from 3 to 26 the program sums all h-1 distance tables generated
by exact.py. It resolves every actual ballot from integer interval bounds
and checks majorities on all successor moves, including the last to first.
For h=26 the 159 moves each get 57917 votes out of 115833. A smaller
member of this specific family must fail at least one of these tests.

Supplement S5
    python3 pairs.py
Checks the five-role site and voter inequalities on nine small examples.
Polynomial multiplication uses the quartic relation. Including the cut
or increasing the B,D entry by one must fail. The proof for arbitrary
lengths, including averaging, is in the text.

Additional checks
    python3 controls.py
This checks the root in Theorem 1, the arithmetic for the first question,
the 3489 column, both radii, the agreement of the index tables on used entries, and the rejection of
two damaged paths. It also launches the deliberate failure above under
-O and checks the return code, both counts and the diagnostic.
