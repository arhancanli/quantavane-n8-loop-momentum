Python 3 (standard library only) and a C++17 compiler. Start each program inside this folder, for example
    c++ -O3 -std=c++17 -ffp-contract=off -o family_balls family_balls.cpp && ./run_and_check.sh ./family_balls 0
Every program ends with one line that begins with RESULT and with code 1 if something is open. Options such as -ffast-math must not be used.

exact_checks.py       Theorem 1 at six lists of masses, Propositions 7 and 8, the example of Section 5; exact, about one second
exact_points.py [n]   Conjecture 1(b) at n random rational points of each of six kinds (default 1000), exact; one control
family_balls.cpp      Theorem 4: midpoints and radii in double precision; argument 0 the theorem, 1 and 2 controls; about two minutes
family_margins.cpp    Theorem 4: margins for rounding derived in advance; "1 0.015 0.268 600" and "2 0 0.015 600" are the theorem,
                      a last argument 1 is the control; about one minute
cones.cpp             Theorems 2 and 3, integers only; argument 4, 3+1, 2+2, 2+1+1, 1+1+1+1 or family; a second argument is the control;
                      up to 500 MB of memory
second/line.cpp       Theorem 2, charges on a line, double precision; write the output to line.log for the next program
second/line_zeros.py  the 16 coefficients that line.cpp leaves open are zero, exact integers
second/axes.cpp       Theorem 2, axes 2+2 and 3+1, double precision, zeros by residues
second/axes_space.cpp Theorem 2, axes 2+1+1 and 1+1+1+1, the same
second/family_b0.cpp  Theorem 3, the same; reads second/family_b0.in

The proof of Theorem 4 depends on one of the two programs family_*.cpp, the proofs of Theorems 2 and 3 on cones.cpp or on the programs
in the folder second. No proof depends on exact_points.py.
