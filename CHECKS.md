# Reproducing the certificate

Use Python 3.11 or newer, GNU C++20 on a 64-bit target with signed 128-bit integers, and GMP including its C++ headers. Assertions must stay enabled. The two programs needed for the proof have no network dependency.

## Required

~~~sh
python -B quartic_fisher_certificate.py
g++ -std=gnu++20 -O3 -Wall -Wextra -Wconversion quartic_exact.cpp -lgmpxx -lgmp -o quartic_exact
./quartic_exact
~~~

The Python program uses fractions. It encloses the gamma ratio by integrating Taylor polynomials, checks both centers, and verifies scalar inequalities from the analysis. It also checks the dyadic slope embedded in the C++ file. The integer sweep uses GMP to construct the coefficients and fixed-width integer arithmetic with explicit outward bounds in the final tests. See Sections 3 and 4 of [the paper](levels.pdf).

The first independent filter leaves 6,642 squares in the field and 6,336 squares in the parameter. The expected final lines are

~~~text
depth total energy-or-range contraction transport subdivided
0 42083712 28278568 0 13795979 9165
1 146640 8492 0 138141 7
2 112 32 1 76 3
3 48 0 20 28 0
No unresolved boxes.
~~~

Require exit status zero as well as the full table. Every subdivision gives 16 children, with the closed faces covered. The 21 boxes accepted by contraction all lie inside the same uniqueness neighborhood. They represent a single solution with positive real part of the field. The other sign follows by evenness.

The release was checked on Linux with GCC 13.3.0 using `-fsanitize=undefined -fsanitize-undefined-trap-on-error`. A second build on Windows with GCC 15.2.0 and `-ftrapv` reproduced the counts before an explicit final `return 0` was added for the optional probe. This is the only source difference in that run.

## Optional cross-checks

~~~sh
python -B quartic_independent.py
g++ -std=gnu++20 -O3 -Wall -Wextra quartic_tape_probe.cpp -lgmpxx -lgmp -o quartic_tape_probe
./quartic_tape_probe
~~~

The optional Python program uses python-flint 0.9.0 with 512-bit precision. It checks the mesh and integer capacities and sums the bivariate moment series in total degree, independently of the recurrences in the principal code. It gives $|Y|\simeq7.39\cdot10^{-16}$ at the first center. At the nonzero center it gives $|G|\simeq4.84\cdot10^{-16}$, $|G_w|\simeq1.16\cdot10^{-15}$ and $|G_{ww}|\simeq2.27824$.

The C++ probe uses the principal program's stored coefficients but a different evaluation. It compares 1,260 accelerated values with full sums of all 301 terms at 420 centers. The largest observed integer $\ell^1$ discrepancy was 13 against a proved radius of 4,096 in modulus. The sample is a diagnostic. The analytic error bound and the full sweep cover the remaining boxes.

Internal AI-assisted review included the endpoint estimates, signs of the weighted identity, both interfaces of the piecewise weight, four-dimensional coverage, error propagation, integer widths, contour deformation, and invertibility in the proof of sharpness. These checks do not substitute for independent human review.
