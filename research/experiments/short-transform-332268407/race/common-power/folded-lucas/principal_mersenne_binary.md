# Can binary arithmetic shrink the shared Lucas calculation?

A binary polynomial GCD recovered the right primes in all six small
controls. For a method that reads the exponent only through binary
matrix powers, the worst-case exact version still requires a combined
matrix dimension of **3,230,021,673,247,929** on the current candidate
list. One dense bit per dimension costs about 404 TB. The bound counts
dimension across queries. Streaming those queries can reduce peak
memory. The result applies to a general decoder of a hidden integer
with the divisibility promise below. A formula exploiting the specific
Lucas sequence remains open.

[Replay](principal_mersenne_binary.py) · [Shared Lucas calculation and sieve](principal_mersenne.md)

## Exact binary test

Given a set of distinct odd prime exponents in a window
\(a\le p\le t\le 2a-2\), write \(M_p=2^p-1\). Define
\(L_0=4,\ L_{i+1}=L_i^2-2\) and
\[
 C=\prod_{i=a-2}^{t-2} L_i.
\]
By the order argument in the shared calculation, \(\gcd(C,M_p)\)
is \(M_p\) on prime labels and 1 on composites. A divisor of an
included trace must be \(1\) or \(-1\bmod 2^a\), which excludes a
proper factor of any label. The Lucas–Lehmer test supplies the converse.

Take any irreducible binary polynomial \(f_p\) of degree p. Its root
has multiplicative order greater than one dividing \(M_p\). Thus
\[
 \gcd\left(X^C+1,\prod_p f_p\right)
   =\prod_{p:\ M_p\mid C}f_p
 \quad\text{over }\mathbf F_2 .
\]
The degree gives the sum of hit exponents and its parity gives hit
parity. For the six batches in the replay, FLINT primality tests and
the integer Lucas GCD agreed with this binary calculation.

## How much can nonlinear processing of matrix powers save?

Allow adaptive queries returning the entire matrix \(B^c\) for a
binary square matrix B, and arbitrary processing of the answers.
The caller knows the labels and is promised
\(\gcd(c,M_p)\in\{1,M_p\}\) for all p. It must decide whether any
label divides c. The cost here is the sum of queried dimensions. The
binary polynomial test gives an upper bound \(D=\sum_p p\) via the
companion matrices of the \(f_p\).

For a matching lower bound take a no-hit input c equal to 1 modulo
all labels. To switch on p only, change c by a multiple of
\[
 E_p=2^{\lceil\log_2 D\rceil}\operatorname{lcm}_{1\le j\le D,\ p\nmid j}
                    (2^j-1).
\]
This is a unit modulo \(M_p\) by the Mersenne GCD identity. It is
zero modulo every other label. A multiplier from 0 to \(M_p-1\)
therefore suffices to turn on p. Choose c at least D to kill the
nilpotent part of every query of dimension at most D.

For each invertible block with irreducible factor of degree j, its
eigenvalue order divides \(2^j-1\). The unipotent part has order
dividing the power of two in \(E_p\). Hence the two inputs produce
identical observations unless some queried irreducible factor has
degree divisible by p. All possible p must be covered along the
no-hit transcript. A degree j divisible by several distinct odd
primes costs at least their product, hence at least their sum.
Adding the costs proves the bound, including adaptive queries.
The same argument works for parity. With error at most \(\epsilon\)
on each input, coupling the two runs with identical random coins
requires coverage probability at least \(1-2\epsilon\) for each p.
The expected dimension on the no-hit input is at least
\((1-2\epsilon)D\). If a query individually exceeds D, charge its
cost for covering every label.

For a test using the actual \(a=7,t=11\) trace product, c has 1,885
bits and GCDs 127 and 1. Switching either answer preserved every bit
above the low 128 and the bottom five. Among all 4,094 monic binary
polynomials of degrees 1 through 11, exactly 558 and 186, respectively,
could distinguish the switches by powering X. Every result agreed
with the irreducible-degree condition. The altered inputs are
artificial integers satisfying the promise.

## Using the binary digits directly

Consider any method in which the answer over the binary field is
a sum of r products of a function of the upper bits and a function
of the lower bits, across one cut. This includes linear state updates
on a stream of digits, with r equal to the intermediate dimension.
Let \(q_p\) be the least prime divisor of \(M_p\). On promised inputs
the minimum ranks for parity and for the indicator of no hits are
\[
  \sum_p(q_p-1)+(\#\{p\}\bmod2),\qquad \prod_p(q_p-1),
\]
provided both sides of the cut contain D free bits.

Indeed, fix every bit outside two adjacent D-bit words. Set those
words to zero in a base integer b. Let s be the low word's offset.
For each vector of digits \(0\le u_p<q_p\) use CRT to choose the
upper word A with \(2^D A\equiv u_p\bmod M_p\). Choose the lower word
B independently with \(B\equiv-v_p-b2^{-s}\bmod M_p\). Both fit since
\(\prod_p M_p<2^D\). The input \(b+2^s(2^D A+B)\) has residue
\(2^s(u_p-v_p)\), giving a hit exactly when the digits agree.
Every nonzero difference is a unit by the least-factor condition.

For each coordinate let J be the all-ones matrix and I the identity.
The no-hit matrix is the tensor product of \(J+I\) over the binary
field. It has rank \(\prod_p(q_p-1)\). The parity matrix is the sum of
tensor products with I at one position and J everywhere else.
Since every \(q_p\) is odd, J projects onto constants along the
zero-sum subspace. The parity matrix acts as identity on components
with exactly one zero-sum coordinate, as parity of the coordinate
count on constants, and as zero elsewhere. These ranks are attainable
by computing equality modulo each \(q_p\) on the two sides of the cut
with the appropriate shift and sign, using the promise. This is an
existence bound allowing even the least factors to be supplied free.

The replay replaced only bits 900 through 935 of the actual trace
product. Direct GCDs on all 8,532,241 entries of the resulting
2,921-square matrix and binary elimination gave ranks **148** and
**2,772**. The sieve guarantees \(q_p\ge10p+1\) for the 7,736,217
remaining labels. Thus even the parity rank is at least
32,300,216,732,479,290, and the no-hit rank exceeds
\(2^{244803735}\). These bounds concern exact linear separation.
They do not bound general nonlinear digit algorithms or methods
specialized to the single known trace product.

The local replay took 0.51 CPU seconds with a peak resident size of
46.3 MB. No large candidate was tested for primality in this replay.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B principal_mersenne_binary.py
~~~
