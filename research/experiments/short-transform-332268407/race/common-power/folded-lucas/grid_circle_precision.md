# How much of the cyclic grid can a predictor skip?

For the [random wheel](grid_circle_wheel.md), grant the predictor the
entire stride B, certified step q, eight unit choices, every wrap,
and the leading and trailing bits of **all 8,355,585 cyclic coordinates**.
The start A is uniform and the coordinate at position i is
\(r_i=(A+iB)\bmod M\). Think of a common interval of consecutive bit
positions in these coordinates as hidden. The predictor can compare,
combine or learn from all the available values jointly.

With a common **216-bit gap**, even one optimal guess has probability
below **49.532%** of being a prime. A gap of **2,196 bits** gives the
same upper bound for twelve guesses. The coordinates have more than
173 million bits each. With a common million-bit gap, even granting the
exact eight-bit first answer, twelve guesses succeed with probability
below **27.378%**.

There is a corresponding bound for approximating both aggregate
answers, including by nonlinear predictors. Let the prefix and suffix
together contain 96 bits per coordinate. On the draws where the exact
decoder returns a verified prime, the following fractions bound how
often a prediction can fall within the stated number of bit errors.

| Bits supplied exactly | Bits predicted | Errors allowed | Upper bound on fraction within that distance |
|---:|---:|---:|---:|
| 0 | 30 | 5 | 17.528% |
| 0 | 30 | 6 | 77.191% |
| First 8 | 22 | 0 | 0.02573% |
| First 8 | 22 | 3 | 46.15% |

These estimates concern lossy access to the random start. They permit
arbitrary computation on the observations and hold without a noise
model. An algorithm that processes all the bits of A together, even
to produce a short result, can escape the access restriction. The
fixed Mersenne control in the wheel has a prescribed start. Its
hit rates are outside the random-start calculation.

[Interval arithmetic and exhaustive controls](grid_circle_precision.py)

## A bound for progression cells

Fix q, the units, B and all coins independent of A. A prime is sought
at one of the labels \(n_i=n_0(u_g)+Sr_i\) of the wheel. The constants
are
\[
 N=332192810,\quad X=2^N,\quad Y=2^{25},\quad S=120qT,\quad
 L=8355585,\quad SM\le X,\quad 2^{173058949}<M<X/q,
\]
where \(T=\prod_{7\le p\le Y}p\) over primes and
\(q\ge 2^{110730937}\) is prime. The following upper bounds hold at
every such q, irrespective of its discrepancy bound.

Suppose the observable information can be refined to J disjoint
cells of possible starts. Require constant wrap counts on each cell
and let each cell be a contiguous run of an arithmetic progression
of spacing D, which may vary by cell. On the all-failures path the
predictor has a fixed list of at most K proposed indices in the cell.
Such a list covers the event of finding a prime with K attempts when
only a success or failure signal is returned. Additional feedback can
be charged to the arbitrary bits below.

Cells of size below \(2^r\) account for probability at most \(J2^r/M\).
In a cell of size \(l\ge 2^r\), with integer \(r\ge1\), each proposed
label ranges through l consecutive terms of a progression of step
\(R=SD\). Here \(D<M\), so \(R<X\). A nonreduced progression has
no primes in this interval because all labels are at least X. In a
reduced class, use Brun–Titchmarsh on the interval of length lR
starting one integer before the first label. At most
\(2lR/(\varphi(R)\log l)\) terms are prime. Thus if \(R/\varphi(R)\le V\)
throughout the long cells, success has upper bound
\[
                  \frac{J2^r}{M}+\frac{2KV}{r\log2}.                \tag{1}
\]
[Montgomery and Vaughan, The large sieve](https://doi.org/10.1112/S0025579300004708)

For powers of two D, including 1, all prime divisors of R already
divide S. One can take
\[
 V=e^\gamma\log Y\left(1+\frac{0.2}{\log^2 Y}\right)(1+2^{-480})
 <30.885.
\]
For general D take \(Z=2^{28}\). The primes dividing R above Z
number at most \((N+1)/28\), and each costs at most \(1/(Z-1)\)
in the log of the product. Hence a general V is
\[
 e^\gamma\log Z\left(1+\frac{0.2}{\log^2 Z}\right)
 \exp\left(\frac{N+1}{28(Z-1)}\right)<36.149 .
\]
[Dusart, Theorem 6.12](https://arxiv.org/pdf/1002.0442#page=11)

In addition, allow t arbitrary bits of information about A, including
answers to adaptive questions about the complete prime flags. For
each of the \(2^t\) possible hint strings simulate the predictor with
those answers fixed. Pad early stops with zeros. A real success is
a success in at least one such simulation. Thus multiply (1) by
\(2^t\). This argument allows arbitrary dependencies of the hints
on the hidden bits. Conditioning on the answers and treating A as
uniform afterwards would fail.

## Counting cells with missing bits

Let \(b=\lceil\log_2 M\rceil\) and represent each coordinate in b
bits. With H leading and F trailing bits supplied, the common gap
has length \(G=b-H-F\). For a fixed i, as A increases from 0 to
\(M-1\), the coordinate visits the entire period in order with at
most one wrap. There are at most \(2^H-1\) ordinary prefix boundaries
and one wrap. Combining all i gives at most \(1+L2^H\) intervals.
Inside an interval \(r_i=A+\text{constant}\) for each i. The entire
array of trailing bits is determined once \(A\bmod 2^F\) is given.
Consequently
\[
 J\le(1+L2^H)2^F<2^{23+b-G},\qquad
 \Pr(\text{success})\le
 2^t\left(2^{24+r-G}+\frac{2KV}{r\log2}\right).                    \tag{2}
\]

One can even read individual coordinate bits adaptively, provided
every terminal path leaves a common untouched interval of G bits.
Assign each such path one untouched interval, for example the
lowest one. For a fixed interval, refine each path to the complete
observations outside that interval and the wrap counts. A refinement
cell meeting that path stays in it because all the queried bits are
fixed there. Paths assigned different gaps remain disjoint after
refinement. There are fewer than \(2^{28}\) possible gaps since
\(b\le N-110730937<2^{28}\). Charge this factor only to the first
term within parentheses in (2). When simulating a fixed hint string,
drop paths that fail the gap condition. The surviving paths suffice
to cover all actual successes.

For the first two examples in the introduction use \(r=180,2160\)
respectively with \(t=0\). The adaptive-gap versions need 244 and
2,224 untouched bits. The million-bit example uses \(r=999912\)
and \(t=8\). With H plus F equal to 96, take \(G\ge173058853\)
and \(r=173058765\). Nineteen arbitrary hints and one guess then
give an upper bound of 0.269971. Sixteen hints and twelve guesses
give 0.404957.

The same argument covers precomputed leading and trailing bits
of every integer label \(n_i\). In the interval \([X,2X)\), retain
H high bits after the fixed leading one and J low bits. There are
at most \(2^H-1\) high-bit thresholds per i apart from the wrap.
Within a wrap cell the low bits follow from
\(A\bmod 2^{\max(0,J-3)}\), since \(v_2(S)=3\). Substitute
\(F=\max(0,J-3)\) in (2) with \(H+F\le b\).

For a more general observation protocol, reveal all wraps and take
up to 96 additional bits of interval comparisons and complete modular
residues of A or of fixed affine expressions in A. The queries can
depend on earlier answers. In each of at most \(L+1\) wrap intervals,
a transcript leaves one progression in an interval by the Chinese
remainder theorem and linear inequalities. Residue answers are charged
their bit width, and the transcript tree has at most \(2^{96}\)
leaves per wrap interval. Using the general V in (1), even with
sixteen more unrestricted hints and twelve guesses the probability
remains below 0.474.

## From lists to approximate answers

The exact decoder first uses an eight-bit XOR, then a random selector
depending on that XOR, and a 22-bit XOR. Supply independent coins
for the selector for every possible first answer. Once these coins
are fixed, each pair of answers decodes to at most one proposed
position. Given a prediction, every bit string within distance e
of it can therefore be tried by a list of at most
\[
                K=\sum_{j=0}^e\binom{30-t}{j}
\]
indices. Use \(t=0\) for a prediction of both words or \(t=8\)
when the exact first word is supplied. If the exact procedure
certified a prime and the prediction was within e errors, the list
includes a prime. Divide the unconditional list bound (2) by the
[exact procedure's success lower bound](grid_circle_wheel.md#thirty-bits-and-a-final-order-proof)
of 0.51246730. This proves the table, while allowing arbitrary
correlations between bit errors and primality.

## Exhaustive checks

Take \(q=12289,\ T=7,\ S=10322760,\ M=65521,\ X=SM\).
This smaller example uses a prime period and three rows of five
positions. The two units 2 and 3 generate row residues 2, 3 and
6 modulo 7. All labels are in \([X,2X)\) and below \(q^3\).
FLINT tested every label in each row. The replay grouped all
65,521 starts by their observed coordinates and wraps. It checked
that each cell is an unbroken progression and compared its largest
prime count with the Brun–Titchmarsh bound.

For each cell the best single guess uses the most frequent prime
position. The best two guesses maximize the union by enumerating
all 105 pairs. One arbitrary hint with one guess can always attain
the latter value by selecting between the two positions.

| B | Observations beyond wraps | Cells | Best one, starts won | Best two, starts won |
|---:|---|---:|---:|---:|
| 19 | None | 15 | 10,525 | 19,333 |
| 19 | One low bit | 30 | 10,569 | 19,474 |
| 27,241 | One high bit | 30 | 11,177 | 20,314 |
| 27,241 | Two adaptive bits | 60 | 11,360 | 20,663 |
| 27,241 | Each coordinate modulo 13 | 195 | 13,263 | 23,750 |

The adaptive test reads the highest bit of every coordinate, then
the second highest if the first coordinate begins with 1, otherwise
the lowest. Only three cells across these examples are large enough
for the individual prime-probability bound to be below one. The
small examples test the geometry and list calculation. The large
limits use 160-bit interval arithmetic and the stated inequalities.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_circle_precision.py
~~~
