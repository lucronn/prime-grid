# Can the grid carry one polynomial for many tests?

All 6,553,600 radices separate at their first nonzero carry, after
five or six binary squares. Even allowing the source and destination
to be at different positive exponents, no two radices can use
identical bounded digits in the pre-wrap range proved below once
their first carry has occurred.

For later steps, a shared polynomial can occasionally serve multiple
cells. A common input and common output with a genuine carry correction
can serve at most **two cells per bit value**. The following bounds
use a run of 60,390,635 one bits in at least 876,760 of any 3,078,115
screened candidates. The latter count is a necessary test count under
the [independent density model](grid_affine_word_twist.md).

| How the shared groups can change | Minimum charged transform pairs over those one bits | Device-years at 320 GB/s |
|---|---:|---:|
| Split without merging | 26,474,043,941,020 | 1,055.59 |
| Free regrouping at every bit | 25,651,567,165 | 1.0228 |

Each pair here is the whole [six-channel forward and inverse update](grid_affine_word_twist_square.md)
charged at \(32\cdot6m\) bytes once per distinct literal input polynomial
per aligned bit position. The table rounds down. The model charges
the same traffic for all updates, including sparse polynomials. It gives
the initial states for the chosen interval free and excludes the rest
of the exponent. Reuse between different bit positions, faster sparse
updates, cyclic digit rotations, altered addition chains, early rejection
and different representations require separate accounting. The zero
tail and scalar unit rotations are treated at the end.

[Reproducible checks](grid_affine_word_twist_radix.py) ·
[Candidate grid](grid_affine_word_twist.md) ·
[Base-three criterion](grid_affine_word_twist_proof.md)

## First carry and the pre-wrap interval

Use \(m=2^{21},k=54,w=2^k z,\alpha=1+iw^m,N=|\alpha|^2,R=|w|\).
The digit polynomial \(D\in\mathbb Z[i][X]\) has degree less than m
and each digit has magnitude at most \(3R/4<2^{79}\). Here \(R>2^{79}\).
Write e for the current binary prefix of the exponent \((N-1)/(4m)\).
For \(e\le104796330\), interval logs at the smallest radix give
\(3^e<R^m/8\). Since
\[
 |D(w)|\le(3R/4)(R^m-1)/(R-1),
\]
congruence to \(3^e\) modulo \(\alpha\) forces literal equality.
The nearest-quotient carry leaves \(3^e\) in one digit for \(e\le49\)
because \(3^{49}<R/2\). Since \(3^{50}>R\), the first carry occurs
at the first prefix in \([50,99]\), on square five or six.

Suppose two distinct radices w and v use the same polynomial D at
prefixes e and f in this interval after the first carry. Reducing
modulo \(2^{54}\) gives \(3^e=3^f\bmod 2^{54}\). The order of three
there is \(2^{52}\), by the dyadic valuation of \(3^{2^j}-1\), hence
\(e=f\). The polynomial \(D-3^e\) has the two distinct roots w and v,
so its constant term is a multiple of \(wv\), hence of \(2^{108}\).
This would require the centered residue of \(3^e\bmod2^{108}\)
to have magnitude less than \(2^{79}\). A single unsigned 128-bit
recurrence found **zero** such e from 50 through 106,000,000.
The upper endpoint also covers every e with \(3^e<R^m\) at every radix.

The replay carried all 50 first exponents at 128 distinct production
radices using 16-digit vectors. All 6,400 results were distinct and
evaluated exactly to the intended integers.

## A nonzero correction has capacity two

Let \(\zeta\) be a primitive \(4m\)-th root with \(\zeta^m=i\).
In \(\mathbb Z[\zeta]=\mathbb Z[i][X]/(X^m-i)\), the ideal
\(I_w=(\zeta-w)\) has quotient \(\mathbb Z[i]/(\alpha)\), so has
norm N. For distinct w and v the sum \(I_w+I_v\) has quotient
\(\mathbb Z[i]/(\alpha,w-v)\). Since two is a unit modulo \(\alpha\),
this quotient has size at most
\[
     |(w-v)/2^k|^2=|z-z'|^2<2^{53}.
\]
The final inequality follows from \(|z|^2<2^{51}\).
For any three labels the intersection of the corresponding ideals
has norm at least \(2^{3(158m-1)-159}\). Indeed \(N>2^{158m-1}\)
and, prime by prime, the maximum of three valuations is at least their
sum less their three pairwise minima.

At bit b the folded polynomial before carrying is
\(F=3^b D^2\bmod(X^m-i)\). For a valid output E the correction
\(G=F-E\) vanishes modulo \(I_w\). If \(G\ne0\), the absolute field
norm of \(G(\zeta)\) is a positive integer. Each embedding bounds
D and E by \(m2^{79}=2^{100}\), hence G by \(2^{202}\). The norm
is less than \(2^{404m}\), too small for three labels. Moreover,
if F is itself a bounded output for any one label, every embedding
bounds G by \(2^{101}\). Its norm is then below \(2^{202m}\), too
small even for two labels. These inequalities allow nonprimitive
Gaussian moduli, shared factors and arbitrary admissible digit choices.

## When must a correction occur?

A state is nonzero, because three is a unit at every label.
For a folded polynomial D the mean of \(|D(\zeta)|^2\) over the m
embeddings fixing i equals its coefficient energy \(\sum_j|D_j|^2\).
Thus the root mean square is at least one and below \(2^{90}\) for
any admissible state. With no correction on a one bit, the next
root mean square is at least three times the square of the current
one by the mean-square inequality. Six consecutive exact updates
would give at least \(3^{63}>2^{90}\).

For any particular common starting polynomial, consider the first
nonzero correction at each label over six one bits. Let j be the
earliest such step. All labels have the same folded F up to that step.
A nonzero correction forces some coefficient of F to exceed \(2^{76}\)
in magnitude. Otherwise all coefficients of \(G=F-E\) have magnitude
at most \(7R/8\). This gives \(|G(w)|<|\alpha|\), hence \(G(w)=0\),
and repeated reduction modulo w forces every coefficient to vanish.
Any label still exact at j therefore has root mean square above
\(2^{76}\) and must correct at \(j+1\). So only **two adjacent times**
can occur. If both occur, the earlier correction has capacity one
per output because F was admissible for the later label. At the later
time capacity is two. If only one time occurs its capacity is two.

For a direct check, the common constant \(11\cdot2^{35}\) corrected
at the first one bit for 109 of the 128 sample radices. The other
19 corrected at the second. The replay verifies the ordinary integer
value after each step.

## The common block of one bits

Write \(T=km,\ P=|z|^2,\ d=\operatorname{Im}(z^m)\). Then
\[
 (N-1)/(4m)=2^{T-22}\big(2^{T-1}P^m-d\big).
\]
Using the largest arm norms gives \(|d|<2^{52855572}\). For \(d>0\)
subtraction forces all bits numbered 52,855,572 through \(T-2\)
inside the parentheses to be one, a run of \(H=60,390,635\).

To certify the sign for a product of arms a and b, compute
\((a/|a|)^m\) and \((b/|b|)^m\) with 192-bit interval arithmetic.
Round their coordinates after multiplying by \(2^{30}\), checking
that the intervals each give a unique rounded integer. The imaginary
part of the integer product differs from the scaled exact value by
less than \(2^{32}\), by the four coordinate errors of at most half.
The smallest observed absolute integer was 291,124,335,402.
The raw grid split evenly. The 42-bit survival mask contained
2,200,190 positive and 2,201,355 negative cells.

Using the optimistic per-test probability ceiling
\(p=e^\gamma 42\log(2)/(10^8\log(10))\), independence requires
at least \(\lceil\log(1/2)/\log(1-p)\rceil=3,078,115\) tests at 50%.
Thus **any** set of this size contains at least \(L=876,760\)
positive cells. The incidence bounds below use just those L cells.

## Counting groups even when membership changes freely

For groups that can split but never merge, every group after the
first six updates has at most two members, by its first nonzero
correction. This gives \(\lceil L/2\rceil(H-6)\) charges.

For freely changing groups let \(s_t\) be the number of distinct
input polynomials at step t among these L labels. Put
\(B=\sqrt{L/3}\) and \(u_t=\max(0,s_t-B)\). From a fixed input D
at t, every label's first correction has one of the two times above.
For each time the folded input is determined by D. Counting possible
outputs with capacities one and two gives, for \(t\le H-6\),
\[
       L\ \le\ s_t\left(3B+2\sum_{r=1}^6 u_{t+r}\right).
\]
If \(s_t<B\), at least one of the next six counts exceeds B.
Moreover, summing \(L/s_t-3B\) over such low positions uses each
excess \(u_t\) at most 12 times including the coefficient two.
The total \(\sum_t s_t\) therefore pays at least B for each high
position and at least
\[
    s_t+\frac{L/s_t-3B}{12}\ \ge\ 2\sqrt{L/12}-B/4=3B/4
\]
for each low position in the first \(H-6\) steps. Every complete
seven-position block contains a high position. The lower bound is
\(\lfloor(H-6)/7\rfloor\,11B/2\), giving the second row above.

## The zero tail and four free scalar orientations

The common trailing block has \(T-22=113,246,186\) zero bits.
A state consisting of a single Gaussian unit digit is a monomial
\(\zeta^a\). If even one zero square remains, its final exponent
would be even, whereas the [prescribed target](grid_affine_word_twist_proof.md)
has odd exponent. They cannot agree because w has order \(4m\)
modulo \(\alpha\). Such a state permits immediate rejection.

For n labels staying nonmonomial at all inputs in this block the
initial energy is at least two. Eight correction-free zero steps
would give root mean square at least \(2^{128}\). Repeat the previous
count with eight steps and \(B=\sqrt{n/3}\). Charging each excess
at most 16 times gives at least
\[
   (T-22-8)\left(\frac{\sqrt n}{2}-\frac{3B}{16}\right)
\]
pairs, even without counting the mandatory high positions separately.
For all 3,078,115 labels this alone gives 3.1034 modeled device-years.

Suppose multiplication by any of \(1,i,-1,-i\) is free when sharing
an input polynomial. Squaring transports the scalar to its square.
After dividing out the transported scalar, each target class supplies
four possible outputs for a fixed symbolic input. Both first-correction
capacities increase by at most four and the incidence bounds above
use \(L/4\) and \(n/4\). Thus the regrouping lower bounds halve.
Even if only one tenth of the tests stay nonmonomial throughout the
zero tail, the two disjoint intervals together still give **1.0021
modeled device-years** with free scalar units. This conditional estimate
does not assume a frequency for early monomial rejections.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_affine_word_twist_radix.py
~~~
