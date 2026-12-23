# A 25-byte read weighted by the physical labels

One weighted extraction over the entire [dense grid](grid_parallel_pelldiskmiddense.md)
gives a conditional lower estimate of **50.0737%** for selecting a prime
for one proof. It uses the existing aggregate count model, including
the allowance for possible marks on screened composites. The bound
averages over new random weights and holds pointwise for arbitrary
fixed arrangements of each set of counts. The assumptions on the
counts remain unverified.

The weight is a Boolean polynomial of degree at most ten in the 27
bits of the physical label. A product with 2,048 states constructs its
coefficient kernel. The eligibility mask enters only when checking
up to eight proposed labels after the read. At reduced exponent the
weighted pass took 0.0251 CPU seconds compared with 0.0568 for the
216-bit division. The full source still spans all 134,217,728 positions.
Efficient extraction at prize depth remains open.

[Replay](grid_parallel_pelldiskmiddensesimple.py) ·
[Native reduction](grid_parallel_pelldiskmiddensesimple.cpp) ·
[Earlier masked and prefix probes](grid_parallel_pelldiskmiddenseprobe.md)

## The weight and the proposal

Use binary vectors with XOR as addition throughout the weight.
Write \(j=8x+v\), with 24 bits in x and three in v. Draw
independent uniform binary matrices M of size \(24\times3\)
and P of size \(11\times24\). Independently draw a three-output
Boolean cubic h on eleven variables, choosing all coefficients
of squarefree monomials through degree three independently and
uniformly. There are \(1+11+55+165=232\) coefficients per output.
A table of 2,048 bytes holds all evaluations of h.

Set
\[
 u=x+Mv,\qquad g=v+h(Pu).
\]
For each marked label XOR the word \((1,u)\) into bucket g, with
the parity bit at the top. Every input participates. For each bucket
from zero through seven, skip a word with top bit zero. Decode each
other word as
\[
                v=g+h(Pu),\qquad x=u+Mv,\qquad j=8x+v.
\]
Take the first eligible j, or stop without a proposal. A bucket
containing exactly one mark decodes that mark. An odd collision
can yield a false label.

## A finite kernel for the theta product

Let \(w(j)\) be the 200-bit word with that single bucket populated.
For \(H=2^{27}\) use
\[
 K(X)=\sum_{j<H}w(j)X^{H-1-j}.
\]
The [dense product](grid_parallel_pelldiskmiddense.md#one-series-spanning-the-whole-row)
has \(m_j=[z^{b+Dj}]F(z)\) with \(b=(2^q-16)/120,\ D=2^{q-2}\).
Thus the entire answer is one vector coefficient
\[
                [z^{b+D(H-1)}]F(z)K(z^D).
\]
For any fixed bucket its indicator is the product of three Boolean
polynomials of degree at most three. Multiplying by a tag bit bounds
the degree by ten. In particular every bit of the answer is a linear
combination of \([Y^r]\sum_{j<H}m_j(1+Y)^j\) with r of Hamming weight at
most ten. Indeed the coefficient of \(Y^r\) in \((1+Y)^j\) is the
product of the bits of j at the set bits of r, by binary expansion.

For a factored form use states \([s]\) indexed by 11-bit vectors
with \([s][t]=[s+t]\). The coefficient of a state is a pair
\((a,u)\in\mathbf F_2\times\mathbf F_2^{24}\), with multiplication
\((a,u)(b,w)=(ab,aw+bu)\). In particular
\((1,u)(1,w)=(1,u+w)\). With \(e_i\) the bit vectors, form
\[
 T(X)=\prod_{i=0}^{23}
 \left(X^{8\cdot2^i}[0]\,(1,0)+[Pe_i]\,(1,e_i)\right).
\]
Choosing the second term at the set bits of x gives
\(X^{8(2^{24}-1-x)}[Px]\,(1,x)\). For each v multiply T by
\(X^{7-v}[PMv]\,(1,Mv)\), send state s to bucket \(v+h(s)\),
and add the eight results. This is K. Its factorization controls
the number of state indices, while its polynomial degree still
reaches \(H-1\).

## Fixed sets of marks

Let x, f and g now count primes, other eligible marks and marks on
screened composites. Put \(t=x+f+g\). Use zero credit if \(x=0\)
or \(t>15\). The argument for the other cases uses three facts.

**Independent outputs of the cubic.** On any set of at most 15
distinct inputs the values of h are independent and uniform.
If evaluations of all degree-at-most-d polynomials sum to zero on
a nonempty set, the set has at least \(2^{d+1}\) elements. For d
zero the constant term forces even cardinality. Otherwise split
on a coordinate distinguishing two points. Multiply any polynomial
of degree at most \(d-1\) by the indicator of either side to obtain
the claim inductively on both nonempty halves. Thus no nonzero
binary dependence among up to 15 evaluations exists at degree three.

**Projection collisions.** For any fixed nonzero difference of
physical labels, \(x+Mv\) on that difference is zero with probability
at most \(2^{-24}\). Otherwise P sends it to zero with probability
\(2^{-11}\). Charge every repeated projection among the t marks.
When \(t=4\), also charge a zero projection of the XOR of all four
labels if that XOR is nonzero. The total probability charged is at most
\[
             \eta_t=\left({t\choose2}+[t=4]\right)(2^{-24}+2^{-11}).
\]
Outside these events the bucket assignments on the marks are
independent uniform choices conditional on M and P.

**One additional recoverable pattern.** At \(t=4\) the probability
under independent assignments of a triple before a singleton that is
a prime is \(x{8\choose2}/8^4\). The decoder considers the XOR tag
of the triple first. For this pattern the probability mass lost to
an eligible false triple label is at most one quarter of the pattern
mass, in addition to the projection charge. To see this, write
\((x_*,v_*)\) for the XOR of the three physical labels. The proposed
triple label has the form
\[
                  (x_*+M d,\ v_*+d).
\]
Here d is the difference between the proposed and XOR low bits.
If the XOR of all four labels is nonzero, the projected XOR of
the triple differs from the fourth projection by the extra check
above. It differs from any of the three projections by pairwise
distinctness. The extra h evaluation is uniform, so d is uniform
among eight values. For \(d=0\) charge every case. For each fixed
nonzero d, \(Md\) is uniform before imposing any projection checks.
Summing over the seven distinct low-bit values bounds the eligible
fraction by \(1/8+C/2^{27}<1/4\), where \(C=15\,202\,085\).

If the XOR of all four labels is zero, the triple tag equals the
singleton tag. Then d is the XOR of the two bucket numbers. Over
all increasing pairs of buckets each nonzero d occurs four times.
The same bound becomes \(C/(7\cdot2^{24})<1/4\). Both calculations
upper-bound the joint mass of a bad proposal and passing the
projection checks by dropping the latter restriction when averaging
over M. They require no uniformity of M conditional on passing.

## Aggregate probability

Let \(R(r,y,g)\) credit the first eligible singleton among r uniform
buckets of y eligible and g screened marks. Skip even buckets and
screened singletons. Give zero credit after any earlier odd collision.
The boundary values at \(r=0\) or \(y=0\) are zero. The recurrence is
\[
 r^{y+g} R(r,y,g)=
 \sum_{i=0}^y\sum_{k=0}^g {y\choose i}{g\choose k}(r-1)^{y+g-i-k}
 \left([i=1,k=0]+
 [\,2\mid(i+k)\text{ or }(i,k)=(0,1)\,]\,
 R(r-1,y-i,g-k)\right).
\]
That is, the continuation term applies to even sizes and to a
single screened mark. By symmetry of the eligible singleton identity
the lower credit for \(x>0,\ t\le15\) is
\[
 \max\left(0,\ \frac{x}{x+f}R(8,x+f,g)
       +[t=4]\frac{3x{8\choose2}}{4\cdot8^4}-\eta_t\right).
\]

Use the [aggregate assumptions](grid_parallel_pelldiskmiddensereuse.md#conditional-probability-after-reuse)
with \(\ell=110/10^9,\ h=180/10^9,\ \delta=7644/10^{13}\).
For random counts X, F and G as above, assume
\[
 C\ell\le\mu=E[X]\le Ch,\quad E[X(X-1)]\le1.30\mu^2,\quad
 E[F]\le C\delta,\quad E[G]\le806582(h+\delta).
\]
Set \(b=0.08665,\ a=1.30C(\ell+h)b\). The replay verifies exactly
that the credit is at least
\[
             ax-bx(x-1)-0.262f-0.08g
\]
on all 312 cases with \(1\le x\le6,\ 0\le f\le3,\ 0\le g\le12\).
Elsewhere the polynomial is nonpositive since \(a<6b\) and its
x-dependent part is at most one on nonnegative integers.
The lower expectation
\[
 a\mu-1.30b\mu^2-0.262C\delta-0.08\cdot806582(h+\delta)
\]
has equal values at both endpoints and is concave. Its minimum
is greater than 0.5007376263.

## Checks and costs

The replay enumerated all \(8^4\) bucket assignments for each
eligible count from one to four. At \(q=4,8,12\) the 512-label
products gave 185, 151 and 124 marks. The 200-bit read agreed with
the expanded state product in each case. All 512 singletons decoded.

At the full width with \(q=4\) the independent sieve took 0.179024
CPU seconds. Forward division took 0.056764 seconds. The native
weighted read took 0.025124 seconds and agreed with an independent
bit-by-bit projection. The speed ratio on that run was 2.26 for
the readout alone and 1.15 including the sieve. Timings exclude
compilation, I/O, construction of the small weight tables and
verification. The seeded replay tests arithmetic. The probability
calculation uses freshly drawn independent weights.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddensesimple.py
~~~
