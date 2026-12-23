# Absorbing field weights into the Euler marker

## Protocol · 2026-12-19

Use the [two independent starts](quadratic_line_radius_strip_singular_homogeneous_iid.md)
of width \(n=2^{22}\) with the same stride. Allow
the relative tag offset to depend on both starts
and the stride, subject to disjoint tags. Test
three ways to simplify the coefficient.

* Try removing the field denominator from a finite
  subproduct of the Euler factors. Check whether
  the necessary binary factor changes the prefix
  through the last sampled label.
* Use Euler's pentagonal identity to derive an
  exact recurrence. Test whether a homogeneous
  recurrence can operate entirely within the
  sampled lists. Require a positive lower bound
  for a genuine prime after an empty prefix, even
  when that prefix covers all but the last slot.
* Try replacing the weighted numerator by sparse
  unary theta series followed by a geometric sum.
  Bound their support on the actual start
  progression, allowing arbitrary coefficients,
  shifts and any integer-valued quadratic.

In the [replay](quadratic_line_radius_strip_singular_cancel_euler.py)
use the field of 256 elements and tags of order 17.
Check direct twisted and binary polynomial division
at \(M=1,2,3,4,6,8,16,32\). Test dyadic heights
7 and 9, then 11 and 13, with \(m=15D\), four
starts, four strides and four slots, including
all ordered pairs of starts and every disjoint
tag offset. Compare divisor parity, the two
numerator bits, the geometric update and direct
pentagonal shifts. Count the influence of
off-grid terms and the length of each empty
prefix. Use exact small primality for the
singleton controls. Test the quadratic support
bound on 1,024 translations with both dyadic
and squarefree odd step factors. Reject any
claimed identity on one discrepancy. Use a
single low-priority thread and small inputs.

## A forced binary factor

Order the two starts by size and remove their
common nonzero field scalar. Write
\[
 F(q)=E(q)^7\frac{1+\beta q^\Delta}{1+\alpha q^M},
 \qquad E(q)=\prod_{l\ge1}(1+q^l),\qquad
 T=\operatorname{ord}(\alpha)=2^{24}+1.
\]
Here \(\beta\ne1\) belongs to the same circle.
In the [independent draw](quadratic_line_radius_strip_singular_homogeneous_iid.md),
\(W=m/24,\ M=Ws,\ \Delta=W d\),
\(s=S/m,\ d=|u_0-u_1|<J=2^{166098000}\).
For \(n=2^{22}\) the top address
\(A_*=(\max_j N_{j,n-1}-7)/24\) is below \(nM\).

The field denominator **does divide a small list
of Euler factors**. For \(16\mid M\) use two copies
at \(TM/16\) and seven at \(TM/8\), both within
the requested prefix. Their product is
\(1+q^{TM}\) by Frobenius. Its quotient by
\(1+\alpha q^M\) is the length-\(T\) geometric sum.
The Euler product with just these factors removed
agrees exactly with \(E^7\) through \(A_*\).
The first \(n\) geometric terms are back.

This behavior is forced in the following model.
Allow **any finite subproduct** of untwisted Euler
factors, including arbitrary multiplicities. Put
\(M=2^v M_o\) with \(M_o\) odd. Among the roots
of \(1+\alpha q^M\) there is one of order \(T M_o\).
Indeed after taking the unique \(2^v\)-th root,
one wants an \(M_o\)-th root of a primitive
\(T\)-th root. Relative to a generator of order
\(T M_o\), lift the required unit exponent modulo
\(T\) to a unit modulo \(T M_o\) by avoiding every
additional prime divisor. Each denominator root
has multiplicity \(2^v\).

At that primitive root an untwisted factor
\(1+q^l\) vanishes only if \(T M_o\mid l\).
Then its multiplicity \(2^{v_2(l)}\) is shared
by every root of unity of order dividing \(T M_o\).
Consequently any absorbing subproduct must contain
the entire factor \(1+q^{TM}\) as a divisor.
Factoring through this forced binary polynomial
always gives the same prefix identity.

### After numerator cancellation

The same argument works for absorption of the
[reduced denominator](quadratic_line_radius_strip_singular_cancel.md)
whenever the primitive root retains its full
multiplicity. To cancel even once requires
\(M_o\mid\Delta\) since \(\beta^T=1\). A repeated
start has a nonzero constant numerator. Thus the
only possible exception has \(d>0\) and the odd
part of \(s\) divides \(d\).

In the exception, all denominator roots have the
same \(\Delta\)-th power. Either none cancel or
every root loses \(2^e\) copies for \(e=v_2(\Delta)<v\),
since \(0<\Delta<M\). In the latter case the
forced binary divisor is
\[
 H=(1+q^{TM_o})^{2^v-2^e},\qquad
 H^{-1}\equiv1+q^{TM_o2^e}\pmod{q^{A_*+1}}.
\]
The removed binary factor thus introduces just
one possible additional translate on the Euler side.

For the independent draw this exception has
probability below \(2^{-166096999}\), even with
adaptive tags. Indeed \(s>2^{166107700}\) by the
[wheel bound](quadratic_line_radius_strip_singular_homogeneous_margin.md).
For fixed \(s\) the chance of a positive difference
divisible by its odd part is at most \(2^{v_2(s)}/s\).
For \(b_0=166097000\) stride bits, the probabilities
of \(v_2(s)=t<b_0\) are \(2^{-t-1}\). The remaining
tail has probability \(2^{-b_0}\). The total is
bounded by \(b_0\,2^{-166107701}+2^{-b_0}\).
The probability bound uses the independent draw
and need not apply to a deliberately constrained
stride. The divisibility statements apply to
the original Euler product before sectioning.

## A recurrence and its missing inputs

The numerator by itself never cancels overlapping
binary coefficients. Its coefficient at \(h\)
before the geometric sum is \(e_h+\beta e_{h-\Delta}\),
where \(e_h=[q^h]E^7\) and negative indices give
zero. Its support is the union of the two binary
supports since \(1,\beta\) are independent over
the binary field.

There is an exact recurrence for the full answer
series. Multiplying by \(E\) gives
\[
       E(q) F(q)=E(q^8)
             \frac{1+\beta q^\Delta}{1+\alpha q^M}.
\]
All exponents on the right are even. At each
sampled upper-arm address \(A_i=(\max_j N_{j,i}-7)/24\)
one has \(A_i\) odd since \(N_{j,i}=-1\bmod16\).
Euler's pentagonal theorem therefore gives
\[
       F_{A_i}=\sum_{t\in\mathbb Z\setminus\{0\}}
                    F_{A_i-t(3t-1)/2}.
\]
Already for \(i=0\) every positive
\(t\le2^{166096399},\ t=1\bmod4\) gives an odd
shift smaller than \(A_0\). These \(2^{166096397}\)
distinct inputs lie outside the common progression,
whose step \(W\) is even. A literal stream of one
bit per such term at 320 GB/s exceeds
\(2^{166096330}\) years. This prices explicit
enumeration only.

### A finite obstruction on the actual prime draw

The sampled numerator values \(b_i\) and sampled
prefix answers \(w_i\) satisfy
\[
 b_i=\left(\frac{\tau(N_{\rm high,i})}2\bmod2\right)
     +\beta\left(\frac{\tau(N_{\rm low,i})}2\bmod2\right),
 \qquad w_i=b_i+\alpha w_{i-1},\qquad w_{-1}=0 .
\]
Neither sequence can be continued exactly from
its first \(t<n\) values by a homogeneous update
that preserves the all-zero state. This covers
input-dependent coefficients in the update.
The explicit injection of a new \(b_i\) above
remains available if one can compute it.

Use the [stride-averaged pair and point bounds](quadratic_line_radius_strip_singular_homogeneous_margin.md)
\(\ell,h,\epsilon,e\) under Dirichlet GRH. At any
specified position in arm zero, subtract joint
prime probabilities with every other position of
that arm. The probability it is the arm's only
prime is at least \(\ell-(n-1)(h^2+\epsilon)\).
Conditional on each stride the second arm is
independent and has probability at least \(1-nh\)
of no primes. Thus with
\[
       a=(1-nh)\big(\ell-(n-1)(h^2+\epsilon)\big)
\]
the chance of this exact singleton and no composite
marks anywhere is at least \(a-2ne>4.14\cdot10^{-9}\).
This holds for either arm. A repeated start cannot
produce such a singleton.

Sum the disjoint prime events before charging
composite marks just once. A clean single prime
after \(t\) empty positions in both arms has
probability at least \(2(n-t)a-2ne\). A second
bound subtracts \(2th\) from the [one-or-two
floor](quadratic_line_radius_strip_singular_homogeneous_iid.md).
Both events require a nonzero final word under
every legal choice of the two tag intervals.

| Initial zero pairs \(t\) | Lower bound for zero prefix and nonzero answer |
| ---: | ---: |
| 150,000 | .502000651158 |
| 2,097,152 | .107753840850 |
| 4,194,303 | .000000029832 |

These are joint probabilities for the full draw,
including genuine prime discovery opportunities.
An algorithm using a different state or additional
input at each step can evade this recurrence test.

## How sparse can the final theta expression be?

Consider replacing all or part of the calculation
by a list of unary theta supports. Each support can
be any subset of the values of one nonconstant
integer-valued quadratic on the integers. Allow
arbitrary weights and translations. Fix the stride,
signed start difference, tag offset and section level
when choosing the list. Allow the common translation
of the starts to select the offset and level after
seeing the entire draw. The supports themselves
must be fixed for each such choice. Permit either
the original geometric denominator or its reduction
by the binomial gcd, including no denominator.

**Even \(2^{83048900}\) such supports per choice
give probability below \(2^{-21}\) of a nonzero
answer on the actual independent draw.** The
required word has probability at least .542212891676
of being nonzero under Dirichlet GRH. This rules out
an exact expression in this model even if only
the final coefficients are requested. Products
of two independent unary series, such as the
existing binary norm marker, can exceed the support
bound. A representation chosen using further
information about the common translation can
also avoid the bound.

### Counting quadratic supports on translated addresses

At fixed signed difference the larger start index
varies over a subinterval of \([0,J)\). Its final
address varies as \(a_0+V u\) where \(V=W\), or
the quotient of \(W\) by the common section scale.
Thus \(V\) is a power of two times a squarefree
product of wheel primes at least five. That odd
part is below \(J\).

One quadratic meets at most \(16\sqrt J\) of these
addresses. Double the equation to clear halves
and divide by the gcd of its leading coefficient,
linear coefficient and \(2V\). Unless that gcd
also divides the constant term there are no
solutions. Otherwise write the reduced equation
\[
      a t^2+b t+c=L u,\qquad L=2^e P',
      \qquad (a,b,L)=1,\qquad a\ne0 .
\]
The real restriction \(0\le u<J\) gives at most
two intervals for \(t\) of total length at most
\(2\sqrt{LJ/|a|}\), by completing the square.
There are at most two root classes modulo each
odd prime of \(P'\). At two, odd \(b\) gives
simple roots and unique lifts. For even \(b\)
and \(e>0\), \(a\) is odd. Complete the square
to \((at+b/2)^2=(b/2)^2-ac\bmod 2^e\). A zero
right side forces the square root to vanish
modulo \(2^{\lceil e/2\rceil}\). For valuation
\(2f<e\), strip \(2^f\) from the root and use
at most four odd square roots modulo \(2^{e-2f}\).
Thus four classes modulo \(2^{\lceil e/2\rceil}\)
always suffice.

Combine the local classes. Each resulting class
has spacing \(2^{\lceil e/2\rceil}P'\), so the
total number of hits is bounded by
\[
       4\cdot2^{\omega(P')}
           \left(2+2\sqrt{J/P'}\right)\le16\sqrt J .
\]
Here \(2^{\omega(P')}\le\sqrt{P'}\) and \(P'<J\).
The scale \(\sqrt J\) is attained by \(Vt^2\)
at offset zero.

There are fewer than \(2J\) signed differences,
at most \(2^{24}\) relative tags other than one,
and fewer than \(2^{27}\) choices among all common
dyadic depths and the full wheel section. The
reduced denominator's inverse is the gcd binomial
times the original geometric series. At the requested
precision this adds at most \(2n=2^{23}\) translates
for power series with nonnegative exponents.
Divide this union count by \(J^2\) ordered draws.
For \(K\) supports the probability is at most
\[
          2^{1+24+27+23+4} K/\sqrt J,
\]
with strict slack from the number of differences.
This is the stated bound. The support estimate
itself uses no prime distribution hypothesis.

## Replay and cost

The 512 polynomial divisions agreed, including
310 absorptions. The miniature field used the
order-17 circle with four slots per arm and
relative offsets 4 through 13. The draws used
\(C=8m+D(2D^{-1}\bmod15)-1,\ S=sm,\ s=17,\ldots,20\),
and \(u_0,u_1=0,\ldots,3\).

| Heights | Ordered draws | Prefix checks | Errors dropping off-grid terms | Clean terminal singletons |
| --- | ---: | ---: | ---: | ---: |
| 7, 9 | 128 | 5,120 | 71 of 128 | 8 |
| 11, 13 | 128 | 5,120 | 88 of 128 | 2 |

All combined prefixes passed. Among 640 quadratic
tests the largest support intersection was 52.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_cancel_euler.py
~~~

The M4 used .29 CPU seconds, .38 wall seconds
and 33,996,800 bytes peak RSS. No production
powers, cloud, GPU or training. The exact
recurrence gives no measured improvement on
the [two-start budget](quadratic_line_radius_strip_singular_homogeneous_iid.md)
of 15,660,524–17,730,512 seconds after visits,
the reserve and 84.69–108.65 modeled T4-days
for proof and independent replay. A method that
computes a full binary theta contraction directly
at the realized translation remains open.
