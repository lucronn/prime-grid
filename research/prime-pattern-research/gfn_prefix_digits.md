# Digit observations inside the original binary power

## Protocol · December 21, 2026

The [prefix result](gfn_prefix_relation.md) allowed
all signs of differences and sums between consecutive
states. It kept the actual prime, multiplier three,
entry exponent, power status and projections but varied
the incoming residue. Test how much literal integer
information about that residue **and all succeeding
states** can be supplied without gaining any new
regular sign law. Also test whether the restriction
to the first or last 30% of the odd-part chain can
be eased without assuming random bits.

* Permit up to 2,048 consecutive steps with every
  equal-bit law imposed. Ask for all regular sign
  assignments after prescribing up to five million
  state bits in two intervals per state. Include
  a partial top-interval control. Count actual
  permitted representatives when a high interval
  abuts the field boundary. Derive an explicit
  minimum on the support of each such transcript
  and a consequent obstruction to equality tests.
* An initial check of every odd H below 8,192 except
  one and \(H=d^{L-1}\) for odd d from 5 through
  103, \(L=4,8,16\), verified the pairwise gcd
  estimate in 11,411 windows of five odd prefixes.
  Test the stronger bound for every window length
  from three to five. Predict that on the physical
  grid at most 24 runs consisting of a one followed
  by zero or more zeros can violate the proposed
  gcd cutoff on any exponent. Count runs separately
  from positions. Retain the odd end of H as an
  excluded endpoint.
* For a literal arithmetic control take \(B=16d\),
  the first four primes \(p=B^2+1\) with odd d
  from 101 through 399 prime to three. Use \(W=1\).
  Take the longest odd prefix of \(H=d^2\) through
  the middle bit with gcd one. From its literal
  entry fix bit zero, then bit five of the next
  state and bit ten of the third, counting bits
  from zero. Enumerate the permitted entry coset
  and check the predicted local laws, retaining
  every missed pattern. These small fields are
  outside the quantitative guarantee. Check Fourier
  bounds separately on p=17,41,97,257 by direct
  summation. No physical power or device work.

## The comparison at the same prime

Use \(p=1+B^L\) prime on the [physical list](gfn_shift_four.md),
\(L=2^{23},\ 2^{39}<B<2^{40},\ B=2^s d\), d odd,
\(4\le s\le10,\ 3\nmid B\). Put \(F=2^{sL}\),
\(D=d^L,\ W\mid D,\ W<2^{369},\ H=D/W\) and
\(\ell=\operatorname{bits}(H)\). After reading i bits
with \(1\le i<\ell\), use
\[
 e_i=\lfloor H/2^{\ell-i}\rfloor,\qquad
 g_i=\gcd(e_i,H),\qquad G=FWg_i.
\]
A good position has \(g_i<2^{(18.5-s)L}\).
At such a position
\[
             \log_2(\sqrt p/G)>L-369.
\]
Write \(e=e_i\) and append the actual next n bits
\(b_1,\ldots,b_n\), continuing into the plain square
suffix if the steps exist, \(1\le n\le2048\).
With u running over \(\mathbb F_p^*\), put
\[
 x=3^e u^G,\qquad z_0=x,\quad
 z_j=3^{b_j}z_{j-1}^2=3^{c_j}x^{2^j}.
\]
Here \(c_j\) is the integer on the first j appended
bits, \(c_0=0\). Every x is an e-th power because
\(\gcd(e,p-1)\mid G\), and all states have their
actual projections under the power \((p-1)/G\).
This includes all dyadic and W projections. The
incoming value in the search has \(u=1\). The
following comparison varies that entry while using
the actual multiplier at every later step.

For each j prescribe a set \(A_j\) of allowed least
nonnegative representatives of \(z_j\), such as
residues with selected bits matching the actual
value. Write \(\delta_j=|A_j|/p>0\). Keep the signs
of every sum and difference of two distinct states,
away from zeros. Encode a negative sign as one.
The only local laws are
\[
 m_{a+1,b+1}=m_{ab}+p_{ab}+b_{a+1}\pmod2
 \quad\text{when } b_{a+1}=b_{b+1},\quad 0\le a<b<n,
\]
where m and p with two subscripts denote the bits
of the difference and sum. The laws follow by
factoring a difference of squares. The Jacobi symbol
of three is −1 on the grid, even for composites.

**Result.** Under the digit conditions below, every
assignment satisfying the local laws still occurs.
The number of distinct entering residues per assignment
is
\[
      \frac{p}{G2^r}\left(\prod_{j=0}^n\delta_j\right)
      (1+\theta),\quad |\theta|<2^{-5000},
      \qquad r=n(n+1)-\binom{n_0}2-\binom{n_1}2 ,
\]
where \(n_b\) counts appended b bits. This number
exceeds \(\sqrt p\). Thus any extra equality given
by a nonzero polynomial in the entering residue of
degree at most \(\sqrt p\) fails at some matching
entry. This includes coefficients chosen from the
fixed transcript. A nonempty disjunction of such
equalities has the same obstruction if their degrees
sum to at most \(\sqrt p\), by taking the product.

For example, using the recorded states, scalar
operations, additions and m new multiplications, even
a degree \(2^{n+m}\) equality is covered for
\(n+m\le 19.5L\). This tests what can be forced by
the supplied information. A deduction using the
specific entering identity \(x=3^e\) beyond that
information remains outside the result. The number
of matching entries is a count at one prime, with
no prediction of how often different primes occur.

### Digits that can be fixed simultaneously

Write \(b=\operatorname{bits}(p)\) and represent
each state using b bits, allowing initial zeros. If
\(m_j\) distinct bits are specified on state j,
require
\[
              |A_j|\ \ge\ p\,2^{-m_j-1}.
\]
This holds automatically if the top bit is free or
fixed to zero. The lower half of the b-bit words is
fully available. If the top bit is fixed to one,
count the permitted words below p instead. For
example, at \(p=257\) just the high bit equal to
one forces the singleton 256. The width alone cannot
give a lower bound in that case.

Any one of these three budgets suffices.

* At most **5,170,000** bits in total, read as a high
  prefix and low suffix per state. The same bound
  permits normalized high digits
  \(\lfloor2^h z_j/p\rfloor\) and l literal low bits
  with \(m_j=h+l\). The normalized version always
  meets the size condition since the count is at least
  \(\lfloor p/2^{h+l}\rfloor\).
* At most **5,050,000** bits in total, in any two
  contiguous windows per state.
* At most **178,000** bits in total in arbitrary
  positions.

An overlapping prescription can be combined first.
All choices may depend on earlier observed values by
considering a fixed transcript. A more general
sufficient condition below uses the actual masses of
the sets, including clipped high cells.

## Proof by Fourier completion

Let \(L_j\) denote the sum of absolute normalized
additive Fourier coefficients of \(1_{A_j}\) over
\(\mathbb F_p\). The [independence proof](gfn_prefix_relation.md#independence-of-the-remaining-signs)
gives r independent polynomials after removing
redundant differences and known monomial signs.
Its root separation part uses only \(2^{2n+1}<F\)
and the divisibility of the order of three by F.
Every nonempty product has a simple root over the
algebraic closure. Each polynomial comes from
\(3^{c_v-c_a}x^{2^v-2^a}\pm1\) after substituting
\(x=3^e u^G\). All degrees together are at most
\[
             T=n(n+1)2^nG .
\]
The omitted differences introduce no new zeros
by the factorization laws. At \(n\le2048\) the rank
is at most 3,148,800, attained with the two counts
equal at the largest n.

Expand the regular sign indicator by the products of
\((1\pm\chi(f))/2\), correcting exceptional zeros
at the end. Also expand every digit indicator by its
additive Fourier series. An additive frequency vector
\((t_j)\) contributes phase
\[
             P(u)=\sum_{j=0}^n t_j
                    3^{c_j+2^j e}\,u^{2^j G}.
\]
Every nonzero vector gives a nonconstant phase of
degree \(h\le2^nG<p\), since the powers are distinct.
The zero vector and empty character product give
exactly \(p2^{-r}\prod\delta_j\) on all u.

Every other complete sum is bounded by
\(6T\sqrt p\). For a pure multiplicative character
this follows from the Weil bound for a nonsquare
polynomial and for a pure additive character from
\(h<p\). For clarity, for a mixed term write its
character polynomial as a square times a squarefree
part R of degree \(m\ge1\). Removing the square
changes at most T summands. On the smooth curve
\(v^2=R(u)\), the phase P has one pole of order
2h if m is odd, two geometric poles of order h if m
is even. Their orders are prime to p. The standard
Weil bound for an additive character on a curve is
\((2g-2+\sum_{\rm poles}(\operatorname{ord}_{\rm pole}+1))
\sqrt p\), where pole orders here are positive and
\(g=\lfloor(m-1)/2\rfloor\). This gives
\((m+2h-2)\sqrt p\). Subtract the ordinary affine
sum of the phase, of magnitude at most
\((h-1)\sqrt p\), by counting the \(1+\chi(R(u))\)
points over each u. This proves the stated
conservative bound.

The sum of absolute weights of the sign expansion
is one. The Fourier expansions contribute
\(\prod L_j\ge1\). Dropping \(u=0\) and correcting
the zeros adds at most \(T+1\) to the total error,
so the absolute error is below \(8T\sqrt p\prod L_j\).
Each distinct start has G preimages. In particular a
sufficient condition for the result, including its
minimum support, is
\[
 \log_2(\sqrt p/G)-
 r-n-\log_2(n(n+1))-4-
 \sum_j\log_2(L_j/\delta_j)>5000 .
\]

### Fourier cost of an interior window

On a cyclic interval of length q, the absolute
Fourier sum of an interval indicator is at most
\(2+\ln q\). The geometric sum bounds a nonzero
coefficient by \(1/(2\min(k,q-k))\). This also
applies to a progression with invertible step
by changing coordinates. A prescribed high prefix
and low suffix cuts out one such progression modulo p.

A window ending just below bit t, counting from
zero, is an interval restriction modulo \(2^t\).
Expand in that period. Multiply all the window
expansions for the same state before changing the
period. Every resulting pure frequency
\(\exp(2\pi i\alpha x)\) on \(0\le x<p\) has
absolute Fourier sum at most \(3+\ln p\) on
\(\mathbb F_p\). Indeed its coefficient at k is
bounded by one and by \(1/(2d_k)\) when
\(d_k=\operatorname{dist}(p\alpha-k,p\mathbb Z)>0\).
The two closest integers cost at most two in total.
Subsequent pairs at distances at least \(j=1,2,\ldots\)
cost at most \(1/j\) per pair. Thus a state with w
windows costs at most
\[
           L_j\le(3+\ln p)(2+\ln(2^b))^w .
\]
Every factor is below \(2^{28}\), since \(b\le40L\).
These bounds give digit costs of at most
\(\sum m_j+29(n+1)\) for the two ends,
\(\sum m_j+85(n+1)\) for two general windows and
\(29\sum m_j+29(n+1)\) in the fully scattered
case. Using \(\log_2(n(n+1))<23\) in the sufficient
condition gives margins above 7,943, 13,199 and
15,943 bits respectively before the 5,000-bit gate.

## A deterministic bound on the exceptional runs

Group the binary digits of H into a one and all
zeros immediately following it, ignoring the final
one of H. Every position in a run has the same
\(g_i\), since H is odd and a zero doubles e.
For two first positions of runs \(i<j\),
\[
         0<e_j-2^{j-i}e_i<2^{j-i},\qquad
         \gcd(g_i,g_j)\mid(e_j-2^{j-i}e_i).
\]
The positive suffix ends in one. Also \(g_i\)
divides both \(e_i\) and the positive unread suffix
\(H-2^{\ell-i}e_i\), giving \(g_i<2^{\min(i,\ell-i)}\).

Let m be the number of exceptional runs for a
cutoff \(g_i\ge2^a\). Their first positions lie
strictly inside \((a,\ell-a)\). For any k of those
positions \(i_1<\cdots<i_k\),
\[
 2^{ka}\le\prod_{v=1}^k g_{i_v}
 \le\operatorname{lcm}_v(g_{i_v})
    \prod_{u<v}\gcd(g_{i_u},g_{i_v})
 <2^{\ell+\sum_{u<v}(i_v-i_u)}.
\]
The middle inequality holds one prime at a time by
pairing each valuation except the largest with a
largest one. The lcm divides H. Sum the strict gap
bound over consecutive windows of k exceptional
positions. Within a window the gap after position
j has weight \(j(k-j)\), so its total weight in all
windows is at most
\(\sum_{j=1}^{k-1}j(k-j)=\binom{k+1}3\).
Consequently when \(ka>\ell,\ \ell>2a\),
\[
            m< k-1+\binom{k+1}3
                          \frac{\ell-2a}{ka-\ell}.
\]
The same inequality is automatic for \(m<k\).
When \(\ell\le2a\) there are no exceptions.

Take \(a=(18.5-s)L,\ \ell\le(40-s)L\).
The right side increases with \(\ell\) in its
applicable range. The best integer bounds from
\(k=3,4,5\) are

| Shift s | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Exceptional runs at most | 5 | 7 | 8 | 10 | 13 | 18 | 24 |

A single exceptional run could be long. This
argument gives no density statement about the
number of individual prefix positions covered.

## Arithmetic checks and effect on cost

The [checker](gfn_prefix_digits.py) passed 4,245
odd inputs with 23,785 repeated zero steps and
19,525, 15,358 and 11,411 windows at lengths three,
four and five. At the scaled cutoff
\(a=\lceil17\ell/60\rceil\) it saw 232 exceptional
runs, at most two on any input. It checked all
twelve Fourier norms and the two singleton examples
at 17 and 257. For the three prescribed literal
state bits the results at the four reduced primes
were

| d | Entry e | Appended bits | Matching entries | Patterns covered | Minimum multiplicity |
| ---: | ---: | --- | ---: | ---: | ---: |
| 101 | 79 | 10 | 1,294 | 64/64 | 11 |
| 131 | 67 | 00 | 2,136 | 32/32 | 51 |
| 139 | 75 | 01 | 2,321 | 64/64 | 22 |
| 145 | 41 | 00 | 2,576 | 32/32 | 68 |

Every field passed trial division to its square
root. No matching entry had a zero sign. The
comparisons use many entries in each field and
supply no prime-versus-composite yield estimate.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_prefix_digits.py
~~~

The M4 replay used .15 CPU / .16 wall seconds on
one low-priority thread, peak RSS 17,203,200 bytes.
The first gcd control used .07 CPU / .11 wall
seconds, peak RSS 16,449,536 bytes. No target power,
GPU or cloud work. Credited saving 0%, speedup
1.0000×. Retain the [pooled estimate](gfn_sign_pairs.md#pooling-proof)
of 111,472.349 T4-years at roughly 50%, including
screening, retries, proof and independent replay,
with its supply, lift, fault and timing assumptions.
An exact early rejection still needs a property
specific to the literal entering value beyond
the retained projections, edges and digit cells.
