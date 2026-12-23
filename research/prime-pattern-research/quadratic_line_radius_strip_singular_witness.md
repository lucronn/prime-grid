# Small cubic witnesses for every pure quadratic-row position

## Protocol · 2026-12-19

Use the [complete row](quadratic_line_radius_strip_singular_budget.md)
at \(n=2^{18},\ B=3^{209590315}\), with positive odd
\(t<2n,\ N=A-Bt^2\). Choose \(A=1\bmod7\).
Test whether all 262,144 positions can pass the sieve
and admit a deterministic cubic trace at a small prime.
Require exactly the same full-width square and product
counts as the [centered certificate](quadratic_line_radius_strip_third.md).

* In increasing order take primes \(q=(1+3b^2)/4\)
  for positive odd \(b\), starting at seven, with
  \(q\le 2^{19}\). After seven choose \(A\bmod q\)
  with \(3A\) nonsquare, minimizing the remaining count
  of uncovered positions. Break ties by the smallest
  nonnegative residue. Cover a position when \(N\)
  is a noncube unit modulo \(q\). Stop at full coverage.
  Verify with an independent cube table. A single
  uncovered position rejects the proposed cover.
* Verify each Jacobi sum against its six unit associates
  and their conjugates. For every witness prime check
  every \(1<N<3^{3a}\) with \(N=1\bmod3^a,\ N=5\bmod8\)
  at \(a=2,3,4\), including the cube residues as negative
  controls. Use trial primality, two trace ladders and
  an independent quadratic-ring power. Test fresh
  \(a=5\) on the first applicable witness per input.
  Stress the centered gap with both signs of planted
  composites through \(a=11\). Reject any disagreement.
  One low-priority local thread, no target powers.

## The entire pure-power row has witnesses

Put \(X=3^{209590328},\ D=3^{69863447},\ H=3^{104795157}\)
and \(B=3H^2\). In the [random complete row](quadratic_line_radius_strip_singular_budget.md)
keep the uniform draw from a fixed class of centers
modulo \(16DP_{19}\) inside
\(B(2n-1)^2+(X/2,X)\), retaining \(A=8\bmod16\)
and \(A=1\bmod D\). At the eight wheel primes below
choose the indicated residues. At every remaining
wheel prime \(q\ge5\) choose the least residue with
\(3A\) nonsquare modulo \(q\).

| \(b\) | Prime \(q\) | \(A\bmod q\) | Newly covered | Uncovered |
| ---: | ---: | ---: | ---: | ---: |
| 3 | 7 | 1 | 224,695 | 37,449 |
| 5 | 19 | 5 | 29,565 | 7,884 |
| 7 | 37 | 8 | 5,968 | 1,916 |
| 9 | 61 | 35 | 1,418 | 498 |
| 13 | 127 | 11 | 371 | 127 |
| 19 | 271 | 28 | 98 | 29 |
| 21 | 331 | 268 | 25 | 4 |
| 23 | 397 | 15 | 4 | 0 |

Every entry has \(3A\) nonsquare. A divisor \(q\mid N\)
would give \(3A=(3Ht)^2\bmod q\), impossible. Thus every
position passes the sieve through \(2^{19}\). At seven
the residues of \(N=1-3t^2\bmod7\) are \(1,2,3,5\).
The first occurs exactly at \(7\mid t\). The others
are noncubes. The [finite enumeration](quadratic_line_radius_strip_singular_witness.py)
uses a histogram of \(Bt^2\bmod q\) on the uncovered
positions, selecting each further residue by testing
the cubic power \((q-1)/3\). An independent check
uses \(3(Ht)^2\) and the complete set of cubes
including zero at each prime. All \(2^{18}\) positions
have a noncube witness. At a decoded \(t\), at most
eight small modular lookups suffice to identify one.

The jump \(8nB/X=2^{21}/3^{13}>1\) gives exactly
\(n\) positive labels. Each satisfies
\[
      X/2<N<A<172411X<D^3,\qquad
      N=1\bmod D,\quad N=5\bmod8 .
\]
The translate of the center progression at each position
is reduced modulo the same \(16DP_{19}\). The pair and
triple sieve proof uses that every gap
\(4B(j-i)(j+i+1)\) has prime factors at most \(2^{19}\),
which holds here too. The composite-mark argument again
has \(f>2^{19}\) for every marked composite \(p f^2\).
Thus under Dirichlet GRH, conditional on computing the
exact parity answers, the [50 plus 18 bound](quadratic_line_radius_strip_singular_budget.md)
is **.500198216063** and the [1,058 unweighted answers](quadratic_line_radius_strip_singular_divisors.md)
give **.500265783465** on this pure-power distribution.
They are separate plans. No extra screen at seven
or debit for multiples of seven is needed.

Since 43 is absent from the table, a separate plan
can prescribe \(A=43^9\bmod43^{10}\) and drop
\(43\mid t\) by the usual two evaluations. The
256,048 retained positions still have witnesses.
The 51-primary-row bound **.506357773254** applies
to that complete screened version with the balanced
decoder. The full-row divisor census counts a different
set of positions.

## A trace with one small scale factor

For any \(a\ge2,\ D=3^a,\ 1<N<D^3\) with \(N=1\bmod D\)
and \(N=5\bmod8\), take a prime \(q=(1+3b^2)/4\)
with \(b\) positive odd and \(N\) a noncube unit modulo
\(q\). Set
\[
   x=q^{-1}-2\bmod N,\qquad
   V_0=2,\quad V_1=x,\quad V_{i+1}=xV_i-V_{i-1}.
\]
Use \(K=(N-1)/(4D)=Dc+r,\ |r|<D/2\).
Then \(N\) is prime exactly when both tests hold:

1. \(V_{(N-1)/3}=-1\bmod N\).
2. \(c=0\) or \(r^2-c\) is negative or a nonsquare.

### Necessity of the first test

In \(\mathbb Z[\omega]\) with \(\omega^2+\omega+1=0\),
put \(\pi=(1+b\sqrt{-3})/2=(1+b)/2+b\omega\).
Its trace is one and norm \(q\). Write \(\alpha=\pi/\bar\pi\).
Then
\[
  \alpha+\alpha^{-1}
      =\frac{(\pi+\bar\pi)^2-2\pi\bar\pi}q=\frac1q-2 .
\]
The recurrence gives \(V_i=\alpha^i+\alpha^{-i}\)
after reduction at every prime away from \(q\).

Since \(q=1\bmod3\) is odd, take a nontrivial cubic
character \(\chi\) modulo \(q\) with values in
\(\{1,\omega,\omega^2\}\) on units, extended by zero.
Let \(\zeta\) be a primitive \(q\)-th root, and put
\[
 G=\sum_u\chi(u)\zeta^u,\qquad
 H_\chi=\sum_u\bar\chi(u)\zeta^u,\qquad
 J=\sum_u\chi(u)\chi(1-u).
\]
All sums run over \(\mathbb F_q\). The identities
\[
         GH_\chi=q,\qquad
         G^2=JH_\chi,\qquad H_\chi^2=\bar J G
\]
follow by collecting terms of each exponent. In the
first product exponent zero contributes \(q-1\)
because \(\chi(-1)=1\). At a nonzero exponent \(s\),
the ratio \(u/(s-u)\) runs through the field except
\(-1\) as \(u\ne s\) varies. Thus the coefficient is
\(-1\), giving the first identity since
\(\sum_{s\ne0}\zeta^s=-1\). In the square, exponent zero
gives \(\sum_u\chi(u)^2=0\). At \(s\ne0\), substitution
\(u=sv\) gives \(\chi(s)^2 J=\bar\chi(s)J\).
Swapping the two characters gives the third identity.

In characteristic zero these identities imply
\(J\bar J=q\). The quotient by the ideal \((J)\)
has \(q\) elements by the determinant of multiplication,
so it is a field. Since \(J\mid\pi\bar\pi\), it divides
\(\pi\) or \(\bar\pi\), and equal norms show they are
associates. The units are \(\pm1,\pm\omega,\pm\omega^2\)
by the elementary norm equation. Consequently
\(J/\bar J=\omega^j\alpha^{\pm1}\) for some \(j\).

Now let \(N\) be prime. Take \(\omega\) of order three
in \(\mathbb F_N\) and \(\zeta\) of order \(q\) in an
extension. The same product identities hold there,
and \(q\ne N\) keeps all denominators invertible.
With \(U=G/H_\chi\) they give \(U^3=J/\bar J\).
Frobenius permutes exponents by multiplication by \(N\),
so \(G^N=\bar\chi(N)G,\ H_\chi^N=\chi(N)H_\chi\). Hence
\[
  \alpha^{\pm(N-1)/3}
     =(J/\bar J)^{(N-1)/3}
     =U^{N-1}=\chi(N) .
\]
Here \(9\mid N-1\) removes the unit rotation. A noncube
gives trace \(-1\), while a cube gives trace two.
The divisibility by nine matters. At \(a=1,N=13,q=127\),
\(13^{42}=107\bmod127\) but \(x=2\bmod13\), so the
prime gives trace two.

### Sufficiency and the centered test

For every prime divisor \(l\mid N\) the norm-one
element \(\alpha\) has order dividing \(l-1\) or
\(l+1\) according as Frobenius fixes \(\omega\) or
exchanges it with \(\omega^2\). The first test forces
\(\alpha^{(N-1)/3}\) to have exact order three since
\(l>3\). Thus \(3^{a+v_3(K)}\) divides the order of
\(\alpha\), and \(l=\pm1\bmod2D\).

The [centered argument](quadratic_line_radius_strip_third.md)
now applies. If composite, write \(N=(2Du+\epsilon)
(2Dv+\epsilon)\) with \(\epsilon=\pm1\) and positive
\(u,v\), using a prime divisor and its complement.
Since \(2K=2Duv+\epsilon(u+v)\) and \(uv\ge u+v-1\),
\((2D-1)(u+v)\le2K+2D<D^2/2+2D\), so \(u+v<D\).
The sum is even. Thus \(r=\epsilon(u+v)/2,\ c=uv>0\)
and the gap \(((u-v)/2)^2\) rejects. Conversely any
such square gap \(w^2=r^2-c,\ c>0\) yields the two
proper factors \(2D(|r|\pm w)+\operatorname{sgn}(r)\).

## Implementation and price

Given \(N\bmod q\), take \(h=-N^{-1}\bmod q\) in
\([1,q-1]\) and use the exact quotient
\(x=(hN+1)/q-2\). For a replay use
\(h'=N^{-1}\bmod q,\ x'=(h'N-1)/q+2\), representing
\(-x\). The final index is even. The two odd steps
from the [trace ladders](quadratic_line_radius_strip_third.md)
now read
\[
     V_{2i+1}=q(V_i+V_{i+1})^2-2,\qquad
     V'_{2i+1}=2-q(V'_{i+1}-V'_i)^2 .
\]
Indeed \(x+2=1/q\) and \(x'-2=-1/q\) modulo \(N\).
The forward path reads the odd \(K\) in binary, doubles
twice and triples \(a-1\) times. The difference path
reads the odd \((N-1)/12\) and doubles twice.
An alternative replay triples first and then uses the
ordinary adjacent product identity on \(K\).

At the target height the bit caps are 221,461,886 for
\(K\) and 332,192,828 for \((N-1)/12\).

| Path | Modular squares | General products | Separate linear operations |
| --- | ---: | ---: | ---: |
| Forward | 512,787,218 | 69,863,446 | 955,710,988 |
| Reverse order | 291,325,334 | 291,325,331 | 512,787,219 |
| Difference | 664,385,656 | 0 | 1,328,771,310 |

One small multiplication counts as one linear operation.
With each linear operation fused, including every scale
through 397, use the provisional 6.6899224 ms per modular
square. Select the cheaper independent replay. Reserve
75 days for center construction, sieve, sampling, decoding,
witness choice, initialization, gap checks, output, retries
and independent verification overhead, plus 1 ms for each
of 15,466,496 or 82,575,074 position visits respectively.

| Product / square | Proof and replay days | Seconds per balanced-plan answer | Seconds per unweighted-plan answer |
| ---: | ---: | ---: | ---: |
| 1 | 90.2289 | 253,599 | 16,235 |
| 1.5 | 99.2623 | 242,121 | 15,498 |
| 2 | 101.9671 | 238,684 | 15,277 |

These are budgets. Timing of small-scale fusion, the
reserve and evaluation of \(R(A,B)\) itself remain open.
The [direct family estimate](quadratic_line_radius_strip_singular_budget.md)
is still 838,160–944,619 modeled T4-years at half odds.

## Reduced checks

The replay verifies the Jacobi products coefficient by
coefficient at all eight primes. On every tested unit
pair it compares the forward, difference, reverse-order
and direct quadratic-ring powers, then the centered
gap against independent primality evidence.

* At \(a=2,3,4\), 921 labels gave 7,134 unit pairs
  and 1,822 prime cases. All 617 cube-prime controls
  gave trace two. The noncube primes included 386 with
  \(3\mid K\). Two composite cases passed the trace alone.
* At fresh \(a=5\), the first applicable witness gave
  7,379 checks on 7,381 arbitrary labels, including
  1,442 primes and 237 primes one modulo seven.
  Two arbitrary labels had no witness from this list.
  Full coverage comes from the prescribed CRT row.
* The 286 planted composite cases
  \((2Du\pm1)(6Du\pm1)\) at odd positive \(u\) gave
  1,442 noncube checks. Seven passed the trace alone,
  including six negative remainders. All failed the
  centered gap. For example \(N=79381=163\cdot487\)
  at \(a=4,\ q=37\) gives \(N^{12}=26\bmod37\),
  trace \(-1\), and \(r=2,c=3\).

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_radius_strip_singular_witness.py
~~~

The cover check and complete replay used .72 M4 CPU
seconds and .81 wall seconds, peak 21,250,048 bytes
RSS. No production powers, GPU, cloud or model fitting.
