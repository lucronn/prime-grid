# One possible exceptional run in the odd exponent

## Protocol · December 21, 2026

The [lcm bound](gfn_prefix_lcm.md) controls short windows
crossing two or more runs. A window staying inside one run
can encounter a very large prefix gcd throughout its length.
Test whether preserving only part of the dyadic projection,
while still requiring every exact order, confines the remaining
exceptions to one short interval of starting positions.

* For every odd \(3\le H<8192\), test one through four
  zero steps at all strict starts ending before the last bit.
  Use \((T,B,W,W_*)=(10,2,1,1),(12,1,1,3),(12,1,3,3)\)
  whenever \(W_*\mid WH\). Use the integer upper bound
  \(c=\lceil\log_2 W_*\rceil\). Require the two endpoint
  inequalities, the count and the single-run conclusion
  for every failure of the size test. Require failures in
  the panel. These are integer controls with no primality
  assumption. For mixed windows reuse the published packing
  proof and check the two boundary intervals separately.
* For exact orders use the [reduced fields](gfn_transcript_order.md)
  at \((L,d,q)=(2,343,7),(4,71,71)\), \(p=1+(2d)^L\),
  \(W_*=q,\ W=1,q\), with one guaranteed dyadic bit.
  Check up to 32 nonidentity variations per window using
  literal powers. Require order, power and retained projections
  throughout. Look for order changes on removing one necessary
  dyadic bit, dropping the odd gcd or applying the zero-step
  rule to a following one. Require examples losing the full
  dyadic projection. No full-size power or time extrapolation.

## A smaller index inside a run

At a prime on the [physical grid](gfn_shift_four.md), let
\[
 N=p-1=(2^s d)^L=2^T WH,\quad L=2^{23},\quad
 4\le s\le10,\quad T=sL,\quad \ell=\operatorname{bits}(H).
\]
Here d is odd, \(W\mid W_*\mid d^L\), where \(W_*\) takes
the first power of each prime dividing d reaching \(2^{37}\).
Write \(A=\tfrac12\log_2 N,\ w_*=\log_2 W_*\le c=369\)
and \(w=\log_2 W\). Fix an integer margin B and take
\(k=\lfloor T/2\rfloor-B-c-1\ge1\), with \(k\le T\).

Read i bits of H, \(1\le i,\ i+n<\ell\), and suppose the
next n bits are zero. Put
\[
 e=H\mathbin{\rm div}2^{\ell-i},\quad t=v_2(e),\quad
 g=\gcd(e,H),\qquad m=\gcd(N,2^{\max(k,t+1)}W_*g).
\]
Vary the entry over \(x=3^e u^m\) with \(u\ne0\) in the
field, then use \(z_j=x^{2^j}\) through \(j=n\). On the
[full-side event](gfn_transcript_order.md#which-witness-information-is-fixed),
the logarithm b of three in a generator is odd and
\(v_q(b)<v_q(W_*)\) for every odd prime \(q\mid N\).
At such q either \(v_q(e)\ge v_q(H)\), in which case m
contains the whole q-part of N, or \(v_q(m)\) reaches at
least \(\min(v_q(N),1+v_q(be))\). At two, the perturbation
of the logarithm at step j is divisible by
\(2^{\min(T,t+1+j)}\), since the initial difference is
multiplied by \(2^j\). Thus every state has the exact order
of \(3^{2^je}\), is a \(2^je\)-th power and agrees under
the projection to order m. This fixes the projection to
order \(2^k W_*\), potentially only part of the full dyadic
data. The support argument varies the entry even though the
actual chain uses \(u=1\).

## Locating failures of the margin

The positive unread suffix \(H-2^{\ell-i}e\) is divisible
by g and below \(2^{\ell-i-n}\). Also \(2^t g\le e\).
Consequently \(2^{t+n}g^2<H\). If \(t+1\le k\), this gives
\(m\le2^kW_*g<2^{A-B}\). Otherwise \(m\le 2W_* e\)
and \(m\le2^T W_*g\). A failure of
\(\log_2(\sqrt p/m)>B\) therefore requires
\[
      A-B-w_*-1<i<\ell-n-A+B+T+w_* .
\]
The open interval has length below \(2B+2w_*-w+2-n\)
because \(\ell-\log_2 H<1\). At most
\(\max(0,2B+2c+2-n)\) integer starts remain. When
\(W=W_*\), replace \(2c\) by c.

For the leading one \(j=i-t\) of any failing run,
\[
 A-B-w_*-1\le t+\log_2g < \ell-j-n .
\]
Thus \(j<\ell-n-A+B+w_*+1\). This upper limit lies
below the lower limit for i whenever
\(2A-\ell+n>2B+2w_*+2\), true for \(B\le L\) here.
Every failing run spans the same cut, so **at most one
run** can contain any failures. In particular such a run
must have \(t>T-2B-2c-3+n\) zeros already read.

## Windows crossing a one

For a mixed window, keep the full index from the
[packing theorem](gfn_prefix_lcm.md#packing-the-exceptional-windows)
and its cutoff \(a=(18.5-s)L\). At most K marked runs
meet all bad windows. For each marked run \([u,v]\), a
mixed window meeting it either starts before u or starts
inside and passes v. The two start intervals are exactly
\([u-n,u-1]\) and \([v+1-n,v]\) after intersecting with
the applicable start ranges. This charges at most \(2nK\)
positions, including those starting in individually bad
runs. The same bound applies if the marked runs are chosen
from mixed windows alone. There are at most n additional
strict starts reaching the excluded last bit in n steps.

## What the margin buys

Use the [Fourier bound](gfn_prefix_digits.md#proof-by-fourier-completion)
with subgroup index m. The independence argument uses the
order of literal three and the prescribed bits. It needs only
the quadratic sign of the entering state when removing its
monomial factors, which is fixed since m is even. For a
zero-step stream the number of independent regular pair signs is
\(r=n(n+1)-\binom n2=(n^2+3n)/2\). For a chosen subset of
signs, project the full affine set given by the equal-bit laws
onto the chosen coordinates. Expand independent rows of that
projection after substitution of the laws. Each nontrivial
mode still uses a nonempty product of the original independent
factors, with degree bounded by the original sum of degrees.
Exclude zeros of all the original factors as before.

At \(n=2048\), \(r=2{,}100{,}224\) on zero streams.
Without digit observations the sufficient condition is
\(B-r-n-23-4>5000\). This holds at \(B=2{,}120{,}000\)
for all pairs or at \(B=7210\) for up to 128 chosen signs.
At \(B=L-369\) use the original
[digit budgets and clipping condition](gfn_prefix_digits.md#digits-that-can-be-fixed-simultaneously).
Mixed windows that pass the lcm test always have the larger
margin \(L-369\), even when testing just the signs.
For each covered window every compatible regular pattern
has more than \(\sqrt p\) distinct entries, with relative
count error below \(2^{-5000}\).

For each shift add \(2nK\) to the central count and divide by
the lower bound \((39-s)L-369-n\) on the number of windows
ending strictly before the final bit. Use K equal to
45, 48, 45, 49, 54, 61, 59 at shifts four through ten.
The largest fraction occurs at shift ten in each row.

| Data at 2,048 steps | B | Central starts at most | Total at shift ten at most | Fraction outside guarantee at most |
| --- | ---: | ---: | ---: | ---: |
| Digits and all signs | 8,388,239 | 16,775,170 | 17,016,834 | 6.99513% |
| All signs | 2,120,000 | 4,238,692 | 4,480,356 | 1.84175% |
| Up to 128 signs | 7,210 | 13,112 | 254,776 | 0.10474% |

These are worst-case position counts at a fixed prime. They
give no prime-frequency estimate or test of the unique literal
entry. The [quotient certificate](gfn_prefix_lcm.md#one-certificate-for-the-entire-strict-chain)
can cover every strict window with full dyadic data when
its explicit arithmetic checks pass.

## Replay and cost

The [integer and field replay](gfn_prefix_center.py) checked
83,029 zero windows across the three integer panels. All
27 failures lay inside the claimed bounds across 19 choices
of H and parameters, with one run per affected choice. At
cutoff \(a=\lceil17\ell/60\rceil\) the separate mixed replay
found 5,328 bad windows among 103,706. All were covered,
including 1,181 starting in individually bad runs.

Both reduced primes passed trial division and had three
as a generator. All 8,608 field states passed the exact
order, power and projection checks. Of them, 2,208 changed
their full dyadic image. Keeping \(\max(1,t)\) dyadic bits
instead of \(t+1\) lost the correct order on 1,232 states.
Dropping g lost 70. Applying the zero rule at a following
one lost nine. Counts include overlapping windows.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B gfn_prefix_center.py
~~~

The one-thread M4 run used .31 CPU / .43 wall seconds and
16,859,136 bytes peak RSS. No physical power, GPU or cloud
allocation. This gives no candidate rejection, 0% saved and
1.0000× speedup. Retain the [sustained estimate](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
of 113,261.547 T4-years at .500088250031 modeled discovery
and proof odds including screening, retries and independent
replay. A physical check can use any one set bit in the common
cut region to exclude a failing zero run for that exponent.
