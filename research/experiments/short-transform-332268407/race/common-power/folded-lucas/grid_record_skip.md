# Skipping intervals in the shared divisor scan

The [signed divisor scan](grid_record_character.md#one-sweep-without-supplied-factors)
visits possible divisors up to \(\lfloor\sqrt{1+BP^2}\rfloor\).
For each residue modulo \(P\), a modular minimum can instead reject
a whole interval of quotients. In the same 60-label control, the
first minimum kept **6,689 of 2,097,210 rows** for further positive
quotient tests. All 316 divisor pairs agreed with independent
factorizations. The 316 include pairs from quotient zero, handled
separately.

For the [linear grid](grid_record_linear.md), the resulting upper
bound drops from scanning about \(P\sqrt B\) positions to
\(O(P\log P)\) arithmetic operations on \(O(\log P)\)-bit integers.
It still requires an outer pass through **\(2^{136279841}-2\)**
residues. This is infeasible at prize size.
[Replay](grid_record_skip.py)

## A line of possible complementary divisors

Take an odd prime \(P>3\) and \(1\le b\le B<P\). Write
\(N_b=1+bP^2\). The control selects \(b=4\bmod6\), so \(N_b=2\bmod3\)
and is never square. It computes the full integer count
\[
 -36\sum_{d\mid N_b}\chi_3(d)d^2
        =-36\sum_{\substack{de=N_b\\d<e}}\chi_3(d)(d^2-e^2),
\]
with \(\chi_3\) the nontrivial character modulo three. The same
pair enumeration works for a narrower list by testing membership
before accumulating each contribution.

Write \(d=aP+r\) with \(1\le r<P\). For this row compute once
\[
 u=r^{-1}\bmod P,\qquad c=(ru-1)/P,\qquad w_0=-cu\bmod P.
\]
Since \(de=1\bmod P^2\), the complementary divisor has the form
\(e=u+wP\), where
\[
                     w=w_0-au^2\bmod P.                        \tag{1}
\]
The choice \(a=0\) allows \(e>P^2\). In this case take all
\(b=b_0+kr\) in range, where
\(b_0=(c+rw_0)/P\) and \(0\le b_0<r\). Then \(e=N_b/r\)
is exact. In particular \(r=1\) gives \(b_0=0\), so the first
positive label here is one.

For \(a\ge1\), \(d<e\) requires \(a\le\lfloor\sqrt B\rfloor\).
Also \(e<P^2\) since \(d>P\) and \(B<P\). Thus (1) fixes \(w\)
in \([0,P)\), and
\[
                   aw<b=\frac{de-1}{P^2}<(a+1)(w+1).          \tag{2}
\]
In particular \(w<B\). Take the minimum of (1) over
\(1\le a\le\lfloor\sqrt B\rfloor\) to test that whole row.

## A Euclidean minimum with one branch

For \(0\le v,m<M\) consider the least of \((v+im)\bmod M\),
\(0\le i<n\). If \(2m>M\), reverse the list by replacing
\((v,m)\) with \(((v+(n-1)m)\bmod M,M-m)\). Now \(m\le M/2\).
A minimum occurs at the first entry or immediately after
crossing a multiple of \(M\). Put
\[
                       K=\lfloor(v+(n-1)m)/M\rfloor .
\]
If \(K=0\), return \(v\). Otherwise the first index after crossing
\(kM\) is \(\lceil(kM-v)/m\rceil\), with remainder
\((v-kM)\bmod m\). Hence the answer is the smaller of \(v\) and
the minimum of
\[
           ((v-M)+i(-M))\bmod m,\qquad 0\le i<K .
\]
The new modulus is at most half the previous one. This takes
\(O(\log M)\) arithmetic operations and can use a loop with a
running minimum. In the control, the first pass batches this test
and the reciprocal calculation for many rows at once.

## Splitting only productive intervals

For each retained row group the positive quotients in
\(A\le a<2A\) with \(A=1,2,4,\ldots\), clipping at the divisor
endpoint. Take the minimum \(w_*\) of (1) on the current interval.
If \(Aw_*\ge B\), discard it by (2). Otherwise the unique
position of this minimum is
\[
                      a_*=(w_0-w_*)r^2\bmod P .
\]
Indeed the inverse of the slope \(-u^2\bmod P\) is \(-r^2\), and
all positions are less than \(P\). Emit the pair and recurse on
the parts strictly before and after the position. The test keeps
the original \(A\) on both parts. Check \(d<e\), \(b\le B\) and
the selected labels on each emitted pair.

Each productive interval generates at most two additional minima.
More importantly, even a rejected pair emitted by this process
has a small multiplier. By \(Aw_*<B\) and (2),
\[
                 b<2A(B/A+1)\le4B .
\]
Every emitted pair, including quotient zero, has a distinct
\((b,d)\) because \(d\) fixes \(a,r\) and \(b\) then fixes \(e\).
Thus the total \(H\) emitted is bounded by
\[
                        H\le\sum_{b\le4B}\tau(1+bP^2).
\]
Likewise for each row passing the initial minimum test, choose one
minimizing quotient. By (2) that pair has
\(b<(\sqrt B+1)B\le 2B^{3/2}\), even if it exceeds the target
range. The same argument bounds the number \(R\) of retained rows
by the divisor sum up to \(2B^{3/2}\). There are therefore at most
\(O(P+R\log B+H)\) minimum calls and other row visits.

## Applying the bounds

For \(B=2^{59633129}(3(2^{26}-1)+2)<2^{59633157}\) and
\(P=2^{136279841}-1\), every integer in either divisor sum is
below \(2^{2^{29}}\). For any integer \(N\) in these sums,
\[
             \tau(N)\le 2^{29\cdot82025} N^{1/20}.
\]
There are 82,025 primes below \(2^{20}\), each allowing at most
\(2^{29}\) exponent choices. For every prime \(q\ge2^{20}\)
and \(q^\nu\parallel N\), \(1+\nu\le2^\nu\le q^{\nu/20}\).

| Quantity | Multiplier below | Upper bound |
|---|---:|---:|
| Retained rows \(R\) | \(2^{89449737}\) | \(2^{109928933}\) |
| Pairs emitted \(H\) | \(2^{59633159}\) | \(2^{78621527}\) |

These estimates give \(R\log_2 B+H<P\). A reciprocal, one
Euclidean minimum and the other work in a row cost at most
\(O(\log P)\) arithmetic operations per visit. The calculation can
stream the pairs and retain only the requested labels. The replay
stores the pairs separately for verification.

## Controls

For \(P=2097211,\ B=362\), the initial scan took 0.78 CPU seconds
with scalar inverses. Using the same batched inverses in both
implementations and alternating their order over five repetitions
gave medians of 0.2015 seconds for the full sweep and 0.1989 seconds
for interval skipping on a single low-priority thread. The observed
difference is about 1%. The sweep timing includes decoding and the
interval timing includes sorting the 316 selected pairs. Direct
primality checks took about 0.000021 seconds on these small numbers.

| \(P\) | \(B\) | Original endpoint | Positive rows retained | Interval minima | Raw pairs | Selected pairs |
|---:|---:|---:|---:|---:|---:|---:|
| 43 | 28 | 227 | 40 | 143 | 177 | 13 |
| 127 | 70 | 1,062 | 120 | 542 | 543 | 29 |
| 65,537 | 500 | 1,465,451 | 10,163 | 53,299 | 8,032 | 413 |
| 2,097,211 | 362 | 39,902,160 | 6,689 | 34,981 | 6,577 | 316 |

All selected pairs and all exact signed sums agreed with direct
factorization in each run. The first three cases check summation
outside the hypotheses for detecting primes. In the last case,
reducing the counts modulo \(P^2\) and using the
[location decoder](grid_record_character.md#recovering-all-locations-from-two-residues)
at \(w=3\) gave **0x29020000200080** with precision exponent eight.
Separate primality checks gave exactly the same positions
\(7,21,41,48,51,53\). The two implementations of the minimum test
also agreed with literal enumeration for every modulus from 2
through 24, every start, every step and every length from one
through the modulus.

The vectorized control uses \(P<2^{30}\) to keep the products
inside signed 64-bit integers. The record calculation in the replay
evaluates the bounds only.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_record_skip.py
~~~
