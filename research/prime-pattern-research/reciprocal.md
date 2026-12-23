# One norm-one sum over a fixed divisor range

## Protocol · 2026-12-16

Use \(D=2^m,\ m=166096404\), but specialize the
[screened progression](theta_block.md) to \(N=D^2-Dr+1\),
odd \(r\le R=D^{3/4}\). Count divisors below \(D\) modulo
two. Require all primes to pass, a rigorous upper bound
below \(10^{-6}\) for any composite pass in a uniform
screened block, and over 55% modeled success with full
costs including one proof and an independent replay.
Separate conditional odds from achieved speed.

* Use \(B=(2^{25}+1)/3\). Choose a tag of exact order \(B\)
  on the norm-one circle in the degree-50 binary field.
  Try recovering up to two positions with one sum, without
  random decoding errors through capacity. Count every block
  with more than two passes as a loss. Measure the case of
  correlated rates from the previous model. Account for all
  field setup, extraction, proof, and replay. Try to remove
  the clipping indicator on each divisor by a difference
  of two endpoint values in the same field.
* Compare the parity bit on every raw position at
  \(m=5,6,7,9,10,11,12,13,14\), taking \(R=2^{\lfloor
  3m/4\rfloor}\). Count all pairs of divisors straddling
  the proposed cutoff incorrectly, and check the exact
  characterization of extra survivors. At \(m=11,12,13,14\)
  take \(B=5,\ P=15\), \(L=P\) times the largest power of
  two with \(BL\le R/2\). Use every eligible start. Compare
  direct divisors, reciprocal locations and the two endpoint
  sums, including the conjugation identity at each endpoint.
  Compare uniform full tests, division through 23, all
  nonzero reciprocal coefficients and the first position
  from a single weighted sum. Charge all preparation and
  Proth proof replays on the identical TF5 pool. Compare
  labels to independent factorization and count losses.
* Test all supports through capacity in norm-one groups of
  orders 5, 17 and 65, and all oversized sets at order 5.
  Use the generator of the order-5 group in the small census.
  At the target use the empty set, the singles at positions
  \(0,1,\lfloor B/2\rfloor,B-2,B-1\) and all ten pairs from
  that list. Check roots and order by a second implementation.
  The field polynomials have low parts 0x3, 0x1b, 0x9 and
  0x1d at degrees 4, 8, 12 and 50, from the irreducibility
  precheck. Any ambiguity through capacity rejects the decoder.
* Test whether signed inversion modulo \(D\) can pair the
  contributing divisors. Try to extend the analysis across
  distinct positions, including residues \(a/b\) with odd
  \(|a|<Y^2,\ 0<b\le Y,\ Y=2^{26}\). Count small products
  by the divisor bound. For large products use an auxiliary
  quadratic congruence, treating even coefficients and
  repeated roots. Check every signed inverse in the small
  blocks, all reduced \(a/b\) with odd \(|a|<25,\ 0<b\le5\)
  there, and quadratic root multiplicities for moduli
  \(2^v,\ 1\le v\le8\), coefficients from −4 through 4.
* Check a separable rank argument on the actual screened
  start interval using divisor periods. Use independent
  linear elimination in characteristic two on examples
  with \(P=15,\ B=5,\ T=16,32,64\), columns
  \(T/2<d\le T,\ (d,2P)=1\) and \(2T^2\) rows. Distinguish
  a lower bound on a restricted sum or the full kernel from
  a bound on the scalar required for the search.

Only small arithmetic controls will run. The earlier binary
and root confirmation sets are reserved.

## One 50-bit value identifies two positions

Put \(q=2^{25}\), \(B=(q+1)/3=11184811=11\cdot251\cdot4051\)
and use a generator \(z\) of the subgroup of order \(B\)
in \(\mathbb F_{q^2}^\times\). Write \(\bar x=x^q\).
Each tag \(x=z^j,\ 0\le j<B\), has \(x\bar x=1\).
The sum of zero, one or two distinct tags determines the
support exactly.

* Only the empty sum gives zero. A single tag has norm one.
  If \(x+y\) has norm one for distinct tags, then
  \(x/y+y/x=1\), so \(x/y\) has order three. But \(3\nmid B\).
* A two-tag sum \(s=x+y\) determines \(xy=s/\bar s\).
  Split \(T^2+sT+s/\bar s\) by the trace method in
  [the previous decoder](theta_block.md). Require each
  root in the subgroup and recover its exponent by
  baby-step giant-step. The same membership check applies
  to a proposed singleton.

The packed information minimum for this task is
\(\lceil\log_2(1+B+\binom B2)\rceil=46\) bits. This construction
uses 50 and one weighted sum. Its table has 3,345 baby steps,
about 37 KiB at 11 bytes per packed tag and index before
lookup overhead. There are at most two walks of 3,345 probes
each. An oversized support can alias a short one. In the
order-five controls every oversized set decodes as its
complement. We charge every oversized block as lost and
require a deterministic proof of any selected position.

## Fixed cutoff and risk

Take \(K=R/2\) indices \(i\) with
\(N_i=D^2-D(2i+1)+1\). They are a subset of the earlier
100-million-digit plus interval. Use its
[TF26 product, density and rounded stride](theta_block.md)
with this new \(K\). Thus \(Q=K/(BP)\),
\(h=\lfloor\log_2 Q\rfloor-25>0\), and
\(L=P2^h\lfloor Q/2^h\rfloor\). Draw the start \(u\)
uniformly below \(L\) conditional on \((N_u,P)=1\).
Each of the \(LV\) disjoint screened blocks consists of
\[
 C-jH,\quad C=N_u,\quad H=2DL,\quad 0\le j<B .
\]
The phase runs downward here. The positions are pairwise
coprime, have the same TF26 residues, and share a Proth
witness except with probability \(2^{-128}\). We have
\(L/P>2^{27572276}\) and \(K/(LV)<2^{28}\).

Write \(\nu(N)=\#\{d\mid N:1\le d<D\}\bmod2\). For a
nonsquare \(N<D^2\) each divisor pair has at least one
member below \(D\). If \(J(N)\) pairs have both members
below \(D\), the integer count equals \(\tau(N)/2+J(N)\).
Every prime passes. With \(N=D^2-Dr+1=ab,\ a,b<D\),
put \(v=D-a,\ w=D-b\). Both are positive and strictly
below \(r\), so
\[
 vw=1+tD,\qquad 0\le t<\sqrt D .
\]
The case \(t=0\) would give \(v=w=1,\ r=2\). Each other
factor pair determines \(r=v+w-t\). Define
\[
 U(s)=2^{29\pi(2^{16})+\lfloor s/16\rfloor},\qquad s\le2m.
\]
Then \(\tau(n)<U(s)\) for \(1\le n<2^s\), by the same
prime split as in [the square-table bound](theta_block.md),
now counting 6,542 small primes explicitly. There are at
most \(\sqrt D\,U(3m/2+1)\) affected positions, a raw
fraction below \(2^{-25762845}\).

Outside this event a composite pass has the previous form
\(p f^2\) with \(f>Y\) odd. At \(f\le2^{192}\) the remaining
prime has one reduced residue modulo \(2D\) over length
\(DR/f^2\). Brun–Titchmarsh gives raw risk at most
\(4/(f^2\log(R/(2f^2)))\). For \(2^{192}<f\le D^{2/3}\)
sum \(1/f^2+2/R\). At \(f>D^{2/3}\) the cofactor is
below \(D^{2/3}\). Each cofactor admits at most four roots
for \(f\bmod D\) and \(f<D\). The latter two costs together
are at most \(2^{-192}+10D^{-1/12}\). Including the
double-small event, the block risk is below
\[
 \frac{B}{0.062(1-2^{-25})}
 \left(\frac{2}{Y(3m/4-385)\log2}+2^{-191}\right)
 <6.227\cdot10^{-8}.
\]

## A difference of two endpoint sums

For \(1<d<D,\ (d,2P)=1\), \(d>Y>B\) and \((d,H)=1\).
Define \(j_d(A)=(A H^{-1}\bmod d)\) in \([0,d)\). This
is the only possible contributing position. The divisor one
contributes zero to the weighted sum since \(z\) has order
\(B\). The desired scalar is
\[
 S=\sum_{j<B}z^j\nu(C-jH)
   =\sum_d z^{j_d(C)}[j_d(C)<B].
\]
There is no need to test this cutoff inside the sum. Put
\[
 \Psi(A)=\sum_d\frac{z^{j_d(A)}}{1+z^d}.
\]
All denominators are nonzero. Going from \(C\) to \(C-BH\)
replaces \(j_d\) by \(j_d-B\), adding \(d\) only if the
original \(j_d<B\). Thus
\[
 \boxed{S=\Psi(C)+\Psi(C-BH)}.
\]
Conjugation gives a separate identity
\(\overline{\Psi(A)}=\Psi(-A)+\sum_d[d\mid A]\).
Indeed \(d-j_d(A)\) already represents \(j_d(-A)\)
unless \(j_d(A)=0\), in which case the difference of the
two fractions is one. This last identity does not evaluate
either endpoint individually. The direct loop still visits
exponentially many divisors.

## Why inversion does not pair off the terms

Consider **all** contributing divisors \(1<d,e<D\) at
positions \(j,k\) of the same block, including equal
positions. Except with block risk below \(2^{-25762660}\),
none satisfy
\[
 bde\equiv a\bmod D,\qquad a,b\text{ odd},\quad
 0<|a|<Y^2,\quad 0<b\le Y,\quad (a,b)=1.
\]
This includes signed inversion. It concerns the terms of
the clipped sum. It does not bound cancellations among the
other terms in the two separate endpoint sums.

Write \(r_j=2u+1+2Lj,\ bde=hD+a\). Since \(d,e>Y\)
and \(D>Y^2\), \(1\le h<bD\). Fix \(a,b,j,k\).
For \(h\le b\sqrt D\), \(de\le D^{3/2}+Y^2\). Each \(h\)
gives at most \(U(3m/2+1)\) ordered pairs. For each pair
the two congruences on \(r_0\) give at most one class
modulo \(\operatorname{lcm}(d,e)\). The number of starts
is at most \(1+R/\sqrt{de}\le1+R\sqrt{2b/(hD)}\).
Summing gives at most \(5b\sqrt D\,U(3m/2+1)\) starts.

For larger \(h\) we have \(de>D^{3/2}\). Divisibility
at the two positions implies the integer identities
\[
 dA=a(D-r_j)-h,\qquad eE=a(D-r_k)-h,\qquad
 dA-eE=\Delta=2aL(k-j).
\]
If \(A=0\), then \(bde=aN_{u+Lj}\). The sieve and
coprimality of \(a,b\) force \(b=1\), and the size forces
\(a=1\). This is a double-small pair already charged.
The same applies if \(E=0\). Otherwise
\[
 0<|AE|< Z=4Y^4\sqrt D .
\]
Set \(t=\min(v_2(A),v_2(E))\le m/4+53\). Divide the
exact identity by \(2^t\), denoting the results by primes,
and multiply by \(d\). The full modulus survives,
\[
 A'd^2-\Delta'd-(a/b)E'=0\bmod D.
\]
For odd \(\Delta'\) the derivative is odd, giving at most
two roots. At even \(\Delta'\) an odd root requires both
\(A',E'\) odd. Complete the square. With \(n=A'E'\),
the square on the right is \((\Delta'/2)^2+(a/b)n\).
If its two-adic valuation capped at \(m\) is \(s\), it
admits at most \(4\cdot2^{s/2}\) roots. This follows by
removing the even valuation and lifting the at most four
odd roots, including the separate zero case.

For fixed \(t\) write \(X=Z/4^t\). Each signed \(n\) with
\(0<|n|<X\) has at most \(2U(m/2+106)\) ordered signed
factorizations. The condition \(s\ge i\) is one class
modulo \(2^i\) since \(a/b\) is odd. Hence summing the
weight \(2^{s/2}\) over \(n\) costs at most
\[
 \sum_{i=0}^m 2^{i/2}(2X/2^i+1)<8X+4\sqrt D .
\]
This also majorizes the count for odd \(\Delta'\). A root
\(d\) determines \(e\bmod D\), hence \(e,h,r_0\) uniquely.
Sum over \(t\), using \(\sum X\le4Z/3\) and
\((m/4+54)\sqrt D<Z\). The total is below
\(2^7 Z U(m/2+106)\). The two counts are below powers
of two with exponents 98,809,486 and 88,428,552. Charge
fewer than \(2^{48+3\cdot26}\) choices of positions and
fractions, divide by \(LV>2^{3m/4-29}\) and add the
double-small risk. This gives the asserted bound. The
exact division before reduction came from independent
review and avoids a factor \(2^t\) in root lifting.

## A finite rank obstruction

Choose any fixed start \(u_*\bmod P\) passing TF26, with
\(0\le u_*<P\). Restrict to \(u=u_*+Pt,\ 0\le t<L/P\).
For each eligible \(d\) form the column
\[
 f_d(t)=\sum_{j<B}z^j [d\mid N_{u_*+Pt+Lj}].
\]
Take \(T=2^{13780000}\) and only \(T/2<d\le T\).
There are at least \(0.015T\) such columns. Inclusion and
exclusion gives the main count \(VT/4\) with error at most
\(2^{\pi(Y)}\). The wheel through 13 bounds \(\pi(Y)\)
by 12,873,606. Also \(\varphi(d)/d\ge1-m/(26Y)>0.9\).

Work in the algebraic closure of the binary field. The
divisor condition is one class of \(t\bmod d\) shifted
by \(-jL/P\). Since \(d\) is odd, the Fourier expansion
on \(d\)-th roots exists. Every primitive frequency
\(\xi\) of order \(d\) has nonzero coefficient. Up to a
nonzero scalar it is a geometric sum with ratio
\(z\xi^{\pm L/P}\), whose \(B\)-th power has order \(d\)
because \((d,BL/P)=1\). No other column in the chosen
range contains this frequency.

There are at most \(\sum_{d\le T}d\le T^2\) distinct
frequencies altogether and more than \(2T^2\) actual
start rows. A Vandermonde minor forces all the columns
to be independent, giving rank above \(2^{13779993}\)
even on these screened starts. The sum over this restricted
range contains at least \(0.015T\cdot0.45T>T^2/160\)
distinct primitive modes. An annihilating constant-coefficient
recurrence of smaller order on the finite interval would
have to vanish at every such mode by the same Vandermonde
argument. Its order therefore exceeds \(2^{27559992}\).
Extending the column set preserves the matrix rank lower
bound, but summing additional columns might cancel modes.
The recurrence bound applies to the selected range only.

## Costs and observations

Use the same conditional prime rate \(1.39400617\cdot10^{-7}\)
and [20-moment model](theta_block.md). All local progressions
above \(Y\) still exclude distinct starts. The independent
chance of one or two primes is 58.354361%. Charging the
local correlation bounds, witness and composite risks
gives above **58.35430%** in that model. The common-rate
mixtures of half-width 25%, 50% and 100% give 56.18%,
49.31% and 17.65% before those charges. Extrapolation to
the narrower strip and calibration of prime counts remain
assumptions.

After 75 days for preparation, screening, downtime and
retries and 26.11 days each for proof and independent
replay, the selection budget on a single T4-equivalent
year is strictly under 20,565,792 seconds. This includes
the decoder, with at most 10,282,896 seconds per endpoint
at equal cost before decoding. Throughput for this Proth
family is unmeasured. Neither the number of bits nor the
successful extraction from a supplied scalar measures
the cost of obtaining that scalar.

Run [python3 -B reciprocal.py](reciprocal.py) and
[python3 -B reciprocal_check.py](reciprocal_check.py).
The decoder passed all 2,316 small cases within capacity
and 16 full-range cases including setup in 0.385 seconds
for the latter group. The degree-50 generator in the stated
basis is 457901158005360. Independent multiplication checked
all 92 nonempty singles and 2,236 pairs. The raw census
had 1,276 positions, 143 primes, 16 double-small pairs
changing parity and 68 composite passes.

For 72 screened small blocks there were 360 survivors
from 675 covered positions. The endpoint identity agreed
with all direct weighted bits. Both conjugation checks
passed per block. There were 47 blocks with a prime and
four blocks above capacity. Setup of the divisor inverses
was shared across eligible starts at each small size and
charged to each method that used them.

| Method | Tests | Proved primes | Missed | Precision lift | Seconds with replay |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uniform | 360 | 69 | 0 | 1 | 0.00311 |
| Trial division through 23 | 222 | 69 | 0 | 1.622 | 0.00224 |
| All nonzero divisor bits | 74 | 69 | 0 | 4.865 | 0.01617 |
| First decoded position | 49 | 41 | 28 | 4.366 | 0.03543 |

All 5,832 quadratic checks passed, including 85 with more
than four roots. There were 125 small rational matches in
10,032 ordered pairs, including 72 across positions and two
signed inverses. The low and high arguments applied to 105
and 20. The three finite matrices had ranks 2, 5 and 8.
Berlekamp–Massey gave orders 22, 114 and 382 against lower
bounds 22, 114 and 376. Independent review supplied the
finite frequency argument and checked the risk bounds.
Final Apple M4 runs took 2.06 seconds summed wall and
1.79 CPU seconds, with peak RSS under 23.4 MiB. The earlier
root estimate and field compatibility checks used another
0.55 CPU seconds. These small arithmetic controls give no
target-speed discount.
