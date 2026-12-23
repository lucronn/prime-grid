# The inverse sum on a pure binary step

## Protocol · 2026-12-16

Set \(n=332192807,\ H=2^n,\ B=2^{27}\) and take
\(N_k=Hk-1,\ 1\le k\le B\). Charge the sieve through
\(B\), algebraic exclusions, common arithmetic, extraction,
testing, proof, independent replay and the previous 75-day
reserve. Compare the unfiltered scalar with a version
restricted to actual sieve survivors. Price the extra
uncertainty at a Mersenne exponent separately. Use no target
labels. The trial sieve on small integers should need only
two bitmaps and a few seconds on one low-priority CPU core.

* Count all TF27 survivors and exclude perfect powers of
  \(Hk\) by the odd multiplier and \(n+v_2(k)\), including
  a separate primality check on the exponent for powers of
  two. Count any other pure powers of two separately, with
  no assumed credit for those positions. Check the trial
  prime count against an independent quotient sieve. Verify
  the rejected residue per prime by modular powering in
  both directions. For each remaining ordinary survivor
  measure the first odd prime of negative Jacobi sign up to
  257, recording gaps. Verify the Lucas parameter obtained
  from the least such prime and an independent trace replay.
  Try binary-prefix Jacobi bisection as a universal fallback.
* Model the ordinary TF27 odds using the previous local
  moments, with both ends of the bit range, and the
  common-rate mixtures. Require over 55% modeled success
  assuming a cheap exact scalar. Use a norm-one tag of order
  \(2^{28}+1\) in the degree-56 binary field, using the low
  polynomial 0x95 from the irreducibility precheck. Test the
  empty set, singles and pairs on \(1,2,2^{24},B/2,B-1,B\)
  including possible erasure of the special \(2^{24}\)
  position. Count all larger supports as losses.
* For \(d=1+4i,\ e=4j-1,\ 0\le i<H/4,\ 1\le j\le H/4\)
  use \(j=i/(1+4i)\bmod H/4\). Sum the weights at
  \(h=(de+1)/H\le B\) subject to \((d,e)=1\).
  Try correcting all missing small pairs with a sieve
  using only \(H^{-1}\bmod d^2\). Compare to summing
  just the pairs at pre-sieved indices. Check every raw
  multiplier through 64 for \(n=9,10,11,12,13,14,15,16\).
  Verify all counts by independent factorization and
  proof replay. For timing and selection remove duplicate
  numbers in increasing \(n\) order, then compare all
  TF64 survivors, trial division through 97, all exact
  bits and the first decoded position at capacity two
  in the order-65 group. Count lost positions and blocks.
* Test whether the graph can be represented compactly
  across any binary reading order. Use the constraint on
  four rectangles of inverse pairs, then test it on all
  ordered pairs of different inputs and all balanced
  digit cuts for \(n=5,6,7,9\). For the full phase after
  eliminating \(j\), try to isolate rows by column
  differences at a natural cut. For the clipped unitary
  sum use the known composite \(k=2\), exploiting primitive
  prime factors at the divisors of \(332192808\).
  Require a proof about the actual low coefficients,
  distinguish any effect of masking out known composites,
  and check the height and column inequalities. Preserve
  the binary-ranking and cyclotomic confirmation sets.

### Refinements before proof and rank controls

The C census has established complete witness coverage
for the fixed ordinary population. Test the general
prefix fallback separately using the first 2,500 seeded
binomial examples from a second implementation, seed
8413, \(32\le E<2500\), random odd \(K<4096\) with
every eleventh \(K=1\), and \(1\le i<E\).

For the phase with the inverse coordinate summed out,
an independent suggestion uses private jumps for slopes
one modulo eight. Check \(n=36,37,42\), tag orders
5, 5, 17 and slope bounds 32, 32, 64 respectively.
For the clipped minor take \(n=17,23,29,35,47\), low
cutoff four and three or more fixed low bits where
possible. Test the selected minor by direct modular
inversion. At the target use the 90 smallest eligible
totients after reserving seven for orientation. Keep the
known-composite control separate from the filtered sum.

### Refinement before the masked rank test

For the actual ordinary TF27 mask, count the primes
\(B<p<2B,\ p\equiv3\bmod4\) with
\(k=2^{-n}\bmod p\) in the mask and
\(p^2\nmid N_k\). Keep every such pair, including any
shared \(k\). Cross-check the count and sum of all band
primes using the quotient sieve. Try to isolate the pairs
by the low and high parts of \(i=(N_k/p-1)/4\) at every
cut with \(4B^2\le 2^{r+2}\le H/(8B^2)\). Compare the
resulting lower bound for one dense field transfer per bit
with the time for the masked scalar at 320 GB/s, charging
seven bytes per field element. Check the isolation directly
at small \(B=4,8,16\) for \(n=15,\ldots,23\), on the same
TF mask with the power exclusions. This exercise concerns
the matrix at the specified sieve depth. Dropping all the
newly factored inputs changes that mask.

The first masked control gave seven pairs but **zero**
off-diagonal entries in its admissible cuts. Extend the same
direct check to \(B=2^5,\ldots,2^9\), \(32\le n\le80\).
Require at least 100 mixed entries in this extension.

## Actual supply and witnesses

The inputs have 100,000,000 through 100,000,008 digits.
Even \(H-1\) exceeds the lower cutoff, since
\(n\log_{10}2>99999999.25\). For each odd trial prime
\(p\le B\), strike \(k=2^{-n}\bmod p\) and its translates.
The [C sieve](dyadic_sieve.c) checks each inverse by an
independent forward power. A quotient sieve agrees on the
7,603,553 primes including two and their sum 494,848,669,845,962.
The 8,054,761 survivors are pairwise coprime, since any
shared prime would divide the difference of the multipliers.

Write \(k=2^v K\) with \(K\) odd. If \(K>1\), strike every
\(K=a^\ell\) for prime \(\ell\mid n+v\). Then \(Hk\) is
a proper power and subtracting one factors. This removes
16 more survivors. For \(K=1\) one surviving exponent is
composite and one, \(332192831\), is prime. Set aside
its multiplier \(k_*=2^{24}\). Its primality as a Mersenne
number remains unresolved here. In particular
\(n=31\cdot10715897\) itself is composite.
The **8,054,743 ordinary survivors** sum to 540,577,006,079,617
in multiplier space. This census measures supply after these
specific exclusions, with no credit for discovery priority.

Let \(q\) be the first odd prime with \((q/N)=-1\).
The sieve uses \((q/N)=((1-Hk)/q)\) by reciprocity.
The 16,113,633 lookups found a witness for every ordinary
survivor, always \(q\le89\). Set \(P=2q-2\).
Then \(((P+2)/N)=-1\) and \(((P-2)/N)=1\), because
\((2/N)=1\) and every prime factor of \(q-2\) is smaller.

For a prime \(N\), Frobenius interchanges the two roots
\(\alpha,\alpha^{-1}\) of \(X^2-PX+1\). The identity
\((\alpha+1)^2=(P+2)\alpha\), raised to \((N+1)/2\),
gives \(\alpha^{(N+1)/2}=-1\). Thus
\(V_{(N+1)/4}=\alpha^{(N+1)/4}+\alpha^{-(N+1)/4}=0\).
Conversely, a zero modulo \(N\) forces the same negative
half-power at every prime factor \(p\), excluding repeated
roots and forcing \(2^{n+v}\mid p\pm1\). Since
\(p\ge H-1>\sqrt N\), this directly proves primality.

The [main path](dyadic.py) computes \(V_k\) and applies
\(V\gets V^2-2\) exactly \(n-2\) times. The
[independent path](dyadic_check.py) selects the parameter
by Euler's criterion on small primes and starts with
\((U_0,U_1)=(0,1)\). Use
\[
 U_{2a}=U_a(2U_{a+1}-PU_a),\qquad
 U_{2a+1}=U_{a+1}^2-U_a^2,\qquad
 U_{2a+2}=PU_{2a+1}-U_{2a}.
\]
Set \(Z=(P^2-4)U_k^2=V_k^2-4\), double \(n-3\) times
by \(Z\gets Z^2+4Z\) and test \(Z=-2\). Each long
tail needs one modular square per step. The implementations
are arithmetic controls on small inputs. A target run
still needs suitable transform kernels and proof logs.

### A general witness search

For \(N=2^E K-1\), the first binary prefix of \((N-1)/2\)
has sign \(+1\) and the full integer has sign \(-1\)
because it represents \(-1/2\bmod N\). Bisect, keeping
opposite signs at the endpoints. A zero reveals a proper
factor. Otherwise two adjacent signs eventually differ,
with the second prefix \(q=2q'+1\) since doubling has
positive character. Here \(P=4q-2\) gives the two required
signs. The argument needs no monotonicity. It takes at
most 29 probes at this size. The final parameter may be
large. This alternative is unnecessary in the measured pool.

Prefixes are prefixes of \(K-1\) or \(2^iK-1\).
The [prefix control](dyadic_prefix.py) uses
\(F(a,b)=2^aK^{\max(b,0)}-K^{\max(-b,0)}\).
For \(c\ge a\), \(t=\lfloor c/a\rfloor\), \(r=c-ta\),
\(f=d-tb\), reduction modulo \(F(a,b)\) gives
\[
 F(c,d)\equiv K^{\max(-d,0)-\max(-f,0)}F(r,f).
\]
If \(b=0\) the extra power cancels. Otherwise \(K\) is
a unit and its character follows by reciprocity. Use
reciprocity to swap the large odd operands and apply this
reduction until the smaller exponent is at most
\(J=\lfloor\sqrt{E\,\mathrm{bitlength}(K)}\rfloor+2\).
After the first reduction the two exponents on \(K\)
have opposite signs or one is zero. The determinant
\(|ad-bc|=E-i\) gives \(|f|\le E/a\) at each reduction.
Thus every large operand exchanged is positive and the
first expanded signed remainder is bounded by
\(J+E\,\mathrm{bitlength}(K)/J+2\) bits, below 190,000
for the actual range where the odd part has at most 27
bits. Strip sign and twos, then reduce the previous
binomial by modular powering. The seeded tests produced
686 zero, 898 positive and 916 negative symbols, all
matching direct evaluation. The 512 raw prefix controls
gave 289 factors, 128 composite trace failures and 95 prime
passes, checked by trial division and matrix powering.

## An exact bit and its boundary

Put \(D=H/4\). In a factorization of \(N_k\) one factor
is one and the other three modulo four. Orient them as
\(d=1+4i,\ e=4j-1\). In the complete table with
\(0\le i<D,\ 1\le j\le D\), negative inversion modulo
\(H\) gives
\[
 j\equiv i/(1+4i)\pmod D,\qquad h=(de+1)/H=(dj-i)/D .
\]
Use \(j=D\) for residue zero. Retain \(h\le B\) and
\(\gcd(d,e)=1\). Write \(C_k\) for the count at carry \(k\).

Each missing unordered pair has a unique smaller member
\(d<k\), now of either orientation, since its partner
is at least \(H\). For \(d=1\) add one at every \(k>1\).
For odd \(1<d<B\) put \(2^{-n}\bmod d^2=r+ad\),
\(0<r<d\). Take \(k=r+sd\) with \(s\ge1\) through
\(B\). Then \(N_k/d\equiv H(s-a)\bmod d\). Add one
exactly when \(\gcd(s-a,d)=1\). This correction needs
\(B/2-1\) small modular powers and at most
\((B/2)\log(B/2)<1.210\cdot10^9\) progression visits by
integrating \(1/x\) on intervals of length two centered on
the odd \(d\). A parity bitmap uses 16 MiB. Charge up to
\(B\) field multiplications to evaluate it by Horner's rule.
The unmasked correction is unmeasured at full scale.

With this correction the count is \(2^{\omega(N_k)-1}\),
since a unitary divisor takes an entire prime power or none.
No \(N_k\) is a proper power. Even powers fail modulo eight.
For an odd power, raising to an odd exponent is a bijection
on units modulo \(H\), forcing the base to be at least
\(H-1\), whose cube exceeds \(HB\). Thus parity gives
the exact primality bit. At ordinary TF27 survivors only
the correction one is needed. At \(k=1\) the pair with
one already occurs in the table.

## Recovering a position and pricing a search

Use \(z=2911941266092489\) of order
\(2^{28}+1=17\cdot15790321\) in the polynomial basis
modulo \(X^{56}+X^7+X^4+X^2+1\). The
[norm decoder](reciprocal.md) recovers the support of
\(\sum z^{k-1}[N_k\text{ prime}]\) through size two.
For a nonzero sum \(s\), a singleton has norm one. For
a pair their product is \(s/s^{2^{28}}\), which specifies
a quadratic with the two tags as roots. A singleton and
pair cannot collide since three does not divide the order.
Use 16,385 baby steps, reject positions outside the mask,
and prove the first proposed candidate. With the unmasked
sum decode both it and its translate by \(z^{k_*-1}\).
Discard the special position and test the first ordinary
proposal in each valid branch. One branch recovers the
ordinary support through size two regardless of the special
status. Budget two tests and one replay in this version.

For a fixed exponent there is no randomized block theorem.
Assume rates \(1.7810724\cdot27/b\) for
\(n\le b\le n+27\) and the [joint moment model](theta_block.md)
through order 20. Prime factors above \(B\) cannot divide
two positions. Use the looser TF26 error term in the local
product bounds. The expected count is about 1.1660.
Counting support above two as loss, independence at the
low rate gives 57.51668% and the moment calculation gives
at least 57.51660% **under its hypotheses**. Equal mixtures
of common rates with relative half-width 0.25, 0.5 and 1
give 55.54%, 49.53% and 24.52%. These are sensitivities,
with no empirical confirmation at this exponent.

Uniform testing requires 4,788,179 trials at the lower
rate for a modeled median discovery. Price each path at
332,192,977 modular products including a short ladder.
At the historical T4 Mersenne rate of 6.6899224 ms this
would mean 25.7216 days per path and about 337,193 T4-years
through one replay. At relative costs 1, 2 and 3, the
masked method has respectively 20,632,910, 16,188,219
and 11,743,529 seconds for the whole sieve, scalar and
extraction, after one proof, a replay and 75 days for
setup, retries and overhead. The unmasked allowances are
18,410,564, 11,743,529 and 5,076,493 seconds. The rates
on \(Hk-1\), uptime, affordability, scalar algorithm and
discovery priority all remain unverified.

## Which binary tables resist compression?

For any cut of the input bits, flatten the array into
a matrix with the read bits indexing rows. Any linear
state passed across that cut needs dimension at least the
matrix rank. The following four tests concern different
arrays. None bounds arbitrary algorithms for one scalar.

### The full two-coordinate graph in any order

Let \(w=n-2\) and encode \(i,j-1\) by \(w\) bits each.
Changing a legal pair by \(x,y\) gives
\[
 y(1+4i)(1+4i+4x)\equiv x\pmod{2^w}.
\]
The valuations agree and \(y/x\) is one modulo four
when at least two bits remain after removing their common
power of two. A rectangle in any cut has row change
\((x,y)\) and column change \((u,v)\) because the bit
sets are disjoint. Taking the mixed difference of the
four congruences gives \(4(xv+yu)=0\bmod 2^w\).
For different rows and columns both \(x,u\) are nonzero
by uniqueness of \(j\). If \(a=v_2(x), b=v_2(u)\), the
valuation of the left side would be \(a+b+3\) whenever
this is below \(w\). Thus \(a+b+3\ge w\).

Set \(v=\lfloor(w-7)/5\rfloor,\ R=2^v,\ l=2(v+2)\).
Cut when exactly \(v+2\) of the lowest \(l\) input bits
of \(i\) have been read. Group each side by its share of
these bits. Write \(h_r,h_c\) for the numbers of row
and column bits among the highest \(l+2\) bits of \(i\).
Any two rows from different groups share at most
\(2^{h_c}\) columns. Indeed \(a<l\) implies every two
such columns agree in the lowest \(w-l-2\) bits of \(i\),
and each completed \(i\) gives only one \(j\).
Interchange rows and columns for the other direction.

Assume rank below \(R\) with arbitrary nonzero weights.
Fewer than \(R\) row groups can contain a row of degree
above \(R2^{h_c}\). Otherwise choose one such row in
each of \(R\) groups. Each has a private column among
these rows. Likewise for columns of degree above
\(R2^{h_r}\). Remove those groups on both sides. Each
group contained \(2^w/(4R)\) edges, so over half remain.
A row basis of size below \(R\) now covers fewer than
\(R^2 2^{h_c}\) columns, leaving fewer than
\(R^3 2^{l+2}=2^{5v+6}\le 2^{w-1}\) edges. This
contradiction proves rank at least \(2^{66438559}\) at
some cut in every order for the full graph.

### The untruncated phase after solving for the inverse

Put \(D=ML,\ L=2^{\lfloor w/2\rfloor}\) and split
\(i=a+Mx,\ j=b+My\). Use \(0<a<M\),
\(b=a/(1+4a)\bmod M\), \(c=((1+4a)b-a)/M\).
Substitution and \(L\mid M\) give
\[
 y=sx+b'\pmod L,\quad s=(1+4a)^{-2}\pmod L,\quad
 b'=-c/(1+4a)\pmod L .
\]
Indeed \(1-4b\equiv(1+4a)^{-1}\bmod L\).
Let \(t\) be the tag order and take \(\omega\) of order
\(t\) with \(\omega^L=z\). On \(x=tj\) the phase \(z^h\)
is \(\omega^{c+(1+4a)y}\). Each slope one modulo eight
occurs for eight choices of \(a\bmod L\), spaced \(L/8\):
the map \((1+4a)^2=1+8(a+2a^2)\) uses a permutation
modulo \(L/8\) by factoring differences. Choose \(a\ne0\)
with \(t\nmid1+4a\).

Set \(S=2^{\lfloor(\log_2 L-32)/2\rfloor}\) so
\(8tS^2<L\). For \(S\le s<2S,\ s=1\bmod8\) a row
changes exactly at the wraps of \(stj+b'\) modulo \(L\).
There are at least \(s-1\) such jumps. Two slopes \(s,r\)
share at most \(\gcd(s,r)\) jumps. For crossing numbers
\(u,v\) at a shared jump the quantities
\((uL-b'_s)/(st)\) and \((vL-b'_r)/(rt)\) differ by
less than one. Hence \(ru-sv\) lies in an interval
shorter than one. Its unique possible value has at most
\(\gcd(s,r)\) solutions with \(1\le u\le s,1\le v\le r\).

The ordered sum of gcds is at most
\(\sum_{d\le2S}d(2S/d)^2\le4S^2Q\), \(Q=1+\log(2S)\).
Keep each slope with probability \(p=1/(256Q)\), then
delete those with summed overlaps above \(S/2\) with
other chosen slopes. Expected survivors number at least
\(pS/8-8p^2SQ>S/(4096Q)\). Each has a private column
after taking first differences. This gives rank above
\(2^{83048147}\) for the unrestricted phase at this cut.

### The clipped unitary table before masking

At \(k=2\), \(N=2^E-1,\ E=332192808\). For every
\(t\mid E\) except \(1,6\), Bang–Zsigmondy supplies
a distinct primitive prime \(p_t\) of order \(t\).
Reserve \(p_3=7\), of multiplicity one. Take the 90
smallest totients among the other 93 orders. Include
the full power of each selected prime in \(Q\), together
with seven. By lifting the exponent,
\[
 v_{p_t}(N)=v_{p_t}(\Phi_t(2))+v_{p_t}(E/t).
\]
The extra factors across these primes divide \(E\).
The product formula for \(\Phi_t\) gives
\(\log_2\Phi_t(2)<\varphi(t)+2\), since
\(\prod_{j\ge1}(1-2^{-j})>1/4\) by separating the first
two factors and bounding the rest by \(1-\sum_{j\ge3}2^{-j}\).
The selected totients sum to 145,097,059, so
\(Q<2^{145097271}\).

Each subset of the 90 prime powers gives an \(e\mid Q\)
after toggling seven to make it three modulo four.
These \(2^{90}\) distinct \(e\ge3\) give unitary pairs
with \(d=N/e<H,\ d=1\bmod4\). At a cut \(D=ML\)
with \(4M\ge BQ,\ 2L\ge Q\), the columns of
\(i=(d-1)/4\) are \(x_e=\lfloor2L/e\rfloor\).
The subtracted \((1+e)/(4Me)\) is below \(1/e\)
and \(e\) is odd. The columns are distinct since
the fractions differ by at least \(2L/Q\). Furthermore
\(x_e\ge L/e\). Any clipped entry in these columns has
\(e'<BL/x_e\le BQ\le4M\). A row fixes \(d\bmod4M\)
and hence \(e'\bmod4M\), so it fixes \(e'\) and then
\(d\). This gives a diagonal minor across 41,998,240
consecutive cuts, for 145,097,296 through 187,095,535
low bits. Dropping the known composite \(k=2\) removes
this construction.

### The actual TF27 mask

The additional band contains 7,027,290 primes with sum
1,411,967,951,135,692, checked by the quotient sieve.
The optional run finds **146,137** eligible \(p\), with
\(\sum p=28215052705367,\ \sum k=9817147072870\).
None of the hits had \(p^2\mid N_k\). For each, take
\(e=p,\ d=(Hk-1)/p\). Since \(p=3\bmod4\), these are
oriented unitary pairs with \(d<H\). For distinct primes
the reduced fractions \(k/p\) differ by at least
\(1/(4B^2)\). Thus their \(d\)'s differ by more than
\(H/(8B^2)\). With \(W=2^{r+2}\) in the prescribed
range the corresponding high columns are distinct.
Every \(d'\) in these columns exceeds
\((H-1)/(2B)-W>H/(4B)\). A clipped entry must then
have \(e'<4B^2\le W\), uniquely determined by its row
modulo \(W\). As above, inversion determines \(d'\).
The diagonal minor survives the ordinary TF27 mask.

This proves rank at least 146,137 at 332,192,695 cuts
along the natural bit order. Reading even one dense
56-bit transition per consecutive pair of cuts needs
49,660,203,157,316,147,802 bytes. At an assumed 320 GB/s
this takes 155,188,135 seconds or 4.92 years. Sparse
transitions, on-demand arithmetic, direct scalar methods
and an updated mask after the band sieve remain open.
The newly factored positions are used to measure this
particular representation. Any future search should remove
their contributions consistently with the new sieve history.

## Reproduction and controls

Run on one low-priority CPU core with assertions enabled.

~~~sh
clang -O3 -std=c11 -Wall -Wextra -Werror dyadic_sieve.c -o /tmp/prime-dyadic-band-332192807
nice -n 15 /tmp/prime-dyadic-band-332192807 --band
nice -n 15 python3 -B dyadic.py
nice -n 15 python3 -B dyadic_check.py
nice -n 15 python3 -B dyadic_prefix.py
nice -n 15 python3 -B dyadic_rank.py
~~~

All 512 raw counts agreed with factorization, including
493 nontrivial missing pairs, 95 prime occurrences and
145 TF64 positions. The raw and masked sums agreed with
direct tags. The two proof paths agreed throughout.
Independent field arithmetic checked the modulus and
order. The decoder passed 22 plain and 32 exceptional
boundary cases and rejected the three disallowed tags.

After deduplication, 288 distinct inputs left 77 TF64
survivors and 51 primes. Uniform testing, TF97 and exact
selection tested 77, 70 and 51 inputs and found all 51.
Their lifts were 1, 1.10 and 1.510 and they took 0.000515,
0.000516 and 0.01275 seconds through replay. All eight
small blocks exceeded capacity. First-position decoding
produced zero tests and missed all 51 primes in 0.01528
seconds. These are exhaustive checks, with no trained
model, holdout selection or sampling interval. The small
block densities differ sharply from the target model.

The [rank controls](dyadic_rank.py) checked 17,544 ordered
differences, 742,328 rectangles and 14,346 balanced cuts.
The minimum binary ranks at equal halves were 3, 2, 4
and 7. Of 1,102 full-phase jumps, 1,094 were private.
Direct inversion verified 5,801 entries of 116 clipped
minors, and the extended masked test verified 33,478
entries including 23,788 off the diagonal. The initial
small mask had only six entries. Independent reviews
contributed the prefix search, phase, primitive divisor
and extra-band constructions.

On Apple M4 with Apple clang 21 and Python 3.14.6, the
standalone sieve used 3.96 CPU seconds and 26,689,536
bytes peak RSS. The later full run including the band
took 3.06 s wall, 3.04 CPU and 35,078,144 bytes peak.
The Python scripts in the listed order used 6.66, 0.46,
0.12 and 0.97 CPU seconds, with peak RSS below 31 MiB.
No GPU or Colab runs. The literal table still visits
\(2^{332192805}\) pairs. No speedup enters the forecast.
