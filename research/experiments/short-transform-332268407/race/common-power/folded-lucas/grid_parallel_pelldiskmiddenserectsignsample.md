# Two cubic signs in one trial table

The new family gives **8,180,738 distinct candidates** of
100,001,291 to 102,889,357 decimal digits. One search of sixth
powers screens both signs through \(2^{44}\). It proves **4,614,027
composite** and leaves **3,566,711 unresolved**. The native loops
took 4.07 and 4.12 CPU seconds on one low-priority thread, excluding
compilation, prime enumeration and replay.

The independent rough-number model gives **2,977,921 tests** for
50%, down 99,700 or 3.24% from the
[previous grid](grid_parallel_pelldiskmiddenserectsignpriority.md#revised-search-estimate).
The new trial cutoff is deeper. The gain measures modeled test count.
Finding the required modular power at full size remains open.

[Replay](grid_parallel_pelldiskmiddenserectsignsample.py) ·
[Native matching](grid_parallel_pelldiskmiddenserectsignsample.cpp) ·
[Saved mask](grid_parallel_pelldiskmiddenserectsignsample.bits) ·
[Independent audit](grid_parallel_pelldiskmiddenserectsignsampleaudit.py)

## Construction

Use the following integers for each row q, column s and sign
\(\epsilon\in\{1,-1\}\).
\[
 D=3^{14}=4782969,\quad B=3sq,\quad Y=B^D,\quad
 U=\epsilon Y,\quad N=U^2+U+1.
\]
The 1,451 columns are all odd integers \(35000\le s<50000\)
whose prime divisors are below 193. The 2,819 rows are products
\(q=ab\) with \(193\le a<b\) prime and \(270760\le q\le380000\).
The column and row prime sets are disjoint. The replay generates
columns by adjoining the permitted prime powers in increasing
order. Each B recovers s and q uniquely. Distinct Y differ by more
than one, so even the larger sign at a smaller Y is below either
sign at the next Y.

The minimum and maximum sq are 9,479,197,433 and 18,996,910,117.
The corresponding values of \(2D\log_{10}(3sq)\) are
100001290.60900578 and 102889356.33358709 to eight decimal places
truncated. The correction from \(Y^2\) to either candidate changes
the logarithms by less than \(10^{-400}\).

All labels are distinct from the [earlier signed grid](grid_parallel_pelldiskmiddenserectsign.md).
There \(N=X^2-X+1\) with \(X=C^{279936}\) even and \(C<2^{610}\).
Equality with the minus sign would require \(X=Y\), impossible by
parity. Equality with the plus sign would require \(X=Y+1\).
For \(3\mid C\) we have \(3\nmid X-1\). Otherwise lifting the exponent
gives \(\nu_3(X-1)=\nu_3(C^2-1)+7<1300\). Either way this contradicts
\(\nu_3(Y)\ge4782969\).

## One table covers both signs

Neither two nor three divides N. At a prime divisor p of the plus
label, Y has order three, so B has order \(3D\). At a prime divisor
of the minus label, Y has order six, so B has order \(6D\). This
uses that D is a power of three. In both cases \(p=6Dk+1\), since
\(p-1\) is even. FLINT and GMP agreed on the 61,861 primes of this
form through \(2^{44}\).

At each such p compute \(A_s=(3s)^D\) and \(Q_q=q^D\). The paired
test is a single search for
\[
                         A_s^6=Q_q^{-6}\pmod p.
\]
Only 296 primes require exponentiation by fourteen successive cubes.
A list of 4,658 products reconstructs every column and row power.
Prefix products and one inversion yield all inverse row powers.
The [field operations](grid_parallel_pelldiskmiddenserectsigncubic.hpp)
use radix \(2^{64}\). The lazy multiplier on representatives below
\(2p\) stays in that interval since \(4p<2^{64}\).

At equality form \(Y=A_sQ_q\bmod p\). Discard the two roots
\(Y=\pm1\). A cube of one now identifies the plus label and a
cube of minus one identifies the minus label. The scan checks the
corresponding quadratic directly for each hit. The two polynomials
cannot both vanish at any of these primes.

| Measurement | Count |
|---|---:|
| Sixth-power equalities | 9,892,336 |
| Divisor incidences after removing the two trivial roots | 6,592,162 |
| Distinct plus labels excluded | 2,306,874 |
| Distinct minus labels excluded | 2,307,153 |
| Both signs open | 732,183 |
| Only plus open | 1,051,312 |
| Only minus open | 1,051,033 |
| Neither open | 1,255,841 |

The two native runs produced identical bytes. For ten cells including
both endpoints, direct GMP powers and both quadratic evaluations at
all 61,861 primes also agreed with the mask. In increasing q and
then increasing s, pack four cells per byte, first cell low, with the
low bit indicating an open plus label and the high bit an open minus
label. Unused bits are zero. The 1,022,593 bytes have SHA-256

~~~text
bf54372b5bc343ce1d2104173a273d5653163abcf1e1f3b9bf182e833a33ca0e
~~~

## Proof from one long power with a fallback

### The forced cubic value

At every prime N in this family,
\[
                          2^{(N-1)/3}=U\bmod N .
\]
For \(\omega^2+\omega+1=0\), put \(\pi=-1+U\omega\) in the
Eisenstein integers. Its norm is N. It is primary since \(3\mid U\).
Cubic reciprocity with the inert prime two gives
\[
            (2/\pi)_3=(\pi/2)_3=1+\omega=\omega^2\bmod2
\]
since U is odd. The symbol is the root of unity \(\omega^2\)
(the three roots remain distinct at two). Modulo \(\pi\),
\(\omega=U^{-1}\) and \(\omega^2=U\). A failed value thus proves
compositeness.

### At most one extra column prime

Select the primes \(3,a,b\) and, if needed, one more prime from s.
Let H contain their full powers in B and write \(J=B/H\).
Require \(H>J^2\). The replay checks every column at the smallest
row \(q=270811=227\cdot1193\), where this is hardest. Exactly 141
columns work with \(3,a,b\) alone.

For a general verification, initially \(H\ge3\cdot270760\) and
\(J<50000\). If some prime power dividing J is at least 17, moving
that entire power to H multiplies \(H/J^2\) by at least \(17^3\),
which suffices. Otherwise J is a squarefree product supported on
5, 7, 11 and 13. Removing its largest prime if necessary leaves
\(J\le5\cdot7\cdot11=385\), which also suffices.

Write \(F=H^D,\ R=J^D\). Then \(F>R^2+R\) since \(H\ge J^2+1\)
and \(D\ge2\). A single prime divisor \(p=1\bmod F\) forces
primality. Otherwise its complement is also one modulo F, giving
\[
 N=(1+Fx)(1+Fy),\qquad x+y=F(R^2-xy)+\epsilon R
\]
for positive integers x and y. If \(xy>R^2\) the right side is
negative. Equality requires \(x+y=\epsilon R\), impossible for
product \(R^2\). If \(xy<R^2\), the left side is at most
\(xy+1\le R^2\) and the right side is at least \(F-R>R^2\).

### A single product check

Let P be the product of the **distinct** selected primes and put
\(z=2^{(N-1)/P}\bmod N\). Check
\[
 z^{P/3}=U\bmod N,\qquad
 \prod_{\ell\mid P,\ \ell\ne3}\big(z^{P/\ell}-1\big)\ne0\bmod N ,
\]
where the product runs over primes. Here \(P\le3\cdot380000\cdot191\)
has at most 28 bits. The first equality implies \(z^P=1\).
Since \(P\mid B\) and \(N=1\bmod B\), every prime divisor p of N
is coprime to P. If \(z^{P/\ell}=1\bmod p\), it equals one modulo
the entire power of p dividing N. Indeed that residue has order
dividing \(\ell\) and the kernel of reduction to p has p-power order.
Thus a nonzero product guarantees a single prime divisor where
none of the factors vanish. At this divisor U is already of order
three, so the order of two includes every selected prime's full
power in \(N-1\). Consequently \(F\mid p-1\) and the preceding
argument proves primality.

A zero product after passing the cubic test needs more evidence.
For each selected prime \(\ell\ne3\), find a base w with
\(w^{N-1}=1\bmod N\) and
\(\gcd(w^{(N-1)/\ell}-1,N)=1\). Distinct bases are allowed. These
conditions give the needed orders at every divisor. A primitive
root always supplies witnesses at a prime. A failed Fermat equation
proves compositeness. Exhaustion of a short base list leaves the
question open.

At \(D=3,9\) with the original columns, smallest row and both signs,
all **5,804 decisions** agreed with FLINT. The direct product check
proved 128 primes, alternative witnesses proved four more and 5,672
cases were composite. For instance \(s=36935,D=3,\epsilon=-1\)
needs a witness at 89 beyond base two. Base three works.

## Forecast

If B is a uniform unit at p, exactly \(2D\) residues give a strike
for either specified sign. The product of \(1-2D/(p-1)\) through
the screen predicts 3,564,794 open labels against 3,566,711 observed.
This diagnoses the screen's attrition only.

For each open label assign the rough-number heuristic
\[
                 r=\frac{e^\gamma\,44\log2}{2D\log(3sq)}.
\]
Assume independent success events. Order by increasing sq and add
\(-\log(1-r)\) until reaching \(\log 2\). The crossing occurs at
\(sq=15884389367\), with accumulated hazards 0.693147036 immediately
before and 0.693147267 after. The whole grid has a modeled 56.34%
chance, or **48.47%** with rates reduced by 20%.

The nominal 50% count allows 10.60 seconds per test in 365.25 days
on one device. The exponent \((N-1)/P\) in the proof still requires
over 332 million squarings by binary powering. The paired table
reduces repeated screening work. The time for a full primality test
at this size remains unmeasured.

The default replay checks the mask, controls, sample positions and
forecast. The flag below additionally rebuilds the entire scan.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskmiddenserectsignsample.py --rebuild
~~~
