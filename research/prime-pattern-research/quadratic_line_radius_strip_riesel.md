# A fixed Lucas trace and an Eisenstein marker on the Riesel line

## Protocol · 2026-12-18

Set \(a=166096406,\ D=2^a,\ Y=2^{25}\) and let \(P\)
be the product of all odd primes through \(Y\). Use
\(N=KD-1\) throughout \(D^2/2<N<D^2\), with \(N=1\bmod P\).
Include even multipliers. Test three predictions on these
equally sieved slots.

* The parity of the positive odd solutions of
  \(4u^2+3v^2=N\) marks every prime. Composite marks have
  form \(pf^2\) with \(p\) prime, \(f>1\) and \(v_p(f)\)
  even. Reject an error debit exceeding \(4\cdot10^{-8}\)
  per \(2^{23}\) uniformly placed slots, including all
  positions of complete windows.
* A single Lucas test with trace four certifies each hit
  with exactly \(3a-4\) modular squares. Check a separately
  scaled implementation and direct powering in the
  quadratic ring against trial division.
* The [dense schedule](quadratic_line_radius_strip_dense.md)
  transfers with its same conditional half-success bound.
  Charge both proof paths. Price fused additions and a
  1 ms linear-operation sensitivity case.

Check all \(N=7\bmod24\) below 32,768 against direct divisor
pairs and the prime-times-square classification. Test the
tempting replacement of the mixed theta series by
\(\Delta^7\). On toy lines take \(P=105\), \(a=5,\ldots,13\)
and all eligible positions. Check every complete interval
of widths 1, 2, 4 and 8 by an independently grouped norm
count, including descent from every odd answer. Reject any
disagreement between the proposed identities and controls.
These are exact tests, with no learned parameters or choice
of a winning cutoff. Use one low-priority local thread.

## Line and supply

Let \(k_0\) be the least positive residue of \(2D^{-1}\bmod P\).
Write \(Q=DP,\ C=Dk_0-1,\ K=k_0+Ph,\ N_h=C+Qh\). The indices
are consecutive from \(\lfloor(D^2/2-C)/Q\rfloor+1\) through
\(\lfloor(D^2-1-C)/Q\rfloor\). Their count \(H\) differs
from \(D/(2P)\) by at most one. Because \(K\) is integral,
the size cut is equivalent to \(D/2<K<D\). Every label is
7 modulo 8 and 1 modulo 3, hence 7 modulo 24. Each is a
unit at every prime through \(Y\). A common prime divisor
of two labels must divide the index difference, so every
interval of length at most \(Y\) is pairwise coprime.

The [rational replay](quadratic_line_radius_strip_riesel.py)
checks \(10^{100000000}<D^2/2<D^2<10^{100000001}\).
Every label has **100,000,001 decimal digits**. The
[wheel calculation](quadratic_line_radius_strip_ternary_line.md)
counts 2,063,687 primes from 5 through \(Y\), giving
2,063,688 odd primes after including three. Its bit bounds
apply to \(P/3\). Including all prime divisors of \(Q\)
in the totient ratio gives
\[
 48284613.14<\log_2(P/3)<48574160.90,\qquad
 2^{117000000}<H<2^{119000000},\qquad
 .03225094861<V=\varphi(Q)/Q<.03247138845.
\]
The local product model \(1/(V\log N_h)\) gives
\(1.1219496\)–\(1.1296183\) primes per \(2^{23}\)
positions. This is a prediction about this one class.
The inequalities for \(H\) and \(V\) supply no lower
bound on its actual prime count.

## Why the mixed series works

Use the Eisenstein ring \(\mathbb Z[\omega]\), where
\(\omega=(-1+\sqrt{-3})/2\). Its norm \(r^2-rs+s^2\)
is Euclidean since rounding the two coordinates of a
quotient leaves norm at most \(3/4\). Every nonzero ideal
is principal. Each ideal of odd norm has six generators.
Modulo two the ring is the field of four elements, and
the six units \(\pm1,\pm\omega,\pm\omega^2\) map two to
one onto the three nonzero classes. Exactly two generators
per ideal reduce to 1. These are precisely the elements
\(x+y\sqrt{-3}\) with \(x,y\) of opposite parity, by
writing them as \((x+y)+2y\omega\).

If \(N=7\bmod24\), the only possibility for
\(x^2+3y^2=N\) modulo eight is \(x^2=4,\ y^2=1\).
Thus \(x=2u,\ y=v\) with both \(u,v\) odd and nonzero.
The four choices of signs per positive solution give
twice as many elements as there are ideals. In other
words the positive count is half the ideal count.

For a rational prime different from three the polynomial
\(z^2+z+1\) has two roots at \(p=1\bmod3\) and none at
\(p=2\bmod3\), by the order-three condition. A split
prime of exponent \(e\) contributes \(e+1\) choices for
the ideal. An inert prime contributes one at even \(e\)
and zero at odd \(e\). If an inert exponent is odd there
are at least two such exponents since \(N=1\bmod3\).
Then \(4\mid\tau(N)\) and there are no solutions.
Otherwise the ideal count differs from \(\tau(N)\) by
an odd factor. Since \(N\) is nonsquare the halving
is integral in both cases.

Put \(\Delta(q)=\sum_{u>0,\ u\ {\rm odd}}q^{u^2}\)
over the binary field. The fourth power multiplies square
exponents by four, so
\[
 [q^N]\Delta(q)^4\Delta(q^3)
 =\#\{u,v>0:4u^2+3v^2=N\}\bmod2
 =\tau(N)/2\bmod2.
\]
The right side is odd exactly when one prime has exponent
1 modulo 4 and every other exponent is even. Equivalently
\(N=pf^2\) with \(p\) prime and \(v_p(f)\) even. This covers
imprimitive points too. Every prime is marked. A window
of length \(n\) starting at \(h\) therefore has parity
\[
 [q^{N_{h+n-1}}]\Delta(q)^4\Delta(q^3)
                    (1+q^Q+\cdots+q^{(n-1)Q}).
\]
The same coefficient with new endpoints applies to each
child. The factor \(\Delta(q^3)\) matters. Replacing it
with \(\Delta(q)^3\) misses the prime 31 and marks 55.

## Composite debit

Overcount all \(N_h=pf^2\) with \(f>1\). Every prime
dividing \(f\) exceeds \(Y\). Set \(T=2^{128}\) and
\(W=2^{111000000}\).

1. For \(f\le T\), the prime lies in the reduced class
   \(Cf^{-2}\bmod Q\) on an interval of length
   \(y=D^2/(2f^2)\), with \(y/Q>2^{116999700}\).
   The [interval Brun–Titchmarsh bound](https://doi.org/10.1112/S0025579300004708)
   gives at most \(2y/(\varphi(Q)\log(y/Q))\) primes.
   Divide by \(H\) to get at most
   \[
      \frac{2(1+2^{-100})}{V\cdot116999700\log 2}\frac1{f^2}.
   \]
   Through \(Y^2\) the possible \(f\)'s are prime. The
   primes in \((2^j,2^{j+1}]\) divide the central binomial
   coefficient \(\binom{2^{j+1}}{2^j}<2^{2^{j+1}}\).
   Thus there are at most \(2^{j+1}/j\) of them. Summing
   their inverse squares from \(j=25\) gives at most
   \(4/(25Y)\). Add \(1/(Y^2-1)\) for all larger integers.
2. For \(T<f\le W\) the condition \(f^2\mid N_h\) permits
   just one class of \(h\bmod f^2\). Summing
   \(1/f^2+1/H\) gives at most \(1/T+W/H\).
3. If \(f>W\) then \(p<D^2/W^2\). For fixed \(p\) the
   relation \(f^2=-p^{-1}\bmod D\) has at most four roots.
   For any two odd roots \(f,g\), one of \(f-g,f+g\)
   is 2 modulo 4 and the other is divisible by \(D/2\).
   Hence \(f=\pm g\bmod D/2\). Since \(f<D\), these roots
   cost at most \(4D^2/(W^2H)\) in total. Both this and
   \(W/H\) are below \(2^{-150}\).

Using the wheel lower bound gives a population fraction
below \(3.64626\cdot10^{-15}\). Each fixed position of
a uniformly placed length-\(n\) window costs at most
\(H/(H-n+1)<1+2^{-100}\) times this for \(n\le2^{23}\).
A union bound over \(2^{23}\) planned positions charges
less than **\(3.05871\cdot10^{-8}\)** for any composite
mark, including repeated or overlapping windows. Descent
uses positions already covered.

## Fixed-trace proof and replay

Take \(\alpha=2+\sqrt3\), of norm one, and
\(V_m=\alpha^m+\alpha^{-m}\), with
\(V_0=2,\ V_1=4,\ V_{m+1}=4V_m-V_{m-1}\). On this line
the [Lucas criterion](dyadic.md) specializes to
\[
          N\ \text{prime}\quad\Longleftrightarrow\quad
          V_{(N+1)/4}=0\bmod N.
\]
Indeed a prime \(N=7\bmod24\) has \((3/N)=-1\) and
\((2/N)=1\). Frobenius gives \((1+\sqrt3)^{N+1}=-2\).
Since \(\alpha=(1+\sqrt3)^2/2\), Euler's criterion gives
\(\alpha^{(N+1)/2}=-1\), implying the trace condition.
Conversely at every prime divisor \(p\) a zero trace
forces the same negative half-power. Therefore the order
of \(\alpha\) contains the entire two-part of \(N+1\),
at least \(D\). Frobenius fixes or inverts \(\alpha\),
so \(D\mid p-(3/p)\). In particular \(p\ge D-1\).
If \(p=D-1\), reducing \(KD-1\) gives \(K=1\bmod D-1\),
impossible for \(D/2<K<D\). Thus every divisor prime is
larger than \(\sqrt N\), proving primality.

For a square-only path put \(W_m=V_m/2\). Expansion of
the trace gives \((V_{m+1}-V_m)^2=2(V_{2m+1}-2)\), so
\[
 W_{2m}=2W_m^2-1,\qquad W_{2m+1}=(W_{m+1}-W_m)^2+1 .
\]
Start at \((W_1,W_2)=(2,7)\). Each remaining bit of \(K\)
requires the middle index and one even neighbor, two
squares. Double another \(a-2\) times to reach \(KD/4\).
For the second path use the full traces, starting at
\((4,14)\), with \(V_{2m}=V_m^2-2\) and
\(V_{2m+1}=(V_{m+1}-V_m)^2/2+2\). Halve a reduced
residue by adding \(N\) if odd before shifting. These
paths share the trace identity. Separate quadratic-ring
powering checks it on the small controls.

Both paths use \(2(a-1)+a-2=498289214\) modular squares.
Charge a subtraction, a double or half, and two constant
adjustments per prefix bit. The first tail costs a double
and decrement per step, the second a subtraction. This
gives 996,578,428 and 830,482,024 linear operations.

## Conditional cost and controls

At the [dense schedule's](quadratic_line_radius_strip_dense.md)
level \(z=2^{55000000}\), all labels exceed \(z\),
the step contains exactly the prime divisors through \(Y\)
and \(H>2^{117000000}\). The same endpoint and two-root
estimates apply. The replay checks directly that
\(1/(V\log z)+2^{-120}<8.14\cdot10^{-7}\) and
\(2/(V\log z)^2+2^{-120}<1.33\cdot10^{-12}\).
The 2,047 independent uniform windows of width 4,096
use 30,449,157,752 random bytes, with rejection probability
below \(2^{-104}\) in total. The 11 groups use at most
23 parity replies and 2,059 interval visits including
descent. With the existing \(10^{-7}\) composite debit
the floor is **.510007719612**, conditional on at least
.87 true primes per \(2^{23}\) population entries and
the ability to evaluate all replies and certify a hit.
The fixed witness needs one proof and one replay.

Use the [T4 extrapolation](quadratic_line_proth_density.md)
of 6.6899224 ms per modular square. Reserve 75 days for
sieve and step construction, random starts, endpoint
and label generation, validation and retries, plus 1 ms
per planned slot. There are 8,384,512 planned slots.
The two time allowances divide the same remaining balance.
The model has zero training and inference costs.

| Linear price | Proof days | Replay days | Seconds per reply | Seconds per visit | Direct T4-years |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fused | 38.5824 | 38.5824 | 799,155 | 8,926 | 544,102–547,821 |
| 1 ms | 50.1168 | 48.1944 | 719,718 | 8,039 | 706,764–711,596 |

The direct model draws indices with replacement from this
same sieved population. The two endpoint rates imply
5,147,350–5,182,532 trials for 50% success under that
model. Charge one proof path per trial and one independent
replay, plus the same reserve and per-trial overhead.
The direct costs are projections. The modular square
time, unconditional prime mean and affordable interval
access remain unverified.

The [small replay](quadratic_line_radius_strip_riesel.py)
checked all 1,366 indicated inputs. The mixed marker
retained all 439 primes and marked 80 composites.
The \(\Delta^7\) control missed 216 primes and marked
440 composites. On the toy sieved lines exponents 5–10
gave 9 labels and 3 primes. Exponents 11–13 gave 68
labels and 18 primes, with one additional composite mark.
On that latter range the exact marker retained 18/18
primes in 19/68 slots, a descriptive \(68/19\) enrichment
against uniform selection on the same slots. The direct
marker itself scans square coordinates. None of that
enrichment is credited as a running-time gain.
All 77 trace checks, including 38 even multipliers,
256 interval comparisons and 100 odd descents agreed.

For every odd \(u<D/2\), the congruence
\(v^2=-(1+4u^2)/3\bmod D\) has four roots since the
right side is 1 modulo 8. Indeed an odd square root
modulo \(2^j\) can be lifted to \(2^{j+1}\) by choosing
between it and its translate by \(2^{j-1}\), for
\(j\ge3\). Thus a scan over those \(u\)'s before applying
the odd wheel already has \(D/4\) inputs. The next
decisive test is a way to count the entire congruence
class with both norm endpoints in the visit allowance.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B quadratic_line_radius_strip_riesel.py
~~~

The first bound check stopped because the coarse wheel
enclosure alone gives \(1/V<31.01\). Direct checks against
the required single and pair caps then passed. The two
M4 runs used .09 and .15 CPU seconds, .11 and .16 wall
seconds, peak 22,872,064 bytes RSS. No GPU or cloud runs.
