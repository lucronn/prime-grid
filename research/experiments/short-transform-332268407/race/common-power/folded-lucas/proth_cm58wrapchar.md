# Two variable characters in the square grid

The [fixed square bit](proth_cm58wrapsquare.md) at a semiprime
\(n\equiv17\bmod24\) answers whether \(-1\) is a quadratic
nonresidue modulo \(n\). Varying its two characters produces a
one-sided randomized composite test. It takes **under 3.31
parity calls per composite in expectation**, with probability
below \(2^{-64}\) of passing any composite in the
[13,332,059-label pool](proth_cm58band25.md).

These costs count oracle calls. A direct parity still visits
\((n-1)/2\) positions. On semiprimes the variable oracle and
quadratic residuosity reduce to one another with one call and
Jacobi symbols. A fast evaluation on the sparse inputs is open.
[Replay](proth_cm58wrapchar.py)

## What can be extracted by varying just the modulus?

Extend the fixed arithmetic statistic to all positive odd \(n\),
\[
 S(n)=\sum_{p^e\parallel n,\ p\equiv7\bmod12}\lceil e/2\rceil\bmod2.
\]
It adds on coprime products and for any nonnegative \(t\) obeys
\[
 S(n^t)=(t\bmod2)S(n)+(\lfloor t/2\rfloor\bmod2)S(n^2).
\]
Indeed \(\lceil te/2\rceil=\lfloor t/2\rfloor e+
(t\bmod2)\lceil e/2\rceil\). Thus on products of powers of
pairwise coprime bases, all calls, even adaptive ones, follow
from at most two bits per base. GCD, LCM and exact quotient
inside this system take coordinatewise minima, maxima and
differences of exponents. On squarefree bases one bit suffices.

For \(n_i=1+29s_i^2 2^{332192807},\ s_i=3073+6i,\ 0\le i<2^{26}\),
a prime common to two different inputs divides \(s_i-s_j\) or
\(s_i+s_j\). The sum is \(2(3073+3(i+j))\) and the difference
is \(6(i-j)\), so every such odd prime is below \(2^{29}\).
After granting the complete small-prime data through that bound,
the remaining parts are pairwise coprime. This describes the
scope of the two-bit reduction. It permits additional methods
using nonmultiplicative arguments.

At exponent 295, the [351-bit example](proth_cm58wrapsquare.md)
has a prime and a semiprime ten positions apart whose prime
factors are all one modulo four. All powers give zero at both
inputs. Multiplying by the same coprime auxiliary bases preserves
the equality.

## A variable bit with a direct formula

For odd \(n>1\), let \(\ell_n(a)=[(a/n)=-1]\) for a unit \(a\),
using the Jacobi symbol. For units \(a,b\) define
\[
 M_n(a,b)=\sum_{p\mid n}\ell_p(a)\ell_p(b)\pmod2.
\]
Here \(p\) ranges over distinct primes. Put \(d_x=\gcd(x,n)\)
and use least nonnegative residues. Define
\[
 J_b(r)=[0<r<n/2]\,[\, [br]_n>n/2\,].
\]
Then a formula using just GCDs and residue operations is
\[
 M_n(a,b)=
 \sum_{\substack{1\le x\le(n-1)/2\\(d_x,n/d_x)=1}}
   \big(J_b([x^2]_n)+J_b([ax^2]_n)\big)\pmod2.                 \tag{1}
\]
The unitary-divisor condition removes exactly the partial
prime powers in \(d_x\).

To prove (1), fix \(r\ne0\bmod n\), put \(Q=n/\gcd(r,n)\),
and count the roots of each congruence before pairing \(x,-x\).
At \(p^e\parallel n\) with \(p\nmid Q\), the condition forces
\(x=0\bmod p^e\). At any other prime it forces \(x\) to be a
unit locally, so \(p^e\mid Q\) is necessary. There are then
either zero or two local roots by simple lifting. If \(Q\)
contains two primes, each count vanishes after halving and
taking parity. Thus \(Q=p^e\) is the only surviving possibility.
Exactly one congruence has roots if \(\ell_p(a)=1\), and
otherwise their parities cancel.

For \(Q=p^e\), write \(r=(n/Q)y\). Summing \(J_b(r)\) counts
the units \(0<y<Q/2\) that multiplication by \(b\) sends above
\(Q/2\) modulo \(Q\). The parity is \(\ell_p(b)\). Indeed this
counts the orientation reversals on opposite unit pairs, giving
the permutation sign on the full unit group. That group is
cyclic of even order, where translation has negative sign
exactly for a nonsquare. This proves the formula.

Without the unitary condition the same argument permits
\(Q=p^j,\ j=e,e-2,\ldots>0\). At a nonzero local valuation
\(e-j=2k\), the local root count is zero or \(2p^k\),
and inactive primes give odd multiplicities. The raw sum is
therefore
\[
 \widehat M_n(a,b)=
 \sum_{p^e\parallel n}\lceil e/2\rceil\ell_p(a)\ell_p(b)\pmod2.
\]
At \(a=-1,b=3\) this is \(S(n)\), since the two nonsquare
conditions intersect exactly at \(p\equiv7\bmod12\) for
\(p>3\). Here assume \(3\nmid n\). At \(n=17\cdot5^4\)
the raw oracle gives the prime prediction for **all** unit
pairs, as the contribution at 5 is even and the Jacobi
symbol depends only on 17. The corrected oracle rejects
at \(a=b=2\).

## Exact semiprime equivalence

Suppose \(n=pq\) for distinct odd primes. A Jacobi-positive
unit has local bit vector \(00\) or \(11\). It is a square
modulo \(n\) precisely in the first case. A Jacobi-negative
unit has vector \(10\) or \(01\). Taking dot products gives
the following rules.

| Jacobi signs of \(a,b\) | \(M_n(a,b)\) |
| --- | --- |
| Both positive | 0 |
| One positive, one negative | 1 iff the positive one is a nonsquare modulo \(n\) |
| Both negative | 1 iff \(ab\) is a square modulo \(n\) |

Conversely, a Jacobi-negative \(a\) converts the oracle into
a square test on arbitrary Jacobi-positive \(b\). At the
target residue class \(a=3\) works, and \(b=-1\) gives
\(S(n)\). This equivalence specifies the missing operation
on semiprimes and gives no complexity lower bound.

## Screening with independent units

For every prime and all units with both Jacobi signs negative,
\(M_n(a,b)=1\). Discard a label as soon as the answer is zero.
The family excludes proper prime powers, as in the
[square-grid derivation](proth_cm58wrapsquare.md). Hence a
composite has \(\omega\ge2\) distinct prime divisors.

Let \(E=(e_p\bmod2)_{p\mid n}\), where \(e_p=\nu_p(n)\).
The vector is nonzero since \(n=2\bmod3\) is nonsquare.
For a uniform unit, the local sign vector is uniform in
\(\mathbf F_2^\omega\) by CRT. Conditioning on negative
Jacobi sign makes it uniform in \(E\cdot A=1\). Such units
can be generated by rejection, and a proper GCD encountered
in doing so already rejects the input.

* In a pair call draw \(A,B\) independently in that affine
  hyperplane. Conditional on \(A\), \(A\cdot B\) is a fair bit
  unless \(A=E\), in which case it is one. The exception
  occurs only if \(E\cdot E=1\), then with probability
  \(2^{1-\omega}\). Thus the rejection probability is
  \(1/2-[E\cdot E=1]2^{-\omega}\).
* In a diagonal call take \(a=b\) from one fresh draw.
  Then \(A\cdot A=\mathbf1\cdot A\) is fair unless all
  exponents are odd, in which case it is one.

Use two pair calls and one diagonal call, repeated 34 times,
then up to 62 further pair calls, each with fresh randomness.
The maximum is 130 pairs and 34 diagonals. If \(\omega=2\)
and exactly one exponent is odd, the pass probabilities
are \(3/4,1/2\) respectively. Otherwise they are at most
\(5/8,1\). Thus the chance of any composite passing is at most
\[
 13\,332\,059\max\{(3/4)^{130}2^{-34},(5/8)^{130}\}<2^{-64}.
\]
This uses the union bound, allowing dependence across labels.
Summing the prefix survival probabilities gives respectively
3.217392 and 3.307693 as rounded-up bounds on expected
calls per composite. Each actual prime takes 164 calls.

For at most four primes and the earlier budget of 26,935,000
T4 seconds after setup, a proof and its repeat, the expected
call bound leaves about 0.610 seconds per call, including
sampling, GCDs and Jacobi symbols. This is a throughput target.
The direct sum in (1) is exponential in input length. An
independent proof remains necessary for a discovery.

## Controls

The direct GCD grid agreed with both factor formulas on 800
mixed probes over 100 moduli, including seven nonsquarefree
inputs, and on four extra sparse inputs. All 19,728 unit
pairs at \(65=5\cdot13\) and \(161=7\cdot23\) matched the
semiprime reduction by enumerating modular squares. The
power identity passed 3,400 checks. Exhausting all 246 nonzero
exponent-parity vectors with two through seven distinct primes
confirmed both rejection probabilities. Exact fractions checked
the stopping cost and population bound.

The final single-thread nice-19 replay used 0.545428 CPU
seconds internally, 0.98 seconds elapsed and 44,285,952
peak resident bytes. GPU and Colab use was zero.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B proth_cm58wrapchar.py
~~~
