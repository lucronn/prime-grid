# Consecutive states in the actual base-three power

## Protocol · December 21, 2026

The [mixed checkpoints](gfn_mixed_checkpoint.md) vary the
marked prime and the rescaled base in the comparison theorem.
Here fix **the prime, the multiplier three and the actual
incoming exponent e**. Vary the entering state, retaining
its dyadic projection, its class as an e-th power and a
projection on the retained odd axes. Append the actual
bits using literal three. Study every quadratic sign of
a sum or difference of two distinct states.

* Predict that the only restrictions on nonzero signs
  come from pairs of identical appended bits. At n steps
  expect rank \(n(n+1)-\binom{n_0}2-\binom{n_1}2\),
  where the subscripts count the two kinds of bits.
  Check this rank by direct evaluation at 65537 for every
  word through six bits, on the first 128 positive even
  and odd entering exponents separately. Only the rank
  is being tested at this small field. The large-field
  prediction is full joint support for 2,048 consecutive
  steps when the number of odd-part exponent bits read
  or remaining lies between one and 30% of the length.
* Also test the **unique actual entering state** at every
  eligible three-bit window of \(H=d^L/\mathrm{rad}(d)\)
  for reduced \(B=16d\). Require all four states to lie
  in the odd-part chain and the starting prefix to obey
  the same 30% condition. Take the signs of a cross-ratio
  and its complement at all eight signings of these four
  states, fixing the first positive. Include entering
  exponent parity and the three appended bits as side
  information. Compute every admissible 16-bit vector
  by direct enumeration of the twelve edge signs under
  the local equal-bit laws. Require every vector in each
  cell to occur on an actual certified prime, separately
  in both panels. Stop a panel on full support, keeping
  zero signs as inconclusive. This tests arbitrary Boolean
  decisions on a fixed vector, with no model fitting.
* Use odd primitive d coprime to three in [36001,110001)
  at L=4, then [110001,210001) at L=8. Check the first
  sixteen composite survivors of trial division to 4,095
  per panel for the same identities, verify every prime
  by FLINT and use literal modular fractions and Euler
  signs on the first prime of each panel. A missing word
  requires more analysis, never an automatic exclusion.
  No rate extrapolation or time saving from these finite
  support checks. Use one local thread only.

## All constraints from the local recurrence

Write \(p=1+B^L\) prime on the [shift-four grid](gfn_shift_four.md),
\(B=2^s d,\ d\) odd, \(F=2^{sL},\ D=d^L,\ L=2^{23}\).
Here \(4\le s\le10,\ 2^{39}<B<2^{40}\) and \(3\nmid B\).
Let \(W\mid D,\ W<2^{369}\) be the odd divisor used in
the [order proof](gfn_order_remainders.md), and \(H=D/W\).
Writing e for a positive binary prefix of H with j bits
left, use \(1\le j<\ell=\mathrm{bits}(H)\). Define
\[
 G=FW\gcd(e,H),\qquad
 x=3^e u^G,\qquad u\in\mathbb F_p^* .
\]
The actual entry is \(u=1\). All x are e-th powers,
since \(\gcd(e,p-1)\mid G\), and satisfy the **same**
\(x^{(p-1)/G}\) as the actual entry, hence also the same
\(x^{(p-1)/(FW)}\). In particular the full dyadic
projection and the Jacobi symbol are fixed. Every step
uses the same prime, bits, literal multiplier and
corresponding projections.

Take n more binary steps \(z_0=x,\ z_i=3^{b_i}z_{i-1}^2\).
For distinct indices \(a<b\) write \(m_{ab},p_{ab}\)
for the sign bits (negative is one) at
\(z_b-z_a,z_b+z_a\). Restrict to nonzero signs.
Whenever \(b_{a+1}=b_{b+1}\) and \(b<n\),
\[
 m_{a+1,b+1}=m_{ab}+p_{ab}+b_{a+1}\pmod2 .
\]
Indeed the next difference factors and \((3/p)=-1\)
as \(p=17\bmod24\). This holds with Jacobi symbols
at every composite on the grid too. Each relation
uses its own plus variable.

**Result.** For \(1\le n\le2048\) and
\(10\min(j,\ell-j)\le3\ell\), every assignment obeying
these laws occurs as u varies. With \(n_0,n_1\) the
counts of the two bits, its dimension is
\[
 r=n(n+1)-\binom{n_0}2-\binom{n_1}2.
\]
This includes steps continuing past H into the plain
suffix if those steps exist. The proof covers arbitrary
Boolean decisions and adaptive queries on the entire
vector. It tests implications from the retained data
and recurrence. Fixing the entering residue itself
requires separate evidence.

### Independence of the remaining signs

Write \(z_i=3^{c_i}x^{2^i}\), with \(c_i\) the integer
formed by the first i appended bits. Remove the known
sign of \(z_a\) from each observation. The factors
in x are
\[
      3^h x^k\pm1,\qquad h=c_b-c_a,\quad k=2^b-2^a .
\]
Group them by rational slope \(h/k\). Two factors at
different slopes cannot share a root even over the
algebraic closure. A shared root would give
\(3^{2(hk'-h'k)}=1\), whereas the order of three is
divisible by F and \(0<2|hk'-h'k|<2^{2n+1}<F\).
Substituting \(x=3^e u^G\) preserves disjointness
and each nonzero simple root lifts to G simple roots,
since \(p\nmid Gk\).

Within a slope \(v/w\) in lowest terms, scale x by
a fixed root of \(X^w=3^{-v}\) to reduce every factor
to \(Y^k\pm1\). For gap \(t=b-a\), \(k=2^a(2^t-1)\).
The starts a carrying a given gap and slope form a
consecutive interval. Indeed for fixed t moving from
a to \(a+1\) changes \(h/2^a\) by
\((b_{a+t+1}-b_{a+1})/2^{a+1}\). In any finite run
the first nonzero change dominates all later changes.
Equality of slopes therefore requires every intervening
bit pair to agree.

Keep all plus factors and only the first minus per
slope and gap. This removes exactly the relations
displayed above. In any nonempty subset within a
slope take the largest gap t. If any plus factor occurs
at that gap, take one with start a. A root of exact
order \(2^{a+1}(2^t-1)\) lies in this plus factor
alone. Its odd part exceeds any from a smaller gap,
its two-part distinguishes all the plus factors at t,
and the first minus permits at most \(2^a\) as
two-part. If no plus occurs at t, a root of order
\(2^t-1\) isolates the sole minus there. These orders
are prime to p. Each selected product has a simple
root, so is nonsquare.

### Quantitative support at physical size

The sum of degrees in u of the retained factors is
at most \(T=n(n+1)2^nG\). For \(e=\lfloor H/2^j\rfloor\)
the positive remainder \(H-2^je<2^j\) is divisible
by \(\gcd(e,H)\). Also \(e<2^{\ell-j}\). Thus
\[
 \log_2G < sL+369+.3\ell
 \le L(.7s+.3\log_2 B)+369.3 .
\]
Consequently \(\log_2(\sqrt p/G)>.8L-370\).
For \(n\le2048\),
\(r+n+\log_2(n(n+1))+3<4,198,430\).
Expand the indicator of a chosen set of retained
signs using quadratic characters. The Weil bound
on each nonempty product gives an error at most
\(T\sqrt p\) in the total count. Removing the zeros
of the retained factors and the point u=0 adds at most
\(T+1\). The dropped minus factors introduce no
further zeros by the exact factorization. Relative to
the main term \(p/2^r\) the combined error is smaller
than \(2^{-2500000}\). This concerns uniform u only.

## All signed cross-ratios

For each four distinct states take \(a,b,c,d\) to
be their independently signed values. A common sign
change is immaterial. Observe the bits for
\[
 R=\frac{(a-c)(b-d)}{(a-d)(b-c)},\qquad 1-R .
\]
The bits add edge signs along four-cycles because
\(\chi(-1)=1\). Set \(v_{ij}=m_{ij}+p_{ij}\).
Switching the sign at a vertex changes the cycle bit
by the sum of the two incident v values. Thus for
\(n\ge3\), an undetectable perturbation must have
all v equal to one common bit q. Conversely this
eliminates all responses to switching. At the
all-positive signing all cycles vanish precisely when
\(m_{ij}=a_i+a_j+c\) for bits \(a_i,c\), with \(a_0=0\).
Indeed all triangles through vertex zero then have
the same parity c, since two sharing another vertex
differ by a four-cycle. This also proves necessity
using the complete graph on \(n+1\) vertices.

The homogeneous equal-bit laws restrict this kernel
by \(a_i+a_j=c+q\) on each group of vertices in
1 through n with identical appended bits. Write k
for the number of nonempty groups. If any group has
size at least three, \(c=q\), and each group has
one free bit. Otherwise \(c,q\) are independent and
each group still has one free bit. Hence the rank
of the signed cross-ratios after the local laws is
\[
 r-k-1-[\max(n_0,n_1)\le2].
\]
In particular at n=3 the rank is **seven** for every
word, the same as with unrestricted edges. The sixteen
bits have exactly 128 possible vectors irrespective
of the three appended bits or the entering parity.

## Actual primes and controls

The [checker](gfn_prefix_relation.py) obtained the
predicted affine ranks in all 252 small panels on
32,256 entering states. Direct row reduction of the
cycle and equal-bit equations agreed for every binary
word from three through six steps. Enumeration of
the twelve edge signs confirmed the 128 vectors at
each triple. On the literal \(x=3^e\) panels, all
**2,048** combinations of parity, triple and vector
occurred separately at both exponents.

| L | Last d | Certified primes | Regular prime windows inspected | Regular composite controls | Inconclusive composite windows |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 4 | 56,315 | 697 | 10,745 | 392 | 0 |
| 8 | 129,191 | 228 | 11,439 | 1,090 | 4 |

A filled cell needs no further windows. No prime
window inspected had a zero. Every inspected regular
composite window over the 16 surviving composite inputs
per panel obeyed the local laws. The first prime in
each panel passed direct modular powering and direct
cross-ratio Euler tests. SHA-256 of ASCII L, d,
zero-based starting index, parity/triple cell and
vector, single spaces and LF at each first occurrence

~~~text
4 8a672cac89c9873a068e8981989b49d2a933e5d4b34cb97cbf11cf58d2f0bb73
8 319626588d697820cf6636587bb782308dd903ffe072d00a6b07bd4704247c9f
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --python 3.12 python -B -u gfn_prefix_relation.py
~~~

The first M4 run used .82 CPU / .91 wall seconds.
A replay including the general cycle-rank test used
.81 CPU / .83 wall, peak RSS 41,320,448 bytes. No
GPU, cloud work or full target test. No nonempty
regular vector cell on these panels permits guaranteed
rejection by this information alone. Even granting
free sign extraction and retention of the four states,
this gives 0% credited saving, 1.0000×. Keep the
[pooled estimate](gfn_sign_pairs.md#pooling-proof)
of 111,472.349 projected T4-years at roughly 50%,
with 1,578,477 primary tests, all retries, screening,
proof, independent checks and the same conditional
supply, density, lift and tariff assumptions. These
are support checks with dependent windows. A heuristic
classifier would require a separate matched yield
trial. A different exact test would need the literal
entering state beyond its fixed projections, or
observations outside these signed edges.
