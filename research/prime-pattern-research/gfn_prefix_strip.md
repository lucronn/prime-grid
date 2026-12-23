# A uniform test for one pair of states in the middle of the power

## Protocol before the strip test · December 21, 2026

The [common-witness comparison](gfn_prefix_common.md) leaves
a short interval of starting positions unresolved even for
one pair. Keep the same prime, all orders, the full-side
condition, the first 24 dyadic bits and the actual proof
endpoint. For **each** difference of strict prefixes of H
with gap 1 through 2,048 predict that the ratio of the
corresponding states varies on a coset of index less than
\(\sqrt{p-1}/2^{64}\). This would give all four regular
quadratic sign pairs everywhere for a varying witness.
It is a separate claim for each pair. Test the stronger
margin allowing all signs of the first 27 differences
of powers of that ratio from one.

* A possible failure requires an extremely long locally
  periodic bit string and a divisor of H having only two
  separated groups of bits after a small multiplication.
  Compare the valuation and integer identities against
  exact arithmetic on small odd H. Require adversarial
  examples where periodicity holds, including a large
  common divisor and an opposite-sign remainder.
* Use the [entire shift-four strip](gfn_shift_four.md#inventory-and-the-shared-calculation),
  with \(166096403\le\tfrac12\log_2(p-1)<166596420\),
  \(4\le s\le10\) and all odd prime divisors of d between
  5 and 2,017. Check **every** prime in the range and an
  exhaustive cover of the log interval. Work only on
  small powers of these known primes. Never construct H.
  Require an exact integer certificate for every cell
  and an adversarial check against brute force on small
  instances. Any inconclusive cell must stay open or get
  a separately verified tighter bound.
* Compare band widths 16,384 through 131,072 in powers
  of two on q = 5, 101, 839 and 2,017 for the time of
  generating and checking the same type of certificate.
  Choose by CPU cost for the whole strip. Use the inverse
  power of two so that the bounded denominator depends
  on the 2,048-step horizon, independently of band width.
  Check the final inequality on the exact integers even
  when using only leading bits to seek a witness.
* Test the character counts at independently proved
  reduced primes. Separate the two signs of one ratio,
  products of its powers, and conditioning on the signs
  of the literal witness. No candidate label is inferred
  from a coverage result. No device trials or cloud use.

## A single pair gives a short integer relation

Let \(M=p-1=(2^s d)^L=2^T WH,\ L=2^{23},\ T=sL\).
Use the [same side products](gfn_prefix_common.md#why-the-terminal-constraint-matters)
\(W\mid W_*<2^{369}\). Put \(m=2^{24}W_*,\ U=M/m,\ u=T-24\),
\(A=\tfrac12\log_2 M,\ \ell=\operatorname{bits}(H)\).
Take any strict positions \(1\le x<x+t<\ell\), \(t\le2048\).
Put \(j=\ell-x,\ e_x=\lfloor H/2^j\rfloor,\ E=e_{x+t}-e_x\).
The goal here is the integer inequality
\[
                  D=m\gcd(E,U)<2^{A-64}.
\]
It concerns the exponents and requires no primality assumption.

Suppose the inequality fails. Set \(\tau=v_2(E)\),
\(g=\gcd(E,U/2^u)\), so \(g\mid H\), and write \(G=\log_2 g\).
As in the [single-core certificate](gfn_prefix_period_cf.md#from-a-bad-pair-to-two-short-integers),
\[
 G>A-457-\min(\tau,u),\quad
 r=E/(2^\tau g),\quad z=((2^t-1)H-2^j E)/g .
\]
Both small-group coefficients r and z are odd integers,
\(r>0\). The numerator of z equals
\(2^t(H\bmod 2^{j-t})-(H\bmod 2^j)\), of magnitude below
\(2^j\) and odd. Since \(E<2^{x+t}\) and \(\ell<2A-T+1\),
\[
 \log_2 |rz|<\ell+t-\tau-2G
              <t+891-|\tau-u| .
\]
In particular \(\tau>u-t-891\). The last \(\tau\) bits
of the two prefixes must agree. Equivalently the binary
word of H, padded on the left with zeros, has period t
from position \(x-\tau+1\) through \(x+t\), with a mismatch
at the preceding pair. Even at shift four this would need
more than 33 million positions.

Let \(b=j+\tau\). Since \(j>G\), \(b>A-457\), while
\[
 b+\log_2 r<\ell+t-G<A+t+434 .
\]
For \(a_0\le A<a_0+w\) with integer endpoints, put
\(b_0=a_0-456,\ R=2^{b-b_0}r,\ B=2^{2940},\ C=B2^w\).
We obtain
\[
        2^{b_0}R+z=(2^t-1)H/g,\qquad 0<R<C,\quad 0<|z|<B .
\]
This implies \(\log_2(H/g)>166096403-457-2048-1\).
The at most nine distinct prime factors of H lie between
5 and 2,017. At least one supplies over 18 million bits
of prime power in \(H/g\). It suffices to rule out the
displayed relation modulo a much smaller power of each
possible prime.

## Certifying a whole band at once

Choose \(Q=q^k\) with
\(w+5976<\operatorname{bits}(Q)\le w+5987\).
Put \(c=2^{-b_0}\bmod Q\). A solution requires
\(cz+R=hQ\) for some integer h. The reason for taking
the inverse is that the multiplier z now has the same
small bound even when the covered band is wide.

Find coprime integers a and s with
\[
                s\ge B,\qquad |sc-aQ|B+sC<Q .
\]
Then \(|(sc-aQ)z+sR|=Q|sh-az|<Q\), so \(sh=az\)
and \(s\mid z\), impossible. This is an integer check.
To find the pair, take a rational approximation to
the leading 5,970 binary places of \(c/Q\) with denominator
at most \(2^{2980}\). Verify the inequality against
the full values. Moving one band to the left multiplies
c by \(2^w\bmod Q\). Independently check both extreme
values by modular powers.

The [driver](gfn_prefix_strip.py) bounded the two strip
endpoints by rounding successive squares of the minimum
and maximum bases in both directions. The four-prime
pilot used .065553, .053226, .073267 and .137033 M4
CPU seconds at widths 16,384, 32,768, 65,536 and 131,072.
Use **32,768**, giving 16 adjacent half-open bands
covering the entire range. The last
band extends above the largest possible A.

**All 4,864 certificates passed** across 304 possible
primes. The shortest s had 2,969 bits. The left side
of the size test had at least 29 fewer bits than Q.
SHA-256 of s as 384-byte big-endian records by increasing
q and decreasing band was

~~~text
a3caef95ec82f5c8d5757cc74754356845d20127e5d7d1ebb895609b798281ef
~~~

An independent check used \(P=2^{5944}\) and
\(y=\lfloor cP/Q\rfloor\). A solution would have
\(|y z-hP|<B+PC/Q<2B\). The difference of two
[integer floor sums](gfn_window_locator.py), summing
\(\lfloor(yi+2B-1)/P\rfloor-\lfloor(yi-2B)/P\rfloor\)
for \(1\le i<B\), was zero on each of 20 controls.
They used all four widths at (q, zero-based band)
equal to (5,0), (11,1), (271,2), (839,3) and (2,017,last).
Independent interval logarithms gave endpoints
166,096,548.489152719 and 166,596,348.537569513
to the shown precision.

## Which observations can coexist?

Assume now p is prime and three passes the full-side
condition. Take \(X=3v^m\) with v varying through the
nonzero field. Every state \(X^{e_i}\) has its literal
order and the terminal proof endpoint is fixed. Set
\(Y=X^E\). The image is the coset
\(3^E(\mathbb F_p^\times)^D\), uniformly covered.
The signs of the sum and difference of the two states
are those of \(Y\pm1\) times the known sign of
\(X^{e_x}\).

In fact all \(2^{27}\) sign vectors of \(Y^i-1\),
\(1\le i\le27\), occur. For any nonempty product
a primitive root of the largest selected order gives
a simple root. Substituting \(Y=3^E t^D\) preserves
simplicity. The degree sum is at most \(378D\).
There are no zeros in the image since the order
of X exceeds \(M/2^{333}\) and \(27E\) is smaller.
The multiplicative Weil bound and the sign expansion
bound the absolute difference in probability from
\(2^{-27}\) by \((378D\sqrt p+1)/M<2^{-54}\).
Taking the first two coordinates gives the two signs
since \(Y^2-1=(Y-1)(Y+1)\). This proves full support
for **one pair at any strict positions within the
gap bound**. It gives no joint law for different pairs.

### Also imposing the 27 literal signs

Let \(f=\gcd(E,U)\), the number of X in each fiber.
For a nonempty product A of the signs of \(X^i-1\),
\(1\le i\le27\), and any function F of Y bounded by
one in magnitude, Cauchy–Schwarz on the fibers gives
\[
 |\mathbb E[A(X)F(Y)]|^2\le
   \frac1f\sum_{\xi^f=1}\mathbb E[A(X)A(\xi X)] .
\]
Indeed the right side is the mean square of the
average of A within a fiber. The odd-multiplicity
root set of its polynomial is nonempty with at most
378 points. At most 378 rotations can preserve this
set, by considering the possible images of one point.
Otherwise the product has an odd-multiplicity root,
and the polynomial after substitution for X has degree
at most \(756m\). Thus the right side is bounded above by
\[
                  378/f+(756m\sqrt p+1)/M .
\]
For \(f\ge2^{128}\) the correlation is below \(2^{-59}\).
Use F as the indicator of a specific Y vector.
Expanding any prescribed X vector gives a joint
probability at least
\(2^{-27}(2^{-27}-2^{-54})-2^{-59}>0\).
This includes the [27 literal signs](gfn_prefix_anchors.md).
The small-fiber case requires a separate argument.
For instance \(E=1\) identifies the two sets of signs.
The middle-window result without those anchors holds
for every f.

## Controls and cost

Brute force on 24,366 small rectangles found 4,144
with solutions. All 14,100 positive certificates were
sound and doubling the rational numerator and denominator
was rejected. The 79,998 prefix controls included 649
with \(\tau\ge3\) and \(g\ge5\) using \(g=\gcd(E,H)\).
At \(H=85,x=2,t=4\) and \(H=215,x=4,t=2\) the common
values were \(E=40,\tau=3,g=5,r=1\), with z equal to
−1 and +1 respectively.

At the trial-proved primes 21,317 and 470,597 with
primitive witness three the reduced test used
\(m=2q,\ q=73,7\), respectively. All 15 and 91
strict pairs had four sign outcomes. Only 41 of
the latter met even the weaker 32-fold margin.
At the second prime all 21 second-moment identities
for the seven nonempty products of three anchors and
fiber sizes 1, 7 and 49 held by exact enumeration.
Fixing the first three X signs to their literal values
left 1, 4 and 4 two-sign cells at E equal to 1, 7 and
49. The tiny fields check identities and examples.
The large-field estimates follow from the proved bounds.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_prefix_strip.py
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_prefix_strip.py --pilot
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_prefix_strip.py --width 32768
~~~

The measured full strip used 5.21 M4 CPU / 5.49 wall
seconds, peak RSS 39,518,208 bytes. Including controls,
an initial argument type error and the pilot, the total
was 7.97 CPU / 8.50 wall seconds, peak 42,975,232 bytes.
The independent band checks used another 1.90 CPU /
2.14 wall seconds, peak 35,225,600 bytes. No target
power, device or cloud use. The result concerns alternative
witnesses and supplies no test of the unique value three,
no new candidate exclusion and no timing credit. Keep the
[existing price](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
including screening, retries, proof and independent replay.
