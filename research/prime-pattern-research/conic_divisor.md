# Short trace certificates on the minus progression

## Protocol · 2026-12-16

The [conic experiment](conic_sign.md) singles out prime
divisors congruent to either sign of one modulo a high
power of two. Test whether a continuant approximation
rules out *every* proper divisor in those classes.
Normalize \(N=2^n k-1\) with odd \(k<2^d\).
Require \(N+1\) neither square nor cube. For TF28 take
\(d=28,\ n\le332192835\). Try first \(4S-n\ge70000\)
and then the independently suggested margin 68210.

* Write \(A=2^L\) for the exact power dividing a
  hypothetical factor minus its sign, \(L\ge S\).
  Check both signs and the square and cube exceptions.
  In the balanced case seek integer approximations to
  a positive quadratic root with alternating continuant
  digits \(2^{4L-n}h,h\). Require explicit determinant,
  valuation and first-crossing bounds with integer
  target constants. Reject on any gap in the argument.
* For \(n=12,\ldots,48\) and odd \(1\le k<16\),
  take the first sufficient threshold from the proof.
  Scan all possible smaller divisors in both residue
  classes until the square-root bound. Count exceptions
  and also test weaker thresholds. Independently test
  continuant identities by polynomial reduction and
  direct integer evaluation, including low precision
  and the possibility of zero errors. Use small exact
  integers or bit lengths at the target.
* For every odd \(5\le N<512\) and \(2\le S\le8\)
  count all trace certificates exhaustively. Compare
  to the local order prediction, including prime powers,
  malicious traces and small composite false positives
  below the required threshold. Check trace generation
  and a shifted independent recurrence against the existing
  Lucas V proof and U replay on small progression inputs.
  Include physical bit flips and genuine alternative roots.
  Compare the arithmetic cost to full and half replays,
  accounting for the cost of generating the checkpoint.
  Price the same TF28 supply, timing sensitivities and
  reserve as in [the binomial probe](binomial_probe.md).
  Credit only verified savings. No new training or holdout.

## Divisor exclusion

Let \(N=2^n k-1\) with \(n\ge5,\ k\) positive odd,
\(k<2^d,\ d\ge1\). Suppose \(N+1\) is neither
a square nor a cube. For an integer \(S\) set
\[
 c=4S-n,\qquad R=\left\lceil(S-1)/c\right\rceil .
\]
The following are sufficient conditions for **no**
divisor \(1<q<N\) with \(q\equiv\pm1\bmod 2^S\):
\[
 c>0,\qquad c\ge 2Rd+2,\qquad
 S\ge\max(3d+4,\ 2d+2\lfloor\log_2 R\rfloor+2).
\]
Using an upper bound for \(n\) when checking these
inequalities only strengthens the conditions. The same
holds for an upper bound on \(d\).

For the [TF28 block](eta.md), absorb the multiplier's
powers of two into \(n\). The [ordinary sieve](dyadic_sieve.c)
excludes all square and cube exceptions. The verifier
can recheck these from the odd part of the multiplier
and the exponent, without trusting the sieve. At
\(n\le332192835,\ d=28\), **\(S=83065262\)** gives
\(c\ge68213,\ R\le1218,\ 2Rd+2\le68210\).
The threshold 83065709 with margin 70001 works too.

### Reduction to an integer approximation

Take the exact \(L=v_2(q-\epsilon)\ge S\) for the
appropriate \(\epsilon=\pm1\), and put \(A=2^L\).
If \(L\ge n\), the cofactor has the opposite sign
modulo \(2^n\). For \(n>d+1\), their product is
at least \((2^n-1)^2>N\). If \(n\le d+1\), already
\(2^L-1>N\) by the size condition. Thus \(L<n\).
Modulo \(2^{L+1}\) the cofactor has exact valuation
\(L\) from its opposite sign. Write
\[
 N=(Aa-1)(Af+1),\qquad 2^{n-L}k=Aaf+a-f
\]
with \(a,f\) odd and positive. Equality \(a=f\)
would give a square. If \(2L\ge n\), then
\(|a-f|\ge2^{n-L}\), and the right side is at least
\((A-1)af\ge(A-1)2^{n-L}\), impossible.

Hence \(2L<n\), so \(h=|a-f|/A\) is a positive
integer. Put \(u=\min(a,f)\) and let \(\sigma\)
be the sign on the factor \(Au+\sigma\). Then
\[
 N=(Au+\sigma)(A(u+Ah)-\sigma),\qquad
 2^{n-2L}k=u^2+h(Au+\sigma).
\]
The right side is at least \(A\) and exceeds \(Auh/2\).
If \(3L\ge n\), these bounds give \(3L-n<d\)
and \(u,h\le2k\). But \(2^{n-2L}\) divides
\(u^2+\sigma h\) and exceeds \(2^{L-d}\), whereas
\(u^2+h\le4k^2+2k<2^{2d+3}\).
Thus \(\sigma=-1,\ h=u^2\), giving the excluded
cube \(N+1=(Au)^3\). This step works also when
\(2^{n-3L}k\) is fractional.

In the remaining case \(3L<n\), put
\(b=4L-n,\ E=2^b,\ D=2^{n-3L}k=kA/E\).
Here \(D\) is even, \(h\) is odd by reduction
modulo two, and \(h<2D/u<A/2\). Therefore
\[
 w=(u^2+\sigma h)/A=D-uh
\]
is an integer greater than \(-1\). Zero again
gives a cube. Consequently \(u^2>A/2\),
\(D\ge u\), and \(b<(L+1)/2+d\).

Let \(y>0\) solve \(y(y+h)=k/E\). Subtraction gives
\[
 |u-Ay|=\frac{h}{u+Ay+Ah}<1/A.
\]

### Alternating continuants

Start \((p_{-1},p_0)=(1,0),\ (q_{-1},q_0)=(0,1)\).
For either sequence use
\[
 x_j=c_j x_{j-1}+k x_{j-2},\qquad
 c_j=\begin{cases}Eh&j\text{ odd},\\h&j\text{ even}.\end{cases}
\]
The quadratic equation and induction give
\(q_j y-p_j=(-1)^j E^{\lceil j/2\rceil}y^{j+1}\).
Adjacent errors have opposite signs, and the absolute
adjacent determinant is \(k^{j+1}\). Thus
\[
 I_j=q_j u-Ap_j,\qquad
 |I_j|<q_j/A+A k^{j+1}/q_{j+1}.
\]
Even-index \(q_j\) are odd, so \(|I_j|\ge1\) there.
For odd indices,
\[
 q_{2i+1}/(Eh)\equiv(i+1)k^i\pmod E.
\]
Indeed \(q_{2i}\equiv k^i\bmod E\) and the recurrence
for the displayed quotient adds this term to \(k\)
times the previous quotient.

Let \(t\) be the first index with \(q_t\ge A/2\).
Since \((L-1)/(4L-n)\) decreases in \(L\) for \(n>4\)
and \(q_{2i+1}\ge E^{i+1}\), we have
\(1\le t\le2R-1\). Thus \(E>4k^{t+1}\).
For odd \(j=2i+1\le t\) the preceding congruence
gives \(v_2(q_j)=b+v_2(i+1)<L\), since
\(v_2(i+1)\le\lfloor\log_2 R\rfloor<b\) and
\(b<(L+1)/2+d\). Therefore \(I_j\) has this same
valuation and \(|I_j|\ge E\).

* For even \(t\), \(|I_{t-1}|<1/2+2k^t<E\).
* For odd \(t\) with \(q_t<EA/2\), monotonicity gives
  \(|I_t|<E/2+2k^{t+1}<E\).
* Otherwise \(t\) is odd and \(q_t\ge EA/2\), so
  \(|I_{t-1}|<1/2+2k^t/E<1\).

Each contradicts its corresponding lower bound.
The argument only uses the continuants in the proof.
A verifier checks the small inequalities directly.

## A short deterministic certificate

Supply any residue \(x\) in the canonical range
and check \(F^{\circ(S-2)}(x)=0\bmod N\) where
\(F(X)=X^2-2\). At any prime \(p\mid N\), a root
\(z\) of \(Z^2-xZ+1\bmod p\) satisfies \(z^p=z\)
or \(z^p=z^{-1}\). Trace doubling and the zero end
point give \(z^{2^{S-1}}=-1\), hence exact order
\(2^S\). This forces \(p=\pm1\bmod2^S\). The preceding
theorem forces \(p=N\). This argument accepts an
untrusted trace and does not assume its provenance.

For TF28 primes, \(N=7\bmod24\), and
\(\gamma=2+\sqrt3\) has norm one. The identity
\((\gamma+1)^2=6\gamma\) and Frobenius give
\(\gamma^{(N+1)/2}=(6/N)=-1\).
The ordinary Lucas proof already generates the trace
of \(\gamma^{(N+1)/2^S}\). Save it after the short
multiplier ladder and \(n-S\) doublings in normalized
coordinates. For an independent implementation start
\(z=x-2\), iterate \(z\gets z(z+4)\) for \(S-2\)
steps and require \(-2\). This verifies primality
independently of the original run's prefix. Reproducing
the particular prefix still costs its original length.

Over an odd prime field the accepted traces are pairs
of inverse primitive \(2^S\)-th roots when the order
divides \(p-1\) or \(p+1\). There are \(2^{S-2}\)
distinct roots, the degree of the polynomial, so each
lifts uniquely to any prime power. Otherwise there
are none. CRT multiplies these counts. On a TF28 prime
a uniform guess succeeds with probability less than
\(2^{-249127546}\). Applying a nonconstant degree-\(D\)
rational map to a uniform field seed improves this bound
by at most a factor \(D\), by counting preimages away
from poles. The saving applies to checking a success.

## Checks and prices

Run `python3 -B conic_divisor.py`. Polynomial reduction
in the ring with \(z^2+Eh z-kE=0\) independently
checks 8,000 error identities and determinants. Direct
binomial expansion checks the odd denominators, with
3,200 valuation checks and 640 outside that guard.
The divisor scans made 718,677 divisions. No violation
among 252 eligible inputs. The threshold caught proper
divisors on 27 square and five cube exceptions, including
127 at \((n,k,S)=(14,1,7),(21,1,7)\).
Using only \(\lfloor n/4\rfloor+1\) fails on ten eligible
inputs, including \(111\mid5\cdot2^{13}-1\).

All 458,724 trace trials in 1,778 modulus/threshold
pairs matched the predicted counts. There were 828
acceptances and 12 composite pairs with witnesses at
\(S\ge3\), e.g. \(x=10,\ S=3,\ N=49\). This illustrates
the need to check the input conditions. On 81 eligible
progression tests with \(N=7\bmod24,\ S\le n\), V, U
and the saved trace agreed on 14 primes. Of 385 one-bit
edits, one gave a second valid root, confirmed by
direct indexed trace evaluation. An independent proof
checks the mathematics of the supplied value, while
file integrity needs a separate hash.

At the [historical surrogate rate](binomial_probe.md)
the 332,192,983-product first run costs 25.72159 days.
A conservative square-root bound gives a 166,096,417-step
replay at 12.86079 days. The new certificate uses
83,065,260 steps, 6.43171 days, and one trace of at most
41,524,105 bytes. This saves 19.28987 days against full
replay or 6.42907 against the elementary shorter replay.
At 1, 2 and 3 times the historical per-product cost,
reserving 76 days leaves 2.86018, 2.50248 and 2.14477
seconds per TF28 position. The 2× case has only 19,264
seconds of slack at a hypothetical 2.5 seconds per
position. The certificate does not pay for producing
a cheap selection bit. A full reproduction from the
original base retains the earlier 2.64558-second cap
at the historical rate. The model prices one independent
verification of primality and makes no assumption about
EFF acceptance of a particular verification procedure.


