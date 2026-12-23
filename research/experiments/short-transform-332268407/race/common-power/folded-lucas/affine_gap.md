# Adaptive Jacobi probes after one modular squaring

For a 337,223,773-bit Mersenne semiprime, a decision tree using up to
**168,611,750 affine Jacobi symbols** with acceptance gap \(|\delta|\)
gives a classical gcd procedure with success probability at least
\(|\delta|-2^{-81}\) per control sample. When the coefficients and
shifts pass the gcd checks below and both factors exceed \(2^{84}\),
the gap is below **\(2^{-54}\)**.

## Model and classical procedure

Take \(N=qr\) for distinct odd primes \(q<r\). The [square experiment](keep_square.md)
and its control have laws \(P,P_0\) on the same \(z=k^2y\bmod N\). For
each \(z\), \(P(z)\le 2P_0(z)\) by \((c+d)^2\le2(c^2+d^2)\). For a
decision \(0\le D\le1\), its signed gap is
\[
 \delta(D)=\mathbb E_{t\bmod N}D(t^2)
       [e_N((1-h)t)+e_N((1+h)t)],\quad e_N(u)=\exp(2\pi i u/N),
\]
where \(h\) is a root of 1 other than \(\pm1\).

The classifier gets one draw. Its only access to the value of \(z\) is
through at most \(w\) replies \(\left(\frac{Az+B}{N}\right)\) on each
path. Coefficients can use all of \(N\), the previous replies and
private randomness. Fix the randomness throughout the proof, then
average. Arbitrary arithmetic on \(z\) and coherent access to the state
fall outside this model.

Sample the control classically by drawing uniform \(t\bmod N\), accepting
with probability \(\cos^2(2\pi t/N)\), and returning \(z=t^2\bmod N\).
Run the classifier on this sample. Use the following checks, stopping
at the first proper gcd or simultaneous zero.

* A query with \(A=0\bmod N\) is constant. Otherwise check \(\gcd(A,N)\)
  and normalize a unit coefficient to the shift \(a=-B/A\bmod N\).
  The reply is the Jacobi symbol of \(A\) times that of \(z-a\).
* Check the gcd with \(N\) of each nonzero shift and each difference
  from a distinct earlier shift on this path. A proper gcd splits \(N\).
* On a zero reply to a nonconstant query check \(\gcd(z-a,N)\).
  If this equals \(N\), call it a simultaneous zero.

Write \(F\) for the probability of obtaining a proper factor this way.
Direct pairwise checks can cost \(O(w^2)\) gcds. The result is a
probability implication, with the cost of the classifier itself additional.

## Bound for arbitrary coefficients

Form an auxiliary tree. Halt with output zero if the coefficient, shift
or difference check reveals a factor. Treat the normalized zero shift as
having sign \(+1\), reuse repeated signs, and replace a zero answer at a
fresh nonzero shift by a fair sign. Let \(D'\) denote its acceptance
probability. Each leaf reached through \(\ell\) fresh signs has weight
\[
 2^{-\ell}\prod_{i=1}^\ell(1+\epsilon_i J_N(t^2-a_i)),
 \qquad J_N(u)=\left(\frac{u}{N}\right).
\]
Here the shifts are nonzero and pairwise distinct at both primes.

For an odd prime \(s\), the standard Weil character sum bounds for a
squarefree polynomial \(f\) of degree \(d>0\) give
\[
 \left|\sum_{x\bmod s} J_s(f(x))e_s(bx)\right|
 \le d\sqrt{s}.
\]
For \(b=0\) the usual bound is \((d-1)\sqrt{s}\). For \(b\ne0\)
the mixed bound has constant \(d+\deg(bx)-1=d\). A product over
any \(j>0\) selected shifts is squarefree of degree \(2j\), since the
quadratics have simple disjoint roots over the algebraic closure.
Each Fourier term separates by CRT into a pure character sum at one
prime and a linearly twisted sum at the other. Its normalized magnitude
is at most \(4j^2/\sqrt N\). The empty product contributes zero.

Averaging over subsets gives \(\ell(\ell+1)/\sqrt N\) per leaf
per frequency, since \(j\) has the binomial law with parameters
\(\ell,1/2\). Center leaf outputs by subtracting \(1/2\). Their
magnitudes are at most \(1/2\), canceling the two-frequency factor.
There are at most \(2^w\) leaves, giving
\[
 |\delta(D')|\le E,\qquad E=w(w+1)2^w/\sqrt N.
\]

The two decisions agree until the first gcd event or simultaneous zero.
Since \(|P-P_0|\le P_0\) pointwise, changing them there costs at most
the control probability of that event. At a fixed query \(t^2=a\) has
at most four roots modulo \(N\), and each \(t\) has control weight at
most \(2/N\). Before the first event only binary branching is possible,
with at most \(2^w-1\) internal nodes. Thus
\[
 \boxed{|\delta(D)|\le F+E+8\cdot2^w/N.}
\]

## When the coefficient and shift checks always pass

Bound all zero replies directly. Under uniform \(t\), fix \(t\bmod q\)
first. The probability over \(t\bmod r\) and fair coins of any prefix
of \(\ell\) fresh signs differs from \(2^{-\ell}\) by at most
\(\ell/\sqrt r\). In the product expansion the small-prime characters
are fixed multipliers of magnitude at most one, and averaging the pure
Weil bound \(2j/\sqrt r\) gives the claim. A new shift has at most two
roots at \(q\). Summing over the at most \(2^\ell\) nodes at each
fresh-sign depth gives a \(q\)-zero probability at most
\(2w/q+2w2^w/(q\sqrt r)\). Repeated shifts cannot cause the first zero.
The zero shift adds at most \(1/q\), regardless of when it is chosen.
Exchange \(q,r\) and use that control sampling costs at most a factor
of two over uniform \(t\). This proves
\[
 |\delta(D)|\le E+2(1+2w)(1/q+1/r)
       +4w\,2^w(1/\sqrt q+1/\sqrt r)/\sqrt N .
\]
At the stated exponent, \(\sqrt N>2^{168611886}\), so
\(2^w/\sqrt N<2^{-136}\). The [interval calculation](affine_gap.py)
checks both numerical bounds without constructing the large integer.

## Controls

The replay transforms the four actual roots of one and the two opposite
pairs separately. Each unit-square fiber gives the same law on \(z\)
by permuting frequencies. It checks the two-frequency signal and classical
control against these literal transforms at 5,928 frequencies across
six semiprimes, and tests 36 tree–modulus pairs and 78 auxiliary leaves.

* At 2047, querying \(J_N(z-1)\) then \(J_N(z-24)\) on a positive
  answer reaches the difference check with control probability 0.447357.
  The shifts deliberately expose \(\gcd(24-1,2047)=23\).
* At \(3057=3\cdot1019\), accepting a zero reply to \(J_N(z-1)\)
  has gap 0.333004. The same probe on a control draw yields a proper
  gcd with probability 0.665363. Replacing zero replies by fair signs
  gives gap zero for this rule.

One low-priority replay used 0.101 seconds of process CPU time at
192-bit precision, excluding interpreter startup. [Recorded results](affine_gap.json)

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B affine_gap.py
