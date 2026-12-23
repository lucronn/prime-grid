# Short certificates for both signs with an odd multiplier

A saved trace now needs **83,066,149** more Lucas doublings to prove
primality for a [Riesel survivor](sieve.json), down from the
[previous 94,912,238](proof.md#a-shorter-certificate-for-the-survivors).
A saved scalar residue for the [Proth survivors](../pool.json) needs
**83,078,095** more squarings. These counts concern verification from
an untrusted residue. Generating that residue still costs a long prefix.

The [quarter-length argument for pure powers](../../cofactor/reuse/transfer/quarter.md)
uses an integral descent. An odd multiplier introduces a denominator at
each step. Here we clear those denominators and bound their growth over
a fixed number of steps. For a multiplier of \(b\) bits with \(b=o(m)\),
the resulting order exponent is \(m/4+O(\sqrt{mb})\).

## Divisor exclusion

Take \(n=k2^m-\sigma\), \(k\) positive odd, \(\sigma\in\{1,-1\}\).
Require \(k2^m\) to be nonsquare when \(\sigma=1\). Let
\[
 B=2^s,\qquad h=4s-m,\qquad H=2^h,\qquad
 0\le h\le s,\qquad L\ge1.
\]
The two inequalities below control the size of the coordinates during descent.
\[
 H\ge 64 k^{2L+1},\qquad
 \left(\frac H{2k^2}\right)^L\ge 4k\,2^{s-h}.
 \tag{1}
\]
If a proper divisor greater than one is \(1\) or \(-1\bmod B\), then
\(k2^m\) is a cube. The only possible pair is the usual cube split
\(a-\sigma,\ a^2+\sigma a+1\) for \(a^3=k2^m\).

Write the pair as \(BX+\epsilon,Bv-\sigma\epsilon\), with
\(1\le X\le v\) and \(\epsilon=\pm1\). Since \(3s\le m\), reduction
modulo \(B^2\) gives \(v=\sigma X+Bt\). Here \(t>0\) because equality
in the minus case would give a square. Expanding gives
\[
 U=k2^{s-h}=\frac{kB}{H}=tX+\sigma Y,\qquad
 Y=\frac{X^2+\sigma\epsilon t}{B}\in\mathbb Z .
\]
For \(\sigma=-1\), \(X\le Bt/2\). For either sign,
\(U\ge t(X/2-1/B)\), so \(t\le4U\le B/16\) and \(Y\ge0\).
With \(\sigma=1\), \(X\le U\le B/64\). Thus in both cases
\(Y/(tX)\le1/2+1/B<3/5\). Also \(X\le4U\).
If \(Y=0\) then \(\epsilon=-\sigma,\ t=X^2,\ U=X^3\), which gives
the stated pair. Take \(Y>0\) from now on.

## Keeping the descent integral

Write \(X_0=X,\ Y_0=Y\). At step \(0\le i<L\), abbreviate the current
coordinates by \(X,Y\) and set \(A=k^{2i+1}\). The invariant is
\[
 kX^2-HtXY-\sigma HY^2=-\sigma\epsilon At,\qquad
 0<Y\le 3tX/5 .
\]
The equation at step zero follows from \(B=H(tX+\sigma Y)/k\).
Set
\[
 Z=\sigma(kX-HtY),\qquad W=\sigma(kY-tZ).
\]
Direct substitution gives
\[
 XZ=HY^2-\epsilon At,\qquad HYW=Z^2+\sigma\epsilon kAt,\qquad
 kZ^2-HtZW-\sigma HW^2=-\sigma\epsilon k^2At .
\]
This explains the growth by \(k^2\) in (1).

Put \(d=kX/(HtY)\). The invariant gives
\(d=1+\sigma Y/(tX)-\sigma\epsilon A/(HXY)>3/8\)
since \(H\ge64k^2A\). Hence
\(Y/(tX)=k/(Ht^2d)\le1/24\), so \(|d-1|<1/16\).
Also \(At/X=Ak/(HYd)<1/32\). Thus
\(|Z-HY^2/X|<1/32\), forcing \(Z\ge0\).
If \(Z=0\), stop. Otherwise integrality implies
\[
 \frac{32}{33}<\frac{XZ}{HY^2}<\frac{32}{31},
 \quad
 \frac9{10}<\frac{tZ}{kY}=\frac{XZ}{HY^2 d}<\frac65.
\]
In particular \(Z<2k^2 X/H\) and \(|W|<3tZ/5\).
If \(W<0\), then \(-W\le kAt/(HY)\). But \(Z\ge1\) gives
\(t<2kY\), making this bound less than one. Thus \(W\ge0\).

Take \((X_{i+1},Y_{i+1})=(Z,W)\), stopping if either coordinate
vanishes. Otherwise both parts of the invariant persist. With no exit
after \(L\) steps we would have
\(0<X_L<(2k^2/H)^L 4U\le1\), impossible.

## Why neither later exit can occur

Set \(Y_{-1}=2^{s-h}\). Then \(kY_{i-1}=tX_i+\sigma Y_i\),
including \(i=0\). With \(T=Ht^2+2\sigma k\), substitution gives
\(k^2Y_{i-1}=TY_i-Y_{i+1}\). Define
\[
 u_0=0,\quad u_1=1,\quad u_{j+2}=T u_{j+1}-k^2u_j .
\]
If the exit is at step \(N\ge1\), backwards substitution yields
\[
 k^{2N}2^{s-h}=Y_{N-1}u_{N+1}-Y_N u_N.
 \tag{2}
\]
All positive-index terms grow with \(u_{j+1}>(T-k)u_j\), by induction
using \(T-k>k\). Modulo two, \(u_j\equiv j\). More precisely,
\(v_2(u_j)=v_2(j)\) at positive indices. Indeed the recurrence gives
\(u_{2j}=u_j v_j\), where \(v\) has the same recurrence and starts
at \(2,T\). This follows by subtracting the \(2j\)-th powers of the
two characteristic roots. As \(T\equiv2\bmod4\) and \(k\) is odd,
every \(v_j\) is 2 modulo 4.

* If \(X_N=0\), then \(Y_N=\sigma kY_{N-1}\). In (2) the coefficient
  \(u_{N+1}-\sigma k u_N\) is odd and larger than
  \((T-2k)^N>k^{2N}\). It cannot divide the left side.
* If \(Y_N=0\), the odd part of \(u_{N+1}\) exceeds
  \((T-k)^N/(N+1)>k^{2N}\), since \(T-k>2k^2\) and
  \(2^N\ge N+1\). This too contradicts (2).

## Schedules and verification

With \(k<2^b\) use the sufficient bit inequalities
\[
 h\ge6+(2L+1)b,\qquad L(h-1-2b)\ge m-3s+b+2.
\]
The [verifier](suffix.py) finds the least \(s\) satisfying these
bounds by binary search using the largest permitted \(L\) at each
step. The [checker](check_suffix.py) independently minimizes over \(L\)
and verifies (1) with integer arithmetic at the largest multiplier.
For fixed \(L\), \(s\) is at least the larger of
\((m+6+(2L+1)b)/4\) and \(((L+1)m+L(1+2b)+b+2)/(4L+3)\).
Taking \(L\) of order \(\sqrt{m/b}\) gives the stated asymptotic bound.
The schedules below are minima for these bit inequalities.

| Family | Survivors | \(m\) | \(b\) | \(s\) | \(h\) | \(L\) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Riesel | 12,082,520 | 332,192,808 | 31 | 83,066,151 | 71,796 | 1,157 |
| Proth | 8,697,880 | 332,192,752 | 86 | 83,078,096 | 119,632 | 695 |

For the Riesel inputs \(k=5\bmod6\) excludes squares and the sieve
removed the 35 cube multipliers. For the Proth inputs \(3\nmid m\)
excludes cubes. The code uses the sign of the constant term, \(-\sigma\).
For each input it checks the square and cube exclusions directly.

* For \(n=k2^m-1\), iterate \(x\mapsto x^2-2\bmod n\) from an
  arbitrary supplied residue. Reaching zero after \(s-2\) steps proves
  primality. For each prime \(q\mid n\), write \(x=z+1/z\) over
  \(\mathbf F_{q^2}\). Zero gives \(z^{2^{s-1}}=-1\), hence exact
  order \(2^s\). Frobenius fixes or inverts \(z\), forcing
  \(q\equiv\pm1\bmod B\).
* For \(n=k2^m+1\), reaching \(-1\) after \(s-1\) ordinary modular
  squarings proves primality. The seed has order \(2^s\) modulo
  each prime divisor, so every such prime is \(1\bmod B\).

Thus any prime divisor must equal \(n\) itself. An earlier checkpoint
may use a larger order exponent, since the forced congruences then
imply the same ones modulo \(B\). A failed arbitrary certificate is
inconclusive.

## Cost of discovery

For the minus family the [Lucas criterion](../folded-square/batch.md)
supplies the trace of \((2+\sqrt3)^{k2^{m-s}}\). For the plus family
the residue \(3^{k2^{m-s}}\) works by Euler's criterion since a prime
input is 5 modulo 12. Including \(k\) before saving the checkpoint
leaves the verifier with only the specified updates. This saves
11,846,089 updates per independent Riesel verification.

Generating these checkpoints still uses **249,126,657** and
**249,114,656** initial doublings or squarings respectively, plus the
odd multiplier. On a prime input both generators have order with
2-part \(2^m\). Any power with order exactly \(2^s\) needs a nonzero
exponent divisible by \(2^{m-s}\). Starting from the generator with
free inverses and binary group multiplications, exponents at depth
\(d\) have magnitude at most \(2^d\), giving a depth bound \(m-s\)
for this construction. Additional arithmetic or a direct construction
of a new witness could change that cost.

Even if the checkpoints appeared for free, testing 4,788,179 positions
at 83,066,149 updates each with one dense read and write of
\(\lfloor332192838/8\rfloor\) bytes per update at 320 GB/s takes
over **3,273 years**. This is the [dense traffic model](scale.py) for
the Riesel family. Short proofs help once a candidate is selected.

## Independent controls

Complete factorizations of 882 inputs checked 23,982 proper divisors,
including 37 cube splits. Reversing the recurrence with \(B\) allowed
to have an odd factor produced 96 paths containing 480 transitions
to test the two exits. Independent prefix computations and FLINT
primality testing agreed with the verifier at 2,279 inputs up to
519 bits, including 21 primes of each sign.

Two composites demonstrate the guards. With \(k=59^3,m=480\) a supplied
trace reaches zero at \(s=144\) but the core is a cube. For
\(k=65^4,m=394\), write \(a=65\cdot2^{98}\). The two primes
\(2a^2\pm2a+1\) multiply to \(4a^4+1\) and both equal 1 modulo
\(2^{99}\). A supplied residue reaches \(-1\) at \(s=99\), below
the required 124. The verifier rejects both examples. The [record](check_suffix.json)
includes their exact factors and deceptive witnesses.

    rtk proxy nice -n 19 uv run --offline --no-project --with python-flint --python 3.12 python -B check_suffix.py
