# A short certificate for the middle of the shift-four exponent

## Protocol before the physical check · December 21, 2026

Use the [existing timing point](gfn_prefix_physical.md),
\(d=55,826,137,939,\ s=4,\ L=2^{23}\), with the original
retained side product W. Test whether **any** two positive
strict prefixes of \(H=d^L/W\) at distances 1 through 2,048
can have the large common divisor that prevents a direct
four-sign comparison. Work from d and the side factors alone.
Avoid computing H or a primality label.

* Predict that for each prime q dividing d, the first q-power
  above \(2^{4850}\) admits a short determinant certificate.
  Check each certificate by elementary arithmetic. Independently
  count the exact integer solutions using the difference of two
  floor sums. Require zero for all six primes and agreement of
  the directed rounding and interval-log bounds on the center.
  A missing certificate or a nonzero count leaves the test
  inconclusive.
* Check the reduction for every odd \(3\le H<1024\) with
  \(W=W_*=1\), dyadic exponents 4 and 6, two fixed dyadic
  bits and the cutoff \(\sqrt M\). Test all strict pairs up to
  distance four. Require examples reaching the cutoff. Separately
  check odd moduli 9 through 127, each coprime slope and cutoffs
  2 through 7 smaller than half the modulus. Compare exact counts
  by enumeration with the floor sums. Require all determinant
  certificates to be sound, plus examples of actual solutions.
* This is a candidate-specific check of a mathematical obstruction.
  Keep literal small-power conditions separate from the two signs
  under test. No forecast of yield or timing credit.

## From a bad pair to two short integers

Use the [common witness](gfn_prefix_common.md) notation
\[
 M=(2^s d)^L=2^T WH,\quad T=sL,\quad
 A=\tfrac12\log_2 M,\quad \ell=\operatorname{bits}(H).
\]
Write \(a=\log_2 W_*,\ w=\log_2 W\). At this point d is the
product of 11, 13, 17, 101, 271 and 839. The full product
\(W_*\) takes the first power of each of these primes reaching
\(2^{37}\). W omits the 11 component. Thus \(a<236,\ w\ge197\).
Let \(m=2^{24}W_*,\ U=M/m,\ u=T-24\).

For \(1\le x<x+t<\ell,\ 1\le t\le2048\), put
\[
 e_x=\lfloor H/2^{\ell-x}\rfloor,\quad
 E=e_{x+t}-e_x,\quad j=\ell-x,\quad
 \tau=v_2(E),\quad g=\gcd(E,U/2^u).
\]
The odd part \(U/2^u\) divides H. For the possible obstruction
suppose
\[
 D=m\gcd(E,U)=2^{24+\min(\tau,u)}W_*g
       \ \ge\ \sqrt M/32.
\]
This gives \(\log_2g\ge A-29-a-\min(\tau,u)\).
Write \(r=E/(2^\tau g)\) and
\[
 \Delta=(2^t-1)H-2^jE
       =2^t(H\bmod 2^{j-t})-(H\bmod 2^j),\qquad
 z=\Delta/g .
\]
Both r and z are odd integers, with \(r>0\). In particular
\(0<|\Delta|<2^j\), even when the suffix digits are all ones.
Since \(E<2^{x+t}\) and \(\ell<2A-T-w+1\),
\[
 \begin{split}
 \log_2|rz|
 &<\ell+t-\tau-2\log_2 g\\
 &<t+35+2a-w-|\tau-u|\\
 &< t+310 .
 \end{split}
\]
The last line alone constrains the length of any repeated
bit pattern. Retaining the two integers gives a direct test
independent of that pattern.

Set \(b=j+\tau\). From \(2^j>g\) we get
\(b>A-29-a>A-265\). On the other side,
\[
 b+\log_2 r<\ell+t-\log_2g
       <A+t+6+a-w<A+t+45.
\]
Thus \(b_0=\lfloor A\rfloor-264\) is a common lower bound
for b. Absorb the remaining power of two in
\(R=2^{b-b_0}r\). Every such obstruction would imply
\[
           2^{b_0}R+z=(2^t-1)H/g,\qquad
           0<R<B,\quad 0<|z|<B,\quad B=2^{2358}.
\]
Indeed \(\log_2 R<t+310\) and \(r\ge1\).

The right side contains a very large power of one of the
six primes. To see this, \(g\le E/2^\tau<2^{x+t-\tau}\)
and \(g<2^j\), giving \(g^2<2^{\ell+t}\). Hence
\(\log_2(H/g)>(\ell-t)/2-1\), with
\(\ell>35L-198\) at shift four. In particular \(H/g\)
exceeds the product of the six first prime powers
\(Q_q\ge2^{4850}\), each below \(2^{4860}\). At least
one \(Q_q\) divides \(H/g\). No choice of t or sign of z
is needed for the remaining calculation.

## The determinant certificate

For each such Q compute \(c=2^{b_0}\bmod Q\). We seek a
certificate that \(cR+z\equiv0\bmod Q\) has no solution
in the stated box. Use successive Euclidean remainders h
of Q and c, keeping their signed coefficients s of c.
Choose the first \(|s|\ge2B\). The proof only requires
the directly checkable inequalities
\[
 h=cs+kQ,\qquad \gcd(s,k)=1,\qquad
 |s|\ge B,\qquad (|s|+|h|)B<Q .
\]
For a putative solution put \(-z=cR+lQ\). The integer
\(s(-z)-hR=Q(sl-kR)\) has magnitude below Q and so
vanishes. Coprimality then gives \(s\mid R\), impossible.
Failure to find a tuple this way gives no converse.

The independent count uses the [floor-sum recurrence](gfn_window_locator.py)
to evaluate
\[
 \sum_{R=1}^{B-1}
 \left(\left\lfloor\frac{cR+B-1}{Q}\right\rfloor
      -\left\lfloor\frac{cR-B}{Q}\right\rfloor\right).
\]
The summand counts multiples of Q within distance \(B-1\)
of cR. The count even allows \(z=0\).

## Consequence at a prime

At every strict pair on this input, \(D<\sqrt M/32\).
This statement is arithmetic in the integer M and its
prefixes. If \(p=M+1\) is prime with the full-side event,
vary \(X=3v^m\) over the [common family](gfn_prefix_common.md#changing-the-same-witness-throughout).
The ratio \(Y=X^E\) ranges uniformly over \(3^E(\mathbb F_p^*)^D\).
Both signs of the pair are those of \(Y\pm1\) times the
fixed sign of \(X^{e_x}\). Each of the four sign patterns
occurs for more than \(\sqrt p\) distinct Y. For example,
substitute \(Y=3^E y^D\) and expand the two quadratic
indicators. The two binomials have disjoint simple roots
and their product is squarefree. The complete Weil errors
sum to at most \((4D-3)\sqrt p\) before division by four.
Deleting the origin and all roots costs at most \(2D+1\)
more. Divide the resulting lower bound by D preimages.
The stated inequality follows by \(D<\sqrt M/32\).

This addresses each pair separately. Joint signs of several
pairs and [literal anchor constraints](gfn_prefix_anchors.md)
involve X itself. Passing to \(X^E\) alone can lose that
information. The comparison does not label the physical
timing input as prime.

## Reproduction and cost

The [checker](gfn_prefix_period_cf.py) obtained
\(\lfloor A\rfloor=166,514,798\) by 22 directed squarings
with 96 retained high bits and independently by interval
logarithms at 128-bit precision. This gives
\(b_0=166,514,534\). All six determinant certificates
passed. The exact floor sums agreed in every case.

| q | Bits of Q | Bits of absolute s | Bits of h | Solutions |
| ---: | ---: | ---: | ---: | ---: |
| 11 | 4,851 | 2,362 | 2,488 | 0 |
| 13 | 4,852 | 2,361 | 2,488 | 0 |
| 17 | 4,852 | 2,365 | 2,486 | 0 |
| 101 | 4,854 | 2,364 | 2,487 | 0 |
| 271 | 4,858 | 2,361 | 2,496 | 0 |
| 839 | 4,857 | 2,360 | 2,497 | 0 |

For the reduced prefix controls the same algebra with two
fixed bits, cutoff \(\sqrt M\) and unit side products gives
\(b_0=\lfloor A\rfloor-1,\ B=2^{t+3}\). Among 22,588
pairs, 314 reached that cutoff and all obeyed the predicted
integer relation and bounds. The 19,834 small-modulus cases
included 5,942 nonempty boxes. Enumeration and floor sums
always agreed. All 8,178 determinant certificates were sound.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u gfn_prefix_period_cf.py
~~~

The run used .41 CPU / .51 wall seconds on one low-priority
M4 thread with peak RSS 29,474,816 bytes. No large power,
device or cloud use. This rules out one source of extra
sign laws on a varying family, yielding no new candidate
rejection. Credit 0% saved and retain the [campaign cost](gfn_ring_sustained.md#combined-cost-at-matched-discovery-odds)
including retries, proof and independent replay. The next test
is whether one can impose the literal anchors on this family
through the middle of the power as well.
