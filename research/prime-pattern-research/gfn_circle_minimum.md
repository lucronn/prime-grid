# The first occupied abscissa bin at an odd ordinary count

## Protocol · December 21, 2026

The [first displacement signature](gfn_circle_depth.md#angular-arithmetic)
distinguishes some inputs with the same parity as a prime.
Try canceling ordinary representations at low valuations by
conjugating all factors except the one with odd exponent.
Predict an exact minimum bin conditional on odd ordinary count,
with no restriction on the number of distinct primes. Check
every even X from 4,098 through 12,288 and separately fourth
powers plus one at even bases 162 through 300 after screening
through 32. Use FLINT labels and factor only for validation.
Enumerate every interior even coordinate on ambiguous composites.
Require zero discrepancies in the minimum, the forced displacement
rejections and the necessary congruence on the central point.
Compare ordinary, abscissa and displacement misses. Check low
coefficients independently by odd-square loops through bin five.

The initial check found no ambiguous composites in the fourth-power
panel. Keep the same 53 survivors for an additional arithmetic
check on **all** labels. Require the low coefficients to agree
with a cyclic product over the Gaussian factors, and every
coefficient predicted to vanish by its multiplicity bound to be
zero. This additional check uses information from the factors.
Both panels test mathematical identities.

## The minimum over any number of prime factors

For an even positive X let \(N=X^2+1\), \(h=\nu_2(X)\), and
\[
 F_j=\#\{a,b>0:\ a^2+b^2=N,\ \nu_2(a)=j\}\pmod2,
 \qquad j\ge1 .
\]
These are the **full** bins, with \(b\) necessarily odd.
The endpoint \((X,1)\) contributes at h. Given
\(\Delta(z)=\sum_{s>0,\ s\ {\rm odd}}z^{s^2}\) over
\(\mathbb F_2\), Frobenius gives
\(F_j=[z^N]\Delta(z)^{1+4^j}\).
The [ordinary count](gfn_circle_line.md#one-circle-and-the-class-of-filters)
before reducing modulo two is \(\tau(N)/2\). If this is even,
the interior has odd size and N is composite. The rest of
this section assumes that **the ordinary count is odd**.

There is then exactly one prime q to odd exponent e, with
\(e\equiv1\bmod4\). Write
\[
 N=q^e R^2=qY^2,\qquad (q,R)=1,\qquad
 q=g^2+d^2,\quad g>0\text{ odd},\quad d>0\text{ even}.
\]
All primes dividing N are one modulo four. The prime q has
a unique such pair, by unique factorization in the Gaussian
integers. Put \(v=\nu_2(d)\). Then
\[
                    \min\{j:F_j=1\}=v .
\]

To prove this, take \(\pi=g+di\). Use odd-real, even-imaginary
associates and take the absolute imaginary part as a. Up to sign
and conjugation each choice at q is uniquely
\(q^{(e-r)/2}\pi^r\) for one of \(r=1,3,\ldots,e\).
For a fixed r, multiply by all Gaussian choices \(\gamma\)
at norm \(R^2\), up to sign, retaining both conjugates when
distinct. This enumerates the ordinary positive even-odd points
once. Conjugation has one fixed choice \(\gamma=R\) up to sign.
An odd-real associate cannot be purely imaginary.

The imaginary part of \(\pi^r\) has valuation v for r odd,
by binomial expansion. For a nonreal pair \(\gamma,\bar\gamma\)
put \(w=\nu_2(\Im\gamma)\). The imaginary parts of the two
products, ignoring the common odd scalar, are
\[
   \Im(\pi^r)\Re\gamma\ \pm\ \Re(\pi^r)\Im\gamma .
\]
Both have valuation \(\min(v,w)\) when the two valuations
differ, and both have valuation above v when \(w=v\).
Thus the pair contributes nothing modulo two to every bin
through v. The central choice contributes once to bin v for
each of the \((e+1)/2\) values of r, an odd number. This proves
the claim while allowing arbitrary exponents on R.

### Exact boundary of the low test

After removing the known endpoint, **all bins through h vanish
if and only if \(v=h\)**, still assuming odd ordinary count.
If \(v<h\), bin v remains occupied. If \(v>h\), deleting the
endpoint creates an occupied bin at h. The
[first displacement](gfn_circle_depth.md#what-the-signatures-detect)
also sees every such rejection, since
\[
 \{\nu_2(X-a),\nu_2(X+a)\}
 =
 \begin{cases}
   \{j,j\},&j<h,\\
   \{h+1,k\},\ k\ge h+2,& j=h,\ a<X,\\
   \{h,h\},& j>h .
 \end{cases}
\]
Here \(j=\nu_2(a)\). At \(v=h\), the combined parity of the
last case is zero by the even total interior size. Thus all the
remaining information in the first displacement comes from the
refinement of the middle case. Its two valuations sum to
\(\nu_2(b^2-1)\).

At a composite tie \(Y>1\), the central point \(a=dY,\ b=gY\)
has \(1<b<X\) and \(\nu_2(a)=h\). In fact any interior point
in the middle case satisfies
\[
  2^{2h+3}\mid X^2-a^2=b^2-1,\qquad
  b\equiv\pm1\pmod {2^{2h+2}}.
\]
The first divisibility uses the difference of two odd squares
after dividing by \(2^{2h}\). The second follows because one
of \(b-1,b+1\) has valuation one. If \(X\le2^{2h+2}-1\)
there can be no composite tie. More generally, after the
ordinary parity and low-bin tests, direct examination of
these residue classes of b suffices, if affordable. For
the [shift-four inputs](gfn_shift_four.md#inventory-and-the-shared-calculation)
\(16777216\le h\le41943040\) and \(X\ge2^{166096403}\).
The necessary tie prime satisfies \(q\ge2^{2h}+1\), but
even the larger h leaves over \(2^{82210320}\) possible b
before further restrictions. The tie condition concerns
a prime dividing N to odd exponent, distinct from the
repeated prime of a typical \(q_1^2q_2\) example.

## Low coefficients at split primes one modulo eight

Here drop the odd-count assumption. Suppose every prime
\(p_i\) dividing N is one modulo eight, as holds for all
even fourth powers plus one. Choose \(\pi_i\) of odd real
part dividing \(\alpha=1-iX\) above \(p_i\), of exponent
\(e_i\). Then \(4\mid\Im\pi_i\). Write
\(u(z)=1+\nu_2(\Im z)\) and use \(u=\infty\) on real
elements. For these odd-real associates the
[angular product law](gfn_circle_depth.md#angular-arithmetic)
gives \(u(z^s)=u(z)+\nu_2(s)\) for positive s and the
minimum rule at different depths. A choice
\(D=\prod_i\pi_i^{k_i}\), \(0\le k_i\le e_i\), gives
\(\beta=\alpha\bar D/D\). The even coordinate is
\(a=|\Im\beta|\). Since \(u(\bar D^2)=u(D)+1\) and
\(u(\alpha)=h+1\), for \(j<h\) we have
\(\nu_2(a)=j\) exactly when \(u(D)=j\). In particular
the bins below h at 1 and 2 vanish.

For \(3\le j<h\) set \(K=2^{j-1}\). Use the reference
\(\phi=1+4i\) at depth 3. Let \(t_i\bmod K\) be the unique
direction satisfying \(u(\pi_i\bar\phi^{t_i})\ge j+2\).
At each lift through one further bit, the two choices
differ by multiplying by an element of the previous exact
depth, so exactly one reaches the next depth. The total
\(\sum e_i t_i\) is zero modulo K because \(h+1\ge j+2\).
The condition \(u(D)=j\) asks for a direction divisible
by \(2^{j-3}\) but not \(2^{j-2}\). The two possible
residues \(K/4,3K/4\) are exchanged by the complementary
choice \(k_i\mapsto e_i-k_i\). Counting just one residue
therefore counts exactly one point per conjugate pair.
In the cyclic ring \(\mathbb F_2[x]/(x^K-1)\) this gives
\[
 F_j=[x^{K/4}]\prod_i(1+x^{t_i}+\cdots+x^{e_i t_i}).
\]
A sufficient vanishing condition for the whole cyclic
product is
\[
     \sum_i 2^{u(\pi_i)-3}
          (2^{\nu_2(e_i+1)}-1)\ \ge\ K .
\]
Indeed \(x^K-1=(x+1)^K\), and the multiplicity of \(x+1\)
in \(x^r-1\) is \(2^{\nu_2(r)}\) for positive r. Taking
the geometric quotient gives each summand, clipped at K,
because a nonzero \(t_i\) has valuation \(u(\pi_i)-3\).
At \(t_i=0\) the geometric factor is the constant
\(e_i+1\bmod2\), consistent with the clipped rule. For
instance four or more odd exponents force bin three to
vanish when \(h>3\). This product requires the Gaussian
prime factors. It explains cancellations after learning the
factors, leaving the cost of obtaining \(F_j\) from X open.

## Checks and cost

The [checker](gfn_circle_minimum.py) found 616 primes among
4,096 even X from 4,098 through 12,288. Of 3,480 composites,
134 passed ordinary parity, including nine with at least three
distinct prime factors. Those 134 needed 555,844 even interior
coordinates. All minimum predictions matched. The \(v<h,v=h,v>h\)
counts were 28, 70 and 36. Abscissa parity across all depths
missed 68 composites and the first displacement missed 27,
all among the 70 ties. For example at \(X=4782\) the first
displacement misses \(914701\cdot5^2\) with \(v=h=1\) and
central \(b=3825\). All 125 low odd-square checks matched.

The fourth-power panel had 53 survivors through 32 including
19 primes and zero ordinary parity misses. The additional
pass on all 53 verified 80 elementary zeros and 53 cyclic
coefficients, 10 of them occupied. The multiplicity test
forced 31 cyclic products to vanish. This checks the
identity with different arithmetic on the same inputs.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --python 3.12 python -B -u gfn_circle_minimum.py
~~~

On one M4 thread the first census used .12 CPU / .16 wall
seconds and the integrated checker .25 CPU / .29 wall
seconds, peak 27,361,280 bytes. No accelerator or cloud use.
The factor-conditioned cyclic calculation and explicit
small circles do not earn a saving against the
[annual budget](gfn_tag_prefix.md#annual-charges) including
setup, proof, retries and independent verification. The
next decisive test is a direct coefficient evaluation
including the cost of any additional auxiliary data.
