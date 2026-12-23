# Recovering a cyclic rank from either signed coordinate

## Protocol · 2026-12-20

Use \(P=W_1\) through \(2^{25}\), \(W=W_2\) through
105,250,000 and \(M=W\,524287^k\) in
\([2^{221461819},2^{221461838})\). Let \(J=M/P\).
Fix any passing \(c<P\), draw independent uniform \(v,w\)
modulo \(J\) and put \(u_i=c+P((v+iw)\bmod J)\).
Use \(N_i=X+1+D(3+18u_i)\), at most \(2^{18}\)
ranks per line and \(2^{24}\) positions overall with no
prior exclusions.

Predict that 123 distinct primes of \(W/P\) suffice to
recover the rank of every genuine signed site from either
coordinate, with ambiguity probability below \(2^{-80}\)
over the full draw. Include sites on wheel-struck ranks,
zero squares, zero slopes and wrapping. Compare 122 and
123 local tests. Condition on the true \(u_i\) and
count wrong-rank survivors by varying \(w\). Bound the
expected site count at fixed \(c\) by direct geometry.

For acquisition, normalize the affine slopes and use
16 periodic bit tables followed by individual symbols,
stopping at one rank with a final exact square check.
Compare the cyclic masks with the common fixed-stride
projection on the same clips and wheel information.
Test the prediction that the union of the cyclic masks
costs nearly the number of passing ranks times the
fixed support. Bound search orders that expose the
coordinates before reading some of the new residues.

Check all conditional probabilities and the full
decoder against direct enumeration on small wrapped
lines. Include zero slopes, the opposite symbol, removed
zero squares and both axes. Count small prime candidates
for the table sizes by trial division. Reject any failed
identity, missing true site or insufficient probability
margin. Use only tiny low-priority local checks. No
production tables, candidates, training, holdouts, GPU
or cloud work.

### Fixed-stride control before replay

For the fixed step that contains all wheel primes, also
try 123 fresh primes just beyond the wheel. At a true
coordinate the wrong-rank test becomes a shifted-square
condition on the other coordinate. Count those residues
directly over the fixed-stride annulus, including the
wheel pass requirement. Test whether this control also
recovers all true ranks with the same error allowance.

## Result

**123 primes suffice on either line.** The probability
that even one true site has an ambiguous tag from either
coordinate is below \(2^{-80}\) over \(2^{24}\) positions.
The cyclic line uses 67,109,183 bytes of packed tables for
the first 16 tests, versus 210,500,299 for the fixed-stride
control. A tag leaves one exact square check for a supplied
coordinate outside the charged ambiguity event.

The earlier search step remains expensive. At 262,144
ranks, the cyclic union of wheel-filtered projections
has **245,922.4128 to 245,922.4133 times** the expected
size of the shared fixed-stride projection on the same
clip. A successful line of either type still requires
more than \(2^{160050143}\) entries on each axis if
those projections are materialized. The decoder helps
once a coordinate is available.

### Rank tests at a true site

Write \(T=2^{166096404},\ X=T^2,\ D=2^{110730965},
A=D/4,\ 72b+17=X+1+3D\). Set \(H=W/P\). A signed
site satisfies
\[
 F=2x^2+x+9z^2-2z=b+Au_i,\quad
 N_i=72F+17=U(x)+V(z),\qquad
 U=9(4x+1)^2,\quad V=8(9z-1)^2.
\]
Since \(u_i<M<2^{221461838}\) all labels are below
\(2X\) and both nonnegative summands of \(F\) are
below \(X/32\). On a supplied \(x\), test \(N_j-U(x)\)
in \(8S_p\) for all tag primes \(p\), where \(S_p\)
contains every square including zero. On \(z\) test
\(N_j-V(z)\) in \(9S_p\). Every true rank passes.

For every fixed \(c\), the map
\((v,w)\mapsto ((v+iw)\bmod J,w)\) preserves the
uniform product law. Condition on \(u_i\), hence
on every actual site at that rank. For \(p\mid H\),
\[
 N_j=N_i+18DP(j-i)w\bmod p .
\]
Any nonzero rank difference is a unit modulo \(p\).
The residues of \(w\) at the tag primes are independent
uniform. Thus for each wrong rank and either supplied
coordinate the exact survival probability after \(d\)
tests is
\[
        \prod_{p\ {\rm tested}}\frac{p+1}{2p}
        \le \theta^d,\qquad \theta=(1+2^{-25})/2.
\]
This includes zero slopes, accidental repeated ranks
and all wrap counts. It needs no independence between
wrong ranks. Dropping ranks struck by the rest of the
wheel can only reduce ambiguity.

### Expected sites at fixed low residue

The mean is uniform in every passing \(c\). As
\((v+iw)\bmod J\) runs through all \(J\) choices,
the sites tile \(b\le F<b+AM\) subject to
\(F=b+Ac\bmod AP\). At \(P\) the number of conic
residues is \(P\Gamma_P\) with
\[
  \Gamma_P=\prod_{p\mid P}(1-\chi_p/p),\qquad
  \chi_p=(-2/p),
\]
since the live norm is a unit. For each such pair
the vertical spacing is \(P\). At any vertical
integer the horizontal spacing is \(AP\), by the
odd difference quotient of \(2x^2+x\).
The [annular count](prime_norm_window_wheel_sitecost.md)
gives area \(\pi AM/\sqrt{18}\), with error below
\(10T/P\) per pair after division by \(AP^2\).
Indeed the number of vertical integers per ellipse
is at most \(T/P+1\), each rounded within one, and
the unimodal horizontal length has variation below
\(2T\) before dividing by the horizontal spacing.
Divide the complete count by \(J=M/P\). Then
\[
 E[\#\text{ sites at }i\mid c]
 =\pi\Gamma_P/\sqrt{18}\ \pm 10T\Gamma_P/J <1 .
\]
The [small wheel product](prime_norm_window_annuli.md)
gives a main term below .999984703, \(P<2^{49000000}\),
\(\Gamma_P<12\) and \(J>2^{172461819}\).
This counts even the sites that cancel and those on
ranks struck by \(H\).

The union bound on any ambiguous true site is therefore
at most \(2^{24}\cdot2(2^{18}-1)\theta^d\). In units
of \(2^{-80}\) this is 1.999999643 rounded upward
for 122 tests, and **.999999851** rounded upward for 123.
The former is a failed sufficient bound. No assertion
of necessary tag length follows.

### Fixed-stride control

Use the [wide fixed reference](prime_norm_window_wheel_extension.md)
with step \(M_0\ge2^{221461820}\), radical \(W\) and
levels \(b+A(u+iM_0)\). Condition on the same \(c\),
then draw \(u=c+Py\) uniform among the passing choices
at \(H\). Put \(J_0=M_0/P,\ C=\varphi(H)/H\), so
there are \(J_0 C\) choices. All ranks share the
wheel projections. For their tags use the first
123 primes above 105,250,000, with product \(Q\).

For a true \(x\), a wrong rank \(j\) requires
\[
  (9z-1)^2+\delta\in S_p,\qquad
  \delta=18DM_0(j-i)/8\bmod p .
\]
For a true \(z\) replace the square by \((4x+1)^2\)
and divide by 9 instead of 8. In both cases \(\delta\)
is nonzero. The shifted-square count is
\((p+(-\delta/p))/2\) by pairing the two factors
of a difference of squares and including zero roots.
Let \(\beta\le\theta^{123}\) be the product of these
fractions divided by their respective primes. For any
shorter prefix use the corresponding \(Q,\beta\).

Count the wrong-rank survivors over the true rank's
annulus \(b+iAM_0\le F<b+(i+1)AM_0\). Complete
the fixed conic at \(P\), the shifted coordinates at
\(Q\), and the zero norm conic for each squarefree
\(d\mid H\) in a Bonferroni bracket of orders 127
and 128. The zero conic has
\(c_d=\prod_{p\mid d}(p+(p-1)\chi_p)\) residues.
There are \(P\Gamma_P Q^2\beta c_d\) combined pairs
modulo \(PQd\). The per-pair error is below
\(10T/(PQd)\) by the same vertical count. Thus the
main term before division by \(J_0C\) is
\[
       \frac{\pi J_0\Gamma_P}{\sqrt{18}}
                   \beta\frac{c_d}{d^2}
\]
with error at most \(10T\Gamma_P Q\beta c_d/d\).
Here \(Q<2^{3278}\), \(d<2^{3456}\), \(c_d/d\le2^{128}\),
and there are fewer than \(2^{2944}\) bracket terms.
The normalized rounding is below \(\beta 2^{-6300000}\).
The area bracket has width below
\(5^{128}/128!<2^{-418}\), exactly as for the
[full wheel](prime_norm_window_wheel_sitecost.md).
After division by \(C\) the product over \(H\) leaves
\(\Gamma_H\). This bounds the expected number of
true sites passing the wrong rank at one axis by
\[
     \beta(\pi\Gamma_W/\sqrt{18}+2^{-410}) <\beta .
\]
The same 123-test union proof works. This argument
averages over the true annulus because the slope
of the fixed stride is deterministic.

### A decoder with 16 bit tables

At each prime let \(L\) be \(18DPw\bmod p\) for the
cyclic line or \(18DM_0\bmod p\) for the fixed line.
Let \(a=N_0-U(x)\), \(s=8\) on the horizontal axis
or \(a=N_0-V(z)\), \(s=9\) on the vertical. The test
is \((a+Li)/s\in S_p\). A flat slope gives either
the full rank set or the empty set. Otherwise put
\(o=a/L\bmod p\). Read \(n\) bits beginning at
offset \(o\) in the periodic square bitmap. If
\(L/s\) is a nonsquare, complement that row and
restore the bit at \(-o\bmod p\) if in range.
Here \(n<p\), so only one wrap can occur.

Store one packed bitmap per prime for the first
16 tests, common to all starts and both axes.
Set the bits of \(j^2\bmod p\) for \(0\le j\le(p-1)/2\)
by adding \(2j+1\) at each step. The exact counts
use trial division on just the selected short intervals.

| First cutoff | First and last of 123 | Product bits | First 16 bytes | Square insertions |
|---|---|---:|---:|---:|
| \(2^{25}\) | 33,554,467 to 33,556,343 | 3,076 | 67,109,183 | 268,436,710 |
| 105,250,000 | 105,250,021 to 105,252,271 | 3,278 | 210,500,299 | 842,001,166 |

The cyclic tables use about 3.137 times less storage.
At \(n=2^{18}\) a full pass takes 512 KiB of bitmap
payload plus alignment, 65,536 packed 64-bit row words
and a 32 KiB live mask. Evaluate individual symbols
at subsequent primes while two or more ranks survive.
On a supplied cyclic true site the expected number of
individual checks is below
\[
         2(n-1)\sum_{j\ge16}\theta^j
          \le15.999948 .
\]
At each stage the one true rank is tested only when
at least one wrong rank remains. Sum the expected
wrong-rank counts, charging twice each. This is
conditional on the true rank and its actual start value,
with the independent slope still uniform. On the
fixed line the same argument bounds expected extra
checks **summed over all sites per drawn rank** for
one axis, using the annular count for each prefix.
The bound does not price a chosen adversarial impostor.

After one rank remains, check the actual nonnegative
integer quotient \((N_i-U)/8\) or \((N_i-V)/9\) for
an exact square, then choose its root congruent to
\(-1\bmod9\) or \(1\bmod4\) respectively. If none
remains reject. At multiple survivors after 123 tests
either check all or abort that coordinate, paying
the ambiguity debit for any lost true site. A true
site does not by itself prove primality.

Table prices exclude the work of obtaining the
coordinate. If residues are already available, 123
32-bit residues take 492 bytes per supplied index.
Otherwise the input can need 20,762,051 bytes as a
full-width magnitude. Straight per-prime Horner
reduction in 64-bit limbs costs up to 41,524,112
updates for 16 primes, or 319,216,611 for 123.
An alternative is one reduction modulo their product
and a small remainder tree. At \(2^{24}\) supplied
coordinates and maximum width, the table payload
alone is 8,796,093,022,208 bytes. At an assumed
320 GB/s it would take 27.49 seconds of transfers
if all reads reached that interface. One full read
of all the wide magnitudes would cost another
1,088.53 seconds at that rate. These are bandwidth
sensitivities. They omit residue arithmetic, start
setup, exact square checks and the search for inputs.

### Cost of finding a projected coordinate

Keep a fixed coordinate on the common signed clip.
Suppose it meets the \(P\) projection. Let \(f\)
be its probability of passing the rest of the
fixed-stride projection with the full wheel unit
condition already imposed. The cyclic probability
of passing the same tests **and** escaping every
wheel strike at a given rank is \(q=Cf\). Two
distinct ranks have independent residues modulo \(H\)
since their difference is invertible there. Thus
\[
 nq-\binom n2q^2\le
 \Pr(\text{appears on any passing cyclic rank})
 \le nq .
\]
At \(m=3982565\) added primes the unconditioned
projection gives \(q\le2^{-m}/C\). This holds even
for a zero coordinate modulo some prime. Sum over
all signed indices, including the failed \(P\) ones
with \(f=0\). The expected union size is between
\(nC(1-2^{18-m})\) and \(nC\) times the expected
fixed support. The [wheel reciprocal sum](prime_norm_window_free_period.md)
gives \( .93811955570<C<.93811955755\), and the
replay uses a tighter rational bracket for the
reported 262,144-rank ratio. One cannot charge the
cyclic masks as a single common projection.

Even one wheel-unit rank has more than
\(2^{160050143}\) eligible indices on each axis.
The signed clips contain intervals of length at least
\(T/16\), and at each prime a real unit conic projects
onto at least \((p-1)/2\) residues. Count complete
periods of \(W<2^{151846106}\) and use \(W/\varphi(W)<12\).
The resulting lower bound is
\(T2^{-6046252}/(32\cdot12)>2^{160050143}\).
Every successful line contains a wheel-unit rank.

There is also a barrier to partial-input search.
Reveal \(c,w\), all but 166 designated prime
components of \(v\) in \(H\), all other independent
information and any independent coins. A proposed
coordinate still passes a specified rank at those
hidden primes with probability \(\theta^{166}\)
or less, by the independent uniform intercepts.
Allow the policy to observe whether a proposal passes
the full hidden predicate at any rank. Until the
first success all its replies are negative, so the
all-negative path fixes every proposal in advance.
Even \(2^{67}\) proposals have chance below
\(2^{67+18}\theta^{166}<2^{-80}\) of a single hit.
This includes a proposal on either axis. It does
not apply if partial replies or the hidden residues
themselves guide the search. The cut exceeds one
year of traffic at 320 GB/s at one bit per proposal.

### Replay and scope

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 python3 -B prime_norm_window_wheel_ranktag.py
~~~

The [small replay](prime_norm_window_wheel_ranktag.py)
checked 41,888 wrapped decoder cases, 9,792 flat rows,
34,672 wraps and 6,184 cases with actual duplicate
rank hits on short toy lines. Omitting the zero bit
changed 11,503 masks. All 38 cyclic support comparisons,
126 shifted-square counts and 14,128 fixed-stride
tag comparisons agreed. The opposite character sign
failed all 126 checks. Two low-priority local runs
used .44 CPU and .47 summed wall seconds with peak
RSS 17,268,736 bytes. No physical bit tables or
production labels were built.

These are acquisition controls on the same sieved
conditions. No fitting, predictive validation or
prime enrichment enters. The [reference annular
calendar](prime_norm_window_wheel_sitecost.md) charges
the primary and independent replay at 4,999,094.86
projected T4 seconds plus one CPU second. The cyclic
calendar must also price its own input law, strikes,
setup, proof and replay. Neither locator has a
measured end-to-end cost. The next test is to use
all remaining intercept components to generate a
small set of coordinates before applying the tag.
