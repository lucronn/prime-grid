# Inverting one sheared energy key with the rank missing

## Protocol · 2026-12-20

Use the ordinary [two-band sampler](prime_norm_window_wheel_twobands.md)
on the fixed passing class, no further exclusions. Keep the
original 16 panels of \(2^{19}\) ranks. Retain both signs and
all multiplicities even at a composite. Combine the
[regular rotation](prime_norm_window_regular.md) with the
[ordinary shear](prime_norm_window_wheel_shape.md), taking
the origin separately for each panel. The question is
whether a **supplied** match can be decoded on both axes
without building either coordinate list, testing every
rank or enumerating high aliases. Then price finding the
match.

* Use two even-leading, odd-linear quadratics. For a signed
  energy \(U\) write \(U=\alpha+B(\Theta j+S k)\), where
  \(B=2^{110730962}\), \(S=2^{19}\), \(\Theta=27Pw\),
  \(0\le\alpha<B,\ 0\le j<S\). Supply only \(\alpha\)
  and \(k\bmod K\). Predict at most two preimages on each
  axis even if many top bits are missing. Check signed
  ordinary division, both rank carries, and translations
  of the panels. Require all tags and their multiplicities
  to agree with direct unrotated integer enumeration.
* Recover the low coordinate by Newton doubling. For
  a coordinate lift in an interval of length \(U_0\)
  (a power of two at least \(S\)), try a linear
  congruence modulo \(4S U_0\). Discard low bits of
  its intercept and slope **before** taking two modular
  extrema. Predict a collinear enlarged strip modulo
  \(4S^2\) and use the exact remainders to lift the
  line. Clear its short denominator and solve just a
  primitive quadratic with a short power-of-two modulus.
  Check both extrema by independent direct scans, include
  coincident and nonunit cases and require no loss on
  false proposals, repeated roots, endpoints and signed
  values. Compare with one-sided truncation and dropping
  the remainders. Check an insufficient final precision.
* For \(r=166096404,\ A=2B,\ H=AP\), translate every
  level of the first eight panels by \(H 2^h d\), where
  \(h=2r-\log_2 A-48402918-7-e,\ 1\le d\le2^e\).
  Try \(e=55,56,57\). Require the original rank interval,
  full wheel, and every lower comparison bit through
  modulus \(K=27P2^h/S\). Estimate the distinct surviving
  vertical keys using the [occupancy moments](prime_norm_window_wheel_caps.md)
  and a difference-of-quadratics bound on collisions.
  Prove the uniformity of the translated estimates, charge
  overlaps and compare an independent-translation shortcut
  with the worst valid covariance. Require probability
  above .99 of more than a year at one bit per key and
  320 decimal GB/s at \(e=56\). Test the previous width,
  a single panel, and the exact untruncated version.
* Test short dyadic systems, random planted full-width
  **rank limbs** on small operands, all primitive quadratic
  types and signed norm boxes. Count long operations
  separately from the short extrema and the final root
  extraction. Compare a rank sweep and the proposed
  compressed reader at matched keys. Reject any lost
  solution or false exact match. Keep index construction,
  all setup, acquisition, proof, replay and execution in
  the annual price. Use one low-priority M4 thread,
  symbolic physical exponents, no production labels,
  predictive holdouts, GPU or Colab.

### Refinements before the first replay

At a nontrivial coarse line let its two lifted endpoints
differ by \((D,d)\) in rank digit and coordinate lift.
Predict \(v_2(D)=v_2(d)\) since the original congruence
has odd slope even on the enlarged strip. Divide the
line coefficients by this common power of two.
Use \(S^2\) as the primitive quadratic modulus, including
the case of two simple roots. Try \(\nu_2 K=b+s+2\)
for \(b=\log_2 B,\ s=\log_2 S\). Test all primitive
residue triples at small widths and both signs at 19 bits.
Derive the clipped interval from the actual energy bound
and include positive and negative aliases in the small test.

For the upper comparison also try \(e=55\) by counting
each occupied slot twice except when it has odd multiplicity.
Bound exceptions by the prime and false-mark estimates
on fixed-class translated intervals. Test the **centered**
second-moment bound for all translations together and
charge missing odd sites without an independence assumption.
Use identical copies as an adversarial variance check.
Compare 54, 55 and 56 against the full and residual budgets.

### Signed examples after the first replay

The short-control, table and timing checks passed, as
did the equality of all panel sets. The sign-coverage
assertion failed. Every origin in the two-rank case
already included one jump, with a clip too low to admit
a second. Include origins obtained from \(f(1024)\)
minus one jump and \(f(2)\) plus one jump, and plant
a last-rank hit on the wider panels. Keep all previous
examples and independently require both carry values.
The first timing run is retained. Repeat the comparison
on the same inputs. Also check that the reduced line's
odd slope follows for **all** enlarged endpoints and
measure a case with no true lift at either endpoint.

### Exact-key controls and the cost of choosing a query

The corrected sign tests passed. Use the prime-researcher's
two proposed legal slopes to challenge the stronger
claim that full keys are always injective. Verify only
small residues, all possible carries and the clipping
bounds. Test a matching integer identity independently.

The translated bound applies when the real upper bits
are checked last. Also try blind proposals at **full**
precision, granting all short randomness and all but
one fixed contiguous slice of the uniform intercept.
The reader may propose any vertical key adaptively
using these data, independent advice and exact
match-or-empty responses for the whole draw.
Predict that any 93 hidden bits anywhere in the
intercept suffice to prevent a .50 hit rate within
the entire year's bit budget. Split the two signs
of the horizontal coordinate and test the minimum
spacing on each at fixed rank. Include the two
possible vertical preimages, address zero, all panels
and the first adaptive hit. Test tiny slices in all
positions against exhaustive intercepts. Try 92 and
100 bits, high and low ends, and a control revealing
the slice. Also price the case of seeing the entire
intercept and building the index by direct expansion.
The test concerns this restricted access model only.

## Result

A supplied vertical key suffices to recover **all**
its matches without sweeping ranks or either coordinate
list. Each side gives at most two coordinates. The
bound is sharp even on the legal physical law. On
four fixed miniature keys with the full 19-bit digit,
three runs took 492.683 ms of CPU in the sweep and
.350 ms with the short inversion, **99.929% saved**
in this lookup. Large Newton steps, polynomial products
and the cost of finding a matching key remain.

Two limits on finding the keys hold for different
information sets.

* Keeping the exact rank and wheel while dropping the
  last **57 comparison bits** in the implementation
  below leaves more than \(80,787,456,000,000,000,000\)
  distinct spurious matching keys for the first arm
  with probability above **.99523** under Dirichlet GRH.
  They exceed the full year's bandwidth at just one
  bit per match.
* At full precision, hide any one contiguous 93-bit
  slice of the intercept from the proposal mechanism.
  Even granting one whole-draw match query per bit of
  the same budget, the probability of finding **any**
  site by these queries is below **.27372**. This
  second bound is unconditional and allows arbitrary
  dependence on the other bits. A joint computation
  using all the input bits remains open.

### Form of the key

Use \(r=166096404,\ X=2^{2r},\ B=2^b,\ b=110730962\),
\(S=2^s,\ s=19,\ A=2B,\ H=AP\). The ordinary
[panel levels](prime_norm_window_wheel_twobands.md) are
\(t_i=t_0+Hwi\), where \(t_0\) includes the panel offset,
the uniform \(Hv\) and the fixed passing class. In
particular each \(t_i\) is even. The [rotation](prime_norm_window_regular.md)
is a signed bijection to
\[
   F(x)+G(y)=27t_i/2,\qquad
   F(x)=36x^2+21x,\qquad G(y)=2y^2+y .
\]
Work in \([-2^r,2^r)\) on both axes. Retain only
sums with
\[
         X\le 72\cdot2(F+G)/27+17\le1.57X .
\]
This contains every true site and the translations
used below. Each energy is nonnegative and below
\(X/3\) here, so the clips suffice. Recover the
original coordinates by the inverse rotation after
matching. Divisibility by 27 will follow from the
key congruence.

Apply the [ordinary shear](prime_norm_window_wheel_shape.md)
to \(U_x=F(x)-27t_0/2,\ U_y=-G(y)\) with
\(\Theta=27Pw\), odd. For either input write
\[
 U=\alpha+B(\Theta j+S k),\qquad
 0\le\alpha<B,\quad 0\le j<S.
\]
Euclidean remainders give \(\alpha\) and then
\(j=\Theta^{-1}((U-\alpha)/B)\bmod S\). Use the key
\((\alpha,k\bmod K)\). For a supplied vertical key,
recover the vertical list once. For each panel and
\(\lambda=0,1\) query the horizontal key with the
same \(\alpha\) and word \(k_y+\lambda\Theta\bmod K\).
Keep precisely
\[
         0\le i=j_x-j_y+\lambda S<S .
\]
This is equivalent to
\(F+G=27t_i/2\bmod BSK\), with unique carry and rank.
For a nonzero level displacement \(\ell BSK\), setting
\(K=27P2^{h-s}\) changes \(t_i\) by \(H2^h\ell\).
The sum also has the required factor 27. Thus no
extra matching classes are needed.

Put \(p=48402918\). The [measured product](quadratic_heath.md)
gives \(2^p\le3P<2^{p+1}\). Define
\[
 h_e=2r-(b+1)-p-7-e,\qquad K_e=27P2^{h_e-s}.
\]
At \(e=-2\), one period in label units is
\(72H2^{h_{-2}}\ge.75X\), wider than the entire
retained interval. Thus \(K_{-2}\) implements exact
integer equality. At \(e=55\), \(K_{-2}/K_{55}=2^{57}\).
This choice specifies the comparison order precisely.
A narrower real band can be checked earlier.

### Inversion without a table

Write \(U(n)=a n^2+d n+c\) with \((a,d)=(36,21)\)
or \((-2,-1)\). Its difference quotient is always odd.
Obtain the unique solution \(n_*\bmod B\) to
\(U(n_*)=\alpha\bmod B\) by Newton doubling from parity.
Use
\[
 U_0=2^{r-b+1},\quad n_0=n_*-BU_0/2,\quad
 n=n_0+Bu,\quad 0\le u<U_0 .
\]
Here \(n_*\) is the least nonnegative residue. For the
supplied word \(k\) the remaining equation is
\[
 aB u^2+D u+C-\Theta j=0\bmod SK,\qquad
 D=2an_0+d,\quad C=(U(n_0)-\alpha)/B-S k.             \tag{1}
\]
The following works for \(S\le U_0,\ 4SU_0\le B\),
powers of two, and \(4BS\mid K\). Reduce (1) modulo
\(M=4S U_0\), obtaining
\(u=c_0+d_0 j\bmod M\) with
\(c_0=-C/D,\ d_0=\Theta/D\bmod M\).
The slope is odd. Put \(\rho=U_0/S\) and split
\(c_0=\rho c_1+c_2,\ d_0=\rho d_1+d_2\) with
nonnegative remainders below \(\rho\). Every true
solution lies on
\[
     w'=c_1+d_1j\bmod 4S^2,\qquad
     1-S\le w'\le S-1,\qquad
     u=\rho w'+c_2+d_2 j .                              \tag{2}
\]
Indeed \(0\le c_2+d_2j<U_0\). Conversely each lifted
point in (2), even one outside the clip, satisfies
the **original** linear congruence.

Find the first and last digits in this strip with
[the two modular extrema](prime_norm_half_rows.py),
allowing nonunit \(d_1\). Three points have difference
determinant a multiple of \(4S^2\) of magnitude at most
\((S-1)(2S-2)\), by the maximal triangle in the box.
Thus they are collinear. Return immediately on an
empty strip and check a singleton directly. With two
endpoints the lift in (2) is affine, and
\(\nu_2(\Delta u)=\nu_2(\Delta j)\) since their
difference satisfies the odd-slope congruence and
\(0<\Delta j<S\). Divide both differences by this
common power of two, yielding
\[
                 u=(l+mj)/d',\qquad m,d'\text{ odd}.
\]
In particular truncated endpoints outside the clip
cannot introduce an uncontrolled power of two.

Substitute into (1) and multiply by \(d'^2\).
The leading coefficient \(aBm^2\) has valuation
at most \(b+2\). Divide all three coefficients by
their largest common power of two. The remaining
congruence holds at least modulo \(S^2\), since
\(4BS^2\mid SK\). For a primitive quadratic modulo
\(S^2\), there are at most **two possible low digits**
modulo \(S\).

* With odd linear coefficient, lift each root modulo
  two by Newton. With both quadratic and linear
  coefficients even there is no root.
* Otherwise complete the square using the odd leading
  coefficient. For a zero square the projected root
  is zero. A nonzero square must have valuation \(2v\)
  with \(v<s\). After removing it we have an odd square
  modulo \(2^{2(s-v)}\). Its roots project to at most
  two residues modulo \(2^{s-v}\), since the extra
  pair differs by half the modulus. At \(s-v=1\)
  all odd roots have the same low bit. Restore the
  power and undo the shift.

Recompute \(u=(c_0+d_0j)\bmod M\) and check the clip
and the actual supplied key for each candidate. This
keeps multiplicities before the address XOR. The
physical \(U_0,M,4S^2,S^2\) have binary exponents
55,365,443, 55,365,464, 40 and 38. There are at most
27 precision doublings to get \(n_*\), a further
inverse modulo \(M\), the large coefficient products,
two short extrema and at most two final evaluations
per axis query. A full vertical probe takes one such
query plus at most 32 horizontal ones over 16 panels.
These are operation counts. Large products and divisions
still need a physical implementation and timings.

### A double key at the actual parameters

The prime-researcher found a small certificate that
the bound two is necessary even for the ordinary
integer word \(k\). Use the legal denominator
\(q=2305843009213693967\) and rounding input zero.
For \(R=2^{166096532}\), take \(w=3+2\lfloor hR/q\rfloor\).

| \(h\) | Divisor \(J\) of \(w\) | \(w\bmod S\) |
|---:|---:|---:|
| 5410498858 | 277243040901785318547035715220945 | 69921 |
| 8729231962 | 41055181398925903516303228594318723 | 448433 |

Each numerator has positive probability. Compute \(hR\)
modulo \(qJS\) to check the table. Put
\(\Delta=27PJ,\ L=w/J\). The checks \(Jq>173h2^{129}\)
and \(J<2^{116}\) give \(L<2^r/172\) and
\(B\Delta<2^{r-100}\). For \(e=1,3\), choose the
common sign giving residues one modulo four in
\[
             4y_\pm+1=\pm_{\rm common}(eL\pm2B\Delta).
\]
Both vertical coordinates fit and their energies
are below \(X/32\). Set \(U_e=-G(y_+)\). Then
\(-G(y_-)=U_e+Be\Theta\) and
\(U_3-9U_1=-1+4B^2\Delta^2+3B\Theta\).
If neither pair has equal integer word for a given
slope, both digits must wrap. Thus \(j_1=S-1\),
\(j_3\ge S-3\), and
\[
 j_3=-6+c/\Theta\bmod S,\qquad
 c=\lfloor(9\alpha_1-1)/B\rfloor\in[-1,8].
\]
This requires \(a\Theta=c\bmod S\) for some
\(a\in\{3,4,5\}\) and nonzero \(c\).
If both slopes failed, then
\(c_1 a_2 w_2=c_2 a_1 w_1\bmod S\).
All 729 combinations fail the latter equality.
Thus at least one valid pair shares an exact vertical
key. This concerns the supplied unary list, without
assuming a horizontal match.

### Spurious matches after all but 57 comparison bits

For every fixed \(d=1,\ldots,2^e\) with \(e=54\)
through 57, translate the whole first arm by
\(H2^{h_e}d\) in \(t\). Every such level passes the
comparison modulo \(K_e\), with its actual assigned
rank, and is false at exact precision. The extra label
height is at most \(72X/128=.5625X\). Even with the
original padded interval, all labels are in
\([X,1.57X]\) since the initial excess over \(X\)
is below \(2^{-100}X\). The distance of the translated
lift intervals is greater than \(V+2^{21}R\).
The wheel class and within-panel steps persist, so
the [occupancy estimate](prime_norm_window_wheel_caps.md)
and [prime and false-mark bounds](prime_norm_window_wheel_twobands.md)
apply separately at each translation under Dirichlet GRH.

First check that counting sites will count distinct
vertical keys with high probability. Conditional on
the denominator and slope, each offset modulo \(2^{64}\)
has maximum atom below \(2^{-60}\) by the
[rounding error argument](prime_norm_window_wheel_shape.md).
The chance of any two panels sharing a level is below
\(120(2S-1)2^{-60}<1.1\cdot10^{-10}\).
This covers all translations at once since different
translations are disjoint. Condition on the short draws
and leave \(v\) uniform.

Suppose two distinct vertical coordinates on these levels
give the same key. Their energy difference has form
\[
          B(\Theta m+S K_e l),\qquad
          |m|<S,\qquad |l|<2^{e+8}.
\]
Indeed \(BSK_e=(27/2)H2^{h_e}>(X/32)2^{-e}\)
and \(B\Theta S\) is smaller than \(X/32\).
Allowing both signs there are fewer than \(2^{90}\)
possible differences. For a nonzero difference \(D_0\)
the factorization
\[
       G(y)-G(y')=(y-y')(2(y+y')+1)
\]
permits at most \(2\tau(|D_0|)\) ordered pairs.
Every difference here has magnitude below \(2^{2r+4}\)
on the clipped inputs. In the divisor count, charge
\(2^{16}\) primes at most 29 bits each and at most
\(\lceil(2r+4)/16\rceil\) larger prime factors with
multiplicity. Hence \(\tau(|D_0|)<2^{23000000}\).
For one such \(y\), a matching \(x\) is fixed modulo
\(B\) because the rotated horizontal is a permutation
and \(27t_i/2\bmod B\) is fixed. There are at most
\(U_0\) lifts. Choosing a translated position then
determines \(v\).

For equal \(y\) on distinct levels, choose the ordered
levels first, including their translation indices.
There are fewer than \(2^{180}\) choices. Subtract
their equations. The nonzero horizontal difference
is independent of \(v\) and factors as
\((x-x')(36(x+x')+21)\). The same bound applies,
now using the vertical permutation to count at most
\(U_0\) possible values of \(y\). At identical levels,
equal \(y\) implies equal \(x\). Together the two
exception bounds over \(v\) cost less than
\[
        2^{23000000+180+55365443+5}/V < 2^{-87000000}.
\]
One may include the untranslated positions in this
union as well. This is compatible with double keys
elsewhere in the unary list.

On each translation take \(O\) occupied slots, \(Z\)
prime slots and \(E\) odd composite slots. Each occupied
slot contributes at least two sites unless its count
is odd. Thus at least \(2O-Z-E\) distinct keys are
forced off the exceptional event. Write \(n=8S\).
The [eight-panel moments](prime_norm_window_wheel_caps.md)
give
\[
 \mathbb E[O]\ge1732.72683511808,
 \qquad \operatorname{Var}(O)<1735.509408 .
\]
Apply the same variance formula to \(Z\) using
the prime rates. With \(f=n\,2^{-23}p_{1}\) and
\(p_{1}=13404080092/10^{17}\), we have
\(\mathbb E[E]\le f,\ \mathbb E[E^2]\le nf\).
Hence \(2O-Z-E\) has mean above 3464.89146 and
standard deviation below 84.59931, by the triangle
inequality. Averaging this expression across all
\(2^e\) translations preserves the bounds, including
when the centered variables coincide.

For a traffic budget \(C\) bits and lower mean
\(\mu>C/2^e\), apply Cantelli to that average with
standard deviation bound \(\sigma\). The probability
of more than \(C\) spurious matching keys is at least
\[
 \frac{(\mu-C/2^e)^2}{\sigma^2+(\mu-C/2^e)^2}
      -1.11\cdot10^{-10}.
\]
The debit includes seed failure. At 320 decimal GB/s
one Julian year gives \(C=80787456000000000000\).
Using just \(O\) gives .99538 at \(e=56\). Using
\(2O-Z-E\) gives **.99523 at \(e=55\)** and .99828
at the smaller residual reader budget. At \(e=54\)
the mean lower bound misses the full-year threshold,
and gives .98122 at the residual budget. A single
panel misses the full-year threshold through \(e=57\).
These are limits for enumerating this particular
projection. They allow checking the remaining high
digits jointly or summing without enumeration.

### Exact queries missing a slice of the intercept

Allow a proposer all short draws, any independent
advice and randomness, and all the bits of \(v\)
except a fixed contiguous slice of length \(m\)
at position \(a\). Its only further access to those
bits is by specifying a full vertical key and obtaining
the exact matches over all 16 panels, or an empty
answer. Conditional on the visible inputs,
\(v=v_0+2^a u,\ 0\le u<2^m\) is uniform in \(u\).
The vertical inverse is independent of \(v\) and
has at most two coordinates.

Fix one vertical coordinate, panel and rank. The
horizontal requirement is now
\[
             F(x)=C+27BP2^a u .
\]
The permutation property fixes \(x\bmod B2^a\).
On either sign of \(x\), the minimum absolute gap
in \(F\) on this progression is at least
\(36(B2^a)^2-21B2^a\), by subtracting two values.
For \(m\le100\) this exceeds \(27BP2^{a+m}\)
because \(b-p>100\). There is at most one completion
per sign. Thus a single key can hit at most
\(4\cdot2^{23}\) intercept completions before checking
for primality. Until the first hit all choices are
on the fixed path of empty replies. By a union bound,
for a limit of \(C\) such queries the chance of any
hit is at most \(4\cdot2^{23} C/2^m\). At a whole
year of one query per transferred bit this gives

| Hidden bits | Upper bound |
|---:|---:|
| 92 | .547438 |
| 93 | .273719 |
| 100 | .002139 |

The result holds anywhere in the word. Unrestricted
access to \(v\), aggregate queries and revealing extra
information on misses can change the calculation.

### Price and checks

The physical draw still has over \(2^{166096620}\)
possible prime lifts per slot under GRH with the
wheel through \(2^{25}\) and no upper strikes or
historical exclusions. Keep the .51069252 conditional
two-arm floor before capping the outputs. The
[revised stopping rule](prime_norm_window_wheel_caps.md)
instead allows 5,306 ordinary calls or 4,502 priority
calls including negative replies under its respective
.50 certificate. Both need a way to find occupied
positions, then a second site or proof of exhaustion.
The point query here takes a supplied energy key, a
different input from a rank or suffix.

The 75 reserve days, 9,400 setup seconds, .0010003
seconds per slot, one CPU second and 4,981,829.14
projected T4 seconds for proof and independent replay
leave 20,077,978.73 seconds for everything else.
The [script](prime_norm_window_wheel_keyhole.py)
walks the vertical list to supply every key on
miniature panels. Even \(0\le y<2^{r-4}\) fits
the unary clip at physical size. At most two share
a key, giving at least \(2^{166096399}\) distinct
queries by this route. The measured lookup saving
earns no end-to-end calendar credit.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B prime_norm_window_wheel_keyhole.py
~~~

The checks covered 3,640 primitive triples, 16,896
strips and 6,400 unary entries plus planted double
keys. A shorter precision admitted extra starts in
392 triples. One-sided truncation lost 848 lifts
and discarding the remainders changed 3,808.
In 265 enlarged strips both extrema were outside
the clip. The 16 miniature panels visited 110,429
vertical keys and used 331,287 inversions. The
unrotated reference agreed on 53 exact, 12 negative
and two positive translated sites, including 26
second-carry hits. The first run missed positive
coverage, corrected with the planted controls above.
All 30 hidden slices and 22,080 signed classes passed.
Giving the mechanism the slice improved the accessible
set on 1,052 small observations. The physical double
certificate passed the cross-product test and 192
small integer identities.

Timing used 126-bit base exponents and 71-bit lift
exponents, with 120 keys at 8 rank bits, 48 at 12
and four at 19. The direct control inverts the same
low word, then tries each digit. The 19-bit figures
pool three runs on identical inputs, including the
one with the later sign-coverage assertion. They
compare small integer implementations. Three
low-priority M4 runs used 6.16 CPU and 6.70 summed
wall seconds, peak RSS 67,158,016 bytes. The independent
slope check used .31 CPU and .36 wall seconds.
No production labels, GPU, training or cloud.

The next test is a whole-suffix decision that uses
the complete intercept and both quadratics jointly.
It must charge construction of every required key,
including those rejected as misses.
