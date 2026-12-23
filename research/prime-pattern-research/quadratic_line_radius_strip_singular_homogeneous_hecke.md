# Square dilation of the one-word Euler query

## Protocol · 2026-12-19

In the [homogeneous probes](quadratic_line_radius_strip_singular_homogeneous.md)
take \(k=a^2\) and track all the terms added by
increasing the label. Predict a reduction to one
denser row at every single wheel prime, with a
residue projection needed to recover the target.
Check whether the projection can be done in a
single extension field and price its input.

* At \(H=1,2\), then fresh \(H=3,4\), use
  \(D=8\cdot4^H,\ m=105D\), the least positive
  \(N_0=-1\bmod D,\ N_0=1\bmod105\), three
  slots and strides \(m,5m,7m\). Check dilations
  25 and 49 at level zero with shifts
  \(-4^H,0,1\). Compare every divisor count with
  the predicted section, including the boundary
  terms. At \(H=1,3\) also test 121, 625 and
  1,225 for stride \(m\) and zero shift. Seek
  errors on dropping all square corrections or
  all but the central section.
* For \(5\parallel S\), check the complete
  five-phase projection with the production tag.
  Compare one phase alone with the reweighted
  target. Independently check the trace with a
  degree-five extension of the binary field of
  size 16 and a tag of order five. Verify the
  production order calculation for 97 and its
  square. Reject each identity on a single
  mismatch. One low-priority local thread.

## Square multiplication and all surviving terms

Use the [one-word progression](quadratic_line_radius_strip_singular_one_word.md)
\(N_i=N_0+iS,\ N_*=N_{n-1},\ n=7460379\),
with \(N_0=1\bmod 3P_{25}\) and \(3DP_{25}\mid S\).
Let \(\delta=4^{H-j},\ Q_j=D/\delta\). On a
homogeneous probe the dilation \(k=g/\delta\)
satisfies \(k=1\bmod Q_j,\ k=1\bmod3\). In this
note \(k=a^2\), with \(a\) positive and coprime
to six. The generating polynomial for the probe is
\[
   P_{k,t}(x)=\sum_{r\ge0} x^r f(L_r),\quad
   L_r=kN_*+(t-\delta r)S/\delta,\quad
   f(L)=\tau(L)/2\bmod2
\]
on positive labels seven modulo 24. All marker
and square tests below return zero on nonpositive
inputs. The actual query uses \(x=\alpha\).

For \(p>3\) prime write
\(\theta_p(L)=[L=p z^2,\ z\in\mathbb Z_{>0}]\).
As in the [other Euler class](quadratic_line_radius_strip_hecke_local.md),
\[
  f(p^2 L)=f(L)+\theta_p(L),\qquad
  f(p^2 L)+[p\nmid L]f(L)+[p^2\mid L]f(L/p^2)=0 .
\]
For \(L=p^e m,\ p\nmid m\), the change in the
divisor half-count is \(\tau(m)\), odd exactly
when \(m\) is a square. Then \(e\) is odd and
\(p=7\bmod24\). In the three-term Hecke relation,
the end terms agree for \(e\ge2\) as their divisor
counts differ by \(4\tau(m)\). The cases \(e=0,1\)
follow directly. The square tests are invariant
under all further square dilations. Thus
\[
            f(a^2 L)=f(L)+
              \sum_{p\mid a} (v_p(a)\bmod2)\theta_p(L).
\]
The central terms at \(t=0,\ r=k(n-1-i)\) copy
all the screened markers whenever the exceptional
primes in \(a\) are on the wheel. Other terms of
the geometric sum still have to be evaluated.

Here is a direct dissection that tracks their
lower square multipliers. Set \(C=(k,S),\ h=k/C\)
and for each residue \(0\le\rho<h\) put
\[
 e=(h,t-\delta\rho),\qquad d=C e.
\]
For \(r=\rho+h\ell\), this is exactly
\(d=(k,(t-\delta r)S)\). On each term use
\[
 \boxed{\displaystyle
 f(L_r)=[d\text{ square}] f(L_r/d)
  +\sum_{p\mid a}\left(\left\lceil v_p(d)/2\right\rceil\bmod2\right)
       \theta_p(L_r).}
\]
If \(d\) is square the formula is square
multiplication. Otherwise, at each odd valuation
of \(d\), the valuation of \(L_r\) is exactly
that number since the valuation of \(k\) is even.
Two such primes force zero. A unique one can
contribute precisely at valuation one modulo four
with a square remaining after division by the prime.
This proves the formula even in the singular classes.

The ordinary rows occur for \(h/e=z^2\) a square,
since \(d=k/(h/e)\). Their labels and weights are
\[
   z^2N_*+
   \frac{t-\delta\rho}{e}\frac{S}{C\delta}
        -\ell z^2 S/C,\qquad x^\rho (x^h)^\ell .
\]
There are \(\varphi(z^2)\) such residues for
each \(z^2\mid h\) before cropping, by invertibility
of \(\delta\bmod h\). This includes every extra
ordinary term when \(h\) has square factors. The
[fixed common-divisor formula](quadratic_line_radius_strip_singular_homogeneous.md)
can retain these rows together.

### Single wheel primes

The ordinary part has only one row if \(h\) is
squarefree. Equivalently \(k/\operatorname{rad}(a)\mid S\).
This holds for any squarefree product of wheel
primes. The row starts at \(\rho=t\delta^{-1}\bmod h\).
For \(t=0\) set
\[
             F_C(y)=\sum_{\ell\ge0} y^\ell
                         f(N_*-\ell S/C).
\]
Whenever the square corrections vanish,
\(P_{k,0}(x)=F_C(x^h)\).

**For \(a=p\) any wheel prime all the square
corrections vanish at every shift.** Only
\(p=7\bmod24\) needs proof. Then \(p-2=5\bmod8\),
so it has a prime divisor \(l\) with \((2/l)=-1\)
by the Jacobi symbol. This prime is greater than
three and lies on the wheel. Modulo \(l\) one has
\(L_r=p^2\), whereas \(L_r=p z^2\) would require
\(z^2=p=2\bmod l\). This is impossible. The
same witness works for any \(a\) containing \(p\)
if \(l\nmid a\).

For \(p\parallel S\) the result is \(F_p(x^p)\).
For \(p^2\mid S\) it is \(F_{p^2}(x)\). Taking
just the terms indexed by multiples of \(C\)
in \(F_C\) gives the desired labels. The remaining
terms belong to the \(C-1\) other residue classes
of \(\ell\bmod C\), including any partial class
at the low boundary.

## Getting the word back

Allow an evaluator with a choice of field weight.
Over a splitting field,
\[
      W=\sum_{\gamma^C=\alpha} F_C(\gamma).
\]
Indeed the powers of the \(C\)-th roots of unity
sum to zero except at multiples of \(C\), where
they sum to one in characteristic two. Each
\(\gamma\) can be lifted to \(x^h=\gamma\) for
the unreduced probe. At \(C=5\) all five \(\gamma\)
lie in \(K=\mathbb F_{2^{48}}\) since \(5\mid|K^*|\)
and the order of \(\alpha\) is prime to five.
The ordinary fixed-weight probe supplies only
\(F_C(\alpha^h)\).

There is a single trace construction at **97**.
Put \(T=2^{24}+1=97\cdot257\cdot673\), the
order of \(\alpha\). For \(C=97\) or \(97^2\),
any root \(\gamma^C=\alpha\) has order \(CT\).
Since \(v_{97}(2^{48}-1)=1\), lifting gives
\(v_{97}(2^{48b}-1)=1+v_{97}(b)\).
Thus \(\gamma\) has degree \(C\) over \(K\)
and its conjugates are exactly the required
roots. Consequently
\[
  W=\operatorname{Tr}_{K(\gamma)/K} F_C(\gamma).
\]
In the basis \(1,\gamma,\ldots,\gamma^{C-1}\)
the residue classes of the denser row are the
individual coordinates, with their \(\alpha\)
weights. The trace returns the constant coordinate.
This prices one extension-field result at \(48C\)
binary coordinates. An unreduced probe at a root
of \(x^{97^2}=\alpha\) uses degree \(97^2\)
even when \(97\parallel S\).

### A limit on combining phases

For \(p=5,97\) with \(p\parallel S\), the \(p\)
phases are necessary for a **field-linear**
projection which treats distinct remaining marker
values as independent symbols. This statement
allows the local identities at \(p\) before
projection. A trace represents all the conjugate
phases in a single larger field.

Write \(B_\ell=N_*-\ell S/p\). All these labels
are \(-1\bmod D\), and they are units at every
other wheel prime. For \(p\) itself an odd
valuation forces zero, and an even valuation
can be stripped off by the Hecke identity with
no correction. Distinct labels with even valuation
give distinct reduced symbols. Equality would
give \(p^{2b}=1\bmod D\) for \(0<b<332192831\),
whereas \(v_2(p^{2b}-1)=v_2(p^2-1)+v_2(b)<36\).

Choose a consecutive block \(\ell=pj,\ldots,pj+p-1\).
Exactly one residue in the block gives
\(p\mid B_\ell\), independent of \(j\), and it
is different from zero. In this residue \(B_\ell/p\)
changes by the unit \(-S/p\) as \(j\) increases.
Choose \(0\le j<p^2\) giving valuation exactly
two for \(B_\ell\). The actual \(n>p^2+1\)
allows that entire block. It has \(p\) distinct
symbols, of which only its first contributes to \(W\).

If \(s<p\) distinct nonzero phases with coefficients
\(c_i\) suffice, the next \(s\) symbols require
\(\sum_i c_i\gamma_i^{pj+b}=0\) for \(1\le b\le s\).
The Vandermonde matrix is invertible, forcing
all \(c_i=0\). One can choose \(j>0\) if zero
phases are also available, by adding \(p^2\)
when needed. The first symbol then contradicts
the nonzero target weight. The argument concerns
algebraic projection of independent symbols.
It leaves open direct joint computation of the
selected coordinate.

In this same formal model a single ordinary
probe at \(\alpha\) can take **every 48-bit
value with all target symbols fixed**. Choose
one nonzero residue \(u\bmod p\) avoiding the
unique divisible class. The first 48 labels
\(B_{pj+u}\) have independent symbols whose
weights are \(\alpha^{pu}(\alpha^{p^2})^j\).
For both primes the order of \(\alpha^{p^2}\)
is divisible by 673. The order of two modulo
673 is 48 since \(2^{24}=-1\bmod673\) and
\(673\nmid2^{16}-1\). Thus the 48 weights are
a binary basis of \(K\). This claim uses free
symbols only, with no statistical assumption
on actual marker values.

## Height and cost

For a nontrivial square the least possible \(g\)
at any level is **\(25D/8\)**. At \(j=0\), five
is the first allowed root greater than one.
At \(j\ge1\) the congruence \(a^2=1\bmod Q_j\)
requires \(a=\pm1\bmod Q_j/2\). Hence
\(k/Q_j\ge(Q_j/2-1)^2/Q_j>25/8\), since
\(Q_j\ge32\). The raw unshifted address is
\(gv+c\) with \(c\ge0\). In the single-prime
reduction the highest label comes back to \(N_*\)
and \(3D\mid S/C\), so every interleaved row still
has the full repeated low word. Its top compressed
address is the same \(v\) for the combined row.

The number of positions in that row is
\(1+\lfloor C N_*/S\rfloor=Cn-\lfloor C/2\rfloor\)
for these four cases, using \(|N_0/S-1/2|<2^{-300}\).

| \(C\) | Denser positions |
| ---: | ---: |
| 5 | 37,301,893 |
| 25 | 186,509,463 |
| 97 | 723,656,715 |
| 9,409 | 70,194,701,307 |

Even at the hypothetical 1 ms visit charge,
enumerating the last row alone takes over two years.
The first adds 29,841.514 seconds of visits over
the original 7,460,379, before computing a marker.
A trace or phase evaluation has no measured saving
on the [one-word budget](quadratic_line_radius_strip_singular_one_word.md)
of 15,536,837–17,640,725 seconds for the coefficient
after setup, visits and 85.74–110.09 modeled T4-days
for proof and independent replay. The direct fused
projection on this population stays at
607,341–607,362 T4-years. The open computation is
a selected trace coordinate without filling the
other residue classes.

## Replay

The [checks](quadratic_line_radius_strip_singular_homogeneous_hecke.py)
compared direct divisor half-counts to the reduced
positive norm counts. On the wider dilations the
toy wheel stops at seven, so the two-prime case
can have actual square corrections.

| Heights | Probes | Terms | Square corrections | Marks from additional ordinary rows |
| --- | ---: | ---: | ---: | ---: |
| 1, 2 | 39 | 7,793 | 20 | 201 |
| 3, 4 | 39 | 6,971 | 4 | 162 |

All eight five-phase projections and direct trace
checks matched. In every case the ordinary probe
at \(\alpha\) differed from the target reweighted
by \(\alpha^{25}\). The checks establish finite
identities on these inputs, with no fitted model
or inferred prime rates.

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B quadratic_line_radius_strip_singular_homogeneous_hecke.py
~~~

The M4 used .45 CPU seconds and .58 wall seconds
with 33,308,672 bytes maximum RSS. No production
powers, GPU or cloud.
