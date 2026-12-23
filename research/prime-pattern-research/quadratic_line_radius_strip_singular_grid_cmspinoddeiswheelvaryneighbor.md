# Isolating one final parity in a row of signed neighbors

## Question and model · 2026-12-19

Use the [172 signed starts](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md), with
\(K=166490646,\ D=2^d,\ d=111490646\), actual wheel \(M\),
and \(32768\le n\le53092\) on the registered widths.
At one start put
\[
 t_i=t_0+iS,\qquad N_i=h^2-2t_i^2,\qquad
 y_i=[q^{N_i}]X(q)^7
\]
on retained slots, and \(y_i=0\) elsewhere. This is the
**final** [Laurent answer](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarylaurent.md) after
correction, or the uncorrected answer for \(J\le16\).
The [ordinary bit](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md) is
\(\tau(N_i)/2\bmod2\), since \(N_i=7\bmod24\).

Test whether neighboring answers, common low data and
geometric endpoints imply another slot's answer. A pair
of rows with identical observed data and the same answers
except at that slot rejects even a nonlinear exact rule.
The following constructions establish such pairs in the
actual size band. Separate bounds below consider average
success when ignoring rare failures is allowed.

### Observations

Use the [geometric features](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygeometry.md).
Write \(Q=2^b\ge8\), \(H=h/T'\), \(V=t_0/T'\),
\(s=S/T'\), \(X_0=T'^2/2\). Reveal the following.

* Width, slice, sign, each slot number, every clip decision
  and the retained interval.
* \((h,t_0)\bmod Q\), optionally the pair modulo \(3M\),
  and optionally \(e\ge0\) extra shared norm bits
  \[
       N_i=-1+D c_0\bmod 2D_e,\qquad D_e=2^eD,
                    \quad 0<c_0<2^{e+1},\quad c_0\ {\rm odd}.
  \]
  In all ranges used here \(2D_e\mid S\) by the step formula,
  \(\log_2 M<6169758\) and \(n\le53092\).
* The integer parts and \(B\ge0\) fractional bits by floor
  of \(H\), every \(V+is\) and every \(N_i/X_0\), including
  the unretained positions.

Fix admissible low data. The dyadic pair \(\xi\) has
norm \(-1\bmod2Q\) and address \(1\bmod4\). The odd
pair has norm one at three and unit norm at the wheel.
A real observation cell is called interior here if it
contains a closed square of radius
\(\eta=2^{-B-180}\) in the \((H,V)\) coordinates, inside
its actual first strip. We only use the center of such a
square for construction, leaving room for all rounding.

## Unconditional final-bit witnesses

Suppose
\[
                    2b+3B+e\le31000000.                       \tag{1}
\]
If the wheel pair is hidden, take any interior cell.
If it is revealed, require the norm of that pair to
be in the square class of \(p_0=8389039\) at every
wheel prime. The latter restriction is dropped in the
prime-witness theorem below.

For **each** retained \(j\) in this cell there is a row
giving exactly the unit vector \(y=\mathbf e_j\). There
is another row with the very same integer height giving
zero, and a third with the same integer start address as
the unit row giving zero. These witnesses use composite
ordinary marks with square content. They address exact
identities for the stated final parity.

### Annul the other slots

Set \(\gamma=2967+455\sqrt2\), of prime norm \(p_0\).
Use distinct primes \(\ell_i=17\bmod24\) between
\(2^{23}\) and \(2^{24}\), one per slot, and put
\(W=\prod_i\ell_i\). The [finite supply check](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarybridge.md)
found 64,359 such primes and checked the norm and primality.
Thus \(\log_2 W<1274208\). Every \(\ell_i\) splits in
\(\mathbb Q(\sqrt2)\) and is inert in \(\mathbb Q(\sqrt{-6})\).
The stride and nonzero index gaps are units at these primes
by the [stride formula](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md).
Forcing \(v_{\ell_i}(N_i)=1\) rules out every conic pair
at that slot. Indeed divisibility by \(\ell_i\) forces
both coordinates of \(r^2+6z^2\) to vanish modulo \(\ell_i\).

Seek the designated slot in the form
\[
     h+t_j\sqrt2=m\gamma\alpha^2,\qquad
     \alpha=a+c\sqrt2,\quad m>0,\quad A={\rm N}\alpha .
\]
Take \(\alpha=1\bmod Wp_0,\ m=1\bmod p_0\).
For \(i\ne j\) the other norm is
\[
 (m h_\beta)^2-2(m t_\beta+(i-j)S)^2,\qquad
                  \beta=h_\beta+t_\beta\sqrt2=\gamma\alpha^2.
\]
As a polynomial in \(m\) this has two distinct nonzero
simple roots modulo \(\ell_i\). The two linear factors
use \(\pm\sqrt2\), their leading coefficients are units,
and \(h_\beta=2967\bmod\ell_i\) is nonzero. Choose a lift
of one root modulo \(\ell_i^2\) excluding its unique
zero lift. This forces valuation one. At \(\ell_j^2\)
take \(m=1\). At the designated slot
\(N_j=p_0(mA)^2\) with \(p_0\nmid mA\), so its bit is one.
The size bound below makes the square cofactor nontrivial.

### All the initial data are attainable

Choose an odd \(\mu\) satisfying
\(\mu^2=(-1+Dc_0)/p_0\bmod2D_e\), possible since the
right side is one modulo eight. Choose its sign to make
\(455\mu=1\bmod4\). The [dyadic orbit](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryjoint.md)
gives \(\xi=\mu\gamma(3+2\sqrt2)^k\bmod Q\) for some \(k\).
Set
\[
 \alpha=(1+\sqrt2)^k\bmod Q,\qquad
 m A=(-1)^k\mu\bmod 2D_e .
\]
The second condition is imposed after choosing \(\alpha\).
Since \(A=(-1)^k\bmod Q\), this supplies both \(\xi\)
and the extended norm class.

For the odd pair \(\zeta\bmod3M\), choose scalar units
\(m\) and unit \(\alpha\) solving
\(m\alpha^2=\zeta/\gamma\) locally. At a split prime
the two components of the quotient have the same quadratic
character since their product is a square. Take \(m\) of
that character. At an inert prime, including three, a
quadratic-extension unit is a square precisely when its norm
is a square. Here \(m=1\) suffices. CRT combines these
choices. When the wheel is hidden take \(\zeta=\gamma\).
All odd and dyadic data apply also at \(t_0\) since their
moduli for the pair divide the stride.

### Hitting the same geometric cell

Let \((H_*,V_*)\) be the square center above and set
\(\theta=H_*+(V_*+js)\sqrt2\). It is positive in both
real embeddings since \(j\) is retained. Put
\(r=7445000+b+B,\ R=2^r\).
Round each coordinate of \(R\sqrt{\theta/\gamma}\)
to its prescribed progression for \(a,c\), using the
positive roots in the two embeddings. The step
\(3Mp_0 WQ<2^{7443992+b}\) gives normalized coordinate
errors below \(2^{-B-1008}\). The target square roots
have absolute value below one and the embeddings of
\(\gamma\) have absolute value below 4,096. Squaring
and multiplying therefore leaves errors below
\(2^{-B-980}\) in both embeddings of
\(\gamma\alpha^2/R^2\).

Now round \(T'/R^2\) to the prescribed progression for
\(m\), of step \(6D_e M p_0 W^2<2^{d+e+8718201}\).
Since \(T'>2^{K-2}\), the relative error is below
\(2^{-31391797+e+2b+2B}\), smaller than
\(2^{-B-390000}\) by (1). Hence \(m>1\), and both
coordinates of the resulting start lie within \(\eta/4\)
of the square center after undoing the known displacement
\(jS\). This uses the prescribed stride of the very same
slice. In particular all signs and clips are correct.

At \(\ell_j\), both \(h,t_j\) are units. Hold \(h\)
fixed and change \(t_0\) by CRT, preserving its residues
modulo \(6D_e M\) and all the other \(\ell_i^2\).
At \(\ell_j^2\) force \(v_{\ell_j}(N_j)=1\) by a
simple root and a nonzero lift. The step \(6D_e MW^2\)
changes the normalized coordinate by less than \(\eta/4\)
on rounding to the nearest allowed value. This is the
all-zero row. Conversely hold \(t_0\) fixed and do the
same with \(h\), since \(t_j\) is a unit too. Each
construction changes one scalar only and leaves the
entire visible signature and all neighboring bits intact.

## True prime witnesses, conditionally, for every wheel class

For dyadic paired imaginary slope period \(P\ge4\), use
\[
               2B+b+e+\log_2 P\le37500000 .                 \tag{2}
\]
The restriction on the wheel square class disappears.
Under the analytic assumptions specified below, every
retained \(j\) in every interior cell can be made the
**only** marked slot, with \(N_j\) a true prime of any
prescribed paired slope at period \(P\). It can also be
required to pass the [certificate-distance check](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelcount.md).
The two all-zero alternatives, fixing the height or the
start address respectively, apply as before.

### Prime in a specified small box with the other slots killed

Let the same \(W\) and square center be fixed. For each
\(i\ne j\) put \(u=(i-j)S\) and choose a square root
\(\omega\) of two modulo \(\ell_i^2\). Prescribe
\[
       t_j=0,\qquad h=\omega u+\ell_i\bmod\ell_i^2 .
\]
Then \(N_j\) is a unit and \(N_i\) has valuation one.
At \(\ell_j^2\) take \(h=t_j=1\), so \(N_j\) is a unit
and the subsequent perturbation in either coordinate
works. These prescriptions impose one allowed class
on the real generator modulo \(3MW^2\).

Use the [joint character argument](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvaryjoint.md)
and its [small rectangle estimate](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygeometry.md)
with the following enlarged moduli. Assume GRH for the
[finite ray quotient](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelterminalpivot.md) at \(D_e,P\)
and the primitive unitary Hecke characters used there
with real odd modulus \(3MW^2\), including the Dirichlet
twists described below when applying the distance test.
The paired-slope count is unchanged with \(D\) replaced
by \(D_e\) and the prescribed norm \(-1+Dc_0\), which is
seven modulo eight. The [ray calculation for extra
bits](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygroup.md) gives the same index.

The new number of odd classes is
\[
        R_o=4\delta M^2\prod_{\ell\mid W}\ell^2(\ell-1)^2
                      <2^{17436350}.
\]
Indeed each split residue ring modulo \(\ell^2\) has two
components. In the nonprincipal character check, the
local norm from the biquadratic field to the real field
still surjects on these units modulo \(\ell^2\). The
extension is unramified or split there. Surjectivity on
residue units lifts since the trace on the next residue
layer is onto. The finite slope characters are unramified
at the added primes. All other local checks are unchanged.

Use the mesh of the geometric estimate at resolution
\(B'=B+100\), with \(2^{B'+180}\) pieces per axis.
Take the cell containing the desired center in
\((N_j/X_0,t_j/h)\). The inverse map to \((H,V)\)
has partial derivatives bounded by \(2^{68}\), since
\(N_j/X_0\ge2^{-128}\) and \(|t_j/h|\le1/2\). This
mesh cell lies strictly within the reserved square,
with more than \(\eta/2\) left for perturbations.
The exponent budget satisfies
\[
       2B'+\log_2(PQR_o)+e<54936550<54999200.
\]
Thus the log-weighted main term for this one class
is at least \(X_0/(2^{2B'+360}D_ePQR_o)\), leaving
more than 60,000 bits above the square-root error even
with the additional cost below. The upper on the
logarithmic conductor fits the same estimates with
a factor two allowed in the constants. Primes in
\(W\) add at most \(4\log W\) to the omitted prime
weight. In particular there is a prime in this cell.

### Enforcing the distance condition before selecting a prime

For \(p=N_j\) put \(c=(p+1)/D\).
It suffices to require \(c\bmod D\in[D/4,3D/4)\), since
\[
        (c-1)/(D-1)<2X_0/D^2<D/4 .
\]
On the prescribed class write \(c=c_0+2^{e+1}v\).
The extra condition is an interval of exactly half the
residues of \(v\bmod L\), \(L=D/2^{e+1}\). Its Fourier
coefficients have absolute sum below \(2^{29}\), by the
geometric sum bound \(1/(2\min(k,L-k))\) at nonzero
frequency \(k\). The coefficient at zero is \(1/2\).

These modes are restrictions of Dirichlet characters
modulo \(D^2\), up to scalar phases. Indeed dividing \(p\)
by \(-1+Dc_0\) gives \(1-2D_e v\bmod D^2\), with
multiplication adding the \(v\)'s. Extend characters
of this subgroup to the finite unit group. Nonzero
modes cannot give a new principal term after any of
the existing projections. To see this, in the
biquadratic field take a local rational unit at two,
trivial at other finite places, of the form
\(a=1+2^{d+e-1}z\). Both relative norms are \(a^2\).
The real character is trivial on this local unit by
\(a^2=1\bmod Q\). The imaginary projection is also
trivial, since \(a^2\) is scalar with norm one modulo
\(2D_e\). But the rational norm \(a^4\) ranges over
all \(1+2D_e v\bmod D^2\). This follows from
\(v_2(a_1^4-a_2^4)=2+v_2(a_1-a_2)\) for these units.
Thus the twist is detected.

The conductors now divide \(6D^2MW^2\) extended to
the biquadratic field. The logarithm of
\(576(6D^2MW^2)^4\) is below \(2^{30}\); the earlier
weight \(2^{34}+\log(3+|k|)\) still covers it.
The [smoothed explicit formula](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygeometry.md)
therefore gives absolute log-weighted error below
\(2^{200}\sqrt{X_0}\) after all twists, allowing a
factor \(2^{11}\) on top of the earlier \(2^{160}\)
and the Fourier sum. The main term is halved with
the same relative smoothing errors. Its positivity
proves the asserted prime supply. This construction
proves existence under the stated hypotheses. It
does not locate the prime or supply its certificate.

## How many real cells does this cover?

For all registered widths the interior condition
holds outside a fraction below \(2^{-100}\) of starts.
In \((H,V)\) the domain of first strips has area
\(C_0/(2n)>2^{-18}\), with \(C_0=20928507/33554432\).
Use the same cuts as in the [geometric comparison](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygeometry.md).
There are fewer than \(2^{B+40}\) curves, each with
a bounded number of monotone pieces. A radius
\(2\eta\) neighborhood of all the cuts has area
below \(2^{B+55}\eta=2^{-125}\), by summing the
monotone square-cover bounds. The actual start
population is tiled at fixed sign, branch and odd
classes by widths \(24M/T'\) and \(3MD/(2T')\),
the latter using the address lift at each allowed
height. Both are smaller than \(2^{-48000000}\),
so a point within \(\eta\) of a cut costs a tile
within \(2\eta\). Dividing by the first-strip area
gives the assertion. This estimate concerns the
original sampler, before conditioning on extra bits.

There are also interior cells with **every** slot
retained. In slice 2,048 take the positive strip,
\(H_+=2049/4096,\ s=H_+/(2n)\). Here the lower
address is zero. The center \(H=H_+-s/2,\ V=s/4\)
has \(H-2(V+(n-1)s)=s\), and the whole square of
radius \(s/16\) is in the slice, first strip and
full clip. Its area exceeds \(2^{-42}\), much larger
than the excluded boundary neighborhoods.

## Consequences for exact scalar recurrences

For a visible cell with retained set \(I\), the
attainable words include zero and each \(\mathbf e_j\)
for \(j\in I\) under the corresponding hypotheses.
Their affine span over any field is the full space on
\(I\). No nontrivial affine equation depending on
that cell alone can hold among the retained answers.
Even revealing **all** the other answers cannot decide
a prescribed bit exactly. The fixed-height and
fixed-address pairs give the same last conclusion
when either complete integer is additionally supplied,
one at a time. This rules out computing a skipped slot
by an exact recurrence of earlier answer bits and the
stated data. It leaves open arithmetic using both full
coordinates, and common operations that compute a
parity without revealing the constituents.

For a deterministic procedure reading one final bit
at a time, an exact parity of a subset requires every
bit in that subset on the all-zero path. This holds
even with adaptive order, by the singleton witnesses.
It also applies to exact recovery of the whole vector
or its OR for the full set. A zero-error randomized
procedure satisfies this after conditioning on its
coins, up to a null set on this finite input domain.

With all odd residues observed and under the prime
witness hypotheses, the expected number of individual
probes for an exact full-row parity exceeds \(.988n\)
on each width. The [retained fraction](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygeometry.md)
is \(\log(3+2\sqrt2)(1-2^{-128})/(2\sqrt2 C_0)\)
up to negligible relative error, above .996.
The probability of any mark on one row is at most
\(U_n(1+.00006745555)+2^{-80}<.00715\), using
\(U_n<1/140\) and the [ordinary false debit](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md).
Charge all \(n\) positions on that event and on every
boundary exception. With the odd residues hidden and
(1), the same average deduction only needs the earlier
Dirichlet GRH for the mark bound.

## Adaptive discovery cost even when misses are allowed

The following bounds use the [geometric GRHs](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygeometry.md)
alone at their original resolutions. They also extend
to \(e>0\) under the analogous hypotheses at \(D_e\)
if (2) holds. The twists for the certificate check and
the extra blocking primes are unnecessary here.
For the extra norm classes use the preceding ray count
without \(W\), replacing \(D\) by \(D_e\) in each class.
The real tiling then uses steps \(6MQ\) and \(3MD_e/2\).
The latter normalized step is below \(2^{-48000000+e}\).
Since \(B+e\le37500000\), the boundary comparison still
has over ten million bits of slack. Summing the classes
gives the same retained and prime totals. This preserves
the earlier total variation and recall inequalities.

Let \(\mathcal F\) contain the features of **all** 172
rows, plus any independent randomization. All information
about the actual inputs beyond these features must be
accounted for as replies in the models below. Put
\[
 \rho=1.24\cdot10^{-7},\quad \epsilon=2^{-46},\quad
 c_*=1.245\cdot10^{-7},\qquad R_*=8388518.
\]
Let \(p_{ij}\) be the conditional probability of a prime
at position \(j\) of row \(i\), zero when clipped, and
\(b_i=\sum_j(p_{ij}-\rho)_+\). Then
\[
                         \sum_i\mathbb E b_i\le\epsilon .     \tag{3}
\]
Indeed the proof of the [shortlist upper](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelvarygeometry.md)
bounds the **expected count** for any feature selection,
before using a union bound. Apply it to the selection
\(p_{ij}>\rho\), which is itself a function of the data.
This does not require calculating those probabilities.

For any feature-selected list of \(Z\) slots, write
\(z_i\) for its row counts. Conditional on \(\mathcal F\)
the underlying rows are still independent, since we
condition on each row's separate features and independent
coins. Within a row use the union bound \(\rho z_i+b_i\).
The resulting hit probability is at most
\[
 1-\prod_i(1-\rho z_i)+\sum_i b_i
          \le 1-\exp(-c_* Z)+\sum_i b_i.                    \tag{4}
\]
The product loses at most the sum of the positive
increments after capping probabilities at one. For the
last inequality use \(z_i\le53092\) and
\(-\log(1-x)\le x+x^2/(2(1-x))\).
Taking expectations and using concavity gives
\[
              \Pr(\text{hit})\le1-\exp(-c_*\mathbb E Z)
                                     +\epsilon.              \tag{5}
\]
Half odds require over **5,567,000** positions in
expectation for such a list.

### Arbitrary binary replies

Permit a decision tree to ask any binary questions
about the inputs, adaptively, and name one slot to be
tested or proved after its last reply. Grant free
computation of those replies. With at most \(q\) bits,
the list of all possible outputs at its leaves has
size at most \(2^q\) after fixing the features and
random coins. Apply (5) to this list. Even 22 bits
give success below **.407**. Thus at least 23 bits
are needed in this model. This extends the
[earlier capacity bound](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md) beyond
its restricted independent-group schedule. The
23-answer lower on the necessary budget matches
the existing conditional schedule in number of bits.
The cost of computing any of those bits remains open.
Extra candidate attempts or additional observations
outside \(\mathcal F\) change the information budget.

### Adaptive individual probes

Now let each inquiry return only a prime bit, or only
the ordinary final bit. Allow a last guess as one
additional probe. Count distinct queried positions,
as an already received answer can be cached. Before
a first positive, the path is the all-negative path
of length \(Z\le R_*\), fixed by \(\mathcal F\).
One can truncate an impossible path at exhaustion.
Call the actual number \(T\). A hit by the algorithm
requires a prime somewhere on that path or a false
ordinary mark anywhere. The latter event has probability
at most \(f=.000071\) by the [pool price](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md),
and \(f=0\) for a prime oracle. Let \(F\) be its
conditional probability. From (4),
\[
 \Pr(\text{success})\le
      \mathbb E(1-e^{-c_* Z})+\epsilon+f .
\]
For each prefix of length \(k<Z\), reaching the next
probe has conditional probability at least
\(e^{-c_* k}-\sum b_i-F\). Sum these geometric bounds
along the entire negative path to obtain
\[
 \mathbb E T\ge
 \frac{\Pr(\text{success})-\epsilon-f}{1-e^{-c_*}}
                  -R_*(\epsilon+f).
\]
Even allowing the full false debit, half odds require
**more than 4,014,000 expected individual probes**.
This allows arbitrary stopping and choice of the next
slot after each binary response. A more informative
failure response, for instance a new arithmetic feature,
needs a separate bound.

With the [reader allowance](quadratic_line_radius_strip_singular_grid_cmspinoddeiswheelearlypool.md)
of 15,612,801–17,612,443 T4 seconds after reserve,
setup, deterministic proof and replay, this leaves
less than 3.90–4.39 seconds per individual probe on
average before the other acquisition costs. The
inference and preprocessing in the lower bounds were
free. These are mathematical comparisons, with no
training, target labels, timed runs or new speed credit.
The next test is to combine the rows inside an
arithmetic expression that reads a parity directly.
