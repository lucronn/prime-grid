# Literal three across the last mixed steps of a generalized Fermat test

## Protocol · December 21, 2026

The [mixed-checkpoint model](gfn_mixed_checkpoint.md)
uses the base \(3^{(p-1)/(N-1)}\) at comparison primes.
Try to keep **three itself**, the actual low bits of
the odd exponent, the same multiply-by-three steps,
the complete two-part and the designated odd projection.
This matters because the [fixed-prime approach](gfn_prefix_relation.md)
permits the incoming value to vary independently of
the earlier powers. A usable early check on the
ordinary chain could save the remaining squares
without the [split premium](gfn_cm_base_three.md).

* Put \(p=1+FWH,\ F=2^f,\ W,H\) odd, \(3\) a
  nonsquare, \(n=2^J,\ h=H\bmod n,\ X=3^{\lfloor H/n\rfloor}\).
  Use a primitive rotation R of order A, a power
  of two dividing F. Predict no extra constraints
  on the signs of \(1-R^\ell 3^c X^b\) when
  \(0<b\le B_*,\ n\nmid b,\ |nc-hb|\le M_*\),
  \(2AB_*M_*<Fn,\ WM_*\le F/2\), with fewer than
  \(F/A\) distinct observations. Keep formal polynomial
  identities. Allow unrestricted products and adaptive
  queries within these limits. State precisely which
  data remain fixed and what is still different at
  the comparison primes. Seek a bound for simultaneous
  pairs of states spanning \(f-512\) steps on the
  physical shift-four inputs.
* Test the proposed odd-valuation witness for every
  odd \(d\le U/2\) at \(U=4,8,\ldots,256\) in powers
  of two. Use exact cyclotomic recurrences, square-root
  bounds and valuations, with independent small controls
  from the prime-researcher. Check the leaf argument
  by explicit exponent sets on a smaller panel. Verify
  the slope bound, formal rank and the effect of dropping
  the bound, including a nonformal collision. No
  target-sized powers.
* At \(F=4096,\ A=4,\ H=3+16i,\ 0\le i<500000\),
  take \(W=1,5\). At proven primes \(p=1+FWH\)
  with \(p=2\bmod3\), write \(Y=3^H,\ R=Y^{WF/A}\).
  Group by W and \(w=\operatorname{ord}(Y)/F\).
  Condition on both \(1-Y,1-RY\) having positive
  sign. Require all 64 words of the six signs at
  \[
       1-X,\quad 1+X,\quad 1-3X,\quad 1-3X^2,
       \quad 1-RX^3,\quad 1-R\,3^6X^{15},
       \qquad X=3^{\lfloor H/8\rfloor}.
  \]
  Stop each group at coverage. Check the identity
  for \(1-X^2\) and verify the states by direct
  powers. Keep zero rows separate. A failure needs
  analysis, never an automatic prime exclusion.
* Also check literal \(N=(16d)^E+1\), \(A=2E\),
  \(R=16d,\ W=d,\ H=d^{E-1}\), on all squarefree
  \(d=11\bmod48\) in [570001,2000001) at E=8
  and [2000001,5000001) at E=16. Here \(H=3\bmod16\).
  Require the same 64 words on primes in each panel
  without conditioning on the two pure signs. Prove
  each first occurrence by FLINT and full predecessor
  witnesses. Stop on coverage. On the first 32
  Euler-failing composite survivors of trial division
  through 65,535 in each arm check the same formal
  identities. These are support checks only. Grant
  no saving, predictive estimate or physical exclusion
  from the reduced panels.

### Follow-up for projected states anywhere in the odd exponent

The six-sign panels all had full support. A norm
argument for the W-th powers of individual states
can avoid the upper bound on distance to the end.
Put \(Z_j=3^{W\lfloor H/2^j\rfloor},\ j\ge1\).
Try all signs of \(1-R^\ell 3^k Z_j\) for
\(|k|\le2^{32}\) and any window of unread lengths
of span at most \(f-396\), wherever it starts.
Retain the actual odd phase and the same comparison
restrictions. Try to prove that only ordinary
binomial identities survive. Any result concerns
the literal multiplier and the specified bits, with
the large-prime equality still outside this model.

* To obtain an odd valuation when the shift exponent
  is arbitrarily large, start with a prime q of
  order F for three that is 2 modulo 3 and occurs
  oddly. If q divides the shift exponent, use the
  quotient \((X^q+1)/(X+1)\) at \(X=3^{Fd/2}\)
  to force a larger prime with the same properties
  and new odd order part dividing the shift. Check
  the quotient and lifting identities at F=4,8,16.
  Check the strengthened primitive version with
  F=4 on the first two levels. Test the final
  valuation repeatedly at multiples of the starting
  prime, including a second power. No large prime
  divisor search.
* At \(F=256,\ A=4,\ n=2^{10}\) enumerate the
  projected phase sets on windows of span up to
  three with W=1,5, shifts −1 through 1 and all
  rotations. Check the predicted separation for
  each odd h modulo n and verify a collision when
  the span is increased past the sufficient range.
  Exercise exact and nonexact state duplications.
  No new primality panels or parameter fitting.

### Stronger direct norm test before evaluating the follow-up

A prime-researcher pointed out that taking the norm
at \(3^{|a|}\) for odd a absorbs the whole exponent
including any factors shared with the witnessing
prime. This may cover arbitrary odd phases and
unprojected states too. Keep the planned quotient
and projection controls above. Also test the direct
argument for \(U=4,\ldots,128\) in powers of two,
odd \(d\le U/2\), \(a=1,3,5,9,15\), and the lift
with \(U=4,\ a=5,25\). On the original 336-term
panels verify the decomposition by primitive slope
and the full odd support of the normalized roots.
Check separation on late and arbitrarily early
windows using the actual determinant bound instead
of enumerating enormous fields. Try to replace
\(WM_*\) in the norm gate by
\(W\min(B_*,M_*)\), preserving all other hypotheses.
The physical aim is **any** mixed window of span
\(f-372\) at the original states, or \(f-800\)
even with different small powers used on both
states. Use the definite bounds \(W<2^{369}\),
\(|k|\le2^{32}\). Treat the formulas as conditions
in a prime comparison, with no cost credit.

### Higher symbols after the sign replay

The direct norm proof appears to give every dyadic
power symbol through F by using a cyclotomic twist in
the valuation test. On exactly the same comparison
progressions try to cover all 64 pairs of eighth
symbols at \(1-X,1+X\), and all 64 triples of
fourth symbols at \(1-X,1-3X,1-RX^3\). Read indices
in the orientation \(Y^{WF/r}\) for order r.
Recheck the product relation at \(1-X^2\) on both
orders and the low bits against the earlier signs.
Keep the first indices and digests of quadratic
coverage separately. Continue strata through all
three targets or the original cap. Also test which
of the earlier formal relations are genuine integer
multiplicity relations at order F.

## Result on the ordinary power

On the [physical list](gfn_shift_four.md), write
\[
 N=1+B^L=1+FWH,\quad L=2^{23},\quad B=2^s d,\quad
 F=2^f,\quad f=sL,\quad H=d^L/W,\quad A=2^{24}.
\]
Here \(4\le s\le10\), W is the odd divisor used in
the [order proof](gfn_order_remainders.md), \(W<2^{369}\)
and \(3\nmid B\). At a prime, three is a nonsquare
and B is a primitive A-th root. The states
\[
                    x_j=3^{\lfloor H/2^j\rfloor}
\]
use j positive for unread bits of H, zero for the
last mixed state and negative for the ordinary
square suffix. All powers in a field are reduced
there. The final long exponent is \(2^{f-1}H\).

Take any window of **span at most \(f-372\)**
along this chain, measured by the difference of the
largest and smallest j. At least one index must be
positive. Consider all signs of
\[
        1-R^\ell 3^k x_i^{\epsilon} x_j^{\epsilon'},
        \qquad |k|\le2^{32},\qquad
        \epsilon,\epsilon'\in\{-1,1\},
\]
with distinct states and at least one mixed input
of positive index. Also allow a single such input.
R plays the role of B. Include every rotation.
With span **\(f-800\)** the two powers can even
have independently chosen odd absolute values below
\(2^{369}\), including W and every retained side
projection. Products, ratios, sums and differences
of states reduce to this form and monomial factors.

In the comparison below, these observations admit
**exactly the relations already true as polynomial
power identities** with the entering state treated
as a variable. This holds simultaneously for every
dyadic symbol through order F. In particular the
quadratic identities on units continue to hold as
Jacobi signs at composites. The result permits any
decision about the whole vector or any adaptive
subcollection. The span at ordinary powers is
33,554,060 steps at shift four and 83,885,708 at
shift ten. A window can start arbitrarily far from
the end. Even at the unprojected bound it can
straddle the mixed-to-plain transition.

### Comparison data

Use primes \(p=1+FW H'\), fixing \(H'\equiv H\bmod
2^{J+1}\), where J is the largest positive unread
length. Use \(n=2^J,\ h=H\bmod n\). The appended
bits, powers of three in each update, incoming parity
and number of intervening steps are literal. Also fix
the order and orientation of \(3^{H'}\), the reduction
of a specified \(FW\)-th root. Take R a specified
primitive A-th root. We may prescribe the full
F-th symbols of all monomials in the states, rotations
and three by also fixing \(H'\bmod nF\). For example
\(\chi_F(3)=(3^{H'})^W\) and the exponent on three in
the entry is then fixed modulo F. Grant all F-th
symbols of nonzero pure differences of roots of unity
of order dividing FW, and any compatible finite
abelian data over \(K=\mathbb Q(\mu_A)\), including
the [marked symbols](gfn_rational_axis.md).

The comparison varies \(H'\) **above the prescribed
bits**. At the target prime \(H'=H,\ R=B\). At other
primes R is a rotation, while the integer B need not
have that order. The equality \(p=1+B^L\) and the
actual leading prefix can impose extra conditions.
For instance if just the leading one has been read
at the target, the incoming state there is three.
The comparison can have a different incoming value.
There is no lower bound here on frequencies at
generalized Fermat primes. Full support in the
comparison answers what follows from the specified
data alone.

## General theorem and proof

Let \(4\le A<F\) be powers of two, \(W<F\) odd
and prime to three, \(J\ge1\) and h odd between
1 and \(n-1\). Choose a compatible Frobenius as
specified below. In
\[
                P_i(X)=1-R^{\ell_i}3^{c_i}X^{b_i}
\]
allow arbitrary integer coefficients in the exponents
with
\[
 0<b_i\le B_*,\quad n\nmid b_i,\quad
 0<|m_i|=|nc_i-hb_i|\le M_* .
\]
Write \(v_2\) for the two-adic valuation. Assume
\[
  2AB_*M_*<Fn,\qquad W\min(B_*,M_*)\le F/2,\qquad
  \sum_i 2^{v_2(b_i)}<Fn/A .
\]
The last inequality holds in particular for fewer
than \(F/A\) observations. Then for \(X=3^{\lfloor
H'/n\rfloor}\) all joint assignments of
\(\chi_F(P_i(X))=P_i(X)^{(p-1)/F}\) in \(\mu_F\)
occur at infinitely many marked comparison primes
subject only to the product constraints
\[
 \prod_i \chi_F(P_i(X))^{e_i}=1
 \quad\text{whenever}\quad
 \prod_i P_i(X)^{e_i}\in K[X]^F ,
 \qquad 0\le e_i<F.
\]
Here \(K[X]^F\) denotes exact F-th powers, and
zeros of the observations are excluded. The same
proof with any power of two dividing F in place of
the symbol order gives the corresponding lower-order
statement. F in the prime progression stays fixed.

### The literal incoming value

Let G be a finite Galois extension of K containing
\(\mu_{12},\mu_{FWn}\), \(D=3^{1/(FWn)}\), and
the roots of unity used in the slope proof below.
Choose it unramified at every rational prime \(q>F\).
All generators just listed satisfy
the condition. Further Galois extensions with the
same restriction can be included. In particular
one can adjoin roots of the pure binomials since
\(1-\xi\) for \(1\ne\xi\in\mu_{FW}\) has no prime
support outside FW. Include the roots of unity
needed for the additional congruences. Let E be any
finite abelian extension of K.

Fix an automorphism \(\sigma\) of EG over K whose
action on \(\mu_{FWn}\) is exponent \(1+FWh\)
and for which
\[
        \sigma(D)/D=\gamma,\qquad
        \operatorname{ord}(\gamma)=Fnw,\quad w\mid W.
\]
Use compatible choices only. For example take the
Frobenius at an unramified target prime, for which
\(\gamma^n\) reduces to \(3^H\) of two-part F by
Euler's criterion. Fixing \(\sigma\) includes fixing
the auxiliary data on E and G. At a degree-one prime
of K with this Frobenius upstairs, put \(T=D^{FW}\)
and \(\alpha=\gamma/T^h\). Then \(\sigma(\alpha)=\alpha\)
since \(\sigma(T)/T=\gamma^{FW}\). Reduction gives
\[
          \alpha=D^{p-1-FWh}
                =3^{(H'-h)/n}\pmod{\mathfrak p}.
\]
This uses literal three at every step. The verification
of the symbol claims reduces to showing that no
nonformal product of \(P_i(\alpha)\) is an F-th
power in EG.

### An odd valuation with an unrestricted odd exponent

For \(U\ge4\) a power of two, odd \(1\le d\le U/2\)
and any nonzero odd a, there exists a rational prime
\(q>U\) such that
\[
 \operatorname{ord}_q(3^{|a|})=Ud,\qquad
 v_q(\Phi_{Ud}(3^{|a|}))\ \text{is odd}.
\]
For \(d=1\) the odd part of \(3^{|a|U/2}+1\) is
2 modulo three and thus nonsquare. For \(d>1\)
put \(r=\operatorname{rad}(d)\),
\(x=3^{|a|Ud/(2r)}\), \(P=\Phi_{2r}\) of degree
\(2k=\varphi(r)\). The desired integer is
\(P(x)=x^{2k}P(1/x)\). It is odd since
\(\Phi_{Ud}(1)=1\).

Expand the branch \(\sqrt{P(z)}=\sum_j c_j z^j\)
with \(c_0=1\). The linear coefficient of P is ±1.
In the binomial expansion of \(\sqrt{1+(P-1)}\)
the term of index j contributing to \(c_j\) has
exact denominator \(2^{j+v_2(j!)}\). Indeed
\(\binom{1/2}{j}\) has odd numerator before dividing
by \(2^j j!\) and its odd denominators cancel by
the Catalan formula. All earlier indices have
strictly smaller powers of two in their denominators.
Thus \(\sum_{j\le k}c_jx^{k-j}\) has the denominator
of \(c_k\) and is at least \(2^{-(2k-1)}\) from
an integer. All roots of P have modulus one.
Cauchy's bound as the radius tends to one gives
\(|c_j|\le2^k\). The discarded tail is at most
\(2^k/(x-1)<2^{-(2k-1)}\), since \(k<U/4\)
and \(3^{U/2}>2^{3U/4}\). This proves nonsquareness.

Any odd q dividing this cyclotomic value sees
\((3^{|a|})^{Ud/2}=-1\), hence \(U\mid q-1\).
Thus \(q>U\ge d\), and reduction of the cyclotomic
polynomial is separable with roots of exact order
Ud. This proves the assertion. The exponent a is
inside the norm, so even a multiple of q is allowed.
No such large q has to be computed.

### Separating one slope

Group terms by the reduced rational slope
\(u/v=c_i/b_i,\ v>0\). Write \(b_i=v s_i,\ c_i=u s_i\),
\(m_0=nu-hv\). On the slope the observed values are
\[
       1-R^{\ell_i} V^{s_i},\qquad
       V=\gamma^v T^{m_0}.
\]
In a product with exponents \(e_i\) failing the formal
condition, at least one slope polynomial has a root
\(\rho\) of multiplicity not divisible by F. Otherwise
each slope is an F-th power, hence so is their product
after the substitution \(V=3^u X^v\). A polynomial
with constant term one and all multiplicities divisible
by F has a unique F-th root with constant one, so
that root is defined over its coefficient field.

Write \(t=v_2(v)<J,\ N_0=n/2^t,\ a=m_0/2^t\) odd.
The order of \(\rho\) divides \(A s_i\) for some i.
As \(s_i\) divides both \(b_i\) and \(|m_i|\),
all required roots of unity for the slope polynomials
have prime factors at most F. Also \(v_2(s_i)<J-t\).
It follows that
\[
          \delta=\rho/\gamma^v,\qquad
          \operatorname{ord}(\delta)=F N_0 d,
          \qquad d\mid w\operatorname{oddpart}(s_i),
          \quad d\le F/2 .
\]
Indeed the two-part of \(\gamma^v\) strictly exceeds
that of \(\rho\). Apply the lemma at \(U=F\) to
this d and a. Choose a prime over q in the required
cyclotomic field such that
\(\delta^{N_0}=3^a\) in the residue field. Both
sides are primitive of order Fd and all orientations
are conjugate. Arrange also
\(\delta^{N_0/2}=(\sqrt3)^a\) by changing the
embedding if necessary. The automorphism of exponent
\(1+Fd\,z\), z an odd multiple of all odd primes
of the conductor, fixes \(\mu_{12}\) and
\(\delta^{N_0}\) while flipping \(\delta^{N_0/2}\).

Over this cyclotomic field the polynomial
\(Y^{n/2}-\sqrt3\) is irreducible. Indeed the
conjugates of T differ by a subgroup of \(\mu_n\),
so if its degree were smaller than \(n/2\), the
field would contain \(3^{1/4}\), impossible in
an abelian extension of the rationals. Hence
\(Y=T^{2^t}\) can attain any of the \(N_0/2\)
reductions with \(Y^{N_0/2}=\sqrt3\).
Raising those choices to the odd exponent a is
bijective onto the corresponding choices above
\((\sqrt3)^a\). Choose the extension with
\(Y^a=\delta\) modulo the prime and extend to G.
All these reductions are separable at q.

At the resulting prime \(\mathfrak q\) of G the
valuation of \(V-\rho\) equals the valuation of
\(3^a-\delta^{N_0}\), since the \(N_0\) distinct
rotations of \(\delta\) stay distinct. It is odd
by the norm lemma, separability of the Fd-th roots
and absence of ramification at q. Negative a only
inverts a unit. All other slope roots on this same
slope stay distinct.

If terms i and j vanish at this prime, eliminating T
gives
\[
       \gamma^{b_i m_j-b_j m_i}\in\mu_A
              \pmod{\mathfrak q}.
\]
The order retains the full Fn part. The determinant
has magnitude at most \(2B_* M_*<Fn/A\), so vanishes.
Consequently only the chosen slope can contribute.
The valuation of the product at \(\mathfrak q\)
is its formal multiplicity at \(\rho\) times an odd
integer. In particular it is nonzero modulo F.

### Moving the prime and testing a claimed power

In the cyclotomic field containing all the roots just
used, take any of the \(Fn/A\) actions on \(\mu_{Fn}\)
with exponent \(z=1\bmod A\). Extend by the identity
on the odd conductor part using CRT. This fixes
\(\sqrt3\), and therefore extends fixing T by the
irreducibility just proved. Extend further to an
automorphism \(\tau\) of EG over K. At the original
prime \(\mathfrak q\), for a fixed i the condition
\(\tau(P_i(\alpha))=0\bmod\mathfrak q\) now prescribes
the value of the two-part of \(\gamma^{z b_i}\).
The other factors are fixed. This rules out at most
\(2^{v_2(b_i)}\) choices of z. By the weight inequality,
some \(\tau\) makes **every** term a unit there.

Suppose \(P=\prod_i P_i(\alpha)^{e_i}=\beta^F\)
in EG. Let \(\tau\) act by exponent z on \(\mu_F\).
The subgroup \(\operatorname{Gal}(EG/G)\) is central
over K, since G is Galois over K and E is abelian
over K. Each member sends \(\beta\) to \(\xi\beta\)
for some \(\xi\in\mu_F\), hence fixes
\(\tau(\beta)/\beta^z\). This quotient belongs to
G. It follows that
\[
            v_{\mathfrak q}(\tau P)
               -z v_{\mathfrak q}(P)=0\bmod F .
\]
The first valuation is zero, the second is nonzero
modulo F, and z is odd. This contradiction proves
that only formal F-th powers survive in EG.

### Realizing the observations

The fixed automorphism \(\sigma\) fixes all
\(P_i(\alpha)\) and \(\mu_F\). On adjoining their
F-th roots, any lift of \(\sigma\) gives a vector
of root multipliers. Kummer duality gives all its
twists by characters of the generated subgroup of
\((EG)^*/(EG)^{*F}\). The preceding argument identifies
its full relation module. Each normalized formal
root belongs to \(K[X]\) and its evaluation is fixed
by \(\sigma\). Hence the starting vector already has
product one on every relation, and every compatible
vector is attained. Extend the selected lift to the
normal closure over K and apply Chebotarev there.
Choose primes upstairs with the specified Frobenius
within the conjugacy class. Degree-one primes of K
suffice since higher degrees have density zero.
Discard the finite set of zeros and ramified primes.
The multiplier at each surviving prime is exactly
\(P_i(\alpha)^{(p-1)/F}\) by reduction.

For ordinary Jacobi signs at a composite N, the
polynomial square relations still hold on units.
Their normalized square roots have coefficients
integral away from three, since reversing the
constant-one polynomial makes it monic over
\(\mathcal O_K[1/3]\), which is integrally closed.
Use the evaluation \(R\mapsto B\bmod N\) and the
actual entry X. This conclusion needs no definition
of an F-th power residue symbol at composite N.

## Physical window calculation

Take a window with largest unread index J, smallest
index \(J-\Delta\), and let \(h_j=H\bmod2^j\)
for \(j>0\), zero otherwise. Using \(H'\) in the
comparison with the same h gives the identities
\[
 x_j=X^{2^{J-j}}3^{(h-h_j)/2^j},\qquad
 X=3^{\lfloor H'/2^J\rfloor}.
\]
Each exponent on three here is integral also for
nonpositive j. An observation on one or two states
has exponents
\[
 b=\sum_i a_i 2^{J-i},\qquad
 c=k+\sum_i a_i(h-h_i)/2^i,\qquad
 nc-hb=nk-\sum_i a_i 2^{J-i}h_i ,
\]
with one or two odd nonzero \(a_i\) of magnitude at
most P. Distinct indices give \(v_2(b)=J-\max i<J\).
If b is negative, invert the monomial and extract
the known scalar and its sign. Thus
\[
       B_*=2P\,2^\Delta,\qquad
       M_*=n(2^{32}+2P).
\]
The large exponent from plain squarings cancels out
of the second bound. For \(P=1,\ \Delta\le f-372\)
and for \(P=2^{369},\ \Delta\le f-800\), substitution
gives both \(W B_*\le F/2\) and the strict determinant
bound. There are fewer than \(2^{27}\) positions in
either window. Even charging all pairs, both signs,
all allowed powers, all literal shifts and every
rotation gives fewer than
\(4A(2^{27})^2 P^2(2^{33}+1)<F/A\) observations,
since \(f\ge 33,554,432\). The estimate includes
singletons by using the unused diagonal. Thus any
subset, even the whole stated family, meets the
weight test. The simpler condition \(WM_*\le F/2\)
also covers all pairs at \(J+\max(0,\Delta-J)
\le f-512\) with P=1. This explains the original
tail calculation.

For just one projected state \(Z_j=x_j^W\) per
observation a sharper determinant works. The
normalized exponents are \(b_j=W2^{J-j}\) and
\(m_j=2^{J-j}(2^j k-W h_j)\). Eliminating T at a
common zero gives, on cancelling the common powers
of two and the odd W in the dyadic part,
\[
 2^i k_i-W h_i=2^j k_j-W h_j
                  \pmod{F2^{\min(i,j)}/A}.
\]
At span at most \(f-396\), both sides differ by
less than that modulus. Equal integers give the
same slope. Also \(s_i\) in the slope proof divides
\(W2^{J-i}\), so the odd part of the root order d
divides W, by taking the lcm of the two odd orders.
The norm and weight gates therefore still hold.
The same argument covers individual projected signs
even at an early position with hundreds of millions
of unread bits.

### Alternative odd valuation for the projected case

There is an elementary way to avoid the large
shift exponent for a pure dyadic phase alone. For
any positive odd M, find existentially a prime q
at which three has order \(Fd,\ d\mid M\), q does
not divide M, and three has odd valuation in the
sense \(v_q(3^{Fd}-1)\) odd. At d=1 choose an
odd-valuation q congruent to 2 modulo 3 from the
odd part of \(3^{F/2}+1\). If q divides M put
\(x=3^{Fd/2}\). Then
\[
       (x^q+1)/(x+1)=1\bmod3,\qquad
       v_q((x^q+1)/(x+1))=1
\]
by the odd-prime lifting lemma. The quotient is
odd, so removing q supplies another odd-valuation
prime \(q'=2\bmod3\). It cannot divide \(x+1\)
since the quotient at −1 reduces to q. The new
order is \(Fd'\) with \(d'\mid dq,\ q\mid d'\),
so \(q'>q,\ d'\mid M\) since \(q>Fd\).
The odd valuation carries to the new order since
\(q'\nmid dq\). Iterate at most once per different
prime divisor of M. The direct norm argument above
also covers arbitrary allowed odd phases.

## Replays, limitations and cost

The [arithmetic and sign replay](gfn_literal_tail.py)
checked 127 base norms and another 252 with odd
exponents 3, 5, 9 and 15. The exact denominator
and integer-part tests covered 3,788 coefficients.
An independent proof and implementation checked
63 base norms including 473 coefficients. At
\(F=4,\ a=5,25\) the valuation at five in the
power-plus-one norm is two and three respectively.
The auxiliary quotient checks passed at 5, 41 and
17, with two primitive updates starting at 5 and
six exit controls at 1,181. In the projected window
test 16,128 pairs had the same normalized exponent
and 235,776 were separated. At \(h=129,\ F=256\),
indices 1 and 8 with W=1 and zero shifts have the
same phase modulo 128 but different exponents.

At \(F=4096,\ A=4,\ n=8,\ h=3\) the 336 terms used
\(1\le b\le15,\ 8\nmid b,\ -2\le c\le8,\ |8c-3b|\le24\)
and all rotations. For both \(w=1,5\) the formal
polynomial rank, direct radical rank and combined
rank over the binary field were all 300. The three
representations used 2,256 formal roots, 3,416
radical roots and 464 roots after grouping by slope.
Odd orders in the direct norm proof were 1,3,5,7
and 1,3,5,15,35 respectively. All 36 dependencies
came from exact difference-of-squares identities.
The parent in each split has larger b than its two
children, so they eliminate integrally. The remaining
binary-independent columns stay independent modulo
every power of two by successive division. Thus the
same 36 splits generate the relation module at F.

Outside the bound take \(F=16,\ A=4,\ n=2,\ h=1\),
\(w=1,\ R=\gamma^8\). Then \(1-3X\) and
\(1-R^{-1}3^5 X^9\) have disjoint formal roots
but agree at the prescribed entry because
\(X^8=R/3^4\). A relation here uses the orientation
near the endpoint.

### Prime panels

Every comparison stratum met all three 64-word
targets. The first two count columns end at quadratic
coverage, the next two at joint completion of the
three separate support tests. The checks did not
require a full Cartesian product between panels.

| W | w | Last i for signs | Regular | Last i overall | Regular overall |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 28,318 | 349 | 28,318 | 349 |
| 5 | 1 | 86,705 | 245 | 124,034 | 337 |
| 5 | 5 | 24,320 | 289 | 30,914 | 348 |

The literal GFN panels at E=8 and 16 reached all
64 sign vectors after **276 and 180 proved primes**
at d=1,057,979 and 2,380,667. All 64 composite
controls obeyed the polynomial relations. No zeros
occurred. The first occurrence of each word was
checked by Euler signs, deterministic FLINT primality
and the full predecessor certificate. A second
implementation used square divisibility for d and
literal powers of three, including \(Y^2/X\) for
the final observation. It reproduced both terminal
d values and both digests and certified the 128
first occurrences independently.

SHA-256 over the first appearance of each six-bit
word, packing its negative signs low bit first.
For comparison rows record ASCII p, w and word
in i order, for literal rows d and word, with
single spaces and LF.

~~~text
W=1   d36a61448750d4c7973a2f31aef178524ad44d5cbef0262d2248e519304499b4
W=5   f7942e6097908741da0c5d61e59c9c2e1d69c4622563918f624ae5b4b0a8d860
E=8   849a57202e4780f84a12530d9fe1100a1c36b293a2f8f00f5dfa7091c7278fdb
E=16  cd5babc505ff2e660410f5e00c40c9b8cb21d4f704483cc36189c9b17c0e4d4b
~~~

~~~sh
rtk proxy /usr/bin/time -l nice -n 19 env OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u gfn_literal_tail.py
~~~

The final one-thread M4 run took 1.34 CPU / 1.47
wall seconds with 49,250,304 bytes peak RSS. All
three runs took 3.94 CPU / 4.32 wall, same peak.
Independent norm checks took .03 CPU / .06 wall
seconds, peak RSS 16,187,392. Independent prime
panels took .90 CPU / 1.05 wall, peak RSS 41,074,688.
No device, cloud or target power in this study.
The argument grants free symbols and projections
and still gives no new exact exclusion from those
data. The [pooled budget](gfn_sign_pairs.md#pooling-proof)
retains every initial job, retry, proof, replay and
screening charge. A new exact checkpoint would need
information beyond these relations, for instance
the exact equality \(p=1+B^L\) linking the rotation
to the integer B.
