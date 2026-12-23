# Combining the distant rows of a direct jump

The [direct jump](grid_parallel_pelldiskstride.md) contains many terms
with exactly the same multiplier. The coefficients from these rows can
be added by XOR **before** applying a reverse step. A common block of
617,704 rows at \(h=m-3\) can use one recurrence per group. After 157
reverse steps, **every nonempty XOR of the surviving candidate marks
needs at least \(2^{130}\) distinct packed windows** in this approach.
Even at just 20 levels below \(m-3\), writing
one bit for each required group would take at least
\(273{,}137{,}002{,}245{,}948{,}702{,}720\) bits for the whole screened
list. This bound concerns explicit evaluation of the grouped formula.
Obtaining the needed sums implicitly remains open.

[Checks and counting arithmetic](grid_parallel_pelldiskstridefold.py) ·
[Binary basis](grid_parallel_pelldiskmix.md) ·
[Order bound](grid_parallel_pelldisklowrank.md#isolating-a-coefficient)

## The group recurrence

Use \(J=Z2^{q-2}\), \(s=q-2\), \(L=2^h\), \(d=m-3-h\) and
\(n=2^d\ell\), so the target integer is \(1+4J+8Ln\). Write
\(g(i)=i\mathbin{\rm XOR}(i\gg1)\) and let \(\nu(i)\) count the one
bits of \(g(i)\). Assume \(0<J<L/2\), \(2L\mid J^2\).
For \(1\le v<s,\ 0\le u<2^{v-1}\), define
\[
 I=J-2^v+u,\qquad A=J-J^2/L-2^v-u+2T,\qquad
 X_h(v,u,T)=[t^{(A-\nu(I))/2}]C^{(h)}_{g(I)}(t).
\]
Negative degrees give zero. The degree is integral since
\(\nu(I)\equiv I\pmod 2\). The strict order bound requires
\[
 LA-I(L-1-I)=2L(T-u)-(2^{v+1}-2u-1)J
                    +(2^v-u)(2^v-u-1)>0.                    \tag{1}
\]
In particular \(T>u\) is necessary.

Let \(U_{uw}\) be one if \(g(u)\) and \(g(w)\) agree on the zero
bits of w and zero otherwise. For any nonempty set V of admissible
v, put \(Y_{h,V}(u,T)=\bigoplus_{v\in V}X_h(v,u,T)\). Set
\(T'=2T-u\). If \(u<T\) and \(T'\le 2^{\min V-1}\), then
\[
 \boxed{Y_{h,V}(u,T)=
         \bigoplus_{u\le w<T'} U_{uw}Y_{h-1,V}(w,T').}       \tag{2}
\]

Indeed \(I<L/2\) so the reverse step uses predecessors \(i\ge I\).
Write \(i=J-2^v+w\). The binary weight rule gives
\(2A-i=J-J^2/(L/2)-2^v-w+2T'\). At \(w=T'\), (1) at level
\(h-1\) is negative because \(0<2^v-w<J\). Its left side decreases
as i increases up to \(L/2-1\), excluding all later predecessors.
For \(w<T'\), both i and I have the same high bits and their bit
\(v-1\) is zero. Their Gray test thus reduces to \(U_{uw}\). This
proves (2) for each v and hence for the group.

## Invariance of the contribution

Define \(D_u=g(u)-(u+\nu(u))/2\). The binary half-power formulas
give \(D_u=2a-\operatorname{popcount}(a)\) with
\(a=g(u)\mathbin{\rm AND}(\mathbin{\rm NOT}u)\le u/2\). Thus
\(0\le D_u\le u\). Use the normalized series
\[
 H_u(t)=t^{-(u+\nu(u))/2}\mathcal B_{g(u)}(t),\qquad
 \operatorname{ord}_t H_u=D_u.
\]
Here \(\mathcal B\) denotes the ordinary basis product before the
substitution \(t=\Delta(z)\). The distant rows in the direct jump
have \(r=2^v-1-u\), with \(g(r)=2^{v-1}+g(u)\). Their common
multiplier in these coordinates is \(t^T H_u(t)\), of order
\(\tau=T+D_u\). In the direct jump's notation each scalar group
\(Y_{h,V}(u,T)\) gives the bit at \(\tau\) of a packed window with
mask \(g(u)\), restricted here to the chosen heights V.
The [half-power identity](grid_parallel_pelldiskmix.md#half-powers-and-gray-indices)
for \(\mathcal B_{g(w)}\), divided by \(t^{(w+\nu(w))/4}\) and
squared, gives
\[
                  H_w=\sum_{u\le w}U_{uw}\, t^u H_u^2.          \tag{3}
\]
For \(b\le 2^{\min V-1}\) write
\[
 F_{h,V,b}=\sum_{0\le u<T\le b}Y_{h,V}(u,T)t^T H_u.
\]
Let \(\Lambda_0\) take the coefficients at even powers and halve
their indices. Whenever \(2n\le 2^{\min V-1}\), one has
\[
 F_{h,V,n}\equiv\Lambda_0 F_{h-1,V,2n}\pmod {t^{n+1}}.
\]
To prove this, expand the right side using (3). Each surviving
summand has \(u\le w<T'\) and \(T'+u=2T\le2n\). This gives
\(u<T\). The coefficient multiplying \(t^T H_u\) is precisely (2).
The same identity holds after substituting \(\Delta(z)\), as all
powers in \(\Delta(z)^i\) have parity i.

Consequently an entire fixed block can be propagated through
successive levels while the inequalities hold. When n doubles and
the smallest permitted v increases by one, the row at that boundary
needs separate evaluation. The identity preserves all other members
of the block. It does not supply their initial XORs for free.

## How many different groups remain

Here \(Z<2^{1479417}\), so \(L/J>2^{617734-d}\). For
\(0\le d\le617703\) use the common block
\(V=\{d+31,\ldots,617734\}\), for which \(n<2^{\min V-1}\).
For each label choose \(T=n-D_u\). The kernel \(t^T H_u\) has
leading coefficient one at n, which remains true after substitution.
The subtracted term in (1) is less than \(2L\cdot2^d\).
All inputs in the group therefore pass the order test whenever
\(n-D_u-u\ge 2^d\).

* At \(d=0\) all \(0\le u<\lceil\ell/2\rceil\) suffice.
* At \(d\ge1\) all \(0\le u<2^{d-1}(\ell-1)\) suffice.

For fixed J, the row determines v and u uniquely since \(J-I=2^v-u\)
lies in \((2^{v-1},2^v]\). The degree then determines T. For the
terms counted here, \(T+D_u=n\) determines the label. All the
selected groups have disjoint input coordinates. An input coordinate
can still have value zero in the particular table.

For a nonempty XOR of the surviving labels, take its largest n.
By the [leading-term argument](grid_parallel_pelldiskreversebound.md#exact-row-test)
the scalar groups at \(\tau=n\) survive, since they contribute zero
to all smaller indices. The first four labels have divisors 13, 19,
120907 and 11 respectively. Hence \(n\ge61\cdot2^d\). Every
\(0\le u<2^{d+5}\) then works, since
\[
 u+D_u=g(u)+(u-\nu(u))/2<48\cdot2^d.
\]
These u give distinct masks \(g(u)\), even when the scalar groups
are packed together by mask. At \(d=125\) this proves the window
bound after \(m+29-h=157\) reverse steps.

The [trial sieve](grid_parallel_pelldisk.md) retained \(C=8{,}334{,}407\)
labels of the form \(\ell=1+15j\). Replacing the survivors by the
first C such labels can only reduce this count. At \(d=0\) the
sum of \(\lceil\ell/2\rceil\) is at least 260,483,750,152,963 scalar groups,
corresponding to at least 160,901,854,404,485,856,952 individual
input coordinates. At \(d\ge1\) the group count is at least
\(15\cdot2^{d-2}C(C-1)\). Even at \(d=20\), storing one bit per
group already requires over 34 decimal exabytes. An implicit sum
or further use of arithmetic information could avoid enumerating
these groups. This count gives no lower bound for such methods.

## Reduced replay

At depths 8 through 13 the forward tables and (2) agreed on 19,710
coefficient readings, including 1,613 set bits. Of 8,808 groups,
1,211 had nonzero XOR. The replay used odd multiples J of \(2^s\)
below \(L/2\), with \(\lceil(h+1)/2\rceil\le s\le h-2\).
It tested \(T\le\min(16,2^{s-2})\) and took every v allowed by (2).
The multiplier products satisfied (3) for all \(0\le w<32\)
through degree 32. Comparing 405 prefixes both before and after
substituting \(\Delta\) verified 2,706 positive coefficient positions,
including 260 set bits after substitution.

~~~sh
rtk proxy nice -n 19 env OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 uv run --offline --no-project --with gmpy2==2.3.2 --with python-flint==0.9.0 --with numpy==2.5.5 --python 3.12 python -B -u grid_parallel_pelldiskstridefold.py
~~~
