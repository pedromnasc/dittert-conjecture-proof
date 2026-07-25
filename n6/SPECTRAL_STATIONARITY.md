# Spectral stationarity obstruction on the `n=6` hard face

This note records a necessary condition for every non-doubly-stochastic
stationary counterexample to Dittert's conjecture. It is independent of the
floating-point certificate searches in this directory.

## Stationarity identities

Let $A=(a_{ij})$ be a nonnegative $n\times n$ matrix whose entries sum to $n$.
Write

\[
r_i=\sum_j a_{ij},\qquad c_j=\sum_i a_{ij},\qquad
R=\prod_i r_i,\quad C=\prod_jc_j,\quad P=\operatorname{per}A,
\]

and $\Phi=R+C-P$. Suppose $A$ is stationary relative to its positive support
under the fixed-entry-sum constraint. Euler's identity then makes the
Lagrange multiplier equal to $\Phi$, so for every positive entry,

\[
\frac{R}{r_i}+\frac{C}{c_j}-P_{ij}=\Phi,
\]

where $P_{ij}=\operatorname{per}A(i\mid j)$.

Define

\[
v_i=\frac{r_i-1}{r_i},\qquad u_j=\frac{c_j-1}{c_j},\qquad
M=D_r^{-1}A,\qquad L=D_c^{-1}A^{\mathsf T}.
\]

Then

\[
(R-P)v=-C Mu,\qquad (C-P)u=-R Lv.                 \tag{1}
\]

To prove the first identity, multiply the support-stationarity equation by
$a_{ij}$ and sum over $j$. Expansion of the permanent along row $i$ gives

\[
R+C\sum_j\frac{a_{ij}}{c_j}-P=\Phi r_i.
\]

Since

\[
\sum_j\frac{a_{ij}}{c_j}
=\sum_j a_{ij}(1-u_j)=r_i-(Au)_i,
\]

rearrangement and division by $r_i$ prove the first identity. The second
follows by transposition.

## A nontrivial singular value

Composing (1) gives

\[
D_r^{-1}AD_c^{-1}A^{\mathsf T}v=\theta v,
\]

where

\[
\theta=\frac{(R-P)(C-P)}{RC}
=\left(1-\frac PR\right)\left(1-\frac PC\right)
=1-\frac{P\Phi}{RC}.                              \tag{2}
\]

Put

\[
Q=D_r^{-1/2}AD_c^{-1/2}.
\]

The operator in (2) is similar to $QQ^{\mathsf T}$. It is row stochastic, so
its Perron eigenvalue is $1$, and

\[
\sum_i r_iv_i=\sum_i(r_i-1)=0.
\]

Thus, unless $v=0$, $\theta$ belongs to a non-Perron mode and

\[
\sigma_2(Q)^2\geq\theta.                            \tag{3}
\]

If $v=0$ and $C>P$, the second identity in (1) gives $u=0$; hence $A$ is
doubly stochastic. Inequality (3) therefore applies to every
non-doubly-stochastic stationary candidate in the counterexample range.

## Exact `n=6` consequence

For $n=6$,

\[
\gamma_6=\frac{6!}{6^6}=\frac5{324}.
\]

Assume $\Phi(A)\geq2-\gamma_6$. AM--GM gives $R,C\leq1$, and
$P\leq\gamma_6$. Write $P=\gamma_6-\delta$, where
$0\leq\delta\leq\gamma_6$. The shared-deficit inequality is

\[
(1-R)+(1-C)\leq\delta.
\]

Consequently $R,C\geq1-\delta$, and

\[
\frac PR,\frac PC
\leq\frac{\gamma_6-\delta}{1-\delta}
\leq\gamma_6.
\]

Every non-doubly-stochastic stationary counterexample must therefore satisfy

\[
\boxed{
\theta\geq(1-\gamma_6)^2
=\left(\frac{319}{324}\right)^2
=\frac{101761}{104976}}
\]

and

\[
\boxed{\sigma_2(D_r^{-1/2}AD_c^{-1/2})\geq\frac{319}{324}}. \tag{4}
\]

The same argument puts every row and column sum in the rational box

\[
\frac45<r_i,c_j<\frac65.
\]

For example, if one of six nonnegative numbers of sum $6$ is at most $4/5$,
their product is at most $(4/5)(26/25)^5<319/324$. If one is at least $6/5$,
the product is at most $(6/5)(24/25)^5<319/324$. Both conclusions contradict
$R,C\geq319/324$.

Since the largest singular value of $Q$ is $1$, (4) also gives the trace
obstruction

\[
\boxed{
\sum_{i,j}\frac{a_{ij}^2}{r_ic_j}
=\operatorname{tr}(QQ^{\mathsf T})
\geq1+\frac{101761}{104976}.}                       \tag{5}
\]

## Correlation form

Give edge $(i,j)$ probability $a_{ij}/6$, and let $V=v_i$ and $U=u_j$. Both
random variables have mean zero. The two identities in (1) imply

\[
\operatorname{Cov}(V,U)
=-\frac{R-P}{C}\operatorname{Var}(V)
=-\frac{C-P}{R}\operatorname{Var}(U).
\]

Hence, in the non-doubly-stochastic case,

\[
\boxed{\operatorname{Corr}(V,U)=-\sqrt\theta
\leq-\frac{319}{324}.}                              \tag{6}
\]

Thus the row- and column-sum deviations of a counterexample would have to be
almost perfectly anticorrelated across the mass of the matrix.

## Polynomial covariants

Now use the homogeneous variables of the `n=6` search code. Let

\[
S=\sum_{ij}x_{ij},\qquad m=S/6,
\]

with row sums $\rho_i$, column sums $\kappa_j$, and
$R=\prod_i\rho_i$, $C=\prod_j\kappa_j$,
$P=\operatorname{per}X$, $F=R+C-P$.

Define degree-seven row and column covariants

\[
H_i^{(r)}=(R-P)(\rho_i-m)
+\sum_jx_{ij}(\kappa_j-m)\prod_{\ell\ne j}\kappa_\ell,       \tag{7}
\]

\[
H_j^{(c)}=(C-P)(\kappa_j-m)
+\sum_ix_{ij}(\rho_i-m)\prod_{k\ne i}\rho_k.                 \tag{8}
\]

The cellwise complementarity polynomials satisfy the identities

\[
\sum_jx_{ij}(S\partial_{ij}F-6F)=-6H_i^{(r)},\qquad
\sum_ix_{ij}(S\partial_{ij}F-6F)=-6H_j^{(c)}.                 \tag{9}
\]

Every constrained stationary point, including one with additional zero
entries, therefore satisfies $H_i^{(r)}=H_j^{(c)}=0$. Moreover,

\[
\sum_iH_i^{(r)}=0,\qquad\sum_jH_j^{(c)}=0.                   \tag{10}
\]

For a zero-sum line direction $w$, put

\[
L_w^{(r)}=\sum_iw_i(\rho_i-m),\qquad
E_w^{(r)}=\sum_iw_iH_i^{(r)}.
\]

Then

\[
J_w^{(r)}=L_w^{(r)}E_w^{(r)}                                 \tag{11}
\]

is a degree-eight equality polynomial on the stationary variety. There are
analogous column and row-column pairings.

Under the stabilizer of the two prescribed zeroes, the zero-sum line space
splits into three components:

- exceptional difference: $(1,-1,0,0,0,0)$;
- exceptional versus ordinary: $(2,2,-1,-1,-1,-1)$;
- the three-dimensional ordinary standard component.

For the exceptional-difference and exceptional-versus-ordinary components,
there are two transpose-even invariant pairings: row-row plus column-column,
and the row-column cross pairing. For the ordinary standard component, the
ordinary row and column permutations are independent $S_4$ factors, so its
row-column cross pairing is not invariant. Only its diagonal pairing remains.
This gives five unrestricted invariant degree-eight columns.

The generator and numerical diagnostic in this directory construct those
five columns exactly. They also construct the complete invariant
linear-multiplier space generated by the cellwise complementarity equations:
21 ordered-pair orbits with three exact identities, hence rank 18. The five
line-covariant columns lie in that space. Finally, the generator constructs
all 141 invariant degree-two-monomial multiples of the derivative
inequalities $6F-S\partial_vF\geq0$. The equalities alone do not yield a
coefficientwise positive representation of $S^2G_6$; their intended use is
with the nonnegative and SOS cones documented in `STRATEGY_NOTES.md`.

## Scope

Equations (4)--(6) force a hypothetical nonsymmetric stationary counterexample
into an almost-decomposable regime. Equations (7)--(11) expose the corresponding
nontrivial representation modes to certificate searches. Neither result proves
the full `n=6` case.
