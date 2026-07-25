# Exact closure of all complete three-zero families

This note rules out all three possible complete three-zero patterns above the
prescribed independent pair. It is a rigorous reduction of the remaining
`n=6` problem, not a proof for complete patterns with four or more zeroes.

## Classification of the third zero

Put the first two independent zeroes at `(0,0)` and `(1,1)`. Under the
stabilizer of this pair, a third allowed cell has exactly three orbits:

1. the exceptional cross cell `(0,1)` (the **L-shape** orbit);
2. an exceptional-to-ordinary cell `(0,2)`; or
3. an ordinary-to-ordinary cell `(2,2)`.

For a global maximizer whose complete zero pattern is one of the first two,
Hwang's fixed-pattern averaging lemma permits rows with identical zero
patterns, and then columns with identical zero patterns, to be equalized
without losing global maximality.

For the L-shape pattern this gives

\[
A_L=
\begin{pmatrix}
0&0&a&a&a&a\\
b&0&c&c&c&c\\
d&e&f&f&f&f\\
d&e&f&f&f&f\\
d&e&f&f&f&f\\
d&e&f&f&f&f
\end{pmatrix},
\qquad 4a+b+4c+4d+4e+16f=6.
\]

For the exceptional-to-ordinary pattern this gives

\[
A_E=
\begin{pmatrix}
0&a&0&b&b&b\\
c&0&c&d&d&d\\
e&f&e&g&g&g\\
e&f&e&g&g&g\\
e&f&e&g&g&g\\
e&f&e&g&g&g
\end{pmatrix},
\qquad a+3b+2c+3d+8e+4f+12g=6.
\]

All displayed parameters are nonnegative.

## Exact SOS certificates

For each family, divide each parameter's total contribution to the mass by
6 to obtain barycentric coordinates `y`, so `y >= 0` and `sum(y)=1`. Define

\[
H(y)=\frac{643}{324}\left(\sum_i y_i\right)^6-\Phi(A(y)).
\]

The three archives give degree-six parity-matched orthant SOS
decompositions

\[
H(y)=\sum_p y^p m_{(6-|p|)/2}(y)^{\mathsf T}Q_p
m_{(6-|p|)/2}(y)+R(y),
\]

where `p` ranges over the even parity vectors, every `Q_p` is positive
semidefinite, and every coefficient of `R` is strictly positive. Each Gram is
stored as an explicit factor `L/2^16`, so positive semidefiniteness is exact.

| Family | Variables | Blocks | Square columns | Coefficients | Smallest normalized residual |
| --- | ---: | ---: | ---: | ---: | ---: |
| L-shape | 6 | 32 | 397 | 462 | `214413419/173946175488` |
| exceptional-to-ordinary | 7 | 64 | 831 | 924 | `343157647/347892350976` |
| independent diagonal | 13 | 86 orbit blocks | 2,010 | 18,564 | `31741313/43486543872` |

The archive SHA-256 digests are

```text
670df964bfd2b9319cf576093626e373029faa0fbf3dd37022f848e5d65e3765  three_zero_l_shape_exact_certificate.npz
5d81810b5fec674de4298dbf9b172925967c197c2fb0b99c369e88ceb580c8d1  three_zero_exceptional_ordinary_exact_certificate.npz
1344862490901f4587148c085556659281d782e9dda48ef5bdfdc979369496a3  three_zero_independent_exact_certificate.npz
```

The verifiers reconstruct `Phi` independently, including literal sums over
all 720 permutations for the permanent, and check every coefficient using
exact integers and rational arithmetic. Thus all three families satisfy

\[
\Phi(A)<\frac{643}{324}.
\]

## Independent-diagonal certificate

For the third pattern, Hwang equalization leaves 13 parameters: six directed
off-diagonal entries in the leading `3 x 3` block, three exceptional-to-
ordinary row values, three ordinary-to-exceptional column values, and one
ordinary `3 x 3` value. The gap polynomial is invariant under simultaneous
`S3` permutations of the exceptional row/column labels and under transpose.

Explicitly, the family is

\[
A_I=\begin{pmatrix}
0&a_{01}&a_{02}&p_0&p_0&p_0\\
a_{10}&0&a_{12}&p_1&p_1&p_1\\
a_{20}&a_{21}&0&p_2&p_2&p_2\\
q_0&q_1&q_2&g&g&g\\
q_0&q_1&q_2&g&g&g\\
q_0&q_1&q_2&g&g&g
\end{pmatrix},
\]

with

\[
\sum_{i\ne j}a_{ij}+3\sum_i(p_i+q_i)+9g=6.
\]

The certificate does **not** average the matrix, which need not increase
`Phi`. Instead it averages valid SOS terms over this order-12 group. The
complete invariant degree-six cone then has one PSD Gram per parity orbit:
one parity-zero block, 11 parity-two blocks, and 74 parity-four blocks. The
parity-six scalar blocks are unnecessary because they can only subtract from
one already-positive residual coefficient. Explicit factors `L/2^16` for the
86 retained blocks give 2,010 squares, and all 18,564 reconstructed residual
coefficients are strictly positive. Concretely, every stored square occurs in
the certificate through its full orbit sum

\[
\sum_{\gamma\in S_3\times C_2}
y^{\gamma p}\left(\sum_\alpha L_{\alpha k}
y^{\gamma\alpha}/2^{16}\right)^2,
\]

which is manifestly nonnegative without any concavity or matrix-averaging
claim.

## What remains

Consequently, a hypothetical global maximizer cannot have exactly two or
exactly three zeroes. By the published boundary reduction it must now have at
least four zeroes. Parameter-boundary points in the certified equalized
families do not represent arbitrary larger complete zero patterns, because
the equalization step depends on the complete zero pattern. Those complete
patterns with four or more zeroes remain open.

## Reproduction

From the repository root, run

```bash
python3 -I n6/verify_three_zero_equalized.py
python3 -O -I n6/verify_three_zero_equalized.py
python3 -I n6/test_rejects_corrupt_three_zero.py
python3 -I n6/verify_three_zero_independent.py
python3 -O -I n6/verify_three_zero_independent.py
python3 -I n6/test_rejects_corrupt_three_zero_independent.py
python3 -I n6/test_integral_gram.py
```

The exact verifiers' final lines are

```text
TWO EQUALIZED THREE-ZERO FAMILIES CERTIFIED
INDEPENDENT THREE-ZERO FAMILY CERTIFIED
```

The floating-point discovery and dyadic-rounding programs are retained in
`search_three_zero_equalized_sos_n6.py`,
`search_three_zero_independent_sos_n6.py`, and their two certificate builders.
Their floating-point output is not trusted by the exact verifiers.

Given the numerical search outputs, reproduce the shipped dyadic scale with
the following explicit builder commands:

```bash
python n6/build_three_zero_equalized_certificate.py \
  /tmp/n6_three_zero_l_shape_sos.npz \
  n6/three_zero_l_shape_exact_certificate.npz --exponent 16
python n6/build_three_zero_equalized_certificate.py \
  /tmp/n6_three_zero_exceptional_ordinary_sos.npz \
  n6/three_zero_exceptional_ordinary_exact_certificate.npz --exponent 16
python n6/build_three_zero_independent_certificate.py \
  /tmp/n6_three_zero_independent_sos.npz \
  n6/three_zero_independent_exact_certificate.npz --exponent 16
```
