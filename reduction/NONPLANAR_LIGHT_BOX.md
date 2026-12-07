# Three maximal-cut integrals for the nonplanar light-quark box

The single-light gluon-fusion graphs D0937 and D0939 have the same eight denominators at fixed external labels. At generic dimension their maximal cut has three independent moments. In the common loop routing a basis of numerators is $1,z,z^2$, with $z=\ell_2\cdot p_2$. Lower sectors, signed graph numerators and a physical boundary prescription are needed to obtain either graph's finite amplitude. The derivation uses the positive-energy order $p_1,p_2,p_t,p_{\bar t}$, units $m_t^2=1$ and undotted cut propagators. [Signed native graph routings](../benchmarks/two-loop-eight-line-classification.json) · [Exact and numerical replay](fixtures/two-loop-gg-d0937-cut.json)

## Cut Gram determinant

The uncut ordinary-derivative equations retain every lower-sector term and fix the signs of the seven-line daughters for powers through $z^6$. [Exact uncut equations and numerical checks](NONPLANAR_UNCUT.md)

Let $G$ be the external four-by-four Gram matrix, $s=2p_1\cdot p_2$ and $E=G^{-1}$. The eight vanishing inverse propagators set $\ell_1^2=\ell_2^2=\ell_1\cdot\ell_2=0$. The remaining loop–external products are

$$
u=(0,z,x,y),\qquad
v=(s/2-z,z,0,(p_1+p_2)\cdot p_{\bar t}),
\qquad x=\ell_1\cdot p_t,\quad y=\ell_1\cdot p_{\bar t}.
$$

Dividing the six-vector Gram determinant by $\det G$ gives the Baikov polynomial $B=(u^T E u)(v^T E v)-(u^T E v)^2$. Write $t=v^T E v$ and define the quartic $Q(z)=z(s/2-z)t$. The Hessian $H$ of $B$ with respect to $x,y$ and its stationary value $B_*$ obey

$$
\det H=-\frac{4s Q}{\det G},\qquad B_*=-\frac{Q}{s}.
$$

These identities follow from $B=u^T K u$ with $K=tE-(Ev)(Ev)^T$. The determinant lemma gives $\operatorname{adj} K=t^2(\det E)vv^T$. For $U=(3,4)$, the Schur complement of $E_{UU}$ in $E$ is the inverse beam Gram matrix. Consequently $\det K_{UU}=-s(\det E)tz(s/2-z)$ and $H=2K_{UU}$. Completing the square gives $B_* = z^2\det K_{(2,3,4),(2,3,4)}/\det K_{UU}$. Each identity holds for general on-shell external invariants where its denominators are nonzero. The discriminant of $Q$ is nonzero at both exact physical points tested below, establishing that its four roots are distinct for generic kinematics.

At each of the four roots of $Q$, the transverse polynomial is the square of an affine linear form times a nonzero constant. At either zero of $t$, $K=-(Ev)(Ev)^T$ has rank one. At $z=0$, $u$ lies entirely in the last two coordinates and $K_{UU}$ has rank one. At $z=s/2$, $u-v$ lies in those coordinates and $Kv=0$, giving the shifted square. The replay checks this statement even at the two non-real roots. Every two-by-two minor of the homogenized transverse quadratic is divisible by $Q$, while its entries have no common zero on $Q$. The complement of the line in each exceptional transverse plane is $\mathbb C^*\times\mathbb C$. Its local system has monodromy $e^{4\pi i (D-7)/2}$ about the line and has zero cohomology at generic $D$. Hence these fibres supply no additional generic cut period. At infinity the quartic weight on the remaining punctured sphere has monodromy $e^{-2\pi i\,4\alpha}$, nontrivial at generic $D$, with $\alpha=(D-6)/2$.

## Finite-dimensional reduction on the cut

For two loops and four independent external momenta, the cut measure is $B^{(D-7)/2}\,dx\,dy\,dz$. Integrating a nondegenerate quadratic form in $x,y$ contributes a factor $B_*^{(D-7)/2+1}/\sqrt{\det H}$. The remaining differential is proportional to $Q^\alpha dz$, where $\alpha=(D-6)/2$. Moments in the transverse coordinates $x,y$ give rational functions of $z$ with possible finite poles at the roots of $Q$.

For a rational function $f$, a total derivative acts on the remaining numerator by $f'+\alpha (Q'/Q)f$. At generic $\alpha$, poles of degree two and higher at a root $r$ can be removed in descending order using $f=(z-r)^{-k}$. The residue of a simple pole is removed using a polynomial $f$ with independently prescribed values at the four roots. A primitive whose derivative is already polynomial must itself be polynomial and vanish at the roots, so it has the form $f=QP$. Its derivative numerator then has degree $\deg P+3$ with nonzero leading coefficient for generic $D$. This leaves precisely the three polynomial moments $1,z,z^2$. In particular, with $Q=\sum_{j=0}^4 q_jz^j$ and $I_m=\int z^m Q^\alpha dz$,

$$
\sum_{j=0}^4 q_j\,[n+(1+\alpha)j]\,I_{n+j-1}=0,\qquad n\ge 0.
$$

A term with zero prefactor is omitted. Special dimensions, including $D=4$, can make an individual pivot vanish. The Laurent expansion therefore follows the reduction at generic dimension. The three cut periods diagnose the homogeneous sector. The differential equation for the amplitude also requires lower-sector source terms and the normalization of the uncut Feynman integral.

## Checks at two physical events

The replay reads the actual signed propagators, eliminates all eight constraints over the rationals, and compares the resulting transverse determinant with a direct six-vector Gram determinant at three independent ISP assignments per graph and event. Singular then computes the quotient of the three derivatives of $B$ localized at $B\ne0$. Adjoining the full Hessian determinant yields the unit ideal whenever there are critical points, verifying that all those points are nondegenerate. This is an independent three-variable check of the one-variable derivation. [Lee and Pomeransky](https://arxiv.org/abs/1308.6676) · [Page and Song](https://doi.org/10.1007/JHEP02(2026)004)

| Eight-line graph | Proper critical points at archived 500 GeV | At Agarwal point 1 | Independent control |
|---|---:|---:|---|
| D0409 | 0 | 0 | Ordinary triangle IBP reduces this sector to its daughters |
| D0934 | 3 | 3 | The published planar T1 top sector has three masters |
| D0937, also D0939 | 3 | 3 | Three independent periods of the quartic |

Each count was obtained over $\mathbb Q$ and again at primes 1,000,000,007 and 1,000,000,009. At each physical event, direct 56-decimal quadrature integrates $1,z,\ldots,z^7$ on three paths from zero to the other roots in each of two convergent dimensions, $D=44/7$ and $17/3$. The absolute determinants of the row-normalized three-moment matrices range from 0.0037086 to 0.050442. All 60 recurrence checks close within $1.01\times10^{-51}$ relative to the sum of the absolute terms. These are cut-period checks with a separate constant normalization on each path. The physical contour prescription for the uncut scattering amplitude must be fixed separately. The exact algebra, 18 critical-ideal solves and quadrature checks together took 9.21 s locally. [Run, exact quartics and per-event residuals](fixtures/two-loop-gg-d0937-cut.json)

Run from the repository root with SymPy, mpmath and Singular on the path. The script also accepts an explicit Singular executable.

```sh
python3 -B benchmarks/verify-two-loop-nonplanar-cut.py
```
