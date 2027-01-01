# Three exact dualities of the graphene lattice Green function from the Atkin–Lehner group of $X_0(6)$

[Author]

Draft, 1 January 2027

**Abstract.** For the nearest-neighbour tight-binding model of graphene, the on-site Green function and the density of states satisfy three exact functional relations that come from the Atkin–Lehner involutions $W_2,W_3,W_6$ of the modular curve $X_0(6)$. (i) $E\mapsto3/E$: for $1<E<3$ the density of states at $3/E$ equals $\sqrt3/\pi$ times the real part of the Green function at $E$, so the van Hove logarithm at $E=1$ is the band-top logarithm of $\mathrm{Re}\,G$ at $E=3$, and at the fixed point $E=\sqrt3$ the phase of $G$ is $-60^\circ$. (ii) Metal to gapped sheet: the real part of the Green function of pristine graphene at energy $E$ is a rational multiple of the zero-energy Green function of graphene with a sublattice (Semenoff) mass $\mu$, with $(E^2-1)(\mu^2+1)=8$. (iii) Inside the Dirac pockets, $0<E<1$, the map $E^2\mapsto9(E^2-1)/(E^2-9)$ exchanges the density of states and the real part of $G$, with fixed point $E_c=\sqrt3\tan(\pi/8)$. The relations follow from the covariance of the differential equation of the return-walk series $\sum_j\binom nj^2\binom{2j}j$ under the three involutions, with one constant per law, computed to 42–46 digits and recognized; each law is also checked by direct Brillouin-zone quadrature. No statement of these relations was found in the lattice Green function literature read.

## 1 Setting

**Model.** $H(\mathbf k)=\begin{pmatrix}m&f\\ \bar f&-m\end{pmatrix}$ with $f=1+e^{ia}+e^{ib}$, hopping 1, lattice momenta $(a,b)\in[0,2\pi)^2$, and $\langle\cdot\rangle$ the Brillouin-zone average. Pristine graphene is $m=0$, with bands $\pm|f|$, $|f|\in[0,3]$, Dirac points at $|f|=0$, van Hove points at $|f|=1$.

**Functions.** In the variable $u=E^2$: $G(u)=\langle 1/(u-|f|^2)\rangle$, $\rho(u)=\langle\delta(u-|f|^2)\rangle$, so that the on-site Green function and density of states of graphene per site are
$$G_H(E)=E\,G(E^2),\qquad \rho_H(E)=|E|\,\rho(E^2),\qquad -\mathrm{Im}\,G(u+i0)=\pi\rho(u).$$
On the gapped side, $G_{\rm gap}(\mu^2)=\langle1/(\mu^2+|f|^2)\rangle$; at zero energy and sublattice (Semenoff [S]) mass $m=\mu$ the sublattice-A Green function is $G_{AA}(0)=-\mu\,G_{\rm gap}(\mu^2)$.

**Status labels and checks** as in the companion notes: **[PROVED]**, **[COMPUTED]**, **[CITED]**, **[OPEN]**; `name` is an entry of `CHECKS.py`, run as `python3 CHECKS.py name`.

**The equation.** **[PROVED]** (PROOFS PR.L3.1) With $a_n=\langle|f|^{2n}\rangle=\sum_j\binom nj^2\binom{2j}j$ (closed walks of length $2n$ on the honeycomb lattice; Zagier's sporadic sequence C [Z]), $A(t)=\sum a_nt^n$ and $G(u)=tA(t)$, $t=1/u$, one has $(n+1)^2a_{n+1}=(10n^2+10n+3)a_n-9n^2a_{n-1}$ and $L_AA=0$ with
$$L_A=t(1-t)(1-9t)\,\partial_t^2+(1-20t+27t^2)\,\partial_t+3(3t-1).$$
The singular points $u=0,1,9,\infty$ are the Dirac point, the van Hove point, the band top and high energy. In the parameter $k=u-1$ the $t$-line is the base $X_0(6)$ of the elliptic pencil $(1+x)(1+y)(x+y)=kxy$ of [GC], on which $W_2,W_3,W_6$ act by $k\mapsto-8/k$, $k\mapsto(8-k)/(k+1)$, $k\mapsto8(k+1)/(k-8)$.

## 2 The three laws

**Theorem 2.1.** **[PROVED]** (covariance of $L_A$ under $t\mapsto(1-t)/(1-9t)$, $1/(9t)$, $(1-9t)/(9(1-t))$ with gauges $1/(1-9t)$, $1/t$, $1/(1-t)$, exact, and the identification of the real solutions on each interval by their behaviour at the singular points; PROOFS PR.L3.1), up to one constant per law; the constants **[COMPUTED]** to 42–46 digits and recognized (`al_graphene`), and each law **[COMPUTED]** independently by Brillouin-zone quadrature to $10^{-9}$ (`graphene_bz`).

1. ($W_3$, $E\mapsto3/E$) For $1<u<9$:
$$\pi\rho(9/u)=\frac{u}{\sqrt3}\,\mathrm{P.V.}\,G(u),\qquad \mathrm{P.V.}\,G(9/u)=\frac{\sqrt3\,u}9\,\pi\rho(u).$$
In graphene variables, for $1<E<3$: $\rho_H(3/E)=\frac{\sqrt3}{\pi}\,\mathrm{Re}\,G_H(E)$. The fixed point is $E=\sqrt3$, where $\arg G_H(\sqrt3+i0)=-60^\circ$.
2. ($W_2$, metal $\leftrightarrow$ gapped sheet) For $1<u<9$, $k=u-1$ and $\mu^2=(8-k)/k$, i.e. $(E^2-1)(\mu^2+1)=8$:
$$\mathrm{P.V.}\,G(1+k)=\frac2k\,G_{\rm gap}(\mu^2),\qquad\text{so}\qquad \mathrm{Re}\,G_H(E)=-\frac{2E}{(E^2-1)\,\mu}\,G_{AA}^{(m=\mu)}(0),$$
and the density goes to the second real solution on the gapped side (the evanescent cycle, $J_{\rm gap}$ of PR.L3.1): $\pi\rho(1+k)=\frac2kJ_{\rm gap}(\mu^2)$. On the Dirac pockets the same involution gives $G(1-8/k)=\frac k4\,\mathrm{P.V.}\,G(1+k)$ for $k>8$.
3. ($W_6$, inside the pockets) For $0<u<1$ and $u_6=9(u-1)/(u-9)\in(0,1)$:
$$\mathrm{P.V.}\,G(u_6)=-\frac{\sqrt3\,(9-u)}{18}\,\pi\rho(u),$$
fixed at $u=9-6\sqrt2$, i.e. $E_c=\sqrt3(\sqrt2-1)=\sqrt3\tan(\pi/8)$, where $\pi\rho/\mathrm{P.V.}\,G=-\sqrt{3/2}$.

*Remarks.* (i) Law 1 gives the density of states from the real part of the Green function by an algebraic substitution, with no Kramers–Kronig integral; law 2 gives the band-centre Green function of gapped graphene from pristine graphene at a finite energy. (ii) Applying $W_3$ twice multiplies by 9; this fixes the product of the two constants of law 1. (iii) At the mass $\mu^2=1/7$ (the fibre $k=7$, $E^2=8$), $G_{\rm gap}(1/7)=0.738354689871651907766512311161=\tfrac72\,\mathrm{P.V.}\,G(8)$ and $J_{\rm gap}(1/7)=0.551845640960966431883399766562=\tfrac72\,\pi\rho(8)$ (`al_graphene`). (iv) At the integers $k=1,\dots,7$ the density is a real period of an elliptic curve of conductor 14, 36, 30, 20, 90, 84, 14: $4\pi^2\rho(k+1)=\omega_1(C_k)$ to 46 digits (`al_graphene`).

**Remark 2.2** (what is known). **[CITED]** The honeycomb and triangular lattice Green functions are complete elliptic integrals [H], [G], [K]; the density of states in $0<|E|<1$ and $1<|E|<3$ is written in [K] with the moduli $16|E|/((3-|E|)(1+|E|)^3)$ and its reciprocal, which is the analytic continuation across $K(1/k)$, not the laws above. The operator $L_A$ and the modular parametrization of the sequence by level-6 forms are in [Z], [CZ]. The square of the honeycomb function is the simple-cubic lattice Green function under Joyce's map [J], [GC, Remark 2.3a]. The three laws as statements on the physical functions $\rho$, $\mathrm{P.V.}\,G$ and the gapped sheet were not found in [G], [J], [K], in the Atkin involution $x\mapsto1/(64x)$ of the diamond lattice, or in the level-30 hyperkagome function (searched 2027-01-01).

**Remark 2.3** (relation to scattering). The fixed point $E_c$ of $W_6$ is the point $\gamma=3$ of the K3 sector of 5PM black-hole scattering over the same curve $X_0(6)$, the spurious threshold at which every complete 5PM observable is $W_6$-even [GC, Proposition 4.12].

## 3 What is open

**Question 3.1.** **[OPEN]** Derivations of the four constants $2/k$, $k/4$, $\sqrt3$, $\sqrt3/18$ from the modular parametrization, without numerical recognition.

**Question 3.2.** **[OPEN]** The laws for the Green function at a lattice separation other than zero (the off-diagonal entries), and for the gapped sheet at non-zero energy; whether the strained or next-nearest-neighbour honeycomb model keeps any of the three involutions.

**Question 3.3.** **[OPEN]** A measurement: law 1 relates the local density of states at $3/E$ to the real part of the local Green function at $E$, both accessible in a tunable honeycomb lattice (photonic or cold-atom), where the hopping and the sublattice offset are set by hand.

## Appendix A. Reproduction

| claim | status | check | time |
|:--|:--|:--|:--|
| the equation, the covariance | proved | `al_graphene` (section D2) | 5 s |
| Thm. 2.1, constants | computed | `al_graphene` (sections A, B, C) | 5 s |
| Thm. 2.1, all three laws by quadrature | computed | `graphene_bz` | 1 min |
| Rem. (iii), (iv) | computed | `al_graphene` | 5 s |

## References

[CZ] H. H. Chan, W. Zudilin, *New representations for Apéry-like sequences*, Mathematika 56 (2010) 107–117 (as recalled).

[G] A. J. Guttmann, *Lattice Green functions in all dimensions*, J. Phys. A 43 (2010) 305205, arXiv:1004.1435.

[GC] The second-self-force K3 sector of 5PM black-hole scattering over $X_0(6)$, companion preprint (`preprint/gravity_core.md`), Draft, 1 January 2027.

[H] T. Horiguchi, *Lattice Green's functions for the triangular and honeycomb lattices*, J. Math. Phys. 13 (1972) 1411 (as recalled).

[J] G. S. Joyce, *On the cubic lattice Green functions*, Proc. R. Soc. Lond. A 445 (1994) 463–477.

[K] *Green's functions and DOS for some 2D lattices*, arXiv:2008.05544 (2020), eqs. (26)–(28), (36)–(37).

[S] G. W. Semenoff, *Condensed-matter simulation of a three-dimensional anomaly*, Phys. Rev. Lett. 53 (1984) 2449 (as recalled).

[Z] D. Zagier, *Integral solutions of Apéry-like recurrence equations*, in *Groups and Symmetries*, CRM Proc. Lecture Notes 47 (2009) 349–366, case C (as recalled).
