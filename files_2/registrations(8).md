# Registered predictions with frozen kill conditions: gravity, lattice and flavour entries of the Three Scribers corpus

[Author]

Draft, 28 December 2026

**Abstract.** This note collects, in one place and before the data, the predictions of the corpus whose outcome is decided by a computation or a measurement that has not yet been made: the transcendental content of the 6PM two-body sector and of the 5PM dissipative sectors, the fingerprints of the honeycomb pencil in a tunable lattice, and the flavour rows with the experiment that decides each. Every entry carries its statement, its status, its kill condition, its source on the shelf and a runnable check where one exists. Each entry's text is hashed (Appendix A); the Zenodo date of this note is the date that counts. Entries marked READING have no mechanism and are registered so that their outcome is recorded, not as evidence.

## 1 Conventions

Status words: PROVED, COMPUTED, CITED, OPEN, READING. "Named" means: in the span, over the field of the data, of rational numbers, critical $L$-values $L(g,j)/\pi^j$ of the forms of the sector, CM data (Kronecker values $L(\chi_D,2)$, weight-3 CM values $L(\theta_D,3)$) and $\zeta(2k-1)/\pi^{2k-1}$. $J(y)=\int_i^{iy}\tau E_4(\tau)\,d\tau$ (suitably normalized, PR.A57.14) is the one unnamed number per CM point in weight 4. Shelf pointers (SK, PR, VA, CHECKS) refer to the corpus files.

## 2 Gravity

**G1** (the 6PM count by sector geometry; PLAN P67, SKELETON A62). **[PROVED bound; OPEN equality]** At a special point (a CM point fixed by an Atkin–Lehner involution of the sector's base curve) the number of unnamed real constants carried by the sector's Eichler data is at most: for a K3 sector with $\mathrm{Sym}^2$ monodromy, $0$ on the sign with two equations and $1$ on the sign with one; for Eisenstein data of weight $2k$ at a real Fricke point, $k-2$ and $k-1$ (with the CM datum named); for a Calabi–Yau threefold sector with $\mathrm{Sym}^3$ (or $\mathrm{Sp}(4)$) monodromy, two equations on either sign. Strong form: every odd boundary constant of the 6PM sector is a rational plus a rational multiple of $J$ at a CM point fixed by the sector's geometry, and no second independent transcendental appears unless a new CM discriminant enters the kinematics. *Kill:* a 6PM K3 or threefold fixed point whose published constants need 1 equation where 2 are predicted, or 3 where 2 are predicted; or an odd constant outside span$\{1,J(\cdot)\}$ with no new discriminant.

**G2** (rigidity is a weight-4 fact; SKELETON A62). **[PROVED bound]** A conservative sector whose data are weight-$2k$ Eisenstein data at a Fricke point is fold-closed only at $k=2$; at $2k\ge6$ it may carry $k-2$ unnamed constants (exactly $k-2$ under the fold-law Conjecture 3.10). *Kill:* a conservative 6PM sector with weight-6 Eisenstein data at a Fricke point and zero unnamed constants would refute equality (not the bound).

**G3** (the 5PM-2SF dissipative coefficient; PLAN P62). **[COMPUTED values; READING assignment]** The $W_6$-odd $\{O_{20}\}$ part of the dissipative 5PM-2SF angle is $c\cdot\pi^3 i\,A\,O$ with $c=(\lambda_--5)/10=-0.28667044646430668\ldots$ if $F_-$ is the memory source, $c=1$ under the PB routing with $E^*$, $c=0$ under the $\gamma\to3$ routing. *Kill:* a published region-split dissipative angle with another $c$. The extension to the blocks $\{E_{10},O_{22}\}$, $\{E_{13},O_8,O_{23}\}$ and to the impulse and radiated energy is not computed here (round-5 question 5, OPEN).

**G4** (the 1SF threefold; round-5 question 5.1). **[READING]** If the 5PM-1SF dissipative observables carry the 1SF threefold (the Hadamard square of the Legendre family), their boundary constants at its special points are named values of $8.4.a.a$: the span of $1$ and $L(8.4.a.a,j)/\pi^j$, $j=1,2,3$. *Kill:* a published 1SF dissipative constant outside that span.

**G5** (the black-hole loop; round-5 question 4.1). **[READING]** If a 6PM conservative sector carries AESZ34 at its attractor point $\varphi=-1/7$, its constants are named values of $14.4.a.a$ and $14a1$ (the modulus $v^*=7L(14.4.a.a,2)/(\pi L(14.4.a.a,1))$ is a ratio of the two Deligne periods of $14.4.a.a$, not a Chowla–Selberg product: $14.4.a.a$ is not CM, SKELETON A61). *Kill:* a constant of such a sector outside that span.

**G6** (the Ramanujan–Nagell rung; round-5 question 4.2). **[READING, no mechanism]** The finite singular locus of AESZ34 is $\{1/25,1/9,1\}$, its thresholds $8/7,16/7,32/7$ are the first three solutions of $x^2+7=2^n$, and the operator has no fourth (SKELETON A61). Registered: the next threshold that appears in a 6PM geometry, if any of the form $2^n/7$, is $128/7$. *Kill:* a 6PM threshold ladder of this form that skips $128/7$.

**G7** (the crossing constant of CY3′; round-5 questions 8.1, 8.1′ and 5). **[COMPUTED values; first registration killed, amended]** At the crossing point $z=2^{-10}$ of the second-self-force threefold CY3′ two periods survive its duality $z\mapsto2^{-20}/z$: $X_1=64L(f,3)/\pi^3$ ($f$ the level-32 form of its point count, $a_3=-8$, $L(f,2)=0$) and $X_2=-64L(f\otimes\chi_{-4},3)/\pi^2=-8.13638379802511694365716098685208517740\ldots$ (820 digits; $f\otimes\chi_{-4}$ the level-32 form with $a_3=+8$; SKELETON A62, VAULT V144). The first registration, an unnamed $X_2$, is killed by this computation; $L'(f,2)$ does not enter. Registered: a 5PM-2SF dissipative observable that receives CY3′ at its crossing point carries $L(f,3)/\pi^3$ and $L(f\otimes\chi_{-4},3)/\pi^2$, and no free number of the crossing, beside $J(\sqrt2)$ and the K3 data. *Kill:* such an observable with a crossing-point constant outside the span of $J(\sqrt2)$, the K3 data and $\pi^kL(f,j)$, $\pi^kL(f\otimes\chi_{-4},j)$.

**G8** (the generation count; round-5 questions 19 and 19.a). **[READING, no mechanism]** The nontrivial special points of the hub $X_0(6)^+$ that carry unnamed constants are three: the static point ($D=-8$, $\lambda_-$), the crossing ($D=-12$, $a_3$) and the conifold ($D=-24$, two classes, $\nu_6$ and $A_6$), with fold counts $1,1,2$ (SKELETON A57, A62). Registered: the number of fermion generations is the number of these points. *Kill:* a fourth sequential generation, or a further special point of $X_0(6)^+$ that carries an unnamed constant.

**G9** (the dissipative coefficient across the six terms; round-5 question 5). **[PROVED relations; registration]** The W₆-odd blocks of the K3 sector of the 5PM-2SF angle are tied by exact algebra on the published coefficients, $P_{22}(1+x^2)^2(x^2-1)=4x^2r\,P_{10}$, $P_8x^2r=-4(x^2-1)(x^2+1)^2P_{13}$, $P_{23}(x^2-1)(x^2+1)^2=2x^2r\,P_{13}$ ($r^2=-1+34x^2-x^4$), so $\{E_{10},O_{22}\}$ and $\{E_{13},O_8,O_{23}\}$ follow from $\{O_{20}\}$ for every isotropic period (SKELETON A56, PR.A56.3, PR.A56.4). Registered: if the dissipative sector is sourced by $F_-$, the constant of G3 enters all six terms through these relations, with $\lambda_-$ at the base $\tau_1$ or $-5(1+3iL'(\chi_{-3},-1)/\pi)$ at the base $\tau_3$; the impulse carries $\sqrt{\gamma^2-1}$ times the angle term by term and is not an independent observable. *Kill:* a published dissipative 5PM-2SF angle whose six K3 terms carry $\lambda_-$ (or $J(\sqrt2)$) in proportions that break the three relations.

## 3 Lattice

**L1** (band-edge free energies; SKELETON L4). **[PROVED or CITED, COMPUTED]** For the honeycomb pencil $P_k=(1+x)(1+y)(x+y)-kxy$: $m(P_8)=5L'(\chi_{-3},-1)$ (top band edge), $m(P_{-1})=2L'(\chi_{-3},-1)$, $m(P_0)=0$, $m(P_7)=6L'(14a1,0)$; the density of states at the two 3-isogenous energies satisfies $\mathrm{DOS}(k=1)=3\,\mathrm{DOS}(k=7)$; the band is $k\in[-1,8]$.

**L2** (the quantum metric; SKELETON L3). **[PROVED reduction, COMPUTED value]** For the massive two-band honeycomb model with unit bonds, the Brillouin-zone mean of the trace of the quantum metric is $\tfrac1{16}\bigl[1+(9-\mu^2)\,\omega/(2\pi)\bigr]$, with $\omega$ a period of the pencil's fibre at $k=-1-\mu^2$; at $\mu^2=1/7$ (the conductor-14 fibre) it is $\tfrac1{16}\bigl(1+31\omega/(7\pi)\bigr)=0.471232060464664448942\ldots$, a period and not $\pi^2$ times a rational. *Kill:* a measured integrated quantum metric at tuned mass that departs from the formula beyond its error.

**L3** (the square lattice; SKELETON L4). **[COMPUTED, 70 digits]** $m(x+x^{-1}+y+y^{-1}+z+z^{-1}-2)=16\sqrt2\,L(8.3.d.a,3)/\pi^3$ and $m(x+x^{-1}+y+y^{-1}+z+z^{-1})=\tfrac{3\sqrt3}{4\pi}L(\chi_{-3},2)$. Registered as identities to be proved.

**L4** (the interior free energies; SKELETON A62). **[PROVED at $k=4$ (and at $k=3$, entry L5), COMPUTED at $k=5,6$]** For the honeycomb pencil, $m(P_4)=2L'(20a1,0)$. The proof is PR.A62.3: the zero curve of $P_4$ is $X_0(20)$, its coordinates are eta quotients of level 20, and the Mahler cycle is the modular symbol $\{1/4,i\infty\}$. The theorem of Mellit and Brunault then gives $m(P_4)=\tfrac{3}{2\pi^2}L(F,2)$, and $F=\tfrac{20}{3}f_{20}$ plus an Eisenstein part whose $L$-value at 2 vanishes. The cycle is identified numerically. The other interiors hold to 44 digits: $m(P_3)=L'(30a1,0)$, $m(P_5)=\tfrac12L'(90a1,0)$, $m(P_6)=\tfrac12L'(84a1,0)$. Kill for $k=5,6$: a value that departs from these at 60 digits. Check: `r5_epl:level20`, `r5_epl:interior`.

**L5** (the interior free energy at $k=3$; SKELETON A62). **[PROVED]** given the theorem of Mellit and Brunault and the linearity of the elliptic regulator, with the cycle identified numerically: $m(P_3)=L'(30a1,0)$. The proof is PR.A62.4. On $30a1$ the coordinates $x,y$ are not modular units, but their regulator lies along the same direction as that of the W₅-invariant eta quotients $U=(\eta_1\eta_5\eta_6\eta_{30}/(\eta_2\eta_3\eta_{10}\eta_{15}))^2$ and $W=(\eta_1\eta_3\eta_5\eta_{15}/(\eta_2\eta_6\eta_{10}\eta_{30}))^2$ on $X_0(30)$. The theorem then gives $F=-240f_{30}$ plus an Eisenstein part whose $L$-value at 2 vanishes. Check: `r5_epl:level30`.

## 4 Flavour

The rows, their values and their kill windows are those of the corpus register (NU.P1–P9, FR.V3, SK:F1–F9); the dates are the planned run dates as recalled, not re-read.

| row | registered value | decided by | kill |
|---|---|---|---|
| $\sin^2\theta_{12}$ | $25/81=0.308642$ | JUNO six-year data | outside $0.3006$–$0.3166$ |
| $\sin^2\theta_{12}/\sin^2\theta_{13}$ | $14$ | JUNO with the reactor $\theta_{13}$ | more than $3\sigma$ from 14 |
| $\Delta m^2_{31}/\Delta m^2_{21}$ | $(1+\sqrt2)^4=33.97056$ | JUNO | more than $3\sigma$ from 33.97 with $\sigma\le0.2$ |
| $\sin^2\theta_{23}$ | $7/15$ (lower octant) | DUNE, Hyper-Kamiokande | the upper octant |
| $\delta_{\rm PMNS}$ | $242.42^\circ$ ($\tan^2\delta=11/3$); alternative $232.24^\circ$ | DUNE, Hyper-Kamiokande, $\sigma(\delta)\le3.4^\circ$ | outside the registered branch |
| $\gamma_{\rm CKM}$ | $61.874^\circ$; alternative $\arctan\sqrt5=65.905^\circ$ | LHCb Upgrade II ($\sigma\approx0.35^\circ$) | outside $61.87^\circ\pm1^\circ$ |
| $\sin2\beta$ | $1/\sqrt2$ | Belle II, LHCb | more than $3\sigma$ from $0.7071$ |
| direct $\alpha$ | $95.63^\circ$ (closure) | Belle II isospin analyses | outside $95.6^\circ\pm3^\circ$ |
| Koide phase | $2/9$ | lepton masses | more than $3\sigma$ from $2/9$ |
| $m_1$, $\Sigma m_\nu$ | $0$, $58.69\pm0.31$ meV | cosmology, ordering | inverted ordering at $3\sigma$, or $\Sigma m_\nu>70$ meV at $3\sigma$ |

The two forks are independent (round-5 question 13, checked against SKELETON A48): both junction packages $(462;14,33)$ and $(210;14,15)$ carry the quark room 14, so both read $\gamma=61.874^\circ$; the alternative $65.905^\circ$ is the room $(1,5)$ of FR.F4, not the package 210. Joint pulls (HFLAV $\gamma$, NuFIT 6.1 $\delta$): $\chi^2=3.99$ $(61.87^\circ,242.42^\circ)$, $3.23$ $(61.87^\circ,232.24^\circ)$, $1.40$ $(65.91^\circ,242.42^\circ)$, $0.64$ $(65.91^\circ,232.24^\circ)$; with the LHCb $\gamma=63.2^\circ$ the $\gamma$ terms are $0.36$ and $1.39$.

The parameter count (round-5 question 18.1). Of the 26 measured parameters of the Standard Model with massive neutrinos (6 quark masses, 3 charged-lepton masses, 3 neutrino masses, 4 CKM and 4 PMNS parameters with the 2 Majorana phases, 3 gauge couplings, $\theta_{\rm QCD}$, the Higgs mass and the vacuum value) the register reads 10: the 4 PMNS parameters, $m_1=0$ and the splitting ratio, the two Koide numbers of the charged-lepton masses, and $\gamma$, $\beta$ of the CKM matrix. It does not read: the 6 quark masses, the Wolfenstein $\lambda$ and $A$ (no wall reading, SKELETON F11), the 3 gauge couplings, $\theta_{\rm QCD}$, the Higgs mass and vacuum value, the absolute lepton and neutrino scales, and the 2 Majorana phases (no candidate in the corpus). The register uses no continuous input; its 12 rows are four contents (SKELETON F11).

The scale of the rows (round-5 question 18.3). **[COMPUTED]** The Koide phase $2/9$ is read at pole masses: with the pole masses $m_e=0.51099895$, $m_\mu=105.6583755$, $m_\tau=1776.93$ MeV the phase is $\delta=0.22223939$, $0.4\sigma$ from $2/9$ by the error of $m_\tau$; with the running masses at $M_Z$ (arXiv:2009.04851, full Standard Model) it is $\delta=0.21327666$, $67\sigma$ away, and $Q=0.667824$ against $2/3$. The register therefore carries one convention for this row, the pole scheme, which the theory does not derive. The mixing-angle rows were not re-evaluated at other scales.

The dependence of $t$ on the Koide row (round-5 questions 1.2 and 18.3). **[COMPUTED]** (`r5_epl:bij`) On the fixed function family of the flavour reading, with every reading of a value allowed, the six rows Koide, $\theta_{12}$, $\theta_{13}$, $\gamma_{\rm CKM}$, R4 and $\Delta m^2_{31}/\Delta m^2_{21}$ admit one assignment, up to which reading of the single angle $\gamma$ goes to the Koide phase, and only at $t=7/2$ among the 3975 points $t=|z(k)|$ with $k$ of height at most 60. The Koide row sets the window $[3.49886,3.50047]$ at $1\sigma$. With the Koide row removed the window is $[3.4074,3.5123]$, and six points survive at $1\sigma$: $871/255$, $1817/530$, $1030/299$, $2975/858$, $5928/1705$ and $7/2$. Adding the ratio row at $1\sigma$ removes $7/2$, because $14$ lies $1.09\sigma$ from $13.51\pm0.45$, and leaves the other five. The value $t=7/2$ therefore rests on the Koide row at pole masses, the convention of F4; without it the other rows prefer $7/2$ only as the point of smallest height.

The atmospheric angle (round-5 question 1.7). **[PROVED]** from the reading $\tan\theta_{23}=\tanh a$: $\theta_{23}=\tfrac12\,{\rm gd}(2a)$, so $45^\circ-\theta_{23}=\tfrac12\,{\rm gd}((2a)^*)$ with $\sinh(2a)^*\sinh 2a=1$, the Kramers–Wannier dual of $2a$. With $\sinh 2a=4\sqrt{14}$ the deviation is $\tfrac12\arctan(1/(4\sqrt{14}))=1.9113^\circ$ and $\sin^2\theta_{23}=7/15=0.46667$, in the lower octant. Kill: an upper-octant measurement of $\theta_{23}$ at $3\sigma$, or $\sin^2\theta_{23}$ more than $3\sigma$ from $7/15$ once its error is at most $0.01$. Decided by DUNE and Hyper-Kamiokande.

## Appendix A. Hashes

The SHA-256 of the text of each entry, from its bold label to the end of its paragraph or table, is listed below; the check `r5_register` recomputes them from this file.

| entry | sha256 |
|---|---|
| F1 | `b05887c89aa638f51c3fef1090ec5af5ef44daef3ec54294bf875965d7451799` |
| F2 | `3cfc782a8f772a9da786c626b0be05469af08781d36495af546a8760d554f892` |
| F3 | `76b0827647691fe412fe9d4004e8a778054f8246eb97c147fbcb2cc5476f8241` |
| F4 | `96f181183514264771bb3c6cf1ffb8ec42e7c1af82c11f494368286f0d69eb25` |
| F5 | `35ef7db55f947bd4f2c6848d1d6cf4a5f60e2ea782f0a9301f36e0d346febef5` |
| F6 | `57c1647a9a599932ef06746661dd79738fdd9a16be1d6969aa96e9fc06b4a133` |
| G1 | `33fdc61564f8b314dd61147dad7cd17a6fc52da603987ffa4bc06eacd8965fad` |
| G2 | `b7e826b9b1f247869f283ce01f00386a75380eadeb237be1fb6ec881bbecfd54` |
| G3 | `8d6169ff121bb58f4e55aa8bd19811e381ca907cb5f86beca583d69f07682f3e` |
| G4 | `f3b34b41f2a08a9b1d393d767b930f5033a4253217fd1025f87560e4f7b094fd` |
| G5 | `97b69dd827022c09fa3dcf729169160829dde18acfc4c53a247e16e37a717bbb` |
| G6 | `7093c3a65eeb2bd91c45d043172c75cb432a86c4a0f22665a9e150825f00a449` |
| G7 | `3c622766022a590aa543fa53b1eb9e3e7936f0bf901b7a03ef5e234060a896b9` |
| G8 | `bbabbfdcb930be3f2ca079e647330d6ab1c59c22f5b9e87f712eaca9ac1fb7da` |
| G9 | `747ad84a48a1450e73d0734f3ece649ce401a7fe866f82cc75c7fd3eafd33500` |
| L1 | `efdf6ec344f2dbaf0a8f9436702ee28d39ef9a7caa2c81daea75740635b8f948` |
| L2 | `5e62544a02de4c02cc186288e56dbbde1b1ddd9ce6223d7e2171895f1fc92437` |
| L3 | `f5ebc3093af45e0b0f8e8fad4e3cf1cd596d1e756e12563e764ab772aa13fbe4` |
| L4 | `a6cae18603ee4b91b9be3bd5a1373a436f391485b5f9db6a2d1aadbd68263637` |
| L5 | `1d2ef48e7a6df11a4e176b763f7ee020432512089212aaf7e722a4efa894bb37` |

Checks: `r5_walls`, `r5_facts` (`:p74`, `:qm`), `r5_w12`, `r5_register`, `lambda_incomplete`, `fold_count` in `skeleton/CHECKS.py`.
