"""BOD.31 (11-02): the listeners on the two indefinite avatars of 14a.

X0(14): the four Heegner listeners of D = -56 sit at T = g + 1/g = 7 +- 4 sqrt2 (roots of T^2 - 14T + 17, disc 2^7), field Q(sqrt2):
one pair real (amplitude corner F), one pair on the phase walls (Q3).
X^14 (Gonzalez-Rotger model y^2 = -x^4 + 13x^2 - 128, BOD.21): the fixed points of w14 = (y -> -y), the Z[sqrt -14] CM points,
sit at x^2 = (13 -+ 7 sqrt-7)/2 = -tau7^(+-7), tau7 = (1 + sqrt-7)/2 the Frobenius of the step over F_2 (STP.08); field Q(sqrt-7),
no real listener (X^14 has no real points). The two indefinite avatars carry the two non-K quadratic subfields of the genus field.
Why these fields: on each indefinite avatar X the full Atkin-Lehner quotient X/W is a line with four marked points (two images of
w2- or w7-fixed points, two images of listeners), and the double cover branched at all four is the genus-1 quotient by the free
involution: X0(14)/w2 = 14a2 and X^14/w7 = 14a1. The marked points are the 2-torsion of these curves, so the listener fields are the
2-torsion fields Q(sqrt Delta): Q(sqrt2) for 14a2 (Delta = 2^3 7^6) and Q(sqrt-7) for 14a1 (Delta = -2^6 7^3). In the models
y^2 = x(x^2 + 13x + 2^7) (14a1) and y^2 = x(x^2 - 26x - 7^3) (14a2) the two configurations are exchanged by the 2-isogeny, and
13^2 + 7^3 = 2^9 is the discriminant identity of 14a1 in this model.
Run: python3 checks/bod31_twin_listeners.py
"""
import cypari2
P = cypari2.Pari()
ok = []
def check(name, cond): ok.append(bool(cond)); print(('PASS ' if cond else 'FAIL ') + name)
check('X0(14) listeners: T^2 - 14T + 17 has roots 7 +- 4 sqrt2 and discriminant 2^7',
      int(P('poldisc(x^2 - 14*x + 17)')) == 2**7 and float(P('abs(subst(x^2 - 14*x + 17, x, 7 + 4*sqrt(2))) + abs(subst(x^2 - 14*x + 17, x, 7 - 4*sqrt(2)))')) < 1e-12)
check('X^14 model: Jacobian of y^2 = -x^4 + 13x^2 - 128 is 14a2 = [1,0,1,-36,-70] (Jac X^14 = X0(14)/w2)',
      list(P('ellminimalmodel(ellinit(ellfromeqn(y^2 + x^4 - 13*x^2 + 128)))[1..5]')) == [1, 0, 1, -36, -70])
check('X^14 listeners: x^4 - 13x^2 + 128 = (x^2 + tau7^7)(x^2 + conj(tau7)^7), tau7 = (1 + sqrt-7)/2',
      P('my(t = Mod(z, z^2 - z + 2)); lift(t^7 + (1 - t)^7) == -13 && lift(t^7 * (1 - t)^7) == 128'))
check('tau7^7 = (-13 + 7 sqrt-7)/2 is primitive of norm 2^7 (not divisible by 2 in Z[tau7])',
      P('my(t = Mod(z, z^2 - z + 2), u = lift(t^7)); [polcoef(u, 0), polcoef(u, 1)] == [-10, 7]'))   # -13/2 + 7/2 sqrt-7 = -10 + 7 tau7
check('no real listener on X^14: both values of x^2 are non-real', P('#select(r -> abs(imag(r)) < 1e-30, polroots(x^2 - 13*x + 128))') == 0)
def red(ai): return list(P('my(E = ellminimalmodel(ellinit(%s))); [E.a1, E.a2, E.a3, E.a4, E.a6]' % ai))
check('X^14/w7: (X, Y) = (-x^2, xy) maps y^2 = -x^4 + 13x^2 - 128 to Y^2 = X(X^2 + 13X + 2^7), which is 14a1 = [1,0,1,4,-6]',
      P('my(X = -x^2, Y2 = x^2*(-x^4 + 13*x^2 - 128)); Y2 == X^3 + 13*X^2 + 128*X') and red('[0,13,0,128,0]') == [1, 0, 1, 4, -6])
check('the 2-isogenous curve Y^2 = X(X^2 - 26X + 13^2 - 4*2^7) = X(X^2 - 26X - 7^3) is 14a2 = X0(14)/w2, and T -> 49(T - 2)/(T + 2) '
      'sends the X0(14) marks {2, -2, 7 +- 4 sqrt2} to its 2-torsion {0, oo, 13 +- 16 sqrt2}',
      red('[0,-26,0,-343,0]') == [1, 0, 1, -36, -70]
      and P('my(s = quadgen(8), f = T -> 49*(T - 2)/(T + 2)); f(7 + 4*s) == 13 + 16*s && f(7 - 4*s) == 13 - 16*s && f(2) == 0'))
check('listener fields = 2-torsion fields: disc(X^2 + 13X + 2^7) = -7^3 (Q(sqrt-7), 14a1), disc(X^2 - 26X - 7^3) = 2^11 (Q(sqrt2), 14a2); '
      '13^2 + 7^3 = 2^9; the configuration invariants mu = (dX/sum X)^2 are 2^9/13^2 and -7^3/13^2, summing to 1',
      int(P('poldisc(x^2 + 13*x + 128)')) == -7**3 and int(P('poldisc(x^2 - 26*x - 343)')) == 2**11 and 13**2 + 7**3 == 2**9
      and P('(poldisc(x^2 - 26*x - 343)/26^2) + (poldisc(x^2 + 13*x + 128)/13^2) == 1'))
print('\n%d/%d passed' % (sum(ok), len(ok)))
assert all(ok)
