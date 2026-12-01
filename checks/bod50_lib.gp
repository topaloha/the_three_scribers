Dd = [1, 2, 3, 6, 7, 14, 21, 42];
etav(tau) = vector(8, j, log(abs(eta(Dd[j]*tau, 1))));
rels(X, dig) =
{
  my(n = #X, C = 10^dig, M = matrix(n + 1, n), B, out = List());
  for (i = 1, n, M[i, i] = 1; M[n + 1, i] = round(C*X[i]));
  B = M * qflll(M);
  for (j = 1, n, if (abs(B[n + 1, j]) < 100, my(v = B[1..n, j]); if (abs(X*v) < 10^(-dig + 3), listput(out, v))));
  if (#out, Mat(Vec(out)), matrix(n, 0));
}
aquant(Rel, row, zrows) =
{
  my(Z, K, R2, Ru, Y, S, cs, den, c0, smp = 0);
  if (#Rel == 0, return([0, 0, 0]));
  Z = matrix(#zrows, #Rel, i, j, Rel[zrows[i], j]);
  K = matkerint(Z);
  if (#K == 0, return([0, 0, 0]));
  R2 = Rel * K; Ru = R2[1..7, ];
  if (matrank(Ru) == 0, return([0, 0, 0]));
  Y = matkerint(Ru~);
  S = if (#Y == 0, matid(7), matkerint(Y~));
  cs = vector(#S, j, my(lam = matinverseimage(Ru, S[, j])); -(R2[row, ] * lam));
  if (#select(c -> c != 0, cs) == 0, return([#S, 0, 0]));
  den = lcm(apply(denominator, cs)); c0 = gcd(apply(c -> c*den, cs)) / den;
  for (j = 1, #S, if (cs[j] != 0, smp = [S[, j]~, cs[j]]; break));
  [#S, c0, smp];
}

\\ 3-isogeny descent helpers (curve C with a rational 3-torsion point T)
Fx(C, Q) = C.a1*Q[2] - (3*Q[1]^2 + 2*C.a2*Q[1] + C.a4);
Fy(C, Q) = 2*Q[2] + C.a1*Q[1] + C.a3;
onnode(C, Q, p) = (Fx(C, Q) % p == 0) && (Fy(C, Q) % p == 0);
tamat(EL, p) = my(nf = EL.nf, d = idealprimedec(nf, p)); vector(#d, j, elllocalred(EL, d[j])[4]);
islcube(bnf, pr, u) = my(c = nfalgtobasis(bnf, u), dd = denominator(c)); nfislocalpower(bnf, pr, c*dd^3, 3);
