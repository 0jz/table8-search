\\ Elliptic-curve families for the Table 8 equations (ARXM-30111).
\\ Each family fixes one variable at c >= 0 (the equations only see c^2) and turns
\\ the rest into a curve E_c. Integral points come from ellrank generators,
\\ saturated, then every combination with coefficients in [-N, N] plus each
\\ torsion point. Not complete: it misses points outside the box, and curves
\\ whose rank ellrank cannot pin down are reported as RANKUNK.
\\ k is the constant term (6 for fam 1, 11, 3; 2 for fam 2); change it to plant
\\ a known solution as a self-test.
\\
\\ fam 1  Eq1, y=c:  W^2 = X^3 + c^2 - k,             [0,0,0,0,c^2-k]; x=-X, z=W/c
\\ fam 11 Eq1, z=c:  d=c^2-1, V^2 = U^3 - k d^3,      [0,0,0,0,-k d^3]; x=-U/d, y=V/d^2
\\ fam 2  Eq2, z=c:  m=1+c^2, v^2 - u v = u^3 - k m^3, [-1,0,0,0,-k m^3]; x=-u/m, y=v/m^2
\\ fam 3  Eq3, y=c:  Z^2 - c^2 X Z = X^3 - k,          [-c^2,0,0,0,-k]; x=-X, z=Z

ev1(x,y,z,k) = k + x^3 - y^2 + y^2*z^2;
ev2(x,y,z,k) = k + x^3 + x*y + y^2 + y^2*z^2;
ev3(x,y,z,k) = k + x^3 + x*y^2*z + z^2;

EFF = 1;     \\ ellrank effort
TLIM = 900;  \\ seconds per curve before giving up (reported as TIMEOUT)

famcurve(fam, c, k) =
{
  my(d = c^2 - 1, m = 1 + c^2);
  if (fam == 1,  return([0,0,0,0,c^2-k]));
  if (fam == 11, return([0,0,0,0,-k*d^3]));
  if (fam == 2,  return([-1,0,0,0,-k*m^3]));
  if (fam == 3,  return([-c^2,0,0,0,-k]));
  error("unknown family ", fam);
}

\\ Integral point P=[X,Y] on E_c -> [x,y,z] solving the equation, or 0.
topoint(fam, c, P, k) =
{
  my(X = P[1], Y = P[2], d = c^2 - 1, m = 1 + c^2, s, e);
  if (type(X) != "t_INT" || type(Y) != "t_INT", return(0));
  if (fam == 1,  if (c == 0 || Y % c, return(0)); s = [-X, c, Y / c];          e = ev1(s[1],s[2],s[3],k));
  if (fam == 11, if (X % d || Y % d^2, return(0)); s = [-X / d, Y / d^2, c];   e = ev1(s[1],s[2],s[3],k));
  if (fam == 2,  if (X % m || Y % m^2, return(0)); s = [-X / m, Y / m^2, c];   e = ev2(s[1],s[2],s[3],k));
  if (fam == 3,  s = [-X, c, Y];                                              e = ev3(s[1],s[2],s[3],k));
  if (e != 0, error("BUG fam ", fam, " c=", c, " P=", P, " -> ", s));
  s;
}

\\ All torsion points (identity included).
alltors(E) =
{
  my(t = elltors(E), g = t[3], n = t[2], L = List());
  if (#g == 0, return([[0]]));
  if (#g == 1, for (a = 0, n[1]-1, listput(L, ellmul(E, g[1], a))); return(Vec(L)));
  for (a = 0, n[1]-1, for (b = 0, n[2]-1,
    listput(L, elladd(E, ellmul(E, g[1], a), ellmul(E, g[2], b)))));
  Vec(L);
}

MAXCOMB = 200000;  \\ cap on (2N+1)^rank; N is lowered for high rank (printed)

\\ Search one curve. X = extra points (e.g. a Heegner point).
\\ Returns [rank lower, rank upper, list of solutions, N used].
curve(fam, c, N, k, X = []) =
{
  my(E = ellinit(famcurve(fam, c, k)), R, G, T, r, s, sols = List(), seen = Map());
  if (E.disc == 0, return([0, 0, [], N]));    \\ singular: k or c degenerate
  R = ellrank(E, EFF);
  G = concat(R[4], X);
  for (i = 1, #G, if (!ellisoncurve(E, G[i]), error("BUG point not on curve ", G[i])));
  if (#G, G = ellsaturation(E, G, 100));
  T = alltors(E);
  r = #G;
  while (N > 1 && (2*N+1)^r > MAXCOMB, N--);
  forvec (v = vector(r, i, [-N, N]),
    my(P = [0]);
    for (i = 1, r, if (v[i], P = elladd(E, P, ellmul(E, G[i], v[i]))));
    for (j = 1, #T,
      my(Q = elladd(E, P, T[j]));
      if (Q != [0],
        s = topoint(fam, c, Q, k);
        if (s && !mapisdefined(seen, s), mapput(seen, s, 1); listput(sols, s)))));
  [R[1], R[2], Vec(sols), N];
}

\\ Analytic rank (numerical L-series) and, if it is 1, a Heegner generator.
\\ Analytic rank 0 or 1 equals the rank (Gross-Zagier, Kolyvagin).
anarank(fam, c, k) =
{
  my(E = ellinit(famcurve(fam, c, k)), a = ellanalyticrank(ellminimalmodel(E))[1]);
  [a, if (a == 1, ellheegner(E), 0)];
}

\\ Runs f() with the time limit. Timeouts and stack overflows come back as an
\\ error object (the curve is then reported, not silently dropped); any other
\\ error is re-raised.
timed(f) = iferr(alarm(TLIM, f()), e, e);
istimeout(x) = type(x) == "t_ERROR" && (errname(x) == "e_ALARM" || errname(x) == "e_STACK" || errname(x) == "e_STACKTHREAD" || error(x));

\\ Run family fam for c in [c0, c1] with stride (to interleave slices).
run(fam, c0, c1, N, k = if (fam == 2, 2, 6), step = 1) =
{
  my(hits = 0, unk = 0, tmo = 0, an = 0, res, a, res2);
  forstep (c = c0, c1, step,
    if (fam == 1 && c == 0, next);           \\ y=0 gives x^3=-k
    if (fam == 11 && c == 1, next);          \\ d=0 gives x^3=-k
    my(t0 = getwalltime());
    res = timed(() -> curve(fam, c, N, k));
    if (istimeout(res), print("TIMEOUT fam=", fam, " c=", c, " (", errname(res), ")"); tmo++; next);
    if (res[1] < res[2],
      a = timed(() -> anarank(fam, c, k));
      if (!istimeout(a) && a[1] <= 1 && a[1] >= res[1],
        if (a[1] == 1 && res[1] == 0,
          res2 = timed(() -> curve(fam, c, N, k, [a[2]]));
          if (!istimeout(res2), res = res2; res[1] = 1; res[2] = 1),
          res[1] = a[1]; res[2] = a[1]));
      if (res[1] == res[2],
        print("RANKAN fam=", fam, " c=", c, " analytic rank ", a[1]); an++,
        print("RANKUNK fam=", fam, " c=", c, " rank ", res[1], "-", res[2],
              if (istimeout(a), Str(" (analytic: ", errname(a), ")"), Str(" (analytic rank ", a[1], ")"))); unk++));
    if (res[4] < N, print("NREDUCED fam=", fam, " c=", c, " N=", res[4]));
    for (i = 1, #res[3], print("FOUND fam=", fam, " c=", c, " [x,y,z]=", res[3][i]); hits++);
    print("CDONE fam=", fam, " c=", c, " rank ", res[1], "-", res[2], " N=", res[4],
          " secs=", (getwalltime() - t0) \ 1000));
  print("FAMDONE fam=", fam, " c=[", c0, ",", c1, "] step=", step, " N=", N, " k=", k,
        " hits=", hits, " rankan=", an, " rankunk=", unk, " timeout=", tmo);
  hits;
}
