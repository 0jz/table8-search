\\ Exhaustive x-range searches for Grechuk arXiv:2404.08518 Table 8 (ARXM-30111).
\\ k is the constant term (6, 2, 6 in the real equations); pass another k to plant
\\ a known solution as a self-test.
\\   Eq1: k + x^3 - y^2 + y^2 z^2 = 0           (k=6)
\\   Eq2: k + x^3 + x y + y^2 + y^2 z^2 = 0     (k=2)
\\   Eq3: k + x^3 + x y^2 z + z^2 = 0           (k=6)
\\ Each e-function returns every solution with that x, as [x,y,z] with y>=0, z>=0
\\ where the sign is free (Eq1: y,z; Eq2: z; Eq3: y). Degenerate x (constant
\\ term vanishes, infinitely many solutions) prints DEGEN and returns [].

ev1(x,y,z,k) = k + x^3 - y^2 + y^2*z^2;
ev2(x,y,z,k) = k + x^3 + x*y + y^2 + y^2*z^2;
ev3(x,y,z,k) = k + x^3 + x*y^2*z + z^2;

divs(F) = if(matsize(F)[1] == 0, [1], divisors(F));

\\ Eq1: y^2 (z^2 - 1) = N with N = -(x^3+k). y^2 runs over square divisors of N.
\\ F = factor(|N|) may be passed in to share work with Eq3.
e1(x, k=6, F=0) =
{
  my(N = -(x^3 + k), G, D, z, L = List());
  if (N == 0, print("DEGEN1 x=", x); return([]));
  if (F === 0, F = factor(abs(N)));
  G = F; for (i = 1, matsize(G)[1], G[i,2] \= 2);
  D = divisors(factorback(G));
  for (i = 1, #D,
    my(y = D[i]);
    if (issquare(N / y^2 + 1, &z),
      if (ev1(x,y,z,k) != 0, error("BUG1 ", [x,y,z]));
      listput(L, [x,y,z])));
  Vec(L);
}

\\ Eq2 times 4: (2y+x)^2 + (2yz)^2 = R with R = x^2 - 4x^3 - 4k.
\\ All representations of R as a sum of two squares via qfbsolve (flag 3 = all,
\\ including non-primitive; up to rotations, so we add all 8 sign/swap images).
e2(x, k=2) =
{
  my(R = x^2 - 4*x^3 - 4*k, S, L = List());
  if (R < 0, return([]));
  S = if (R == 0, [[0,0]], qfbsolve(Qfb(1,0,1), R, 3));
  for (i = 1, #S,
    my(p = S[i][1], q = S[i][2]);
    foreach ([[p,q],[-p,q],[p,-q],[-p,-q],[q,p],[-q,p],[q,-p],[-q,-p]], w,
      my(u = w[1], v = w[2], y, z);
      if ((u - x) % 2, next);
      y = (u - x) / 2;
      if (y == 0,
        if (v == 0 && ev2(x,0,0,k) == 0, print("DEGEN2 x=", x));
        next);
      if (v % (2*y), next);
      z = abs(v / (2*y));
      if (ev2(x,y,z,k) != 0, error("BUG2 ", [x,y,z]));
      listput(L, [x,y,z])));
  Vec(Set(L));
}

\\ Eq3 as a quadratic in z: roots z, z' with z z' = K = x^3+k and z + z' = -x y^2.
\\ So z runs over the signed divisors of K and y^2 = -(z + K/z)/x.
e3(x, k=6, F=0) =
{
  my(K = x^3 + k, D, y, L = List());
  if (K == 0, print("DEGEN3 x=", x); return([]));
  if (x == 0, return(if (issquare(-k), [[0,0,sqrtint(-k)]], [])));  \\ y is free then
  if (F === 0, F = factor(abs(K)));
  D = divs(F);
  for (i = 1, #D, foreach ([D[i], -D[i]], z,
    my(t = -(z + K/z));
    if (t % x == 0 && issquare(t / x, &y),
      if (ev3(x,y,z,k) != 0, error("BUG3 ", [x,y,z]));
      listput(L, [x,y,z]))));
  Vec(Set(L));
}

report(tag, S) = for (i = 1, #S, print(tag, " ", S[i]));

r1(a, b, k=6) = my(c = 0, S); for (x = a, b, S = e1(x,k); report("SOL1", S); c += #S); c;
r2(a, b, k=2) = my(c = 0, S); for (x = a, b, S = e2(x,k); report("SOL2", S); c += #S); c;
r3(a, b, k=6) = my(c = 0, S); for (x = a, b, S = e3(x,k); report("SOL3", S); c += #S); c;

\\ Eq1 and Eq3 both need factor(|x^3+6|): do them in one pass.
r13(a, b, k=6) =
{
  my(c = 0, F, S);
  for (x = a, b,
    my(K = x^3 + k);
    if (K == 0, print("DEGEN13 x=", x); next);
    F = factor(abs(K));
    S = e1(x,k,F); report("SOL1", S); c += #S;
    S = e3(x,k,F); report("SOL3", S); c += #S);
  c;
}
