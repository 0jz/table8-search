\\ Run slice T (0-based) of G slices. Set T, G, X before read("task.gp").
\\ Slices 0..G/2-1 run r13 (Eq1 + Eq3) over x in [-X, X];
\\ slices G/2..G-1 run r2 (Eq2) over x in [-X, -1] (x >= 0 has no Eq2 solutions).
read("range.gp");
{
  my(H = G \ 2, i, lo, hi, n, a, b, c, t0 = getwalltime());
  if (T < H,
    i = T; lo = -X; hi = X,
    i = T - H; lo = -X; hi = -1);
  n = hi - lo + 1;
  a = lo + (n * i) \ H;
  b = lo + (n * (i + 1)) \ H - 1;
  c = if (T < H, r13(a, b), r2(a, b));
  print("DONE slice=", T, " ", if (T < H, "r13", "r2"), " x=[", a, ",", b, "] hits=", c,
        " secs=", (getwalltime() - t0) \ 1000);
}
quit;
