(* Spin-two DIS check, x = a CF. The g column is divided by
   f = 2 TF nf/CF before setting the closed-loop counting variable to zero.
   hep-ph/9605317, Table 2 and N=2 entries on pp. 29, 30, 34, 36, 38, 41.
   Omit fl11, fl11^g and additional powers of f or CA. *)
If[Floor[$VersionNumber] != 15, Quit[2]];
gqq = 8 x/3 - 112 x^2/27 + (-560/243 + 128 z3/3) x^3;
gqg = -2 x/3 - 74 x^2/27 + (-2155/243 + 32 z3/3) x^3;
c2q = 1 + x/3 + (-4189/810 + 96 z3/5) x^2;
c2g = -x/2 + (-4799/810 + 16 z3/5) x^2;
clq = 4 x/3 + (-1906/135 + 64 z3/5) x^2 +
      (-232798/1215 - 39424 z3/45 + 3584 z5/3) x^3;
clg = 2 x/3 + (-116/135 - 16 z3/5) x^2 +
      (51283/1215 + 928 z3/45 - 160 z5/3) x^3;

poly[p_, n_] := Expand[Normal[Series[p, {x, 0, n}]]];
mix = poly[-gqq/gqg, 2];
c2 = poly[c2q + mix c2g, 2];
cl = poly[clq + mix clg, 3];
(* Ratio of CJ/CT in the complex scalar and Dirac templates. *)
k = Cancel[(2/(d-2)/(2 d/(d-1)))/(tr/(d tr/2))];
ell = poly[(k cl/(c2 - cl + k cl) /. d -> 4), 3];
detector = Expand[1 - 3 ell];
MapThread[WriteString["stdout", #1, " = ", ToString[#2, InputForm], "\n"] &,
  {{"k", "mix", "C2", "CL", "L/R", "X"}, {k, mix, c2, cl, ell, detector}}];
(* Compare only after evaluating all coefficients, using Riembau and Son
   arXiv:2509.02669, Eqs. (9)-(10), with their coupling equal to 2a. *)
bench = 3 x - 15 x^2/2 + 8 (-541/80 - 358 z3/5 + 92 z5) x^3;
If[poly[ell (1 + 3 x - 3 x^2/2) - bench, 3] =!= 0, Quit[1]];
Quit[0];
