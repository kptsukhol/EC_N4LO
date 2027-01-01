(* Exact two-loop vertex times tree, in the bare a=alpha_s/(4 Pi) convention. *)
check[t_,label_] := If[!TrueQ[t],Print["FAIL ",label]; Exit[1]];
check[$VersionNumber >= 15,"Wolfram version"];
SetDirectory[Environment["X31VVR"]];
raw=Import["inputs.json","RawJSON"];
rules=Join[Get["results/va/kira_va.txt.m"],Get["results/vb/kira_vb.txt.m"]];
ids={va[1,1,0,1,1,0,0],va[0,0,1,1,0,0,1],va[1,1,0,1,0,0,1],va[1,1,1,1,0,1,1]};
ms={a22,a3,a4,a6};
project[a_] := Collect[Total@KeyValueMap[ToExpression[#1] ToExpression[#2]&,a] /. rules /. Thread[ids->ms],ms,Factor];
rows=Map[project,raw,{2}];
check[FreeQ[rows,_va|_vb],"unreduced target"];
ward=Factor[Total[Lookup[Values[rows],"W"]]];
check[ward===0,{"Ward",ward}];
amp=Collect[Total[Lookup[Values[rows],"T"]]/(2(2-d)),ms,Factor];
check[Factor[rows["GAABBJ"]["T"]/(2(2-d))-(2-d)^2 a22/4]===0,"repeated self energy"];
(* hep-ph/0507061v3, (1)-(6). Remove S_Gamma^2 and exp(2 i Pi e), include (-i)^2. *)
g[n_]:= Gamma[1+n e];
master={
 (g[1] g[-1]^3/(e Gamma[2-2e]))^2,
 -g[2] g[-1]^5/(2(1-2e)e Gamma[3-3e]),
 g[-2] g[1] g[-1]^4 g[2]/(2(1-2e)e^2 Gamma[2-3e]),
 1/e^4-5 Pi^2/(6 e^2)-27 Zeta[3]/e-23 Pi^4/36+(8 Pi^2 Zeta[3]-117 Zeta[5])e};
phase=8 Exp[3 EulerGamma e] Cos[2 Pi e]/g[-1]^3 *
 Gamma[2-e] g[-3]/Gamma[3-4e] Gamma[2-4e] g[-1]/Gamma[3-5e];
coeff=(Coefficient[amp,#]& /@ ms)/.d->4-2e;
valuation[f_]:=Exponent[Numerator[Together[f]],e,Min]-Exponent[Denominator[Together[f]],e,Min];
orders=1-(valuation /@ coeff);
check[Last[orders]<=1,"A6 depth"];
parts=MapThread[Normal@Series[phase #1 #2,{e,0,1}]&,{coeff,master}] /. PolyGamma[n_Integer,k_Integer]:>(-1)^(n+1) n! (Zeta[n+1]-HarmonicNumber[k-1,n+1]);
parts=Expand/@parts;
result=Total[parts];
check[FreeQ[result,EulerGamma|_Gamma|_PolyGamma|_SeriesData],"series constants"];
show[x_]:=ToString[x,InputForm];
col[x_]:=Association@Table[ToString[n]->show[Coefficient[x,e,n]],{n,-4,1}];
Print[orders," ",col[result]];
Export["vertex.json",<|
  "scope"->"bare VVR CF^3, J at either end, 20/60 virtual orderings",
  "master_order"->Map[show,ms],"master_required_through"->orders,
  "transverse_and_ward_traces"->Map[show,rows,{2}],
  "ward_sum"->show[ward],"transverse"->show[amp],
  "L3_by_master"->AssociationThread[show/@ms,col/@parts],
  "L3"->col[result]|>,"RawJSON"];
(* Compare the published crossed triangle to the integrated inclusive-cut table. *)
single=phase/(8 Gamma[2-e]g[-3]/Gamma[3-4e] Gamma[2-4e]g[-1]/Gamma[3-5e]) *
 g[-1] Gamma[-1-3e]/Gamma[-4e] Gamma[-1-4e] g[-1]/Gamma[-5e];
z2=Zeta[2]; z3=Zeta[3]; z5=Zeta[5];
v8={5/3,-35/3,185/3-85 z2/2,595 z2/2-100 z3-875/3,2495 z2^2/8-3145 z2/2+700 z3+3905/3,
 -17465 z2^2/8+2405 z2 z3+14875 z2/2-3700 z3-1156 z5-16835/3};
singleRes=Normal[Series[single Last[master],{e,0,1}]] /. PolyGamma[n_Integer,k_Integer]:>(-1)^(n+1) n! (Zeta[n+1]-HarmonicNumber[k-1,n+1]);
check[Expand[singleRes-v8.Table[e^n,{n,-4,1}]]===0,"VVRR8/x1 direct check"];
