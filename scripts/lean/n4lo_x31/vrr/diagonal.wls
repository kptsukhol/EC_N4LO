(* Evaluate the diagonal gg self-energy insertions. *)
ClearAll["Global`*"];
If[$VersionNumber<15, Exit[2]];
dir = Last[$CommandLine];
data = Import[FileNameJoin[{dir,"projected.json"}],"RawJSON"];
rows = Select[data,#["diagonal"]&];
SetAttributes[assert, HoldAll]; assert[x_] := If[!TrueQ[x], Print["check failed ",HoldForm[x]]; Exit[1]];
assert[ListQ[rows] && Length[rows]==2];
s = {{0,s12,s13,s14},{s12,0,s23,s24},{s13,s23,0,s34},{s14,s24,s34,0}};
t = {t1,t2,t3,t4};
orb[g_] := Module[{r,ss,num,den,expected,integrated,tagged},
 den = g["den"];
 r = First@First@Select[Tally[den],Last[#]==3&];
 ss = Take[r,4].s.Take[r,4]/2;
 tagged = ss===s12;
 assert[ss===s34 || tagged];
 expected = Join[ConstantArray[{1,1,0,0,0},2],ConstantArray[{0,0,1,1,0},2],
                 {r,{0,0,0,0,1},r+{0,0,0,0,1}}];
 assert[Sort[den]===Sort[expected] && g["tag"]==1];
 num = ToExpression["("<>g["num"]<>")"];
 assert[FreeQ[num,u] && Exponent[num/.Thread[t->h t],h]<=1];
 (* Exact tensor bubble average for (l^2,(l+P)^2). *)
 integrated = Factor[num /. Thread[t -> -s.Take[r,4]/2]];
 assert[Expand[integrated-4(2-d)(d-2)^2 s12^2 s34 s14 ss]===0];
 (* Cancel the repeated propagators, divide by x1(d-2), average over 3↔4. *)
 Factor[integrated/(s12^2 s34^2 ss (d-2) (s12+s13+s14)) /. s14 -> (v-s13) /. s13->v/2]
];
assert[orb/@rows===ConstantArray[Factor[-2(d-2)^2 v/((s12+v)s34)],2]];
(* Coupling-stripped phase volume and real part of massless bubble. *)
vol = Exp[2 EulerGamma e] Gamma[1-e]^3 Gamma[2-2e]/(Gamma[4-4e] Gamma[3-3e]);
bubble = Exp[EulerGamma e] Cos[Pi e] Gamma[e] Gamma[1-e]^2/Gamma[2-2e];
bet[a_,b_] := Gamma[a] Gamma[b]/Gamma[a+b];
moment[a_,b_] := bet[1-2e-b,2-2e-a]/bet[2-2e,2-2e] *
 Sum[(-1)^k bet[-e-b,2-2e-a+k]/bet[1-e,2-2e] *
  bet[1-e-a+k,1-e]/bet[1-e,1-e],{k,0,1}];
raw = -2 (2-2e)^2 vol bubble {moment[e,0],moment[0,e]};
series = Expand[FunctionExpand[Normal[Series[#,{e,0,1}]]]]& /@ raw;
assert[FreeQ[series,EulerGamma|_PolyGamma|_Gamma|_Beta]];
Print["s12 and s34 insertions = ",InputForm[series]];
Print["sum = ",InputForm[Expand[Total[series]]]];
Export[FileNameJoin[{dir,"slopes.txt"}],StringRiffle[ToString[NumberForm[N[Coefficient[#,e],40],38],OutputForm]& /@ series,"\n"],"Text"];

(* Separate validation subset with J at the end of the tree line. *)
ends = {};
Do[
 p = If[k==1,{1,0,0,1,0},{0,0,1,1,0}]; r = {1,0,1,1,0};
 ins = If[j==1,p,r];
 ds = Sort[{p,p,r,r,ins,{0,0,0,0,1},ins+{0,0,0,0,1}}];
 pos = Select[Range[Length[data]],data[[#]]["channel"]=="qqgg" && Sort[data[[#]]["den"]]===ds&];
 assert[Length[pos]==1];
 AppendTo[ends,First[pos]-1];
 pol = ToExpression["("<>data[[First[pos]]]["num"]<>")"];
 ss = If[k==1,s14,s34]; tt = s13+s14+s34;
 target = If[k==1,s13 s34+(s14+s13)^2,s13 s34];
 assert[Expand[pol - 4(2-d)^3 ss s12 target If[j==1,ss,tt]]===0],
 {j,2},{k,2}];
Print["end-current group indices (zero based) = ",ends];
ang = bet[3-2e,1-3e]/bet[2-2e,2-2e] (3-5e)/(2(2-4e));
dalitz[a_] := Gamma[3-3e] Gamma[1-e-a]/(Gamma[3-3e-a] Gamma[1-e]) (1-(1-e)/(e+a));
endRaw = -4 (2-2e)^2 vol bubble ang {dalitz[e],dalitz[0]};
endSeries = Expand[FunctionExpand[Normal[Series[#,{e,0,1}]]]]& /@ endRaw;
assert[FreeQ[endSeries,EulerGamma|_PolyGamma|_Gamma|_Beta]];
Print["end-current pair and triple = ",InputForm[endSeries]];
Print["all diagonal gg insertions = ",InputForm[Expand[Total[series+endSeries]]]];
