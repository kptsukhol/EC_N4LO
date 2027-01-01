(* Self-energy insertions on either internal line of a diagonal ordered qqgg tree. *)
check[ok_,key_] := If[!TrueQ[ok],Print["check failed ",key];Exit[1]];
raw=StringSplit[StringReplace[Import["trees","Text"],WhitespaceCharacter->""],";"];
check[Length[raw]==8,"tagged tree rows"];
{inner,last}=Transpose[Partition[Factor /@ (ToExpression /@ raw),2]]/(2(d-2)^2);
check[Expand[inner-{s13^2 s14 s24,s13 s23 s24^2,0,0}]===ConstantArray[0,4],"middle current"];
check[Expand[last-{s12 s13 s14 s34,0,s13 s23(s13+s34)^2,s13^2 s14 s24}]===ConstantArray[0,4],"end current"];
check[Expand[u w+(s+w)^2+u s-(s+w)(u+s+w)]===0,"Dalitz sum"];
root=Nest[DirectoryName,ExpandFileName[$InputFileName],5];
source=Import[FileNameJoin[{root,"results/lean/n4lo_x31/vvr/vertex.json"}],"RawJSON"];
vertex=source["transverse_and_ward_traces"];
names={"GAABBJ","GABBAJ","GABABJ"};
coeff=Table[Factor[ToExpression[vertex[name]["T"]]/(2(2-d))],{name,names}];
check[Expand[First[coeff]-(d-2)^2 a22/4]===0,"rainbow"];
check[FreeQ[coeff,a4|a6],"one-scale propagators"];
(* Restore e^(2 EulerGamma e) / Gamma(1-e)^2 after removing S_Gamma^2. *)
g[n_]:=Gamma[1+n e];
bubble2=(g[1]g[-1]^3/(e Gamma[2-2e]))^2;
sunset=-g[2]g[-1]^5/(2(1-2e)e Gamma[3-3e]);
h=1-e;
V4=Exp[2 EulerGamma e]g[-1]^3 Gamma[2h]/(Gamma[4h]Gamma[3h]);
phase=V4 Exp[2 EulerGamma e] Cos[2Pi e]/g[-1]^2;
loops=coeff/.{a22->bubble2,a3->sunset,d->4-2e};
bet[a_,b_] := Gamma[a] Gamma[b]/Gamma[a+b];
(* (1-s12/x1)/s34, s12^(-a) s34^(-b). *)
middle[a_,b_] := bet[2h-1-b,2h-a]/bet[2h,2h] *
 Sum[(-1)^j bet[h-1-b,2h-a+j]/bet[h,2h] * bet[h-a+j,h]/bet[h,h],{j,0,1}];
(* T=s134, S=s13/T. T^(-2e) S^(-a) on top of the bare tree. *)
ang=bet[2h+1,2h-1-2e]/bet[2h,2h] * (4h-2e-1)/(2(3h-2e-1));
dalitz[a_] := Gamma[3h] Gamma[h-a]/(Gamma[3h-a]Gamma[h]) (1+h/(h-a-1));
tree[a_,b_] := 4(2h) middle[a,b]+8(2h) ang dalitz[a];
same=phase (tree[2e,0]+tree[0,2e]);
split=phase tree[e,e];
(* Expand log Gamma about integer arguments to depth 3 before summing. *)
gam[x_] := Module[{n=x/.e->0,a=Coefficient[x,e]},
  Exp[-a EulerGamma e+Sum[(-a e)^i Zeta[i]/i,{i,2,3}]] If[n>0,Product[i+a e,{i,1,n-1}],1/Product[i+a e,{i,n,0}]]];
exp[f_] := Module[{r,parts},
  r=Expand[f/.Gamma[x_]:>gam[Expand[x]]];
  parts=If[Head[r]===Plus,List@@r,{r}];
  Expand[Total[Normal[Series[#,{e,0,0}]]& /@ parts]]];
(* Keep enough positive orders of each scalar multiplier for the rational pole. *)
res=Join[exp[same #]& /@ loops,{exp[split First[loops]]}];
check[FreeQ[res,EulerGamma|_Gamma|_PolyGamma|_SeriesData|_Beta],"series"];
check[And@@(TrueQ[Exponent[#,e,Min]>=-3]& /@ res),"order"];
col[f_] := Association[Table[ToString[i]->ToString[Coefficient[f,e,i],InputForm],{i,-3,0}]];
out=AssociationThread[{"cchh","chhc","chch","cc_hh","sum"},col /@ Append[res,Total[res]]];
Print[out];
Export["diagonal.json",out,"RawJSON"];
