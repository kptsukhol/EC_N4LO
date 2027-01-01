(* Run after secondary.py and two_point.wls. Each word uses the hJ crossed tree. *)
ClearAll["Global`*"];
If[$VersionNumber<15,Exit[2]];
{cache,out}=Take[$CommandLine,-2];
SetAttributes[assert,HoldAll];
assert[test_]:=If[!TrueQ[test],Print["Failed ",HoldForm[test]];Exit[1]];
get[name_]:=Get[FileNameJoin[{cache,"secondary",name}]];
save[name_,x_]:=Export[FileNameJoin[{out,name<>".wl"}],ToString[x,InputForm,PageWidth->Infinity]<>"\n","Text"];
raw=Import[FileNameJoin[{cache,"secondary","inputs.json"}],"RawJSON"];
rules=Join[get["results/va/kira_va.txt.m"],get["results/vb/kira_vb.txt.m"]];
masters={va[0,1,1,0,0,1,0],va[0,0,1,1,1,1,0],va[1,1,1,1,0,1,1],va[0,0,1,0,1,1,1]};
names={a3,a4,a6,a22};
projection[a_]:=Collect[(Total@KeyValueMap[ToExpression[#1]ToExpression[#2]&,a]/.rules/.Thread[masters->names])/(2(2-d)),names,Factor];
rows=projection/@raw;
assert[FreeQ[rows,_va|_vb]];
assert[Factor[rows["aJ-bAcBC"]-rows["aJ-bcBAC"]]===0];
assert[Factor[rows["aJ-bAcCB"]-rows["aJ-bcCAB"]]===0];
amp=Collect[Total[Values[rows]],names,Factor];
save["form_factor",Append[rows,"sum"->amp]];
Print[InputForm[amp]];
ga[a_]:=ga[a]=Module[{n=a/.e->0,c=Coefficient[a,e]},assert[IntegerQ[n]&&IntegerQ[c]&&(c!=0||n>0)];
 If[c==0,1,gm[c]]If[n>0,Product[j+c e,{j,n-1}],1/Product[j+c e,{j,n,0}]]];
g[a_,b_]:=ga[a+b-2+e]ga[2-e-a]ga[2-e-b]/(ga[a]ga[b]ga[4-2e-a-b]);
b0=g[1,1];
(* Crossed triangle from ../n4lo_x31/vvr/assemble.wls, with both 1/Gamma[1-e] restored. *)
mi={b0 g[1,e], b0 ga[2e]ga[1-2e]^2/ga[2-3e],
 (1/e^4-5 Pi^2/(6e^2)-27Zeta[3]/e-23Pi^4/36+(8Pi^2 Zeta[3]-117Zeta[5])e)/gm[-1]^2,b0^2};
moments=Get[FileNameJoin[{out,"moments.wl"}]];
volume=ga[1-e]^3 ga[2-2e]/(ga[4-4e]ga[3-3e]);
phase=volume Total[moments[2]]/(2-2e);
coeff=Factor[phase (Coefficient[amp,#]/.d->4-2e)]&/@names;
order[x_]:=Module[{a=Together[x]},Exponent[Numerator[a],e,Min]-Exponent[Denominator[a],e,Min]];
depth=-(order/@coeff);
Print["Required master orders ",depth];
assert[depth[[3]]<=1];
series[x_]:=Module[{lo=order[x],expanded,res},
 expanded=x/.gm[c_]:>Exp[-EulerGamma c e+Sum[(-c e)^n Zeta[n]/n,{n,2,-lo}]];
 res=Expand[Normal[Series[expanded Exp[4 EulerGamma e] Cos[2 Pi e],{e,0,0}]]];
 assert[FreeQ[res,EulerGamma|_gm|_Gamma]];res];
answer=AssociationThread[names,series/@(coeff mi)];
sum=Expand[Total[Values[answer]]];
Print[InputForm[sum]];
save["secondary",Append[answer,"sum"->sum]];
other=Get[FileNameJoin[{out,"series.wl"}]];
save["combined",Expand[other["sum"]+sum]];
routes=Import[FileNameJoin[{cache,"routing.json"}],"RawJSON"];
prefixes=Join[Keys[rows],Keys[KeyDrop[other,"sum"]]];
ids=Flatten@Table[word<>".hJ."<>ToString[i],{word,prefixes},{i,4}];
selected=Select[routes,MemberQ[ids,#["id"]]&];
assert[Sort[Lookup[selected,"id"]]===Sort[ids]];
groups=Union[Cases[Lookup[selected,"group"],_Integer]];
assert[Sort[Lookup[Select[routes,MemberQ[groups,#["group"]]&],"id"]]===
       Sort[Lookup[Select[selected,IntegerQ[#["group"]]&],"id"]]];
Export[FileNameJoin[{out,"coverage.json"}],<|"prefixes"->prefixes,"tree"->"hJ","tags"->Range[4],
  "groups"->groups,"master_order"->(ToString/@names),"master_required_through"->depth|>,"RawJSON"];
