(* Double self-energy insertions on identical trees, with all detector tags. *)
ClearAll["Global`*"];
If[$VersionNumber<15,Quit[2]];
dir=Last[$CommandLine];
rows=Import[FileNameJoin[{dir,"diagonal.json"}],"RawJSON"];
SetAttributes[check,HoldFirst];
check[b_]:=If[!TrueQ[b],Print["Failed ",HoldForm[b]];Quit[1]];
s={{0,s12,s13,s14},{s12,0,s23,s24},{s13,s23,0,s34},{s14,s24,s34,0}};
t={t1,t2,t3,t4};w={w1,w2,w3,w4};
perms=Prepend[#,1]&/@Permutations[{2,3,4}];
pair[i_,j_]:=UnitVector[4,i]+UnitVector[4,j];
sq[r_]:=Expand[r.s.r/2];
models={};
Do[
 {a,b}=Switch[k,0,{pair[1,2],pair[3,4]},1,{pair[1,4],{1,0,1,1}},2,{pair[3,4],{1,0,1,1}}];
 base=Switch[k,0,s12^2 s34 s14,1,s14 s12 (s13 s34+(s14+s13)^2),2,s34 s12 s13 s34];
 Do[AppendTo[models,{k,If[k==2,4,8],Sort[{a,a,b,b,i,j}],{i,j},(d-2)^4 base sq[i] sq[j]}],
 {i,{a,b}},{j,{a,b}}]
,{k,0,2}];
check[Length[rows]==16&&Count[rows,r_/;r["num"]=="0"]==4];
hits={};
Do[
 If[row["num"]=="0",Continue[]];
 den=row["den"];
 hard=Take[#,4]&/@Select[den,Take[#,-2]=={0,0}&];
 loop=Table[
   c=UnitVector[6,i];vv=Select[den,#[[i]]==1&];
   check[Length[vv]==2&&MemberQ[vv,c]];
   -Take[Total[vv],4]
 ,{i,5,6}];
 num=ToExpression[row["num"]];
 check[FreeQ[num,u|v]];
 check[Exponent[num/.Thread[t->h t]/.m->h m,h]<=1];
 check[Exponent[num/.Thread[w->h w]/.m->h m,h]<=1];
 (* The two bubble shifts are independent. *)
 pol=Factor[num/.Join[Thread[t->s.loop[[1]]/2],Thread[w->s.loop[[2]]/2],{m->loop[[1]].s.loop[[2]]/4}]];
 good={};
 Do[
  {k,n,expected,ins,rhs}=models[[i]];
  If[row["n"]!=n||Sort[hard[[All,p]]]!=expected||loop[[All,p]]!=ins,Continue[]];
  If[Expand[pol-(rhs/.Thread[Flatten[s]->Flatten[s[[p,p]]]]) ]===0,AppendTo[good,i]]
 ,{p,perms},{i,Length[models]}];
 check[Length[Union[good]]==1];
 AppendTo[hits,{row["index"],First[good]}]
,{row,rows}];
check[Sort[hits[[All,2]]]==Range[12]];
Print[hits];
vol=Exp[2EulerGamma e] Gamma[1-e]^3 Gamma[2-2e]/(Gamma[4-4e] Gamma[3-3e]);
bubble=Exp[EulerGamma e] Gamma[e] Gamma[1-e]^2/Gamma[2-2e];
bet[a_,b_]:=Gamma[a] Gamma[b]/Gamma[a+b];
middle[a_,b_]:=bet[1-2e-b,2-2e-a]/bet[2-2e,2-2e] *
 Sum[(-1)^k bet[-e-b,2-2e-a+k]/bet[1-e,2-2e] *
  bet[1-e-a+k,1-e]/bet[1-e,1-e],{k,0,1}];
ang[n_]:=bet[3-2e,1-(n+2)e]/bet[2-2e,2-2e]*(3-(n+4)e)/(2(2-(n+3)e));
dalitz[a_]:=Gamma[3-3e] Gamma[1-e-a]/(Gamma[3-3e-a] Gamma[1-e]) (1-(1-e)/(e+a));
series[x_,top_]:=Expand[FunctionExpand[Normal[Series[x,{e,0,top}]]]];
single=-2 (2-2e)^2 vol bubble Cos[Pi e] (middle[e,0]+middle[0,e]+2 ang[1](dalitz[e]+dalitz[0]));
lower=series[single,1];
check[Expand[lower-(6/e^2+65/e+486-95Pi^2/6+e(12393/4-2057Pi^2/12-298 Zeta[3]))]===0];
doubles=(2-2e)^3 vol bubble^2 {
 (middle[2e,0]+2middle[e,e]+middle[0,2e])/2,
 ang[2](dalitz[0]+2dalitz[e]+dalitz[2e])};
ans=series[#,0]&/@doubles;
check[FreeQ[ans,EulerGamma|_PolyGamma|_Gamma|_Beta]];
AppendTo[ans,Expand[Total[ans]]];
Print[InputForm[ans]];
Put[AssociationThread[{"middle","ends","total"},ans],FileNameJoin[{dir,"diagonal.wl"}]];
