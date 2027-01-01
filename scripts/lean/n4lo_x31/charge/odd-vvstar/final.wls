If[$VersionNumber<15,Quit[1]];
$HistoryLength=0;
check[cond_]:=If[!TrueQ[cond],Print["Failed"]; Quit[1]];
cols={"FFF","FFA","FAA"};
raw=Get[#<>".result"]&/@cols;
rr=Get["constants.wl"];
ans=Expand[raw/.rr/.{Pi^n_ :>(6z2)^(n/2),Zeta[3]->z3,Zeta[5]->z5,Zeta[7]->z7}];
check[Dimensions[ans]==={3,8}&&FreeQ[ans,G|Pi|Zeta|_Real|_DirectedInfinity|Indeterminate]];
Print[Variables[Flatten@ans]];
fmt[x_]:=StringReplace[ToString[Expand[x],InputForm],"^"->"**"];
out=Association@Table[cols[[i]]-><|"VVstarR"->AssociationThread[ToString/@Range[-6,1],fmt/@ans[[i]]]|>,{i,3}];
(* Independent path split at 1/2 for every GPL. *)
nmax=210;
coeff[{}]=UnitVector[nmax+1,1];
coeff[w_]:=coeff[w]=With[{a=First[w],v=coeff[Rest[w]]},
 Prepend[If[a==0,Rest[v],Rest[FoldList[(#1-#2)/a&,0,Most[v]]]]/Range[nmax],0]];
half[w_]:=half[w]=N[coeff[w].(2^-Range[0,nmax]),70];
val[w__]:=val[w]=Sum[(-1)^k half[1-Reverse[Take[{w},k]]]half[Drop[{w},k]],{k,0,Length[{w}]}];
rules={z2->Zeta[2],z3->Zeta[3],z5->Zeta[5],z7->Zeta[7],ln2->Log[2],
 h31->val[0,0,-1,-1],h311->val[0,0,-1,-1,-1],h3111->val[0,0,-1,-1,-1,-1],
 h51->val[0,0,0,0,-1,-1],h511->val[0,0,0,0,-1,-1,-1],h331->val[0,0,-1,0,0,-1,-1]};
err=Max[Abs[Flatten[N[(ans/.rules)-(raw/.G->val),60]]]];
Print["residual ",err];check[err<10^-46];
Export["VVstarR.json",out,"RawJSON"];
