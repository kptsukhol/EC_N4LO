(* Sum the signed detector maps against the full Kira export. *)
SetDirectory[Environment["VVDIR"]];
check[x_,why_] := If[!TrueQ[x],Print["Failed ",why];Exit[1]];
check[$VersionNumber>=15,"kernel"];
g=Import["graph.json","RawJSON"];
rules=Get["results/vp/kira_targets.m"];
check[ListQ[rules],"rules"];
lhs=First/@rules;
check[DuplicateFreeQ[lhs],"duplicate reductions"];
targets=ToExpression/@Import["targets","Lines"];
sum[proj_] := Total@KeyValueMap[ToExpression[#2]ToExpression["vp["<>#1<>"]"]&,g[proj]];
t=Collect[sum["T"]/.rules,_vp,Factor]/(2(2-d));
w=Collect[sum["W"]/.rules,_vp,Factor]/2;
masters=Sort@DeleteDuplicates@Cases[{t,w},_vp,Infinity];
check[Intersection[masters,lhs]=={},"chained reduction"];
check[Complement[targets,Join[lhs,masters]]=={},"missing reductions"];
make[f_] := Association@Table[ToString[mi,InputForm]->ToString[Factor[Coefficient[f,mi]],InputForm],{mi,masters}];
Print[Length[rules]," ",Length[masters]," ",masters];
Export["reduced.json",<|"den"->g["den"],"alpha"->make[t],"beta"->make[w]|>,"RawJSON"];
