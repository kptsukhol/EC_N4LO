(* Exact generic-d coefficients in the Kira master bases, retaining graph identity. *)
SetDirectory[Environment["VVDIR"]];
check[x_,why_] := If[!TrueQ[x],Print["Failed ",why];Exit[1]];
check[$VersionNumber>=15,"kernel"];
graphs=Import["graphs.json","RawJSON"];
extra=Flatten[Get/@FileNames["kira_close.m","close",Infinity]];
more=Flatten[(ToExpression/@(First[StringSplit[#," #"]]&/@Import[#,"Lines"]))&/@FileNames["masters.final","close",Infinity]];
reduce[fam_]:=Module[{path,g,rules,targets,lhs,sum,t,w,masters,make,output,final},
 path="results/"<>fam<>"/";
 output=path<>"reduced.json";
 If[FileExistsQ[output]||!FileExistsQ[path<>"kira_"<>fam<>".m"],Return[]];
 g=graphs[fam][[2]];
 rules=Get[path<>"kira_"<>fam<>".m"];
 check[ListQ[rules],"rules"];
 lhs=First/@rules;
 check[DuplicateFreeQ[lhs],"duplicate reductions"];
 targets=ToExpression/@Import[fam,"Lines"];
 final=ToExpression/@(First[StringSplit[#," #"]]&/@Import[path<>"masters.final","Lines"]);
 sum[proj_] := Total@KeyValueMap[ToExpression[#2]ToExpression[fam<>"["<>#1<>"]"]&,g[proj]];
 final=Union[final,more];
 t=Collect[sum["T"]/.rules/.extra,final,Factor]/(2(2-d));
 w=Collect[sum["W"]/.rules/.extra,final,Factor]/2;
 masters=Select[final,!FreeQ[{t,w},#]&];
 check[Complement[targets,Join[lhs,final]]=={},"missing reductions"];
 check[FreeQ[{t,w}/.Thread[final->0],v_[__]/;StringMatchQ[ToString[v],"v"~~DigitCharacter..]],"unknown master"];
 make[f_] := Association@Table[ToString[mi,InputForm]->ToString[Factor[Coefficient[f,mi]],InputForm],{mi,masters}];
 Print[fam," ",Length[rules]," ",Length[masters]];
 Export[output,<|"alpha"->make[t],"beta"->make[w]|>,"RawJSON"]
];
Scan[reduce,Keys[graphs]]
