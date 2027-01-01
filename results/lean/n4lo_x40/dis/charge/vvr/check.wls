(* Read only completed integrated charge rows, all in the same full Born convention. *)
If[Floor[$VersionNumber]!=15,Exit[1]];
check[v_,msg_]:=If[!TrueQ[v],Print["Failed ",msg];Exit[1]];
root=DirectoryName[$InputFileName];
dirs=AssociationMap[FileNameJoin[{root,#}]&,{"FFF","FFA","FAA","FFf","FAf"}];
If[!DirectoryQ[dirs["FFf"]],dirs["FFf"]=FileNameJoin[{root,"..","vvr_FFf"}]];
degrees={"FFF"->{8},"FFA"->{8},"FAA"->{2},"FFf"->{0,8/3},"FAf"->{0,4/3}};
leading=Association[degrees];
read[c_]:=Module[{v,n,t,a,b,err,d=dirs[c]},
 v=Get[FileNameJoin[{d,"series.wl"}]]; n=Get[FileNameJoin[{d,"numeric.wl"}]];
 {a,b,err}=Get[FileNameJoin[{d,"comparison.wl"}]];
 check[Keys[v]===Keys[n]&&Dimensions[Values[v]]==={5,8},c];
 t=v["VVR"];
 check[Expand[Total[Most[Values[v]]]-t]===ConstantArray[0,8],{c,"sum"}];
 check[Take[t,2+Length[leading[c]]]===Join[{0,0},leading[c]],{c,"leading poles"}];
 check[FreeQ[t,_H|_G|_Real]&&Max[Abs[N[t,60]-n["VVR"]]]<10^-40,{c,"slope"}];
 check[Length[a]===Length[b]===6&&Max[Abs[a-b]]<10^-39&&err<10^-39,{c,"helicity"}];
 Print[c," ",N[Last[t],15]," helicity residual ",err];t];
colors=Select[$CommandLine,KeyExistsQ[dirs,#]&];
If[colors==={},colors=Keys[dirs]];
Do[read[c],{c,colors}];
