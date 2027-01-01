If[$VersionNumber<15,Quit[1]];
dir=FileNameJoin[{DirectoryName[$InputFileName],"..","vvstar"}];
Get[FileNameJoin[{dir,"matrices.wl"}]];
check[cond_]:=If[!TrueQ[cond],Print["Failed ",HoldForm[cond]]; Quit[1]];
Get[FileNameJoin[{dir,"rational.wl"}]];
jj=ibp[Get["Singlet.wl"]/.{x->1-r,z->r-y},y,poles,inner];
kk=outerSeries[jj,outer,7];
(* The integral of dV/dy vanishes. Its rows A J=0 complete the r=1 reduction. *)
a=Join[Sequence@@Normal[inner],2];
Do[check[MatrixRank[Join[a,a.res]]==MatrixRank[a]],{res,outer}];
aux=Join[Normal[outer[[2]]],a];
coef=Transpose[LinearSolve[Transpose[aux],Transpose[kk[[All,2]]]]];
check[coef.aux==kk[[All,2]]];
kk[[All,2]]=coef[[All,1;;112]].outer[[2]];
Put[kk,"Singlet.series"];
