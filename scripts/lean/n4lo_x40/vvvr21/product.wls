(* Canonical product of two-loop and one-loop scalar vectors.
   The global eps^-2 (1-2 eps)^-1 of the conjugate loop remains outside. *)
If[$VersionNumber<15,Exit[1]];
dir=DirectoryName[$InputFileName]<>"/../../n4lo_x31/";
SetDirectory[Environment["X31VVR"]];
Get[dir<>"vvstar/matrices.wl"];
gu=Outer[D,du,u];
matrices=Coefficient[gu,dl[#]]&/@{x,y,z,1-x,1-y,1-z};
Do[
 two=Get[Environment["CANONICAL"]<>"/"<>family<>".m"];
 c=Get[Environment["CANONICAL"]<>"/"<>family<>".c"];
 nn=Length[two[[1]]];
 lo=Min[#[[4]]&/@c];
 hi=Min[#[[5]]&/@c]-1;
 (* PE is an exactly factorized bubble or box. Its boundary is constant. *)
 If[family==="PE",hi=4;c=Table[SeriesData[eps,0,{v0},-4,5,1],{v0,{1,1,1,0}}]];
 If[hi-lo==7,
   c=MapIndexed[If[#[[5]]==hi+1,SeriesData[eps,0,Append[#[[3]],missing[family,First[#2]]],#[[4]],hi+2,1],#]&,c];
   c=c/.Get[family<>".support"];
   If[!FreeQ[c,_missing],Exit[1]];hi+=1];
 mat2=MapThread[KroneckerProduct[#1,IdentityMatrix[7]]+KroneckerProduct[IdentityMatrix[nn],#2]&,{two,matrices}];
 cc=Normal@Series[Pi eps/Sin[Pi eps],{eps,0,hi-lo}];
 bc=Flatten[Outer[Times,c,{1,1,1,1,1-cc,0,0}]];
 bc=Map[If[#===0,SeriesData[eps,0,{},hi+1,hi+1,1],#]&,bc];
 Print[family," CDR product ",Dimensions[mat2]," ",Min[#[[4]]&/@bc]," ",Min[#[[5]]&/@bc]];
 Put[mat2,family<>".m"];
 Put[bc,family<>".c"];
,{family,{"PA","NA","NB","PE"}}];
