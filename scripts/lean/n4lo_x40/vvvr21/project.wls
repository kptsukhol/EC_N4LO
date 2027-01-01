(* Multiply the one-loop rows and transform the two-loop scalar basis.
   Preserve the external relabeling on each term from the common Kira table. *)
If[$VersionNumber<15,Exit[1]];
SetDirectory[Environment["X31VVR"]];
check[t_,label_]:=If[!TrueQ[t],Print["FAIL ",label];Exit[1]];
two=Get["two.wl"];one=Get["one.wl"];
check[Dimensions[two]=={6,2,71}&&Dimensions[one]=={2,7},"tensor sizes"];
q2={x,y,z};v=Array[vv,7];
s={{0,1,2},{1,0,3},{2,3,0}};
labels=Permutations[Range[3]];
shifts=Table[With[{a=p[[1]],b=p[[2]],c=p[[3]]},{s[[a,b]],s[[a,c]],s[[b,c]]}],{p,labels}];
wts=Table[With[{sub=Thread[q2->q2[[p]]],perm=Ordering[Join[{1},1+p,4+p]]},
    Map[Together,(one[[All,perm]]/.sub)/.x->1-y-z,{2}]],{p,shifts}];
Put[wts,"permuted.wl"];
f=Environment["FAMILY"];
slots=<|"PA"->Range[18],"NA"->Range[19,40],"NB"->Range[41,69],"PE"->{70,71}|>[f];
t=Get[If[f==="PE","PE.t","anc/1to3/"<>f<>".t"]]/.eps->e;
amps=ArrayReshape[two[[All,All,slots]],{12,Length[slots]}]/.d->4-2e;
vvs=Map[Together,amps.t,{2}];
Put[vvs,f<>".amp"];
Print[f," basis change ",TimeUsed[]];
coef=Transpose[vvs].ArrayReshape[wts,{12,7}];
matrix=Map[Together,coef,{2}];
check[FreeQ[matrix,x|d],"variables"];
Print[f," projected ",ByteCount[matrix]," ",TimeUsed[]];
Put[matrix,f<>".full"];
