(* At the six permuted external labels, sum amplitudes with the emitted gluon’s two-loop
   polarization replaced by p3 and the tree polarization by p1. The p3 tag and
   energy weight accompany both contractions. Group by equal master integrals. *)
srcDir=DirectoryName[$InputFileName];
SetDirectory[Environment["X31VVR"]];
ids=Import["ward.json","RawJSON"];
inv={{0,1-y-z,y},{1-y-z,0,z},{y,z,0}};
perms=Table[With[{a=p[[1]],b=p[[2]],c=p[[3]]},{y->inv[[a,c]],z->inv[[b,c]]}],{p,Permutations[Range[3]]}];
Do[
 rows=Join@@(Get[color<>"W/"<>#<>".wl"]&/@{"pa_total","na_total","nb_total","pe_extra"});
 If[Length[rows]!=71,Exit[1]];
 byId=GroupBy[Thread[{Flatten[ids],Flatten[rows/.perms]}],First->Last,Total];
 nonzero=Select[Factor/@byId,#=!=0&];
 If[Length[nonzero]>0,
    If[!ListQ[swapRow],Get[srcDir<>"/swap.wls"]];
    sub[p_]:=perms[[First@FirstPosition[Permutations[Range[3]],p]]];
    values=restoreDots[Lookup[byId,Range[Max[ids]]],sub];
    nonzero=Select[AssociationThread[Range[Max[ids]],Factor/@values],#=!=0&]];
 Print[color," residual ",Length[nonzero]," of ",Length[byId]," classes"];
 Put[nonzero,color<>"W/residual.wl"];
 If[Length[nonzero]>0,Print[Keys@nonzero];Exit[1]];
 ,{color,StringSplit[Environment["COLORS"]]}];
