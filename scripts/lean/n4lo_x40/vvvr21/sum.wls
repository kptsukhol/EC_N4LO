(* The outer alphabet is {0,1,2}. Reduce the colored endpoint sums through
   weight seven, preserving higher-weight convergent GPLs exactly. *)
SetDirectory[Environment["X31VVR"]];
src=DirectoryName[$InputFileName]<>"/../../n4lo_x31/";
files=StringSplit[Environment["FAMILIES"]];
values=Get[#<>".value"]&/@files;
start=Min[First/@values];
If[!And@@(Length[Last[#]]===1-First[#]&/@values),Exit[1]];
raw=PadLeft[Last[#],1-start]&/@values;
raw={Expand[Total[raw]]};
If[!FreeQ[raw,_missing],Exit[1]];
(* Replace zeta(5,3) by a convergent weight-eight GPL for evaluation. *)
raw=raw/.Mzv[5,3]->G[0,0,0,0,1,0,0,1];
Get[src<>"vvstar/constants.wl"];
check[VectorQ[First[nr],NumberQ]];
Print["values ",First[nr]];
Print["GPLs ",Length[Union[Cases[red,_H,Infinity]]]];
If[Sort[files]===Sort[{"PA","NA","NB","PE"}],
 check[Take[First[red],3]==={0,0,-24}]];
Put[AssociationThread[Range[start,0],First[red]],"series.wl"];
Put[AssociationThread[Range[start,0],First[nr]],"series.numeric.wl"];
