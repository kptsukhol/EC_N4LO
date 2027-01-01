(* Compare literal first derivatives to Magerya and Pikelner, arXiv:1910.07522. *)
SetDirectory[Environment["X31VVR"]];
check[t_,label_] := If[!TrueQ[t],Print["FAIL ",label]; Exit[1]];
check[$VersionNumber>=15,"version"];
fix=Dispatch[Join@@(Get/@FileNames["kira_*.m",FileNames[{"declose*/results/*","de/results/*"}]])];
Do[
 ints=ToExpression/@Import["basis/"<>f<>".txt","Lines"];
 rules=Dispatch@Get["de/results/"<>f<>"/kira_"<>f<>".txt.m"];
 inds=ToExpression@First@StringSplit[#]& /@ Import["de/results/"<>f<>"/masters.final","Lines"];
 matrix[v_]:=Module[{vec=(v/.rules)//.fix,m},
   m=Table[Coefficient[expr,i],{expr,vec},{i,inds}];
   check[Union[Expand[m.inds-vec]]=={0},"DE on foreign basis"];
   m];
 base=matrix[ints];
 Do[
  calc=matrix[Get["de/"<>f<>".d"<>axis]];
  published=Get["anc/1to3/"<>ToUpperCase[f]<>".m"<>axis]/.{y->2,z->3,eps->2-d/2};
  diff=Map[Together,calc-published.base,{2}];
  bad=Select[Range[Length[ints]],Union[diff[[#]]]=!={0}&];
  Print[f," d",axis," inconsistent masters ",bad];
  check[bad==={},"master identity"],{axis,{"y","z"}}],
 {f,{"pa","na","nb"}}];
