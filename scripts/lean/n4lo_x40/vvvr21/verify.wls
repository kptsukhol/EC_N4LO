(* Reread the saved exact coefficients and move the numerical split point.
   This test is independent of the common path at 1/2 used in sum.wls. *)
If[$VersionNumber<15,Exit[1]];
SetDirectory[DirectoryName[$InputFileName]<>"/../../../../results/lean/n4lo_x40/vvvr21"];
exact=Get["series.wl"];reference=Get["series.numeric.wl"];
If[Keys[exact]=!=Range[-8,0]||Keys[exact]=!=Keys[reference],Exit[1]];
words=Union[Cases[exact,H[w__]:>{w},Infinity]];
If[!AllTrue[words,First[#]!=1&&Last[#]!=0&&SubsetQ[{-1,0,1},Union[#]]&&Length[#]<=8&],Exit[1]];
Print["convergent words ",Length[words]," ",Counts[Length/@words]];
nmax=290;
v[{}]=N[UnitVector[nmax+1,1],85];
v[w_]:=v[w]=With[{s=First[w],u=v[Rest[w]]},
 Prepend[If[s==0,Rest[u],Rest[FoldList[(#1-#2)/s&,0,Most[u]]]]/Range[nmax],0]];
a=N[(9/20)^Range[0,nmax],85];b=N[(11/20)^Range[0,nmax],85];
left[w_]:=left[w]=a.v[w];right[w_]:=right[w]=b.v[w];
val[w__]:=val[w]=Sum[(-1)^j right[1-Reverse[Take[{w},j]]]left[Drop[{w},j]],{j,0,Length[{w}]}];
fresh=N[Values[exact]/.H->val,60];
err=Max[Abs[fresh-Values[reference]]];
Print["max error ",err," finite ",Last[fresh]];
If[!TrueQ[err<10^-42],Exit[1]];
