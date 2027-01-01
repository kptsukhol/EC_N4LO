(* J-last two-loop words and their conjugates, with their physical tags.
   Only the first tag survives for the J-last representative. *)
If[$VersionNumber<15,Exit[1]];
src=DirectoryName[$InputFileName];
base=src<>"/../../n4lo_x31/";
SetDirectory[Environment["X31VVR"]];
Get[base<>"vvstar/matrices.wl"];
gu=Outer[D,du,u];
matrices=Coefficient[gu,dl[#]]&/@{x,y,z,1-x,1-y,1-z};
matrices[[2]]-=2 IdentityMatrix[7];
Put[matrices,"V.m"];
cc=Normal@Series[Pi eps/Sin[Pi eps],{eps,0,6}];
bc=Table[SeriesData[eps,0,CoefficientList[v0,eps],0,7,1],{v0,{1,1,1,1,1-cc,0,0}}];
Put[bc,"V.c"];
tag=Get["tag.wl"];
weights=2x {1,e/(1-e)}.tag[[1]]/(x+y);
Put[Together[weights/.x->1-y-z],"V.row"];
raw=Import[src<>"/../../../../results/lean/n4lo_x31/vvr/vertex.json","RawJSON"];
amp=ToExpression[raw["transverse"]]/.d->4-2e;
g[n_]:=Gamma[1+n e];
master={
 (g[1] g[-1]^3/(e Gamma[2-2e]))^2,
 -g[2] g[-1]^5/(2(1-2e)e Gamma[3-3e]),
 g[-2] g[1] g[-1]^4 g[2]/(2(1-2e)e^2 Gamma[2-3e]),
 1/e^4-5 Pi^2/(6 e^2)-27 Zeta[3]/e-23 Pi^4/36};
coef=Coefficient[amp,#]&/@{a22,a3,a4,a6};
clean[expr_]:=Expand[Normal[Series[expr,{e,0,4}]]/.PolyGamma[k_Integer,j_Integer]:>(-1)^(k+1) k! (Zeta[k+1]-HarmonicNumber[j-1,k+1])];
stripped=Total[MapThread[clean[e^2 #1 #2]&,{coef,master}]];
If[Exponent[stripped,e,Min]=!=0||!FreeQ[stripped,EulerGamma|_Gamma|_PolyGamma|_SeriesData],Print[stripped];Exit[1]];
Print["e^2 vertex ",stripped];
(* Here the trace includes 1/(d-2), and the (-i)^2 loop factor is in the masters. *)
pref=Normal[Series[4 Cos[Pi e]Exp[Sum[((-1)^k-1-2^k) Zeta[k]e^k/k,{k,2,4}]] stripped/(1-2e),{e,0,4}]];
Put[Expand[pref],"V.pref"];
