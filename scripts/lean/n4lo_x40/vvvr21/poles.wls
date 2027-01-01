(* Independent abelian infrared prediction, before comparison. *)
If[$VersionNumber<15,Exit[1]];
base=DirectoryName[$InputFileName]<>"/../../../../results/lean/n4lo_x31/";
vvr=Get[base<>"vvr_integration/series.wl"]["VVR"];
mom[k_]:=mom[k]=4 Integrate[t u (Log[t]+Log[u])^k,{u,0,1},{t,0,1}]+4 Integrate[x Log[x]^k,{x,0,1}];
If[Table[mom[k],{k,0,2}] =!= {3,-2,5/2},Exit[1]];
beta[x_,y_]:=Gamma[x] Gamma[y]/Gamma[x+y];
tree=Exp[EulerGamma e]/Gamma[1-e] (4 beta[2-e,1-e]beta[2-2e,1-e]+4/(1-e)beta[2-e,1-2e]beta[1-e,1-e]);
tr=Expand[Normal[Series[tree,{e,0,2}]]/.PolyGamma[k_Integer,j_Integer]:>(-1)^(k+1)k! (Zeta[k+1]-HarmonicNumber[j-1,k+1])];
Print["tree ",tr];
If[Take[CoefficientList[tr,e],2]=!={3,35/2},Exit[1]];
f=-2/e^2+(-3+2h)/e;
(* The finite one-loop hard amplitude cancels at -4 in this combination. *)
op=Expand[Normal[Series[Cos[Pi e] f^3 + 3/e^2 Cos[2 Pi e] f^2,{e,0,-4}]]];
expected=Table[Expand[Total[Table[(mom[j]/mom[0])Coefficient[Coefficient[Expand[tr op],e,k],h,j],{j,0,2}]]-3vvr[[k+9]]],{k,-6,-4}];
Print["VVVR21 pole prediction ",expected];
SetDirectory[Environment["X31VVR"]];
If[FileExistsQ["series.wl"],
 measured=Get["series.wl"];
 If[Expand[Lookup[measured,Range[-6,-4]]-expected]=!={0,0,0},Exit[1]];
 Print["passed"]];
