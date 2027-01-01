If[$VersionNumber<15,Quit[1]];
check[t_,s_]:=If[!TrueQ[t],Print["Failed ",s];Quit[1]];
rows=Take[Import["spin.json","RawJSON"],-2];
tv=Together[ToExpression[rows[[1]]["odd"]]/y+ToExpression[rows[[2]]["odd"]]/z];
tree=Together[2Last[tv]/(y z (d-2)(x+y))];
Print[Factor[tree]];
(* Scalar bubbles through the single pole. Finite scalar boxes do not affect the check. *)
ab=Get["mat.wl"][[All,1;;7]];
tr={e,e(1-e lx),e(1-e ly),e(1-e lz),0,0,0};
t=tv/.d->4-2e/.z->1-x-y;
pole={-2,-1};sub={2lx-3,ly+lz-lx};
Do[
 diff=Together[(ab[[j]].tr/(1-2e)/.d->4-2e)-(pole[[j]]+e sub[[j]])t];
 check[AllTrue[diff,#===0||Exponent[Numerator[#],e,Min]-Exponent[Denominator[#],e,Min]>=2&],{"axial poles",j}];
,{j,2}];
(* Exact tree integral via x=t u, y=(1-t)u, z=1-u. *)
fac[n_,j_]:=If[n>=1,Product[m+j e,{m,1,n-1}],1/Product[m+j e,{m,n,0}]];
mom[{i_,j_,k_}]:=fac[i,-1]fac[j,-1]fac[i+j-1,-2]fac[k,-1]/(fac[i+j,-2]fac[i+j+k-1,-3]);
poly=Together[tree x y z (x+y)];
check[PolynomialQ[poly,{x,y,z}],"tree"];
r=Factor[Total[mom[First[#]]Last[#]&/@CoefficientRules[poly,{x,y,z}]]/.d->4-2e];
Print["NLO rational ",r];
check[Together[r+2(4e^5-19e^4+47e^3-51e^2+24e-4)/(e^2(e-1)(2e-1)(3e-2)(3e-1))]===0,"NLO"];
