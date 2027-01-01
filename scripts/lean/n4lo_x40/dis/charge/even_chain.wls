(* Physical charged-current longitudinal moment, CF f^n at order a^(n+1). *)
If[Floor[$VersionNumber]!=15,Exit[1]];
$HistoryLength=0;
check[test_,tag_]:=If[!TrueQ[test],Print["failed ",tag];Exit[2]];
fmt[x_]:=StringReplace[ToString[Expand[x],InputForm],"^"->"**"];
cut[x_,h_]:=Expand[Normal[Series[x,{ep,0,h}]]];
col[x_,lo_,hi_]:=Association@Table[ToString[k]->fmt[Coefficient[x,ep,k]],{k,lo,hi}];
p=4/3;
(* G[c,b] = Gamma[c+b ep], factoring out exp(-EulerGamma b ep). *)
g[b_]:=1+z2 b^2 ep^2/2-z3 b^3 ep^3/3;
gg[0,b_]:=g[b]/(b ep);
gg[c_,b_]:=g[b] Product[j+b ep,{j,c-1}]/;c>=1;
b[0]=cut[2 g[-1]^2/((1-2ep)gg[2,-3]),3];
piF=-4(1-ep)gg[0,1]g[-1]^2/((3-2ep)gg[2,-2]);
phase={1,2-6z2 ep^2,3-24z2 ep^2};
Do[
 y=gg[0,-n]gg[3,-2]/gg[3,-n-2];
 jn=g[-n-1]g[-1]gg[2,-1]g[-n-2]/(gg[2,-n-3]gg[3,-n-2]);
 b[n]=cut[16(1-ep)y jn piF^(n-1)phase[[n]]/((3-2ep)gg[2,-2]),3-n],
 {n,3}];
Do[
 ct[n]=Expand[Sum[Binomial[n,m](p/ep)^(n-m)b[m],{m,0,n-1}]];
 l[n]=Expand[b[n]+ct[n]];
 check[PolynomialQ[l[n],ep],{"poles",n}];
 x[n]=cut[-(3-2ep)l[n],3-n];
 rho[n]=Expand[Sum[p^(n-m)Coefficient[x[m],ep,n-m],{m,0,n}]],
 {n,0,3}];
(* Independent regulator: direct Mellin transform at d = 4. *)
mellin=Expand[Normal[Series[8 Exp[-5s/3](1-z2 s^2)/((1+s)^3 (2+s)^2),{s,0,3}]]];
Do[check[Expand[p^n n! Coefficient[mellin,s,n]-Coefficient[l[n],ep,0]]===0,{"Mellin",n}],{n,0,3}];
(* Compare to the lower soft/cut results only after computing all four orders. *)
check[cut[x[0],2]===Expand[-6-26ep+(-94+21z2)ep^2],"x1"];
check[cut[x[1],1]===Expand[136/3+(1250/3-44z2)ep],"x2"];
check[Expand[-3Coefficient[x[2],ep,0]/2-(5128/9-32z2)]===0,"aQ3"];
check[rho[1]===32/3&&rho[2]===232/27,"critical"];
out=Association@Table["F"<>StringJoin[ConstantArray["f",n]]-><|
 "bare_L"->col[b[n],-n,3-n],"coupling_CT"->col[ct[n],-n,3-n],
 "L"->col[l[n],0,3-n],"X"->col[x[n],0,3-n],"rho"->fmt[rho[n]],
 "aQ"->fmt[-3Coefficient[x[n],ep,0]/2]|>,{n,0,3}];
WriteString["stdout",ExportString[out,"RawJSON"],"\n"];
Exit[0];
