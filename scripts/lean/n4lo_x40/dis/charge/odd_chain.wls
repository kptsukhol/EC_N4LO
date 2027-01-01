(* Born-normalized nonsinglet charge dipole. Coefficients of a^n CF (TF nf)^(n-1).
   d=4-2 e. Input traces from charge_flow_detector_nf/sources.json. *)
If[$VersionNumber < 15, Exit[2]];
report[tag_,num_,x_] := WriteString[$Output,tag," ",num," ",ToString[InputForm[x]],"\n"];
assert[x_,tag_] := If[Expand[x] =!= 0, Print["FAIL ",tag," ",ToString[InputForm[Expand[x]]]];Exit[1]];
(* Shift Gamma functions to G[s] = Gamma[1+s e]. *)
gam[x_] := Module[{k=x/.e->0, s=Coefficient[x,e]},
 G[s] If[k>0, Product[j+s e,{j,1,k-1}],1/Product[j+s e,{j,k,0}]]];
G[0]=1;
bt[x_,y_] := gam[x] gam[y]/gam[x+y];
(* Strictly nested zeta values from shuffle, stuffle and duality. *)
mz[2,1]=Zeta[3]; mz[3,1]=Zeta[4]/4; mz[2,2]=3 Zeta[4]/4;
mz[2,1,1]=Zeta[4]; mz[2,1,1,1]=Zeta[5];
mz[3,1,1]=mz[4,1]=2 Zeta[5]-Zeta[2] Zeta[3];
mz[2,2,1]=mz[3,2]=3 Zeta[2] Zeta[3]-11 Zeta[5]/2;
mz[2,1,2]=mz[2,3]=9 Zeta[5]/2-2 Zeta[2] Zeta[3];
mz[k_] := Zeta[k];
comps[p_] := Flatten[Permutations /@ IntegerPartitions[p],1];
euler[m_] := Module[{r=m+3,h=m+2},
 Sum[e^p Sum[Sum[r^j h^(i-j),{j,0,i}]
  Total[((r-2)^Length[#] r^(p-i-Length[#]) mz[2+i,Sequence@@#])& /@ comps[p-i]],
 {i,0,p}],{p,0,3}]];
(* Reduce the three exceptional masters with both u,v in the denominator. *)
cross[m_,l_] := Module[{a=l+1-(m+1)e,al=l+1-m e,b=1-e,r=m+3,h=m+2,g,s,t,c1,c2,c3},
 g=G[-2]/G[-r]; s=-g/((m+1)e); t=g ev;
 c1=1/((1-(r-2)e)(1-(h-2)e)); c2=1/(e ((r-2)e-1)); c3=1/(e (1-(h-2)e));
 gam[a] gam[b]^2 gam[al]/gam[a+b] Switch[l,
  -1, s+m e t,
   0, t-g/((1-r e)(1-h e)),
   1, (r c1/2+c2+c3)s-c3 e t-Sum[gam[k-2e]/(gam[k-r e] (k-1-2e) (k-r e) (k-h e)),{k,1,2}]]];
mom[m_,l_,i_,j_] := Which[j>=0, Sum[Binomial[j,k] bt[l+i+2-(m+1)e,2-2e+k]
  bt[l+j-k+1-m e,2-2e+k] bt[1+k-e,1-e],{k,0,j}], i>=0, mom[m,l,j,i],True,cross[m,l]];
rem[m_,k_] := bt[-m e,3-2e] bt[1+k-(m+1)e,2-2e] bt[1-e,1-e] (2+k-(m+3)e)/(1+k-(m+2)e);
bubble = -4 (1-e)/(3-2e) gam[e] gam[1-e]^2/gam[2-2e];
(* c t^l u^i v^j / (2 e-3) from Wreg/((3-2e)t) *)
monomials={
 {16(e^2+e-1),1,-1,-1},{-16(e^2+e-1),0,0,-1},{8(e-1)^2,0,0,-2},
 {16(e-1)^2,0,-1,0},{16(e^2+2e-2),0,-1,-1},{8(e-1)^2,0,-2,0},
 {-8(e-1)^2,-1,1,-1},{16e(1-2e),-1,0,0},{16(1-e),-1,0,-1},
 {-8(e-1)^2,-1,-1,1},{16(1-e),-1,-1,0},{16(e-1),-1,-1,-1}};
(* Massless NLO real Gamma map in charge_flow_detector_nf/result.json *)
real[0]=-2(4e^5-19e^4+47e^3-51e^2+24e-4) G[-1]^2/
 (e^2 (e-1)(2e-1)(3e-2)(3e-1) G[-3]);
real[m_] := Factor[bubble^(m-1)/gam[2-2e] (
 Total[(#1 mom[m,#2,#3,#4])& @@@ monomials]/(2 e-3)
 +16 ((1-e-e^2)rem[m,1]-(1-e)^2 rem[m,0])/(3-2e))];
(* Virtual D1,D2 canceled propagators vanish. The longitudinal term is proportional to D1 D2. *)
d=4-2e;
vec={-2d+4,d^2-10d+16,-2d+4}/(d-2);
ax={-2d+4,d^2-14d+32,2d^2-18d+36}/(d-2);
tri[a_] := gam[a+e] gam[1-e-a]^2/gam[2-2e-a];
virt[m_,num_] := Factor[bubble^m (num.Table[tri[1+m e-j],{j,0,2}])];
(* Each integrated term has a single common Gamma monomial. Include MSbar exp[n gamma_E e] here. *)
expandBare[x_,m_,phase_] := Module[{g,r,lg,powers,dep=5},
 g=Cancel[x/(x/.G[_]->1)];
 r=Cancel[x/g];If[!FreeQ[r,G],Print["mixed Gamma powers"];Exit[1]];
 powers=Table[{j,Exponent[Numerator[g],G[j]]-Exponent[Denominator[g],G[j]]},{j,DeleteDuplicates[Cases[g,G[s_]:>s,Infinity]]}];
 assert[Total[Times@@@powers]-m-1,"MSbar"];
 lg=Sum[(-e)^k Zeta[k]/k Total[(#1^k #2)&@@@powers],{k,2,dep}];
 If[Exponent[Normal[Series[e^(m+2) Coefficient[r,ev],{e,0,1}]],e]>=0,Print["Euler depth"];Exit[1]];
 Expand[Normal[Series[e^(m+2) (r/.ev->euler[m]) phase Exp[lg],{e,0,dep}]]/e^(m+2)]];
Do[
 rr[m]=expandBare[real[m],m,If[m==0,1,Sin[m Pi e]/Sin[Pi e]]];
 vv[m]=expandBare[virt[m,vec+ax],m,Cos[(m+1) Pi e]];
 diff[m]=expandBare[virt[m,vec-ax],m,1];
 report["R",m,rr[m]]; report["V",m,vv[m]],
 {m,0,3}];
(* Chen & Czakon 2112.03795 (4.1-2), TF=1/2 converted to f=TF nf. *)
z={-4,2(-4/(3e)+2/9),4(8/(81e)-16/(27e^2)+52/81),
 8(-8/(27e^3)+4/(81e^2)+26/(81e)+5/9-16 Zeta[3]/27)};
ren[n_,fn_] := Expand[Sum[Binomial[n-1,m] (4/(3e))^(n-m-1) fn[m],{m,0,n-1}]];
raw[m_]:=rr[m]+vv[m];
Do[
 assert[Normal[Series[ren[n,diff],{e,0,0}]]-z[[n]],"vector minus axial"];
 xx[n]=Expand[ren[n,raw]+z[[n]]];
 If[!PolynomialQ[xx[n],e], Print["poles ",xx[n]];Exit[1]];
 report["Zns",n,z[[n]]]; report["X",n,xx[n]],{n,1,4}];
critical=Expand[Sum[(4/3)^(4-n) Coefficient[xx[n],e,4-n],{n,1,4}]];
report["critical",4,critical]; report["X numeric",4,N[xx[4],22]];
(* Compare the rational reduction directly with the cube integral's 3F2. *)
Do[
 Module[{a=l+1-(m+1)w,al=l+1-m w,b=2-2w,h=1-w,r=m+3,s=m+2,exact,eu,reduced},
  exact=Beta[a,b] Beta[h,h] Beta[al,b] HypergeometricPFQ[{1,b,a+h},{al+b,a+b},1];
  eu=HypergeometricPFQ[{1,1-2w,1-s w},{2-r w,2-s w},1]/((1-r w)(1-s w));
  reduced=(cross[m,l]/.{ev->eu,G[q_]:>Gamma[1+q w]})/.e->w;
  If[!TrueQ[Abs[N[exact/reduced,30]-1]<10^-23],Print["cross check failed ",m," ",l];Exit[1]]],
 {m,1,3},{l,-1,1},{w,{-1/8}}];
(* Independent comparisons after assembly, never inputs to renormalization. *)
Do[assert[Coefficient[euler[m],e,3]-{18,36,60}[[m]] Zeta[2] Zeta[3]-
 {207,474,915}[[m]] Zeta[5],"Euler sum"],{m,1,3}];
assert[xx[1]-e(21-24 Zeta[3])-e^2(157/2-14 Zeta[2]-36 Zeta[3]-36 Zeta[4])-
 e^3(1055/4-147 Zeta[2]/2-316 Zeta[3]/3-54 Zeta[4]-168 Zeta[5]+84 Zeta[2] Zeta[3]),"NLO"];
assert[xx[2]-16 Zeta[3]-e(-2438/27+16 Zeta[2]/3+176 Zeta[3]+24 Zeta[4])-
 e^2(-61099/81-320 Zeta[2] Zeta[3]+158 Zeta[2]+776 Zeta[3]+264 Zeta[4]+592 Zeta[5]),"NNLO"];
assert[Coefficient[xx[3],e,0]+1216 Zeta[3]/9,"N3LO"];
WriteString[$Output,"Checks passed\n"];
Exit[0];
