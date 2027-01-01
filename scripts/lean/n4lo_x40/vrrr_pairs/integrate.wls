(* Analytic exchange self-energies on the four-physical-mass supports. *)
ClearAll["Global`*"];
If[$VersionNumber<15, Exit[2]];
SetDirectory[Last[$CommandLine]];
src=Import["self.json","RawJSON"];
SetAttributes[assert,HoldAll];
assert[expr_]:=If[!TrueQ[expr],Print["Failed ",HoldForm[expr]];Exit[1]];
assert[Length[src]===50];
assert[Lookup[src,"insertion"]===Flatten[ConstantArray[{"25","1345","134","134","1345","15","1345","1345","45","35"},5]]];
pol=ToExpression/@Lookup[src,"num"];
h=1-e;
ga[x_]:=ga[x]=Module[{n=x/.e->0,k=Coefficient[x,e]},assert[IntegerQ[n]&&IntegerQ[k]&&(n>0||k!=0)];
 If[k==0,1,gm[k]] If[n>0,Product[j+k e,{j,n-1}],1/Product[j+k e,{j,n,0}]]];
rf[_,0]=1;
rf[x_,n_]:=ga[x+n]/ga[x];
bt[a_,b_,i_,j_]:=rf[a,i]rf[b,j]/rf[a+b,i+j];
root[m_,n_,i_,j_,k_]:=rf[(m-1)h,i+k]rf[n h,j]/rf[(m+n-1)h,i+j+k]*
 rf[m h,i]rf[(n-1)h,j]/rf[(m+n)h,i+j];
angular[m_,n_,i_,j_]:=root[m,n,i,j,0]-root[m,n,i,j,1];
sum[p_,vars_,func_] := Total[(Last[#] Apply[func,First[#]])& /@ CoefficientRules[Expand[p],vars]];
tri[a_,b_,c_] := rf[h,a]rf[h,b]rf[h,c]/rf[3h,a+b+c];
mixed[t_,a_,b_] := Module[{N0=pol[[t]],res},
 (* Average s_i5 by its symmetry on branch 25. *)
 res=Cancel[N0/(s14 s34 s25^2)];
 If[t==11,
   res=Expand[res/.{s12->(s13+s14)/2,s23->(s13+s34)/2,s24->(s14+s34)/2}];
   res*=angular[2,3,-b,-2-a],
   res=Cancel[res s25/(2 {s15,0,s35,s45}[[Ceiling[t/10]]])];
   res*=angular[3,2,-1-a,-1-b]];
 sum[Cancel[res s14 s34],{s13,s14,s34},Function[{i,j,k},tri[i,j-1,k-1]]]
];
(* Four-body measure at d=4 and for a convergent test at d=16. *)
cut[0]=Zeta[2];cut[k_]:=cut[k]=2/k^2-cut[k-1];
SetAttributes[finiteSum,HoldAll];
finiteSum[expr_,iter__]:=Total[Flatten[Table[expr,iter]]];
phi[k_,n_] := phi[k,n] = Module[{a,j,b,H=n+1},
 (* Mapped pair mass u lies between max(0,x+y-1) and xy.
    Density u^n (xy-u)^n (1+u-x-y)^n, measured against 1/(xy). *)
 finiteSum[(-1)^(a+j) Binomial[n,a]Binomial[n,j]*
   With[{r=2n+k+a-j+1,s=n-a},
   (finiteSum[(-1)^(j-l) Binomial[j,l] finiteSum[Binomial[l,b]/((r+s+b)(r+s+l-b)),{b,0,l}],{l,0,j}]-
      If[s==0,cut[r+j],
       finiteSum[Binomial[s-1,b] Beta[s+r+j+b+1,s-b]/(r+j+b+1),{b,0,s-1}]])/r],
   {a,0,n},{j,0,n}]/(Beta[2H,2H]Beta[H,2H]Beta[H,H])];
av[i_,j_] := bt[2h,2h,i+j,0]bt[h,2h,i,0];
xy[i_,j_,k_] := Switch[{i,j},
 {0,0},mm[k],
 {1,0}|{0,1},av[k,-1],
 {1,1},av[k,0],
 {2,0}|{0,2},(av[k+1,-1]+av[k,-1]-av[k,0]+av[k+1,-2])/2];
(* The jet moment with tag inside the 1345 system. *)
jet[col_,a_]:=Module[{p,inner,w},
 p=Expand[Sum[pol[[col+10(k-1)]]/{s12,s12,s23,s24,s25}[[k]],{k,5}]];
 assert[FreeQ[p,s12|s23|s24|s25]];
 p=Cancel[p/(s13+s14+s15+s34+s35+s45)];
 assert[PolynomialQ[p,{s13,s14,s15,s34,s35,s45}]];
 inner=Switch[col,
 2,
  (* 134 recoils against 5, only one power of spectator dot products. *)
  assert[Exponent[p/.{s15->w s15,s35->w s35,s45->w s45},w]<=1];
  p=p/.{s15->yy (s13+s14)/2,s35->yy (s13+s34)/2,s45->yy (s14+s34)/2};
  sum[p,{s13,s14,s34,yy},Function[{i,j,k,m},
      tri[i,j-1,k-1]bt[2h,2h,i+j+k-4-a-m,m]]],
 7,
 p=Cancel[p/s45];
 assert[Expand[p-4 (d-2)^2 (4s13 (s15+s35)+(d-4)(s15 s34+s14 s35+2 s15 s35)+(8-d)s13 s45)]===0];
 p=Expand[4(d-2)^2 (2(1+u-x-y)(x+y-2u)+(d-4)(x-u)(y-u)+
 (8-d)(1+u-x-y)u)];
 sum[p,{x,y,u},Function[{i,j,k},xy[i,j,k-1-a]]],
 5|8,
  (* The common pair and the crossing pair. *)
  w=If[col==5,s15,s35];
  p=Cancel[p/w];
  If[col==8,p=p/.{s15->s35,s35->s15,s14->s34,s34->s14}];
  p=p/.{s15->u z,s34->uu zz r,s14->u zz v,s45->u zz vv,
    s13->uu(v rr+z vv r+2 t),s35->uu(vv rr+z v r-2 t)};
  sum[p,{u,uu,z,zz,r,rr,v,vv,t},Function[{i,j,k,m,n,o,f,g,b},
    If[OddQ[b],0,Pochhammer[1/2,b/2]/rf[h,b/2]bt[2h,2h,i-2-a,j-1]*
      bt[h,2h,k-1-a+b/2,m-1]bt[h,h,n-1+b/2,o+b/2]bt[h,h,f+b/2,g+b/2]]]]
 ];
 inner angular[4,1,-2-e,0]
];
assert[pol[[1;;50;;10]]==pol[[3;;50;;10]]];
Do[assert[pol[[First[pair];;50;;10]]==pol[[Last[pair];;50;;10]]],{pair,{{2,4},{5,6},{7,9},{8,10}}}];
vol=ga[h]^4 ga[2h]/(ga[4h]ga[5h]);
bubble=ga[e]ga[h]^2/ga[2h];
weights={Total[mixed[#,0,e]&/@{1,11,21,31}],Total[mixed[#,e,0]&/@{1,11,21,31}],
 jet[2,0],jet[2,e],jet[5,0],jet[5,e],jet[7,0],jet[7,e],jet[8,0],jet[8,e]};
assert[FreeQ[weights,s12|s13|s14|s15|s23|s24|s25|s34|s35|s45]];
weights=Factor[weights/.d->4-2e];
assert[Sort[DeleteDuplicates[Cases[weights,_mm,Infinity]]]==Sort[{mm[0],mm[-e]}]];
finite=weights/.mm[k_]:>phi[k/.e->0,0];
assert[And@@(TrueQ[Exponent[Numerator[#],e,Min]>Exponent[Denominator[#],e,Min]||#===0]& /@ (Cancel/@(weights-finite)))];
control=N[weights/.e->-6/.mm[k_]:>phi[k,6]/.gm[c_]:>Gamma[1-6c],30];
assert[VectorQ[control,NumberQ]];
Export["sample.json",N[control,MachinePrecision],"RawJSON"];
total=Together[-vol bubble Total[finite]/2];
lo=Exponent[Numerator[total],e,Min]-Exponent[Denominator[total],e,Min];
Print["pole ",lo];
series=Expand[Normal[Series[(total/.gm[c_]:>Exp[-EulerGamma c e+Sum[(-c e)^n Zeta[n]/n,{n,2,-lo}]])Exp[4 EulerGamma e]Cos[Pi e],{e,0,0}]]];
assert[FreeQ[series,EulerGamma|_gm|_Gamma|_mm|_CoefficientRules]&&Complement[Variables[series e^(-lo)//Expand],{e,Pi,Zeta[3]}]==={}];
Print[InputForm[series]];
Export["self_energy.json",<|"ids"->Lookup[src,"id"],"weights"->(ToString[#,InputForm]&/@weights),
"bare"->Association@Table[ToString[k]->ToString[Coefficient[series,e,k],InputForm],{k,lo,0}]|>,"RawJSON"];
(* Five disjoint one-mass triangle groups, separately evaluated by ../vrrr_gluon/moments.wls. *)
triRows=Import["full/averages.json","RawJSON"];
ids=Import["verified.json","RawJSON"];
assert[ids["triangles"]===FromDigits/@Keys[triRows]&&Intersection[ids["triangles"],ids["self_energy"]]==={}];
triBare=Import["full/bare.json","RawJSON"];
triSum=Total[KeyValueMap[ToExpression[#2] e^ToExpression[#1]&,triBare]];
series=Expand[series+triSum];
Print["combined ",InputForm[series]];
Export["partial.json",<|"self_energy"->ids["self_energy"],"triangles"->ids["triangles"],
"nonzero"->27,"total_nonzero"->3268,"bare_CF4"->Association@Table[ToString[k]->ToString[Coefficient[series,e,k],InputForm],{k,-4,0}]|>,"RawJSON"];
