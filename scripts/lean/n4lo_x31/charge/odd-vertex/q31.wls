If[$VersionNumber < 15,Exit[2]];
SetDirectory[DirectoryName[$InputFileName]];
assert[q_,name_]:=If[!TrueQ[q],Print["FAIL ",name," ",q];Exit[1]];
check[v_,name_]:=If[Expand[v]=!=0,Print["FAIL ",name," ",InputForm[Expand[v]]];Exit[1]];
d=4-2e;
z2=zeta2=Zeta[2]; z3=zeta3=Zeta[3]; zeta4=Zeta[4]; z5=zeta5=Zeta[5];
read[s_String]:=ToExpression[StringReplace[s,"**"->"^"]];
ser[f_,n_:2]:=Expand[Normal[Series[f,{e,0,n}]]];
val[f_] := Module[{u=Together[f]},Exponent[Numerator[u],e,Min]-Exponent[Denominator[u],e,Min]];
(* G[n] = Gamma(1+n e) with Euler terms removed in MSbar. *)
g[n_] := g[n]=Exp[Sum[Zeta[k](-n e)^k/k,{k,2,6}]];
gam[x_] := Module[{k=x/.e->0, s=Coefficient[x,e]},
 g[s] If[k>0, Product[j+s e,{j,1,k-1}],1/Product[j+s e,{j,k,0}]]];
(* VV two-loop vertex, gluon self-energy and one-loop product. *)
g11=gam[e] g[-1]^2/gam[2-2e];
vv["A2sq"]=g11^2;
vv["A3"]=-g[-1]^3 g[2]/(2 e(1-2e)gam[3-3e]);
vv["A4"]=g[1] g[-1]^2 g[2] g[-2]/(2e^2(1-2e)gam[2-3e]);
vv["A6"]=-(-1/e^4+5 Pi^2/(6e^2)+27 z3/e+23 Pi^4/36+
 e(117 z5-8 Pi^2 z3)+e^2(19 Pi^6/315-267 z3^2))/g[-1]^2;
vertex[colour_]:=Total@KeyValueMap[Function[{k,c},
 assert[val[read[c]]>=<|"A6"->0,"A2sq"->-2,"A3"->-3,"A4"->-2|>[k],k];
 ser[read[c] vv[k]]],in["VV"][colour]];
vec={-2d+4,d^2-10d+16,-2d+4}/(d-2);
ax={-2d+4,d^2-14d+32,2d^2-18d+36}/(d-2);
tri[a_] := gam[a+e] gam[1-e-a]^2/gam[2-2e-a];
loop[m_,num_] := Factor[num.Table[tri[1+m e-j],{j,0,2}]];
in=Import["vertex.json","RawJSON"]; aux=Import["aux.json","RawJSON"];
Do[
 v[n]=read[aux[ToString[n]]["V"]]; l[n]=read[aux[ToString[n]]["L"]],{n,1,3}];
w=(d-3)(d-4)/6;
(* Pure transverse Gamma_[3]. One-loop projected numerator from gamma contraction. *)
tran[k_]:={-2,-4+(d-2 k)(d-2 k-2)/(d-2),-2 k(d-2 k)/(d-2)};
check[Together[tran[1]-vec].{1,u,u^2},"one-index identity"];
bf=-4(1-e)/(3-2e) g11;
bg=(3d-2)/(2(d-1)) g11;
(* Check the AA projector at 1 loop and for the leading flavor at 2 and 3 loops. *)
Do[
 {dep,m}={{4,0},{2,1},{1,2}}[[n]];
 dv=CF f^m;
 bub[num_]:=dv ser[bf^m loop[m,num],dep];
 pick[x_]:=If[m==0,x,Coefficient[x,f,m] f^m];
 check[bub[vec]-pick[v[n]],"vector bubble"];
 check[ser[(bub[ax]-w bub[tran[3]])/(1-w),dep]-pick[l[n]],"Larin bubble"];
 transverse[n]=bub[tran[3]]-pick[l[n]];
 direct[n]=bub[ax];,{n,1,3}];
combined[side_,num_]:=CF^2 vertex[side<>"_FF"]+CF CA (vertex[side<>"_FA"]+ser[bg loop[1,num]])+
 CF f ser[bf loop[1,num]];
check[combined["V",vec]-v[2],"full V2"];
det[1]=direct[1];det[2]=Expand[combined["O",ax]];
delta[1]=Expand[det[1]-l[1]]; delta[2]=Expand[det[2]-l[2]];
(* The 1/e^2 term in V1 multiplies the CF f term of delta2 at e^3.
   The bubble gives delta2 = w (T2-L2), so T2 and L2 through e^2 suffice. *)
check[ser[w transverse[2]]-Coefficient[delta[2],f] f,"two-loop projected bubble"];
delta[2]=Expand[delta[2]+e^3 Coefficient[Expand[w transverse[2]],e,3]];
check[Coefficient[delta[1],e,1]+2 CF/3,"one-loop evanescent mismatch"];
WriteString[$Output,"delta1 ",ToString[InputForm[delta[1]]],"\n"];
(* Hard ratio H = Zns (D(a0)-L(a0))/(w V(a0)) = Zns (T(a0)-L(a0))/V(a0)
   at Euclidean q^2=-mu^2. Its third-order constant has NOT been computed for FFf, FAf.
   The following is simply the perturbative change of variables from H to bare D.
   No detector pole or finite observable is used as a condition. *)
b0=(11 CA-4 f)/3; b1=34 CA^2/3-20 CA f/3-4 CF f;
z1=-4 CF; zz2=22 CF^2+CF CA(22/(3e)-107/9)+CF f(-8/(3e)+4/9);
u1=z1-v[1];
u2=zz2+v[1]^2-v[2]+b0/e v[1]-z1 v[1];
deltaRen2=delta[2]-b0/e delta[1];
h1=ser[delta[1]/w,3];
h2=ser[(deltaRen2+u1 delta[1])/w,1];
assert[PolynomialQ[h1,e]&&PolynomialQ[h2,e],"lower hard ratios"];
(* Order 3 leading flavor computed independently off the bubble string. *)
nfOnly[x_]:=Expand[x-(x/.f->0)];
ff2[x_]:=Coefficient[Expand[x],f,2] f^2;
lower3=ser[nfOnly[2 b0/e delta[2]-(b0^2/e^2-b1/(2e))delta[1]-u1 deltaRen2-u2 delta[1]],1];
h3ff=ser[(direct[3]-ff2[l[3]+lower3])/w,0];
assert[FreeQ[h3ff,e],"direct Fff ratio finite"];
check[ser[transverse[3]+8 f/(3e) transverse[2]+16 f^2/(9e^2) transverse[1],0]-h3ff,"direct transverse Fff"];
unknown=CF^2 f hFFf+CF CA f hFAf;
det[3]=ser[l[3]+lower3+w(h3ff+unknown),1];
check[ff2[det[3]]-direct[3],"direct Fff detector"];
(* One-loop times 2-loop with a single fermion bubble. 2-loop term needed to e^3. *)
v2nf=CF f ser[bf loop[1,vec],3];
d2nf=CF f ser[bf loop[1,ax],3];
b12=ser[Cos[Pi e](v[1] d2nf+v2nf det[1]),1];
b30=ser[Cos[3 Pi e](v[3]+det[3]),1];
bare=Expand[b12+b30];
pieces=<|"V3_spacelike"->v[3],"L3_spacelike"->l[3],"conversion_spacelike"->lower3,
 "D3_spacelike"->det[3],"B12_bare"->b12,"B30_bare"->b30,"B_bare"->bare|>;
fmt[x_]:=ToString[InputForm[Expand[x]]];
perColor[x_]:=<|"FFf"->fmt[Coefficient[Coefficient[x,f,1],CF,2]],
 "FAf"->fmt[Coefficient[Coefficient[x,f,1],CA,1]/CF],
 "Fff"->fmt[Coefficient[x,f,2]/CF]|>;
data=<|"scope"->"BARE two-particle cut through epsilon. hFFf and hFAf are UNEVALUATED finite hard ratio coefficients. f=TF nf, CF and CA as usual, e=epsilon, mu=Q.",
 "delta1"->fmt[delta[1]],"delta2"->fmt[delta[2]],"H1"->fmt[h1],"H2"->fmt[h2],
 "H3Fff"->fmt[h3ff/(CF f^2)],"columns"->Map[perColor,pieces]|>;
Export["q31.json",data,"RawJSON"];
WriteString[$Output,"H1 ",fmt[h1],"\nH2 ",fmt[h2],"\nH3Fff ",fmt[h3ff],"\n"];
WriteString[$Output,"Bare epsilon coefficients ",ToString[InputForm[perColor[Coefficient[bare,e,1]]]],"\nChecks passed\n"];
Exit[0];
