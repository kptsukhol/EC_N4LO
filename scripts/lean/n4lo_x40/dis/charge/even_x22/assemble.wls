(* Charged-current NNLO coefficient X_2(epsilon), MSbar, a=alpha_s/(4 Pi), mu=Q. *)
If[Floor[$VersionNumber]!=15,Exit[1]];
check[v_,what_]:=If[!TrueQ[v],Print["Failed ",what];Exit[2]];
$HistoryLength=0;
src=Import["source.json","RawJSON"];
rvraw=Import["rv_raw.json","RawJSON"];
read[v_]:=ToExpression[StringReplace[v,{"**"->"^","zeta"->"Z"}]];
fmt[v_]:=StringReplace[ToString[Expand[v],InputForm],{"^"->"**","Z"->"z"}];
norm[t_]:=Expand[Expand[t]/.Z2^2->5Z4/2];
cut[t_,n_:2]:=norm[Normal@Series[t,{ep,0,n}]];
col[t_,lo_:-2,hi_:2]:=Association@Table[ToString[k]->fmt[Coefficient[t,ep,k]],{k,lo,hi}];
unpack[row_]:=Total@KeyValueMap[ep^read[#1] read[#2]&,row];
(* Physical cut masters include the phase volume with full Born divisor. *)
m=Map[unpack,src["masters"]];
depth=Map[Max[read/@Keys[#]]&,src["masters"]];
rr=Association@Table[
  q=Map[Together[read[#]/.d->4-2ep]&,src["rr"]["RR_"<>c]];
  check[AllTrue[Values@KeyDrop[q,Keys[m]],#===0&],{"extra masters",c}];
  Do[check[q[k]===0||depth[k]+Exponent[Numerator[q[k]],ep,Min]-Exponent[Denominator[q[k]],ep,Min]>=2,{"depth",c,k}],{k,Keys[m]}];
  c->cut[Total[MapThread[Times,{Lookup[q,Keys[m]],Values[m]}]]],
  {c,{"FF","FA"}}];
(* Gamma(k+b ep) stripped of exp(-gamma_E b ep), through ep^4. *)
g[k_,b_]:=Product[j+b ep,{j,k-1}](1+b^2 ep^2 Z2/2-b^3 ep^3 Z3/3+b^4 ep^4 (Z4/4+Z2^2/8));
phase=1-3Z2 ep^2+15Z4 ep^4/4;
pref=cut[4g[1,1]g[1,-1]phase/g[1,-2],4];
check[pref===Expand[4(1-4Z2 ep^2-8Z3 ep^3/3+9Z4 ep^4)],"loop prefactor"];
rv=Map[cut[pref (read/@#).Table[ep^j,{j,-2,2}]]&,rvraw];
(* Accepted exact-dimensional cut_result.json sources. *)
check[src["L1"]==="2*exp(EulerGamma*eps)*gamma(1 - eps)**2/((1 - 2*eps)*gamma(2 - 3*eps))","L1 source"];
l1=cut[2g[1,-1]^2/((1-2ep)g[2,-3]),3];
check[src["Ff"]==="-(16 - 16*eps)*exp(2*EulerGamma*eps)*gamma(1 - 3*eps)*gamma(1 - 2*eps)*gamma(1 - eps)**2*gamma(2 - eps)*gamma(3 - 2*eps)/(eps*(3 - 2*eps)*gamma(2 - 4*eps)*gamma(2 - 2*eps)*gamma(3 - 3*eps)**2)","Ff source"];
rr["Ff"]=cut[-16(1-ep)g[1,-3]g[1,-2]g[1,-1]^2 g[2,-1]g[3,-2]/(ep (3-2ep)g[2,-4]g[2,-2]g[3,-3]^2)];
rv["Ff"]=0;
(* Inclusive rate through epsilon^2, full d-Born normalization. *)
rreal=cut[4g[1,-1]^2(2-6ep+5ep^2-2ep^3)/(g[3,-3]ep^2)];
rvirt=cut[-2g[1,1]g[1,-1]^2 phase (2-ep+2ep^2)/(g[1,-2]ep^2(1-2ep))];
r1=norm[rreal+rvirt]; check[PolynomialQ[r1,ep]&&Coefficient[r1,ep,0]===3,"rate"];
beta=<|"FF"->0,"FA"->11/3,"Ff"->-4/3|>;
out=Association@Table[
  b=norm[rr[c]+rv[c]];
  ct=norm[-beta[c]l1/ep]; state=If[c==="FF",cut[-l1 r1],0];
  l2=norm[b+ct]; check[PolynomialQ[l2,ep],{"poles",c}];
  x=cut[-(3-2ep)(l2+state)];
  check[FreeQ[x,_Real]&&Complement[Variables[x],{ep,Z2,Z3,Z4,Z5}]==={},{"constants",c}];
  c-><|"RR"->col[rr[c]],"RV"->col[rv[c]],"bare_L"->col[b],"coupling_CT"->col[ct],
      "L"->col[l2,0],"state"->col[state,0],"X"->col[x,0]|>,
  {c,Keys[beta]}];
(* Only compare old coefficients and independent chain after completing the sum. *)
Do[check[cut[rr[c]-unpack[src["prior"]["RR"][c]],1]===0,{"RR prior",c}];
   check[cut[rv[c]-unpack[src["prior"]["RV"]["RV_"<>c]],1]===0,{"RV prior",c}],{c,{"FF","FA"}}];
check[read[out["Ff"]["X"]["2"]]===Expand[7978/3-1796z2/3-440z3/3],"Ff chain"];
result=<|"L1"->col[l1,0,3],"R1"->col[r1,0],"colors"->out,"poles_cancelled"->True,
    "lower_RR_RV_agree"->True,"Ff_chain_agrees"->True|>;
Print[Map[#["X"]&,out]];
Export["even_x22.json",result,"RawJSON"];
