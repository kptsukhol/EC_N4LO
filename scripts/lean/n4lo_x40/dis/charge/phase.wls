(* Ordered <V(bra) Q O[3](ket)>, Born phase stripped, through a^4.
   Only F f^(n-1) at order n. No DIS or detector coefficients are inputs. *)
If[Floor[$VersionNumber]!=15,Exit[2]];
$HistoryLength=0;
check[x_,tag_]:=If[Expand[x]=!=0,Print["FAIL ",tag," ",InputForm[x]];Exit[1]];
ser[x_,h_]:=Expand[Normal[Series[x,{e,0,h}]]];
fmt[x_]:=ToString[InputForm[Expand[x]]];
p=4/3;d=4-2e;
(* Triangle D0^j coefficients from odd_chain.wls. j=0 cancels. *)
vec={-2d+4,d^2-10d+16,-2d+4}/(d-2);
ax={-2d+4,d^2-14d+32,2d^2-18d+36}/(d-2);
check[Together[(vec-ax+{0,4e,4e^2}/(1-e)).{1,u,u^2}],"projectors"];
(* g[r] = exp[EulerGamma r e] Gamma[1+r e] to relative degree 2,
   sufficient since Delta_m starts at e^(-m) and sin starts at e. *)
g[r_]:=1+Zeta[2] r^2 e^2/2;
b=-4(1-e)g[1]g[-1]^2/((3-2e)e(1-2e)g[-2]);
tr[m_]:=g[m+1]g[-m-1]^2/((m+1)e(1-(m+2)e)g[-m-2]);
ratio[m_]:=-(1-(m+1)e)/(2-(m+2)e);
Do[
 delta[m]=ser[b^m tr[m] (vec-ax).{0,1,ratio[m]},2-m];
 check[Coefficient[delta[m],e,-m]+4(-p)^m/(m+1),{"Delta",m}],
 {m,0,3}];
Do[
 im[n]=ser[-Sum[Binomial[n-1,m](p/e)^(n-1-m)Sin[(m+1)Pi e]delta[m],{m,0,n-1}],4-n];
 If[!PolynomialQ[im[n],e],Exit[1]];
 check[im[n]/.e->0,{"finite",n}];
 WriteString[$Output,"Im ",n," ",fmt[im[n]],"\n"],
 {n,1,4}];
(* a=tally of powers, F and f stripped. At maximal flavor e*=p f a.
   Independent t from the nonsinglet finite axial renormalization. *)
zf=-4a+4a^2/9+208a^3/81;
ts=p a^2 D[zf,a];
absorptive=Expand[Sum[a^n im[n],{n,1,4}]/.e->p a];
check[absorptive+Pi ts,"critical ordered phase"];
WriteString[$Output,"Im critical ",fmt[absorptive],"\n"];
(* At d=4, reflection Gamma[1+t] Gamma[1-t]=Pi t/Sin[Pi t]
   simplifies the exact Hermitian kernel. *)
quad=Coefficient[Normal[Series[(Sin[Pi t]/(Pi t))^2 Cos[Pi t]/
 ((1-t^2)(1+t)(1+t/2)),{t,0,2}]],t,2];
check[quad-11/4+5 Zeta[2],"Hermitian kernel"];
WriteString[$Output,"Hermitian t^2 ",fmt[quad],"\n"];
