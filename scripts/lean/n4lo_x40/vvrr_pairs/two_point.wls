(* Two-loop propagator and one-loop propagator times secondary vertex. *)
ClearAll["Global`*"];
If[$VersionNumber<15,Exit[2]];
{baseDir,out}=Take[$CommandLine,-2];
read[f_]:=ToExpression[StringDelete[Import[FileNameJoin[{baseDir,f<>".wl"}],"Text"],WhitespaceCharacter]];
save[name_,x_]:=Export[FileNameJoin[{out,name<>".wl"}],ToString[x,InputForm,PageWidth->Infinity]<>"\n","Text"];
SetAttributes[assert,HoldAll];
assert[test_]:=If[!TrueQ[test],Print["Failed ",HoldForm[test]];Exit[1]];
ga[a_]:=ga[a]=Module[{n=a/.e->0,c=Coefficient[a,e]},assert[IntegerQ[n]&&IntegerQ[c]&&(c!=0||n>0)];
 If[c==0,1,gm[c]] If[n>0,Product[j+c e,{j,n-1}],1/Product[j+c e,{j,n,0}]]];
bt[a_,b_]:=ga[a]ga[b]/ga[a+b];
d0=4-2e;
g[a_,b_]:=ga[a+b-d0/2]ga[d0/2-a]ga[d0/2-b]/(ga[a]ga[b]ga[d0-a-b]);
b0=g[1,1];b1=g[1,1+e];b2=g[1,e];
(* Pinching 1 leads to a bubble in k with shifts R,-l. A further numerator
   k^2 averages to (1+D3-D4)/2. Pinching 4 is related by reflection. *)
xx=read["cross"];
pinch[mon_]:=Switch[mon,
 D1|D2|D3|D4,b0 b1,
 D5,b0^2,
 D1 D4|D2 D3,b0 b2,
 D1^2|D4^2,b0 (b1-b2)/2,
 D1 D2|D3 D4|D1 D3|D2 D4|D1 D5|D2 D5|D3 D5|D4 D5,0,
 _,Print["Unreduced ",mon];Exit[1]];
reduce[poly_,ds_,func_]:=Total[(Last[#]func[Times@@(ds^First[#])])&/@CoefficientRules[poly,ds]]/.d->d0;
cross=Factor[reduce[xx,{D1,D2,D3,D4,D5},pinch]];
(* One-mass triangle, s34=1. D1^2 yields a numerator k^2 averaging to -1/2. *)
vp[mon_]:=Switch[mon,
 1,b0(1-2e)/e,
 D1,b0,D1^2,-b0/2,
 D2|D3|D1 D2|D1 D3|D2 D3,0,_,Print["Unreduced ",mon];Exit[1]];
vertex=Factor[reduce[read["vertex"],{D1,D2,D3},vp]/(2-d0)];
se=(2-d0)b0/2;
nested=se (2-d0)(d0/2-1-e)/(d0-2-e) b1;
weights=<|"abBcCJ-A"->se^2,"abcCBJ-A"->nested,"abcBCJ-A"->cross,"abBJ-cAC"->se vertex|>;
Print["vertex / bubble ",Factor[vertex/b0]," crossed ",cross];
save["weights",Factor/@weights];
(* Four-body beta chart with p2 spectator and measured b in {1,3,4}. *)
base=bt[2-2e,2-2e]bt[1-e,2-2e]bt[1-e,1-e]^2;
angular[a_,b_,c_,f_]:=angular[a,b,c,f]=Module[{n=Expand[b-c-f]},
 assert[IntegerQ[n]&&n>=0];
 bt[a,b]bt[c,f] Sum[Binomial[n,j] Pochhammer[1,j] Pochhammer[f,j]/Pochhammer[c+f,j] *
  ga[a+b]ga[Expand[a+b-1-f-j]]/(ga[a+b-1]ga[a+b-f]),{j,0,n}]
];
moment[{u_,w_,z_,zz_,v_,vv_,r_,rr_,k_}]:=Module[{h=k/2},
 If[OddQ[k],Return[0]];
 (Pochhammer[1/2,h]/Pochhammer[1-e,h]) *
 bt[1-e+z+h,2-2e+zz]bt[1-e+v+h,1-e+vv+h]*
 angular[2-2e+u,2-2e+w,1-e+r+h,1-e+rr+h]/base
];
trees=read["trees"];
assert[Length[trees]==4&&trees[[2]]===0];
vars={u,w,z,zz,v,vv,r,rr,h};
dot[i_,j_]:=Symbol["s"<>ToString[Min[i,j]]<>ToString[Max[i,j]]];
chart[b_,m_]:=Module[{a=2,c,f,map,pos,cr,dp},
 {c,f}=Complement[{1,3,4},{b}];
 map={dot[a,b]->w zz r,dot[a,c]->w (v rr+z vv r+2 h),dot[a,f]->w (vv rr+z v r-2 h),
 dot[b,c]->u zz v,dot[b,f]->u zz vv,dot[c,f]->u z};
 dp[x_]:=Module[{p=x/.map},assert[FreeQ[p,_Plus]];Exponent[p,#]&/@vars];
 pos=(2+(2-m)e)dp[u]+dp[s14]+(1+m e)dp[s34]+dp[zz];
 cr=CoefficientRules[Expand[trees[[b]]/.map/.d->d0],vars];
 Factor[Total[Last[#]moment[First[#]-pos]&/@cr]]
];
moments=Association@Table[m->Table[chart[b,m],{b,{1,3,4}}],{m,0,2}];
save["moments",moments];
volume=ga[1-e]^3 ga[2-2e]/(ga[4-4e] ga[3-3e]);
total=Association@KeyValueMap[Function[{id,cf},id->Factor[cf volume Total[moments[If[id=="abBJ-cAC",1,0]]]/(2-2e)]],weights];
series[x_]:=Module[{lo,expanded,res},
 lo=Exponent[Numerator[x],e,Min]-Exponent[Denominator[x],e,Min];
 Print["lowest exponent ",lo];
 expanded=x/.gm[c_]:>Exp[-EulerGamma c e+Sum[(-c e)^n Zeta[n]/n,{n,2,-lo}]];
 res=Expand[Normal[Series[expanded Exp[4 EulerGamma e] Cos[2 Pi e],{e,0,0}]]];
 assert[FreeQ[res,EulerGamma|_gm|_Gamma]];res];
ans=series/@total;
Print[InputForm[ans]];
save["series",Append[ans,"sum"->Expand[Total[Values[ans]]]]];
Export[FileNameJoin[{baseDir,"d10.json"}],N[Values[moments]/.gm[c_]:>Gamma[1-3c]/.e->-3],"RawJSON"];
