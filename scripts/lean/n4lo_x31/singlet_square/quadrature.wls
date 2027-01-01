If[$VersionNumber<15,Quit[1]];
(* Integrate the four polarizations directly using the e^2,e^3 coefficients
   of the stripped one-loop vector rather than products of scalar integrals. *)
amp=Get["amplitude.wl"];
b=Table[Normal[Series[amp[[All,j]],{e,0,3}]],{j,7}];
bseries=Table[Transpose[Coefficient[b,e,k]],{k,0,3}];
coeff=Function[{x,y},Evaluate[bseries]];
f[a_,b_,c_]:=Module[{u=-a/b,v=-a/c,w=-a/(b c),lb=Log[b],lc=Log[c]},
 {PolyLog[2,u]+PolyLog[2,v]-PolyLog[2,w]+lc Log[1-u]+lb Log[1-v],
    PolyLog[3,u]+PolyLog[3,v]-PolyLog[3,w]-lc PolyLog[2,u]-lb PolyLog[2,v]-(lc^2 Log[1-u]+lb^2 Log[1-v])/2}];
pt[x_,y_,z_]:=Module[{m0,m1,m2,m3,vec,ll,ff,p,q,n,gn},
 {m0,m1,m2,m3}=coeff[x,y];
 ll=Log[{x,y,z}];
 ff={f[x,y,z],f[y,z,x],f[z,x,y]};
 vec={1,1,1,1,0,0,0};
 p=m2.vec-m1[[All,2;;4]].ll+m0[[All,5;;7]].ff[[All,1]];
 q=m3.vec-m2[[All,2;;4]].ll+m1[[All,2;;4]].(ll^2/2)+m1[[All,5;;7]].ff[[All,1]]+m0[[All,5;;7]].ff[[All,2]];
 n=x y z;
 gn={1/n^3,1/n,1/n,1/n}/(16(x+y));
 {gn.(p^2),gn.(2 p q+(5-Total[ll]-{0,2,2,2})p^2)}
];
node[t_]:=With[{v=Exp[Pi Sinh[t]]},{v/(1+v),1/(1+v),Pi Cosh[t] v/(1+v)^2}];
quad[h_]:=Module[{p},
 p=Table[node[N[i h,105]],{i,-Ceiling[13/4/h],Ceiling[13/4/h]}];
 h^2 Total[Table[u[[3]]w[[3]]u[[2]]pt[w[[1]]u[[2]],w[[2]]u[[2]],u[[1]]],{u,p},{w,p}],2]
];
Print["point ",pt@@N[{1/2,1/3,1/6},70]];
Do[q=quad[h]; Print[h," ",q," ",SessionTime[]]; Put[q,"quad.wl"],{h,{1/6,1/9}}];
ref=Take[Get["numeric.wl"],-2];
Print["difference ",q-ref];
If[!TrueQ[Max[Abs[q-ref]]<10^-27],Quit[1]];
