If[$VersionNumber<15,Quit[1]];
(* Direct double-exponential quadrature of the F_z^2 term without IBP. *)
{c0,c1}=CoefficientList[Normal[Series[Last[Get["Zbox.wl"]],{e,0,1}]],e];
f=Function[{x,y,z},Evaluate[4{c0,c1+(4-Log[x y z])c0}]];
pt[x_,y_,z_]:=Module[{a=-z/y,b=-z/x,c=-z/(x y),lx=Log[x],ly=Log[y],f2,f3},
 f2=PolyLog[2,a]+PolyLog[2,b]-PolyLog[2,c]+lx Log[1-a]+ly Log[1-b];
 f3=PolyLog[3,a]+PolyLog[3,b]-PolyLog[3,c]-lx PolyLog[2,a]-ly PolyLog[2,b]-(lx^2 Log[1-a]+ly^2 Log[1-b])/2;
 f[x,y,z]f2^2+{0,2 First[f[x,y,z]] f2 f3}
];
node[t_]:=With[{v=Exp[Pi Sinh[t]]},{v/(1+v),1/(1+v),Pi Cosh[t] v/(1+v)^2}];
quad[h_]:=Module[{p},
 p=Table[node[N[i h,80]],{i,-Ceiling[4/h],Ceiling[4/h]}];
 h^2 Total[Table[u[[3]]w[[3]]u[[2]]pt[w[[1]]u[[2]],w[[2]]u[[2]],u[[1]]],{u,p},{w,p}],2]
];
ref=Take[Get["Zbox.numeric"],-2];
Print[ref];
Do[q=quad[h];Print[h," ",q," ",q-ref," ",SessionTime[]],{h,{1/8,1/12}}];
If[!TrueQ[Max[Abs[q-ref]]<10^-14],Quit[1]];
