(* PE adds a bubble pair and bubble times the (s12,s23) one-mass box. *)
If[$VersionNumber<15,Quit[1]];
Get[DirectoryName[$InputFileName]<>"/../vvstar/matrices.wl"];
sel={1,2,4,6};
dmat=Outer[D,du[[sel]],u[[sel]]];
Put[Coefficient[dmat,dl[#]]&/@{x,y,z,1-x,1-y,1-z},"PE.m"];
Put[Table[SeriesData[eps,0,{b},-4,4,1],{b,{1,1,1,0}}],"PE.c"];
Put[{-eps^2/(1-2eps)^2 {1,0,0,0},-2eps/((1-y-z)z(1-2eps)) {-1,1,1,-1}},"PE.t"];
(* Pfaff transformation to Li_n(-s) arguments, checked against the published Gauss forms. *)
test[a_,b_,e_]:=Module[{c=1-a-b,w,v,rhs,lhs},
 w={c/(1-a),c/(1-b),c/((1-a)(1-b))};
 v={a b/(1-a),a b/(1-b),a b/((1-a)(1-b))};
 lhs={1,1,-1}.(v^(-e) (Hypergeometric2F1[-e,-e,1-e,#]&/@w));
 rhs={a^(-e),b^(-e),-1}.(Hypergeometric2F1[-e,1,1-e,#]&/@{-c/b,-c/a,-c/(a b)});
 If[!TrueQ[Abs[N[lhs,60]-N[rhs,60]]<10^-45],Quit[1]]
];
test[1/5,1/7,-1/10];test[2/5,1/3,-1/8];
