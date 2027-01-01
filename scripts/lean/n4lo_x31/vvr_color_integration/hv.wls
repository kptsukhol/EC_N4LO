Get[DirectoryName[$InputFileName]<>"/gpl.wl"];
(* Restore bare coefficients using arXiv:2306.10170 section 5. *)
beta0=11 Nc/6-Nf/3;beta1=17 Nc^2/6-5 Nc Nf/6-(Nc-1/Nc)Nf/4;
val[file_]:=Module[{u,v,ans,tr,l1,l2,ps},
 u=Get[file<>".m"];
 check[Length[u]==6&&u[[2,2]]===0&&u[[4,2]]===0];
 v=MapThread[Function[{row,n},Sum[eps^j Coefficient[Last[row],eps,j],{j,-4,n}]],{u,{0,0,2,2,1,1}}];
 Print[file," ",SessionTime[]];
 Table[
  ans=v/.{y->p[[2]],z->p[[3]]}/.G[a__]:>gpl[Most[{a}],Last[{a}]];
  ans=N[ans,prec];
  {tr,l1,l2,ps}=ans[[{1,3,5,6}]];
  l1+=beta0 tr/(2eps);
  l2+=3beta0 l1/(2eps)+(beta1/(4eps)-3beta0^2/(8eps^2))tr;
  {tr,2l1,4l2,4ps}
 ,{p,points}]
];
ifile={"alpha1","alpha2","alpha3","gamma1","gamma2","gamma3"};
raw=Transpose[val/@ifile,{2,1,3}];
Put[raw,"hv.raw"];
