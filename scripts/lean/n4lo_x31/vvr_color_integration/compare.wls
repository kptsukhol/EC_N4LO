Get[DirectoryName[$InputFileName]<>"/gpl.wl"];
col=Environment["COLOR"];
ref=Get["../helicity.wl"][col];
check[Length[ref]===6];
If[MemberQ[{"FFf","FAf"},col],ref=2ref];
factor=-Cos[2Pi e]Exp[2Sum[((-1)^k+2-2^k)Zeta[k]e^k/k,{k,2,5}]];
pref=N[Normal[Series[factor,{e,0,5}]],prec];
total=0;
Do[
 {lo,q}=Get["../"<>f<>".fixed"];
 row=Get[f<>".row"];
 check[Dimensions[q]==={Length[points],6,Length[row]}];
 Do[
  r=Together[(row e^(lo+4))/.Thread[{y,z}->Rest[points[[i]]]]];
  check[FreeQ[Denominator[#]/.e->0,0]&/@r//And@@#&];
  v=Normal[Series[r,{e,0,5}]];
  total+=v.(e^Range[0,5].q[[i]])
 ,{i,Length[points]}]
,{f,{"PA","NA","NB","PE"}}];
ans=Table[Coefficient[pref total,e,k],{k,0,5}];
Print[col," ",N[ans,10]," vs ",N[ref,10]];
err=Max[Abs[ans-ref]];
Print["Kira-HV residual ",err];
check[err<10^-39];
Put[{ans,ref,err},"comparison.wl"];
