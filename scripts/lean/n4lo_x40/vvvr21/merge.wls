(* The identical PA/NA scalar masters are shared before integrating.
   This eliminates the corresponding spurious kinematic pole. *)
If[$VersionNumber<15,Exit[1]];
SetDirectory[Environment["X31VVR"]];
check[t_,label_]:=If[!TrueQ[t],Print["FAIL ",label];Exit[1]];
pa=Get["PA.full"];na=Get["NA.full"];
tp=Get["anc/1to3/PA.t"];tn=Get["anc/1to3/NA.t"];
mp=Get["PA.m"];mn=Get["NA.m"];
cp=Get["PA.c"];cn=Get["NA.c"];
scale=Together[tp[[2,2]]/tn[[1,1]]];
ip={2,3};in={1,6};
outer[rows_]:=Flatten[Table[Range[7(i-1)+1,7i],{i,rows}]];
Do[
 i=ip[[k]];j=in[[k]];
 check[tp[[i]]==tp[[i,i]] UnitVector[Length[pa],i],"PA"];
 check[tn[[j]]==tn[[j,j]] UnitVector[Length[na],j],"NA"];
 check[Together[tp[[i,i]]/tn[[j,j]]-scale]===0,"conversion factor"],
 {k,2}];
p=outer[ip];q=outer[in];
check[Union[Flatten[mp[[All,p,Complement[Range[Length[First[mp]]],p]]]]]==={0},"closed PA"];
check[Union[Flatten[mn[[All,q,Complement[Range[Length[First[mn]]],q]]]]]==={0},"closed NA"];
check[mp[[All,p,p]]===mn[[All,q,q]],"matrix agreement"];
check[AllTrue[Flatten[(#[[3]]&/@(cn[[q]]-scale cp[[p]]))],Together[#]===0&],"boundary"];
pa[[ip]]=Map[Together,pa[[ip]]+(scale/.eps->e)na[[in]],{2}];
na[[in]]=ConstantArray[0,{2,7}];
Put[Flatten[pa],"PA.row"];Put[Flatten[na],"NA.row"];
Print["merged 14 rows, factor ",scale];
