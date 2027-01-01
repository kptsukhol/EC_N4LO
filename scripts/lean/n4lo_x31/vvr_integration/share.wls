(* Equal scalar masters are isolated by diagonal rows of each basis change. *)
If[$VersionNumber<15,Quit[1]];
pa=Get["PA.row"];na=Get["NA.row"];
tp=Get["anc/1to3/PA.t"];tn=Get["anc/1to3/NA.t"];
ip={2,3};in={1,6};
mp=Get["PA.m"];mn=Get["NA.m"];
cp=Get["PA.c"];cn=Get["NA.c"];
scale=Together[tp[[2,2]]/tn[[1,1]]];
check[test_]:=If[!TrueQ[test],Quit[1]];
Do[
 i=ip[[k]];j=in[[k]];
 check[tp[[i]]==tp[[i,i]] UnitVector[Length[pa],i]];
 check[tn[[j]]==tn[[j,j]] UnitVector[Length[na],j]];
 check[Together[tp[[i,i]]/tn[[j,j]]-scale]===0];
 check[Union[Flatten[Delete[#,List/@ip]&/@mp[[All,i]]]]==={0}];
 check[Union[Flatten[Delete[#,List/@in]&/@mn[[All,j]]]]==={0}];
 check[mp[[All,i,ip]]===mn[[All,j,in]]];
 check[AllTrue[Together/@(cn[[j]]-scale cp[[i]])[[3]],#===0&]];
,{k,2}];
pa[[ip]]=Together[pa[[ip]]+(scale/.eps->e)na[[in]]];
na[[in]]={0,0};
Print["merged ",scale," ",Factor[Denominator[#]]&/@pa[[ip]]];
Put[pa,"PA.row"];Put[na,"NA.row"];
