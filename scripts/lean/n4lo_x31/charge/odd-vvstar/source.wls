If[$VersionNumber<15,Quit[1]];
{gram,amp,ma}=Get["garland.wl"];
mat=Get["mat.wl"][[All,1;;7]];
check[cond_]:=If[!TrueQ[cond],Print["Failed"]; Quit[1]];
u=Array[v,7];
tr=Thread[ma->{e v[1],e v[2],e v[3],e v[4],v[7]/z,v[6]/y,v[5]/x}];
gar=Map[Together,{-2amp[[1]], Total[amp]}/.tr/.d->4-2e/.z->1-x-y,{2}];
vec=Table[Outer[D,gar[[i]],u],{i,2}];
ax=Map[Together,mat.DiagonalMatrix[{e,e,e,e,1/x,1/y,1/z}]/(2(d-2)(x+y))/.d->4-2e/.z->1-x-y,{3}];
pairs=Flatten[Table[{i,j},{i,7},{j,i,7}],1];
Do[
 q=Total[Map[Function[p,Transpose[vec[[First[p]]]].ax[[Last[p]]]],Switch[c,"FFF",{{1,1}},"FFA",{{1,2},{2,1}},"FAA",{{2,2}}]]];
 vvs=Map[Function[p,Together[If[SameQ@@p,Extract[q,p],Extract[q,p]+Extract[q,Reverse[p]]]]],pairs];
 Print[c," ",ByteCount[vvs]," ",SessionTime[]];
 check[Together[vvs.(Times@@Range[7][[#]]&/@pairs)-Range[7].q.Range[7]]===0];
 Put[vvs,c<>".wl"];
,{c,{"FFF","FFA","FAA"}}];
