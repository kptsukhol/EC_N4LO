If[$VersionNumber<15,Quit[1]];
{gram,amp,ma}=Get["garland.wl"];
check[cond_]:=If[!TrueQ[cond],Print["Failed: ",HoldForm[cond]]; Quit[1]];
(* Charge-normalized quark and antiquark tags after reflection. Gluon untagged. *)
weights=(gram[[1]]/(x+y)^2+gram[[2]]/(x+z)^2)/(d-2);
tree={0,0,0,0,0,0,2/(y z)};
check[MapThread[Together[tree.#1.tree-#2]===0&,{gram,{2 x (d-2),2 x (d-2),8 x}}]//And@@#&];
check[Together[tree.weights.tree-2x(1/(x+y)^2+1/(x+z)^2)]===0];
(* canonical scalar basis {1,X,Y,Z,Fx,Fy,Fz}, stripped of (e^2(1-2e))^(-1) *)
u=Array[v,7];
tr=Thread[ma->{e v[1],e v[2],e v[3],e v[4],v[7]/z,v[6]/y,v[5]/x}];
{af,aa}=Map[Together,{-2amp[[1]], Total[amp]}/.tr/.d->4-2e,{2}];
g=weights/.d->4-2e;
pairs=Flatten[Table[{i,j},{i,7},{j,i,7}],1];
coef[a_,b_]:=Module[{q,r,l},
 l=Outer[D,a,u];r=Outer[D,b,u];
 q=Transpose[l].g.r;
 Map[Function[p,Together[If[SameQ@@p,Extract[q,p],Extract[q,p]+Extract[q,Reverse[p]]]]],pairs]
];
Do[
 vvs=Switch[c,"FFF",coef[af,af],"FFA",2coef[af,aa],"FAA",coef[aa,aa]];
 Print[c," ",ByteCount[vvs]," ",SessionTime[]];
 mp=Thread[u->Range[7]];
 vv=vvs.(Times@@(u[[#]]/.mp)&/@pairs);
 src=Switch[c,"FFF",af.g.af,"FFA",2af.g.aa,"FAA",aa.g.aa];
 check[Together[vv-(src/.mp)]===0];
 If[c==="FFF",Put[ReplacePart[ConstantArray[0,28],28->Last[vvs]],"Zbox.wl"]];
 Put[vvs,c<>".wl"];
,{c,{"FFF","FFA","FAA"}}];
