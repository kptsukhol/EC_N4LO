(* Derive the two CDR components per tag of the abelian one-loop amplitude. *)
If[$VersionNumber<15,Exit[1]];
check[t_,label_]:=If[!TrueQ[t],Print["FAIL ",label];Exit[1]];
SetDirectory[Environment["X31VVR"]];
{gram,amp,ma}=Get["garland.wl"];
g=2 x {{d-2,4-d},{4-d,d-2}};
dot={{0,x,y},{x,0,z},{y,z,0}};
t=Total[dot];
r1={Join[y(t-dot[[1]])/4,{0,0,0},{y z/2}],
    Join[{0,0,0},z dot[[1,{2,1,3}]]/4,{0}]};
r2={Join[-y dot[[2]]/4,{0,0,0},{0}],
    Join[{0,0,0},-z (t-dot[[2]])[[{2,1,3}]]/4,{y z/2}]};
proj={r1,r2,-r1-r2};
tree={0,0,0,0,0,0,2/(y z)};
Do[check[Union[Flatten[Expand[Transpose[proj[[i]]].g.proj[[i]]-gram[[i]]]]]==={0},{"Gram",i}],{i,3}];
check[(#.tree&/@proj)==={{1,0},{0,1},{-1,-1}},"Born"];
u=Array[v,7];
tr=Thread[ma->{e v[1],e v[2],e v[3],e v[4],v[7]/z,v[6]/y,v[5]/x}];
af=Together[-4amp[[1]]/.tr/.d->4-2e];
tag=Table[Together[proj[[i]].af],{i,3}];
cross=Thread[u->u[[{1,2,4,3,5,7,6}]]];
check[Together[tag[[1]]-Reverse[tag[[2]]/.Join[cross,{y->z,z->y}]]]==={0,0},"charge conjugation"];
one=Together[tag[[1]]-t[[1]]/t[[3]] tag[[3]]];
weights=Outer[D,one,u];
check[Together[weights.u-one]==={0,0},"linear one-loop master coefficients"];
norm=Together[Sum[af.gram[[i]].af/t[[i]],{i,3}]/.d->4-2e];
half=tag[[1]].(g/.d->4-2e).one/t[[1]];
check[Together[norm-half-(half/.Join[cross,{y->z,z->y}])]===0,"one-loop square all tags"];
Print["three CDR Gram matrices, charge conjugation and complete one-loop square passed"];
Put[Map[Factor,weights,{2}],"one.wl"];
Put[Map[Factor,Outer[D,tag,u],{3}],"tag.wl"];
