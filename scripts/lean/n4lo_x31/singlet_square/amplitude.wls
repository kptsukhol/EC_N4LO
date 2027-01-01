If[$VersionNumber<15,Quit[1]];
check[cond_]:=If[!TrueQ[cond],Print["Failed ",HoldForm[cond]]; Quit[1]];
red=Get["results/bx/kira_targets.m"];
basis={bx[1,0,0,1],bx[1,0,1,0],bx[0,1,0,1],bx[1,1,1,1]};
check[Sort[Complement[ToExpression/@Import["targets","Lines"],First/@red]]===Sort[basis]];
(* Strip rGamma/(e^2(1-2e)) and the common timelike phase. *)
conv=Thread[basis->{e c0,e cs,e ct,2(1-2e)(cs+ct-c0-cf)/(s t)}];
master[ind_]:=master[ind]=Module[{m=bx@@(1-ind)/.red/.conv/.d->4-2e},
 check[FreeQ[m,bx]];Together[Coefficient[m,#]&/@{c0,cs,ct,cf}]];
(* One-mass triangle in the timelike convention. *)
check[Together[master[{0,0,0,1}]-{0,(1-2e)/s,0,0}]==={0,0,0,0}];
(* Loop directions 0,1,2,3 on a fixed cyclic ordering of the gluons.
   T is a unit spacelike vector transverse to span(p1,p2,p3). *)
g={{0,x,y},{x,0,z},{y,z,0}}/2;
{p1,p2,p3,k,tt}=IdentityMatrix[5];
pp={p1,p2,p3};
pol={y p2-x p3,z p1-x p3,z p1-y p2};
check[Expand[Table[{pol[[j,;;3]].g.UnitVector[3,j],pol[[j,;;3]].g.pol[[j,;;3]]+x y z},{j,3}]]===ConstantArray[0,{3,2}]];
ds={dd0,dd1,dd2,dd3};
u=Array[v,7];
sub={z->1-x-y};
simplify[f_]:=Together[f/.sub];
loop[perm_]:=Module[{a,b,c,rr,ss,st,op,kp,g5,ks,perp,tr,project,box},
 {a,b,c}=perm;
 rr={k,k+pp[[a]],k+pp[[a]]+pp[[b]],k+p1+p2+p3};
 {ss,st,op}=2{g[[a,b]],g[[b,c]],g[[a,c]]};
 kp=Ordering[perm];
 kp=({dd1-dd0,dd2-dd1-ss,dd3-dd2-1+ss}/2)[[kp]];
 g5=Join[MapThread[Join[#1,{#2,0}]&,{g,kp}],{Join[kp,{dd0,w}],{0,0,0,w,-1}}];
 perp=Together[-(dd0-kp.Inverse[g].kp)/(d-3)];
 box[j_]:=box[j]=With[{vv=master[j]/.{s->ss,t->st}},
    ReplacePart[ConstantArray[0,7],{1->vv[[1]],Position[{x,y,z},ss][[1,1]]+1->vv[[2]],
      Position[{x,y,z},st][[1,1]]+1->vv[[3]],Position[{x,y,z},op][[1,1]]+4->vv[[4]]}]];
 project[curr_,pols_]:=Module[{vec,numer,ns,fr},
    vec=Riffle[Prepend[pols[[perm]],curr],rr];
    check[Length[vec]===8];
    ks=Expand[vec.g5.Transpose[vec]];
    Clear[tr];
    tr[{}]=4;
    tr[l_]:=tr[l]=Expand[Sum[(-1)^j ks[[First[l],l[[j]]]] tr[Delete[Rest[l],j-1]],{j,2,Length[l]}]];
    numer=tr[Range[8]];
    check[Exponent[numer,w]<=2&&Coefficient[numer,w]===0];
    numer=Together[(numer/.w^2->perp)/.d->4-2e];
    fr=Denominator[numer];check[FreeQ[fr,Alternatives@@ds]];
    ns=CoefficientRules[Numerator[numer],ds];
    check[Max[Total/@ns[[All,1]]]<=4];
    simplify[Total[Map[Last[#] box[First[#]]&,ns]]/fr]
 ];
 Print[perm, " ",SessionTime[]];
 Join[{project[p1,pol]},Table[project[p1,ReplacePart[{tt,tt,tt},i->pol[[i]]]],{i,3}],
      {project[p1+p2+p3,pol]},Table[project[p1,ReplacePart[pol,i->pp[[i]]]],{i,3}],
      Table[project[p1,ReplacePart[{tt,tt,tt},i->pp[[i]]]],{i,3}],
      Table[project[p1+p2+p3,ReplacePart[{tt,tt,tt},i->pol[[i]]]],{i,3}]]
];
orders={{1,2,3},{2,3,1},{3,1,2}};
all=loop/@orders;
back=loop/@(Reverse/@orders);
check[DeleteDuplicates[Flatten[Together[all-back]]]==={0}];
Print["traces ", SessionTime[]];
full=Together[Total[all]];
Print["amplitude ",SessionTime[]," ",ByteCount[full]];
Put[full,"trace.wl"];
check[DeleteDuplicates[Flatten[full[[5;;]]]]==={0}];
amp=Take[full,4];
check[DeleteDuplicates[Flatten[amp[[All,1;;4]]/.e->0]]==={0}];
check[DeleteDuplicates[Together[Total[Transpose[amp[[All,1;;4]]]]/e]/.e->0]==={0}];
Put[amp,"amplitude.wl"];
Print["OK ",SessionTime[]];
(* Color d^{abc}/2 squared, 3 tags / 3!, Born trace and compensation
   for the factor 4 in the open-line integration routine. *)
norm=x y (1-x-y);
gram=DiagonalMatrix[{norm^-3,(1-2e)/norm,(1-2e)/norm,(1-2e)/norm}];
square=Together[Transpose[amp].gram.amp/(32(2-2e)(x+y))];
pairs=Flatten[Table[{i,j},{i,7},{j,i,7}],1];
vvs=Map[Function[p,If[SameQ@@p,1,2] Extract[square,p]],pairs];
check[Together[(vvs.(Times@@u[[#]]&/@pairs)/.{x->y,y->x,v[2]->v[3],v[3]->v[2],v[5]->v[6],v[6]->v[5]})-vvs.(Times@@u[[#]]&/@pairs)]===0];
Put[vvs,"Singlet.wl"];
Print["source ",SessionTime[]];
