If[$VersionNumber<15,Quit[1]];
check[t_,s_]:=If[!TrueQ[t],Print["Failed ",s];Quit[1]];
rows=Import["spin.json","RawJSON"];
{gram,amp,ma}=Get["garland.wl"];
g={{0,x,y},{x,0,z},{y,z,0}}/2;
sq[r_]:=Expand[r.g.r];
mass= {x+y+z,x,y,z};
zero=ConstantArray[0,7];
bb[t_]:=If[t===0,zero,UnitVector[7,First@FirstPosition[mass,t,Missing[],{1}]]];
sm[rs_]:=sm[rs]=Table[sq[a-b],{a,rs},{b,rs}];
scaleless[rs_]:=Length[rs]<2||Union[Flatten[sm[rs]]]==={0};
scalar[rs_]:=scalar[rs]=Module[{s=sm[rs],ss,a,b,bs,st},
 ss=DeleteCases[Flatten@Table[s[[i,j]],{i,Length[s]},{j,i+1,Length[s]}],0];
 Switch[Length[rs],
 2,bb[First[ss]],
 3,check[1<=Length[ss]<=2,ss];{a,b}=PadRight[ss,2];2(d-3)/(4-d)*(bb[a]-bb[b])/(a-b),
 4,bs=Together[LinearSolve[s,ConstantArray[1,4]]];
 st=Complement[mass,ss];check[Length[st]===1,ss];
 Together[bs.Table[scalar[Delete[rs,i]],{i,4}]+(d-3)Total[bs]UnitVector[7,3+First@FirstPosition[mass,First@st,Missing[],{1}]]]
 ]];
ls={u,h1,h2,h3};
mon[v_,p_]:=Times@@MapThread[If[#2===0,1,#1^#2]&,{v,p}];
proj[rs_]:=proj[rs]=Module[{r0=First[rs],ds=Array[dd,Length[rs]],vv,iv,zz,hh,p,pp,jj},
 vv=(#-r0)&/@Rest[rs];iv=Inverse[vv.g.Transpose[vv]];
 zz=(Rest[ds]-First[ds]-(sq/@vv))/2;
 hh=Together[zz.iv.vv.g];
 p=Map[Together,g-g.Transpose[vv].iv.vv.g,{2}];
 pp=Together[First[ds]-zz.iv.zz];
 jj=Prepend[IdentityMatrix[3],-2r0];
 {ds,Prepend[hh-r0.g,First[ds]-2r0.hh+sq[r0]],jj.p.Transpose[jj] pp/(d-Length[rs]+1)}
];
reduce[rs_,expr_]:=If[scaleless[rs],zero,Total[Prepend[(Last[#]red[rs,First[#]])&/@CoefficientRules[expr,ls],zero]]];
red[rs_,p_]:=red[rs,p]=Module[{ds,hh,pm,poly},
 check[Total[p]<=3,p];{ds,hh,pm}=proj[rs];
 poly=mon[hh,p]+Sum[If[p[[i]]>0&&p[[j]]>Boole[i==j],p[[i]](p[[j]]-Boole[i==j])pm[[i,j]]mon[hh,p-UnitVector[4,i]-UnitVector[4,j]]/2,0],{i,4},{j,4}];
 Together[Total[Prepend[(Together[Last[#]]pinch[rs,First[#]])&/@CoefficientRules[poly,ds],zero]]]];
pinch[rs_,p_]:=pinch[rs,p]=If[Total[p]===0,scalar[rs],reduce[Pick[rs,p,0],mon[(u+2#.Rest[ls]+sq[#])&/@rs,Max[0,#-1]&/@p]]];
process[row_]:=Module[{den=row["den"],ext,rs,poly},
 ext=Times@@(sq[Most[#]]&/@Select[den,Last[#]===0&]);
 rs=Most/@Select[den,Last[#]===1&];
 poly=ToExpression[Join[row["odd"],row["vector"]]];
 Print[row["id"]," ",SessionTime[]];
 Together[reduce[rs,#]/ext]&/@poly];
rows=Take[rows,11];
raw=process/@rows;
Put[raw,"raw.wl"];
colors=Transpose[Lookup[rows,"twice"]]/2;
mat=Map[Together,colors.raw/.z->1-x-y,{3}];
Put[mat,"mat.wl"];
new=Join[Take[ma,4],Reverse@Take[ma,-3]];
gar=Map[Together,{-2amp[[1]], Total[amp]},{2}];
cmp=Table[2 gram[[1]].Outer[D,gar[[i]],new],{i,2}]/.z->1-x-y;
dv=Map[Together,mat[[All,8;;14]]-cmp,{3}];
Put[dv,"dv.wl"]; Print["vector zeros ",Count[dv,0,{3}]," / 98 ",SessionTime[]];
check[Union[Flatten[dv]]==={0},"vector reconstruction"];
