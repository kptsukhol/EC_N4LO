(* Independent spin-two subtraction and detector projection. Run at the checkout root. *)
Print[$Version]; If[Floor[$VersionNumber]!=15,Exit[1]];$HistoryLength=0;
load[p_]:=Import[p<>".json","RawJSON"];root="results/lean/n4lo_x40/dis/";
parse[t_String]:=Module[{s=StringReplace[t,{"**"->"^",Whitespace->""}]},
 If[!StringMatchQ[s,RegularExpression["(?:eps|ep|lab|z[2-7]|CA|CF|f|h|qa|qf|y|[0-9*/^()+-])+"]],Print["unexpected expression ",StringTake[s,UpTo[60]]];Exit[3]];
 ToExpression[s]]/.{eps->ep,z4->2z2^2/5,z6->8z2^3/35};
check[v_,label_]:=If[!AllTrue[Flatten[{Expand[v]}],#===0&],Print["FAIL ",label," ",Expand[v]];Exit[2]];
base=load[root<>"raw"];adj=load[root<>"colors/lower/raw"];faa=load[root<>"colors/lower/FAA"];fl=load[root<>"colors/lower/flavor"];
loc[k_]:=root<>Switch[k,"FFFF","", "FFFA","colors/adjoint/",_,"colors/full/"<>k<>"/"];
third={"FFF","FFA","FAA","FFf","FAf","Fff","S"};
uu=<|"FFFF"->1,"FFFA"->y,"FFAA"->y^2,"FAAA"->y^3,"QFA"->qa,"FAff"->y h^2,"fS"->h sg,"FS"->sg,"AS"->y sg,"QFF"->qf,"FFFf"->h,"FFAf"->y h,"FAAf"->y^2 h,"FFff"->h^2,"Ffff"->h^3|>;
res=load[root<>"X40"];
names=Keys[res];
If[Length[uu]!=15||names=={}||Complement[names,Keys[uu]]!={},Exit[4]];
Print[Length[names]," of 15 channels"];
part[v_,k_]:=Fold[Coefficient[#1,#2,Exponent[uu[k],#2]]&,v,{y,h,sg,qf,qa}];
pick[v_]:=Total[Table[uu[k]part[v,k],{k,names}]];
pull[p_,i_]:=parse/@Lookup[p,ToString[i]<>#&/@{"q","g"}];
col[1]=pull[base,1];col[2]=pull[base,2]+y pull[adj,2]+h pull[fl["Ff"],2];
w3={1,y,y^2,h,y h,h^2,sg};
col[3]=w3.(pull[#,3]&/@{base,adj,faa,fl["FFf"],fl["FAf"],fl["Fff"],fl["S"]});
col[4]=Total[Table[With[{raw=load[loc[k]<>"raw"]},uu[k]pull[If[KeyExistsQ[raw,k],raw[k],raw],4]],{k,names}]];
d=4-2ep;
expand[v_,l_]:=Expand[Normal@Series[v,{ep,0,l}]];
l[0]={0,0};f2[0]={1,0};
Do[norm=col[i]{1/8,-1/(4(d-2))};l[i]=expand[(norm/.lab->0)/(d^2-1),4-i];
If[i<4,f2[i]=expand[(Coefficient[norm,lab]/(d-1)+(d-1)l[i])/(d-2),3-i]],{i,4}];
mix=load[root<>"colors/mixing/flavor"];a=parse/@mix["A"];b=parse/@mix["B"];
beta={(11y-4h)/3,(34y^2-20y h)/3-4h,2857y^3/54+(2-205y/9-1415y^2/27)h+(44/9+158y/27)h^2,0};

(* Solve directly for the inverse MS matrix and the bare coupling. *)
bb[0]=0;mat[0]=IdentityMatrix[2];bb[1]=1;
Do[gg=Outer[Times,{1,-h},{a[[i]],b[[i]]}];g[i]=gg;
mat[i]=Expand[-Sum[mat[i-j].(g[j]+(i-j)beta[[j]]IdentityMatrix[2]),{j,1,i}]/(i ep)];
If[i>1,bb[i]=Expand[-Sum[(i-j)beta[[j]]bb[i-j],{j,i-1}]/((i-1)ep)]],{i,1,4}];
xb=Sum[bb[i]x^i,{i,1,4}];
Do[op[i,j]=Sum[Coefficient[Expand[xb^j],x,i-k]mat[k],{k,0,i-j}],{i,0,4},{j,0,i}];
Do[ren=expand[Sum[prop[j].op[i,j],{j,0,i}],If[prop===l,4,3]-i];
If[i==4&&Length[names]<15,ren=pick[ren]];
check[Table[Coefficient[ren,ep,-j],{j,1,4}],{"pole",prop,i}];
finite[prop,i]=ren,{prop,{l,f2}},{i,0,If[prop===l,4,3]}];
Print["Poles clear"];star=-Sum[beta[[i]]x^i,{i,3}];
fix[v_,n_]:=Table[Sum[Coefficient[v,ep,j]Coefficient[Expand[star^j],x,i],{j,0,n}],{i,0,n}];
Do[fixrow[prop,n]=Total[Table[fix[finite[prop,i],n-i][[-1]],{i,0,n}]],
 {prop,{l,f2}},{n,0,If[prop===l,4,3]}];

(* Use the unnormalized right null vector after the fixed-point substitution. *)
Do[tp[prop,i]=Expand[Sum[fixrow[prop,i-j].{b[[j+1]],-a[[j+1]]},{j,0,Min[3,i]}]],
 {prop,{l,f2}},{i,0,If[prop===l,4,3]}];
dc=4-2star;
num=-(dc-1)^2 Sum[tp[l,i]x^i,{i,4}];
den=2(dc-2)Sum[tp[f2,i]x^i,{i,0,3}]-(dc-3)Sum[tp[l,i]x^i,{i,3}];
nn=Table[Expand[Coefficient[num,x,i]],{i,4}];dd=Table[Expand[Coefficient[den,x,i]],{i,0,3}];
r4=Expand[nn[[4]]/dd[[1]]-(nn[[3]]dd[[2]]+nn[[2]]dd[[3]]+nn[[1]]dd[[4]])/dd[[1]]^2+
 (nn[[2]]dd[[2]]^2+2nn[[1]]dd[[2]]dd[[3]])/dd[[1]]^3-nn[[1]]dd[[2]]^3/dd[[1]]^4];
If[Length[names]==15,check[r4-pick[r4],"full color basis"]];

(* Restore the physical coefficient using the lower-dimensional cut slopes. *)
low=load[root<>"../../n4lo_x31/assembly"];tab=load[root<>"../../n4lo_x31/X31"];
s[i_,j_]:=parse[low["X"<>ToString[i]][ToString[j]]]/.{CF->1,f->h,CA->y};
s31=w3.(parse[tab[#]["X31"]]&/@third);
{b0,b1,b2}=Take[beta,3];
del=Expand[b0 s31+b1 s[2,1]+b2 s[1,1]-b0^2 s[2,2]-2b0 b1 s[1,2]+b0^3 s[1,3]];
Do[data=load[loc[k]<>"coefficient"];
cl=If[MemberQ[{"FFFF","FFFA","QFA"},k],data["CL"],data["detector"][k]["CL"]];
If[Length[cl]>2,cl=Last[cl]];
check[part[finite[l,4],k]-(parse/@cl),{"CL",k}];
check[part[r4,k]-parse[res[k]["rho4"]],{"crit",k}];
check[part[r4+del,k]-parse[res[k]["X40"]],{"X",k}];
check[part[r4+del,k]+2parse[res[k]["A4"]],{"energy",k}];
Print[k," pass ",N[part[{r4,r4+del},k]/.Table[Symbol["z"<>ToString[i]]->Zeta[i],{i,2,7}],18]],{k,names}];
If[Length[names]<15,Exit[0]];
(* SU(3) Gell-Mann basis, normalized by 1/2. Symmetrized traces are read off
   as the coefficients of the generating polynomial divided by multinomial. *)
gell={{u3+u8/Sqrt[3],u1-I u2,u4-I u5},{u1+I u2,-u3+u8/Sqrt[3],u6-I u7},{u4+I u5,u6+I u7,-2u8/Sqrt[3]}}/2;
vars={u1,u2,u3,u4,u5,u6,u7,u8};
inv[n_]:=Expand[Tr[MatrixPower[gell,n]]];
check[inv[2]-vars.vars/2,"trace"];
(* On F x Fbar the eigenvalues are pairwise differences. The singlet contributes zero. *)
adj4=Expand[6inv[4]+6inv[2]^2];
contract[a_,b_]:=Sum[rule[[2]] Fold[Coefficient[#1,First[#2],Last[#2]]&,b,Transpose[{vars,First[rule]}]]/(Multinomial@@First[rule]),{rule,CoefficientRules[a,vars]}]/3;
{sing,qfa,qff}=FullSimplify[{contract[4 inv[3],4 inv[3]],contract[inv[4],adj4],contract[inv[4],inv[4]]}];
Print["dabc²/3, dFA/3, dFF/3 = ",{sing,qfa,qff}];check[{sing,qfa,qff}-{40/9,5/2,5/36},"SU3 color"];
cf=4/3;

(* Compare the full charge-dependent SU(3) polynomial, including both quartics. *)
qcd=load[root<>"QCD"];
fields={"rho4","X40","A4"};
poly=cf^4 {r4,r4+del,-(r4+del)/2}/.
 {y->3/cf,h->nf/(2cf),qa->qfa/cf^4,qf->nf qff/cf^4,sg->sing rq/cf^3};
basis=<|"1"->1,"nf"->nf,"nf**2"->nf^2,"nf**3"->nf^3,"rQ"->rq,"nf*rQ"->nf rq|>;
Do[row=qcd["SU3"][fields[[i]]];
 If[Sort[Keys[row]]!=Sort[Keys[basis]],Exit[5]];
 check[poly[[i]]-Total[Table[basis[k]parse[row[k]],{k,Keys[basis]}]],fields[[i]]],{i,3}];
Do[charges=Take[{2,-1,-1,2,-1},n]; ratio=Total[charges]^2/(charges.charges);
 row=qcd["electromagnetic"][ToString[n]];
 check[ratio-parse[row["rQ"]],{"charges",n}];
 val=N[poly/.{nf->n,rq->ratio}/.Table[Symbol["z"<>ToString[i]]->Zeta[i],{i,2,7}],30];
 nums=Lookup[row,fields];
 If[!AllTrue[nums,StringMatchQ[#,RegularExpression["-?[0-9]+[.][0-9]+"]]&],Exit[6]];
 If[Max[Abs[1-(ToExpression/@nums)/val]]>10^-18,Exit[7]];
 Print["SU(3) nf=",n," checked ",N[val,16]],{n,3,5}];
Exit[0];
