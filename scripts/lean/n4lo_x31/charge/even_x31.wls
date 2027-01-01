(* Parity-even charged-current x31. Optional Q31_CUTS names a bare cut JSON. *)
If[Floor[$VersionNumber]!=15,Exit[1]];
$HistoryLength=0;
check[q_,msg_]:=If[!TrueQ[q],Print["Failed ",msg];Exit[2]];
home=Environment["EC_HOME"];If[!StringQ[home],home=FileNameJoin[{$HomeDirectory,"EC_N4LO"}]];
res=FileNameJoin[{home,"results/lean/n4lo_x40/dis/charge"}];
src=FileNameJoin[{home,"scripts/lean/n4lo_x40/dis/charge"}];
load[path_]:=Module[{v=Import[path,"RawJSON"]},check[AssociationQ[v],path];v];
fmt[v_]:=StringReplace[ToString[Expand[v],InputForm],"^"->"**"];
norm[v_]:=Expand[v/.{z4->2z2^2/5,z6->8z2^3/35,z8->24z2^4/175}];
cut[v_,n_]:=norm[Normal@Series[v,{ep,0,n}]];
col[v_,lo_,hi_]:=Association@Table[ToString[j]->fmt[Coefficient[v,ep,j]],{j,lo,hi}];
(* Allow Euler sums in individual cuts, as in n4lo_x31/constants. *)
read[t_Integer]:=t;
read[t_]:=Module[{s,u},
 check[StringQ[t],{"exact input",t}];
 s=StringReplace[t,{"**"->"^","zeta"->"z",WhitespaceCharacter->""}];
 check[StringMatchQ[s,RegularExpression["(?:[0-9+*/^()-]|z[2-9]|ln2|h[1357]+|g[a-e]+)+"]],{"bad constants",t}];
 u=Check[ToExpression[s],$Failed];
 check[FreeQ[u,$Failed|_Real|_DirectedInfinity|Indeterminate]&&PolynomialQ[u,Variables[u]]&&
  AllTrue[Variables[u],StringMatchQ[ToString[#,InputForm],RegularExpression["z[2-9]|ln2|h[1357]+|g[a-e]+"]]&],
  {"bad expression",t}];
 norm[u]];
unpack[row_,lo_,hi_]:=Module[{},
 check[AssociationQ[row]&&Sort@Keys[row]===Sort[ToString/@Range[lo,hi]],{"epsilon depth",lo,hi,row}];
 Expand@Total@Table[ep^j read[row[ToString[j]]],{j,lo,hi}]];
colors={"FFF","FFA","FAA","FFf","FAf","Fff"};
units=<|"FF"->cf^2,"FA"->cf ca,"Ff"->cf tf|>;
proj[v_,c_]:=Fold[Coefficient[#1,#2[[1]],StringCount[c,#2[[2]]]]&,Expand[v],{{cf,"F"},{ca,"A"},{tf,"f"}}];
beta0=(11ca-4tf)/3;
beta1=(34ca^2-20ca tf)/3-4cf tf;
lower=load[FileNameJoin[{src,"even_x22/even_x22.json"}]];
chain=load[FileNameJoin[{res,"even_chain.json"}]];
b1=cf unpack[lower["L1"],0,3];
r1=cf unpack[lower["R1"],0,2];
check[b1===cf unpack[chain["F"]["bare_L"],0,3],"one-gluon seed"];
(* Spectral rates. A_k multiplies exp[(k+1) ep log(mu^2/(-q^2-i0))]. *)
disc[n_]:=n(1-(n^2-1)z2 ep^2);
a0=cut[4(1-ep)(1-z2 ep^2/2)/(ep(3-2ep)(1-2ep)),1];
a1=cut[a0 r1/disc[2],1];
check[Coefficient[a1,ep,-1]===2cf&&Coefficient[a1,ep,0]===Expand[cf(55/3-16z3)],"Pi1"];
g2=4cf/3(-3cf/2+133ca/12-11tf/3);
p2=16cf(cf(-143/72-37z3/6+10z5)+ca(44215/2592-227z3/18-5z5/3)+tf(-3701/648+38z3/9));
a2=2beta0 Coefficient[a1,ep,-1]/(3ep^2)+(g2+3beta0 Coefficient[a1,ep,0])/(3ep)+p2+beta0 Coefficient[a1,ep,1];
r2=cut[(disc[3]a2-beta0 disc[2]a1/ep)/a0,1];
rateFile=load[FileNameJoin[{home,"results/lean/n4lo_x31/inputs.json"}]];
check[PolynomialQ[r2,ep],"R2 poles"];
KeyValueMap[Function[{k,v},
 check[StringMatchQ[rateFile[k],RegularExpression["(?:CF|CA|[ef0-9 +*/()^-]|z[2-5])+"]],k];
 check[norm[ToExpression[StringReplace[rateFile[k],{"**"->"^","CA"->"ca","CF"->"cf","f"->"tf","e"->"ep"}]]-v]===0,
       {"spectral rate",k}]],<|"R1"->r1,"R2"->r2|>];
b2=0;
Do[lc=lower["colors"][c];
 raw=unpack[lc["bare_L"],-2,2];
 check[norm[unpack[lc["RR"],-2,2]+unpack[lc["RV"],-2,2]-raw]===0,{"B2 cuts",c}];
 b2+=units[c]raw,{c,{"FF","FA","Ff"}}];
ct2=Expand[-beta0 b1/ep];
l2=Expand[b2+ct2];check[PolynomialQ[l2,ep],"L2 poles"];
ell2=cut[l2-b1 r1,2];
Do[lc=lower["colors"][c];
 check[proj[ct2,c]===unpack[lc["coupling_CT"],-2,2]&&proj[l2,c]===unpack[lc["L"],0,2]&&
  proj[cut[(2ep-3)ell2,2],c]===unpack[lc["X"],0,2],{"L2 CT and X2",c}],{c,{"FF","FA","Ff"}}];
(* Use bare B2 once in the coupling replacement and check via renormalized L2. *)
ct3=cut[-2beta0 b2/ep+(beta0^2/ep^2-beta1/(2ep))b1,1];
check[ct3===cut[-2beta0 l2/ep-(beta0^2/ep^2+beta1/(2ep))b1,1],"CT3"];
state3=cut[-ell2 r1-b1 r2,1];
check[state3===cut[-l2 r1+b1(r1^2-r2),1],"rate division"];
check[proj[ct3,"FFF"]===0&&proj[state3,"Fff"]===0,"zero columns"];
shifts=Association@Table[
 ct=proj[ct3,c];st=proj[state3,c];
 c-><|"coupling_CT"->col[ct,-2,1],"state"->col[st,0,1],
 "X31_offset"->fmt[2Coefficient[ct+st,ep,0]-3Coefficient[ct+st,ep,1]]|>,{c,colors}];
(* Verify the stored charge VVR components BEFORE using their sum. *)
pinned[name_,sha_]:=Module[{path=FileNameJoin[{res,"vvr_FFf",name}]},
 check[FileHash[path,"SHA256","HexString"]===sha,name];Get[path]];
vvr=pinned["series.wl","e0e73cdab9d5efd5b94e3489454b1d397b4785a13109ba6e6a49cf4c8ce13ed2"];
num=pinned["numeric.wl","77a4796bb72eb31d02258a8b95bd8a6f6ebccd8c1cb297915659406d975955ba"];
check[Keys[vvr]===Keys[num]==={"PA","NA","NB","PE","VVR"}&&Dimensions[Values@vvr]==={5,8}&&
 Expand[Total[Most[Values[vvr]]]-vvr["VVR"]]===ConstantArray[0,8],"FFf VVR pieces"];
check[Max[Abs[N[vvr["VVR"],65]-num["VVR"]]]<10^-43,"FFf numerical VVR"];
vvrFFf=Expand[(vvr["VVR"]/.{Pi->Sqrt[6z2],Zeta[3]->z3,Zeta[5]->z5}).Table[ep^j,{j,-6,1}]];
check[Complement[Variables[Expand[ep^6 vvrFFf]],{ep,z2,z3,z5}]==={},"VVR constants"];
cutrow[row_]:=Module[{lo},
 check[AssociationQ[row]&&KeyExistsQ[row,"1"]&&KeyExistsQ[row,"0"]&&
   AllTrue[Keys[row],StringMatchQ[#,RegularExpression["-?[0-9]+"]]&],{"missing cut coefficients",row}];
 lo=Min[ToExpression/@Keys[row]];
 check[Length[row]===2-lo,{"missing epsilon power",Keys[row]}];unpack[row,lo,1]];
assemble[c_,cuts_]:=Module[{names,rows,bare,ct,ren,st,ell,x30,x31},
 check[AssociationQ[cuts],{"cut table",c}];
 names=If[c==="Fff",{"VRR"},{"RRR","VRR","VVR"}];
 If[!StringContainsQ[c,"f"],AppendTo[names,"VVsR"]];
 rows=Map[cutrow,cuts];
 If[c==="FFf",
   check[Lookup[rows,"VVR",vvrFFf]===vvrFFf,"FFf VVR supplied"];
   rows["VVR"]=vvrFFf];
 Do[If[!MemberQ[names,k]&&Lookup[rows,k,0]===0,KeyDropFrom[rows,k]],{k,{"RRR","VVR","VVsR"}}];
 check[Sort[Keys[rows]]===Sort[names],{"cut content",c,Keys[rows],names}];
 bare=Expand[Total@Values[rows]];ct=proj[ct3,c];
 ren=Expand[bare+ct];
 check[PolynomialQ[ren,ep],{"uncancelled poles",c,Expand[ren-Coefficient[ren,ep,0]-ep Coefficient[ren,ep,1]]}];
 st=proj[state3,c];ell=Expand[ren+st];
 x30=-3Coefficient[ell,ep,0];x31=2Coefficient[ell,ep,0]-3Coefficient[ell,ep,1];
 check[Expand[x31-2Coefficient[bare,ep,0]+3Coefficient[bare,ep,1]-read[shifts[c]["X31_offset"]]]===0,{"X31 offset",c}];
 <|"bare_L"->col[bare,Min[0,Exponent[bare,ep,Min]],1],"L"->col[ren,0,1],"ell"->col[ell,0,1],
   "X30"->fmt[x30],"X31"->fmt[x31]|>];
fchain=chain["Fff"];
leading=assemble["Fff",<|"VRR"->fchain["bare_L"]|>];
check[proj[ct3,"Fff"]===unpack[fchain["coupling_CT"],-2,1]&&
 unpack[leading["L"],0,1]===unpack[fchain["L"],0,1]&&
 Expand[read[leading["X30"]]+ep read[leading["X31"]]]===unpack[fchain["X"],0,1],"chain"];
path=Environment["Q31_CUTS"];
inputs=If[StringQ[path],load[path],<||>];
check[Complement[Keys[inputs],colors]==={}&&(!StringQ[path]||Length[inputs]>0),"cut colors"];
done=Association@KeyValueMap[#1->assemble[#1,#2]&,inputs];
check[Lookup[done,"Fff",leading]===leading,"Fff input"];
done["Fff"]=leading;
(* Historical soft/bridge X30 is loaded only after forward assembly. *)
post=load[FileNameJoin[{src,"even_reference.json"}]]["comparison"];
Do[check[read[done[c]["X30"]]===read[post[c]["X"]],{"X30 mismatch",c,done[c]["X30"]}],{c,Keys[done]}];
rates=<|"F"->col[Expand[r1/cf],0,2]|>;
Do[rates[c]=col[proj[r2,c],0,1],{c,{"FF","FA","Ff"}}];
out=<|"rate"->rates,"shifts"->shifts,"FFf_VVR"->col[vvrFFf,-6,1],
 "assembled"->done,"pending"->Complement[colors,Keys[done]],"poles_cancelled"->Keys[done],
 "X30_checked"->Keys[done],"Fff_chain_checked"->True|>;
WriteString["stdout",ExportString[out,"RawJSON"],"\n"];
Exit[0];
