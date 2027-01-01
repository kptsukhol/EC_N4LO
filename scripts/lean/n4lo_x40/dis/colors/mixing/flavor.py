"""Spin-two DIS with sea and separate-current terms. Run with one or more color JSON maps."""
import argparse
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

from higher import DIS, KERNEL

DEPENDENCIES = {
    'FFFF': (), 'FFFA': (), 'FFAA': (), 'FAAA': (), 'QFA': (),
    'Ff': (), 'FFf': ('Ff',), 'FAf': ('Ff',), 'Fff': ('Ff',), 'S': (),
    'FFFf': ('FFf',), 'FFAf': ('FFf','FAf'), 'FAAf': ('FAf',),
    'FFff': ('FFf','Fff'), 'FAff': ('FAf','Fff'), 'Ffff': ('Fff',),
    'FS': ('S',), 'AS': ('S',), 'fS': ('S',), 'QFF': (),
}

PROGRAM = r'''
check[test_,details_] := If[!TrueQ[test], Print["flavor DIS check failed ",details]; Exit[1]];
check[Floor[$VersionNumber]==15,$Version];
$HistoryLength=0;
{root,input,output}=Take[$CommandLine,-3];
load[path_]:=Import[FileNameJoin[{root,path}],"RawJSON"];
parse[t_String]:=Module[{str=StringReplace[t,{"**"->"^",Whitespace->""}]},
 check[StringMatchQ[str,RegularExpression["(?:eps|ep|lab|z[2-7]|CA|CF|f|y|[0-9*/^()+-])+"]],"bad expression"];
 ToExpression[str]/.eps->ep];
canon[u_]:=Expand[Expand[u]/.{z4->2z2^2/5,z6->8z2^3/35}];
cut[u_,n_]:=canon[Normal[Series[u,{ep,0,n}]]];
equal[u_,v_]:=AllTrue[Flatten[{canon[u-v]}],#===0&];
fmt[u_]:=StringReplace[ToString[u,InputForm],"^"->"**"];
encode[u_]:=Map[fmt,u,{ArrayDepth[u]}];
(* h=f/CF. The scaled gluon operator basis changes BOTH rows of gamma. *)
base=load["colors/mixing/higher.json"];
(* Moch et al. 1707.08315 (B.1) and 2111.15561 (5),(8). *)
ns4=2h (190912/2187-2528z3/81+128z4/3-640z5/3+
 y (-177748/2187+12928z3/27-544z4/3+320z5/9)+
 y^2 (-53018/243-4040z3/9+416z4/3+4480z5/27))+
 4h^2 (24944/2187-128z3/3+64z4/3+y (6350/729+128z3/3-64z4/3))+
 8h^3 (-1024/2187+128z3/81)+qa (-736+1984z3+5120z5)/9+
 qf (832+1024z3-2560z5)/9;
ps4=2h (227938/2187+1952z3/81+256z4/9-640z5/3+
 y (-162658/6561+8048z3/27-1664z4/9+320z5/9)+
 y^2 (-410299/6561-26896z3/81+1408z4/9+4480z5/27))+
 4h^2 (-73772/6561-5248z3/81+320z4/9+y (160648/6561+48z3-320z4/9))+
 8h^3 (-1712/729+128z3/27)+qf (1024+256z3-2560z5)/9;
qg4=4h (-110714/6561-272z3/9+224z4/9+
 y (249310/6561+5632z3/81-440z4/9)+
 y^2 (48625/2187-3572z3/81+24z4+160z5/27))+
 8h^2 (-8744/2187+128z3/27+y (3385/2187-176z3/81))+
 qa (368-992z3-2560z5)/9+qf (-928-640z3+2560z5)/9;
(* Tanaka 1811.07879 (72)-(74), ln mu -> ln mu^2 and nf -> 2f. *)
aq=Expand[(parse/@base["A"])+{0,-208h/27,
 h (256z3/3-14188/243+y (-256z3/3-44/9))-1136h^2/81,ns4+ps4}];
bg=Expand[(parse/@base["B"])+{0,0,2h (2116y-346)/243,qg4}];
(* SU(3) checks of both columns, 2111.15561 (21),(25). *)
qcd[v_,nf_]:=N[Table[(v[[j]]/v[[1]]) (1/(3Pi))^(j-1),{j,2,4}]/.
 {h->3nf/8,y->9/4,qa->5/2 (3/4)^4,qf->5nf/36 (3/4)^4,
 z3->Zeta[3],z4->Zeta[4],z5->Zeta[5]},12];
check[Max[Abs[Flatten[{qcd[aq,3],qcd[aq,4],qcd[bg,3],qcd[bg,4]}-
 {{.736828,.517255,.756972},{.621883,.146133,.362201},
 {.900404,.012215,-.055970},{.900404,-.102840,-.236731}}]]]<.000001,"QCD singlet gamma"];
beta={(11y-4h)/3,34y^2/3-(20y/3+4)h,
 2857y^3/54+(2-205y/9-1415y^2/27)h+(44/9+158y/27)h^2};
{b0,b1,b2}=beta;
star=-beta.{x,x^2,x^3};
xb=x-b0 x^2/ep+(b0^2/ep^2-b1/(2ep))x^3+
 (-b0^3/ep^3+7b0 b1/(6ep^2)-b2/(3ep))x^4;
check[Normal[Series[Expand[(ep x-x star)D[xb,x]-ep xb],{x,0,4}]]===0,"coupling RG"];
gg=MapThread[{{#1,#2},{-h #1,-h #2}}&,{aq,bg}];
rho={};
Do[AppendTo[rho,Expand[-(aq[[n]]+Sum[bg[[j]]rho[[n-j+1]],{j,2,n}])/bg[[1]]]],{n,4}];
Do[check[equal[aq[[n]]+Sum[bg[[j]]rho[[n-j+1]],{j,n}],0],{"stationary",n}],{n,4}];
zz={IdentityMatrix[2]}; uu=zz;
Do[
 term=gg[[n]]+Sum[gg[[j]].zz[[n-j+1]]-(n-j)beta[[j]]zz[[n-j+1]],{j,n-1}];
 AppendTo[zz,Expand[term/(n ep)]];
 AppendTo[uu,Expand[-Sum[zz[[j+1]].uu[[n-j+1]],{j,n}]]];
 check[equal[Sum[uu[[j+1]].zz[[n-j+1]],{j,0,n}],0],"reverse inverse"],
 {n,4}];
Do[check[equal[{h,1}.zz[[j]],{0,0}],{"momentum sum",j-1}],{j,2,5}];
Do[check[equal[v/.{h->0,qa->0,qf->0},Map[parse,base[k],{-1}]],k],
 {k,{"rho","Z","Zinv"}},{v,{Switch[k,"rho",rho,"Z",zz,"Zinv",uu]}}];
check[FreeQ[rho,qa|qf],"quartic cancellation"];
(* Flavor-dependent residues in Tanaka (75),(76) separately in both columns. *)
check[equal[zz[[4,1]]-(zz[[4,1]]/.h->0),{
 (2h(320/81-616y/81)+4h^2 32/27)/ep^3+
 (2h(3272y/243-560/243)-4h^2 104/81)/ep^2+
 (2h(-2(192z3+11)y/27-2(3547-5184z3)/729)-4h^2 284/243)/ep,
 (4h(154y/81-80/81)-8h^2 8/27)/ep^3+4h(-355y/243-10/9)/ep^2+
 4h(1058y-173)/(729ep)}],"Tanaka (75),(76)"];
mix=<|"A"->encode[aq],"B"->encode[bg],"beta"->encode[beta],
 "rho"->encode[rho],"Z"->encode[zz],"Zinv"->encode[uu]|>;

(* Express the bare forward sum in x, then multiply on the right by Z inverse. *)
change[rows_,var_]:=Table[
 Sum[Coefficient[Expand[var^j],x,i]rows[[j+1]],{j,0,i}],{i,0,Length[rows]-1}];
multiply[rows_,z_]:=Table[
 Sum[rows[[n-j+1]].z[[j+1]],{j,0,n}],{n,0,Length[rows]-1}];
subtract[t_,extra_:0]:=Module[{r=change[t,xb],c},
 c=multiply[r,uu];
 check[equal[multiply[c,zz],r],"forward substitution"];
 Table[cut[c[[n+1]],Length[c]-1-n+extra],{n,0,Length[c]-1}]];
polynomial[v_]:=AllTrue[Flatten[v],PolynomialQ[#,ep]&];

(* Round trip on arbitrary dimensional rows, truncated before subtraction. *)
inv=Normal[InverseSeries[Series[xb,{x,0,4}]]];
Do[
 test=Prepend[Table[Sum[(1+i+2j+3k){i+1,-i-2}ep^k (y+2h)^j,{j,0,i-1},{k,0,m-i}],
  {i,m}],born];
 test[[4]]+=sg {11,-7}(1+(m-3)ep);
 If[m==4,test[[5]]+=(qf+sg (1+y+3h)){13,17}];
 synth=change[multiply[test,zz],inv];
 synth=Table[cut[synth[[i+1]],m-i],{i,0,m}];
 check[equal[subtract[synth],test],{"round trip",m}];
 synth[[-1,2]]+=h y/ep;
 check[!polynomial[subtract[synth]],"perturbed gluon pole"],{m,{3,4}},{born,{{0,0},{1,0}}}];

rows=Import[input,"RawJSON"];
(* Each monomial is divided by the corresponding power of CF. *)
units=<|"F"->1,"FF"->1,"FA"->y,"Ff"->h,
 "FFF"->1,"FFA"->y,"FAA"->y^2,"FFf"->h,"FAf"->y h,"Fff"->h^2,"S"->sg,
 "FFFF"->1,"FFFA"->y,"FFAA"->y^2,"FAAA"->y^3,"FFFf"->h,"FFAf"->y h,
 "FAAf"->y^2 h,"FFff"->h^2,"FAff"->y h^2,"Ffff"->h^3,"FS"->sg,"AS"->sg y,
 "fS"->sg h,"QFA"->qa,"QFF"->qf|>;
part[v_,k_]:=Fold[Coefficient[#1,#2,Exponent[units[k],#2]]&,v,{y,h,sg,qf,qa}];
only[v_,cols_]:=If[cols==={},0v,Total[(units[#]part[v,#])&/@cols]];
thirdNames={"FFF","FFA","FAA","FFf","FAf","Fff","S"};
low=load["../../n4lo_x31/assembly.json"]; third=load["../../n4lo_x31/X31.json"];
slope[i_,j_]:=parse[low["X"<>ToString[i]][ToString[j]]]/.{CF->1,CA->y,f->h};
x3[j_]:=Total[(units[#]parse[third[#]["X3"<>ToString[j]]])&/@thirdNames];
shift=canon[-Sum[x^i star^j slope[i,j],{i,2},{j,1,4-i}]-x^3 star x3[1]];
ref=load["../shifts.json"]["X40_minus_rho4"];
check[equal[Coefficient[shift,x,4],Total[(units[#]parse[ref[#]])&/@Keys[ref]]],"all physical shifts"];
If[Length[rows]==0,Export[output,mix,"RawJSON"];Exit[0]];

(* Include the existing ordinary color rows through order three. Missing fourth-order
   longitudinal terms drop out in every other fourth-order color. *)
pure=load["raw.json"]; adj=load["colors/lower/raw.json"]; faa=load["colors/lower/FAA.json"];
levels={{"F"},{"FF","FA","Ff"},thirdNames,Keys[ref]};
cols=Table[Select[levels[[i]],KeyExistsQ[rows,#]&],{i,4}];
keep={{"F"},Join[{"FF","FA"},cols[[2]]],Join[{"FFF","FFA","FAA"},cols[[3]]],cols[[4]]};
last=If[cols[[4]]==={},3,4];
row[k_]:=Switch[k,"F"|"FF"|"FFF",pure,"FA"|"FFA",adj,"FAA",faa,_,rows[k]];
d=4-2ep;
norm={1/8,-1/(4(d-2))};
bareL={{0,0}}; bare2={{1,0}};
Do[
 key=ToString[i]<>#&/@{"q","g"};
 raw=Total[Table[
   pair=Expand[parse/@Lookup[row[k],key]];
   check[FreeQ[pair,y|CF|CA|f],{k,"expect color-stripped rows"}];
   check[AllTrue[pair,PolynomialQ[Expand[ep^i #],ep]&&PolynomialQ[#,lab]&&Exponent[#,lab]<=1&],
    {i,k,"Laurent"}];
   Do[If[pair[[j]]===0,
     check[j==2&&MemberQ[{"Ff","Fff","Ffff"},k],{i,k,j,"unsupported zero"}],
     check[Exponent[pair[[j]]/.lab->0,ep]>=4-i,{i,k,j,"longitudinal depth"}];
     If[i<4,check[Exponent[Coefficient[pair[[j]],lab],ep]>=3-i,{i,k,j,"angular depth"}],
       check[FreeQ[pair[[j]],lab],{i,k,"four-loop projector"}]]],{j,2}];
   units[k]pair,{k,keep[[i]]}]];
 l=norm (raw/.lab->0)/(d^2-1);
 AppendTo[bareL,cut[l,4-i]];
 If[i<=3,AppendTo[bare2,cut[(norm Coefficient[raw,lab]/(d-1)+(d-1)l)/(d-2),3-i]]],
 {i,last}];
wilson[t_,m_]:=Module[{v=subtract[t,m-Length[t]+1],col,residues},
 Do[Do[col=part[v[[i+1]],k];residues=canon[Sum[ep^j Coefficient[col,ep,j],{j,-i,-1}]];
    check[equal[residues,0],{"pole",m,i,k,residues}],{k,keep[[i]]}];
   v[[i+1]]=only[v[[i+1]],keep[[i]]],{i,Length[t]-1}];
 v];
cl=wilson[bareL,4]; c2=wilson[bare2,3];

(* Larin et al. hep-ph/9605317 Table 2 and pp. 34,36,38,41.
   Each reference row is {CLq,CLg,C2q,C2g}, with the gluon rescaling. *)
bench=<|
 "Ff"->{2(-80/27-92/27),0,2(-133/81-4),0},
 "FFf"->{2(-46898/1215-5056z3/45+512z5/3+25534/405-2848z3/45),
   4(9031/1215+256z3/45),
   2(-28249/2430-17296z3/405+32z4/3+128z5/3-341701/21870-1352z3/45+32z4/3),
   4(23291/4860-104z3/405)},
 "FAf"->{2(-48058/1215+304z3/5-256z5/3-204548/1215-1568z3/45+320z5/3),
   4(-5431/405+4z3/15),
   2(1177679/21870-1376z3/45-32z4/3-64z5/3-998153/10935+17432z3/405-32z4/3+80z5/3),
   4(130219/21870+622z3/405)},
 "Fff"->{4(3364/405+64z3/15+2168/243),0,
   4(-77623/10935+3232z3/405+7814/2187+64z3/81),0},
 "S"->{82/15-168z3/5+32z5,1/3+476z3/15-112z5/3,
   31/5-76z3/15-16z5/3,-1/2+34z3/15-8z5/3}|>;
Do[residual=canon[part[Join[cl[[i+1]],c2[[i+1]]]/.ep->0,k]-bench[k]];
 check[equal[residual,0],{"Larin",k,residual}],{i,2,3},{k,cols[[i]]}];

stress[c_,depth_]:=Table[cut[c[[n+1,1]]+Sum[rho[[j+1]]c[[n-j+1,2]],{j,0,n-1}],depth-n],
 {n,0,Length[c]-1}];
lt=stress[cl,4]; ft=stress[c2,3];
den=2(d-2)ft-(d-3)Take[lt,4];
check[Expand[den[[1]]]==4-4ep,"Born"];
ratio={1};
Do[AppendTo[ratio,cut[(-(d-1)^2 lt[[n+1]]-
 Sum[den[[j+1]]ratio[[n-j+1]],{j,1,n-1}])/(4-4ep),last-n]],{n,last}];
(* Substitute epsilon* separately into numerator and denominator for a second check. *)
fixed[v_,n_]:=canon[Sum[Coefficient[v[[i+1]],ep,j]Coefficient[Expand[star^j],x,n-i],
 {i,0,Min[n,Length[v]-1]},{j,0,n-i}]];
crit=Table[fixed[ratio,i],{i,0,last}];
Do[check[equal[fixed[(d-1)^2 lt,n]+Sum[fixed[den,j]crit[[n-j+1]],{j,0,n-1}],0],
 {"fixed point tensor",n}],{n,last}];
phys=Table[canon[crit[[i+1]]+Coefficient[shift,x,i]],{i,0,last}];
Do[check[equal[part[phys[[i+1]],k],part[If[i==3,x3[0],slope[i,0]],k]],
 {"physical",i,k}],{i,3},{k,keep[[i]]}];
one[i_,k_]:=Module[{at,critical,z,values},
 at=part[ratio[[i+1]]/.ep->0,k];critical=part[crit[[i+1]],k];z=part[phys[[i+1]],k];
 values=<|"order"->i,"CL"->encode[part[cl[[i+1]],k]],"CLT"->fmt[part[lt[[i+1]],k]],
 "DIS_at_ep0"->fmt[at],"critical_shift"->fmt[canon[critical-at]],"critical"->fmt[critical],
 "physical_shift"->fmt[canon[z-critical]],"X"->fmt[z],"energy"->fmt[canon[-z/2]]|>;
 If[i<=3,values["C2"]=encode[part[c2[[i+1]],k]];values["C2T"]=fmt[part[ft[[i+1]],k]]];
 values];
out=Association[Flatten[Table[k->one[i,k],{i,2,last},{k,cols[[i]]}]]];
If[KeyExistsQ[out,"Ffff"],
 check[equal[part[phys[[5]],"Ffff"],parse[load["../Ffff.json"]["X40"]]],"independent Mellin X40"]];
Export[output,<|"poles_cancelled"->True,"detector"->out|>,"RawJSON"];
'''


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('maps', nargs='*', type=Path, help='color to {nq, ng} bare Laurent polynomials')
    cli.add_argument('--channel', nargs=2, action='append', metavar=('COLOR','JSON'), default=[],
                     help='add an unwrapped raw pair, e.g. --channel FS full/FS/raw.json')
    args = cli.parse_args()
    rows = {}
    for path in args.maps:
        new = json.loads(path.read_text())
        if not new or set(new) & set(rows) or not set(new) <= DEPENDENCIES.keys():
            cli.error(f'empty, duplicate or unknown colors in {path}')
        rows.update(new)
    for color, path in args.channel:
        if color not in DEPENDENCIES or color in rows:
            cli.error(f'duplicate or unknown color {color}')
        rows[color] = json.loads(Path(path).read_text())
    for key, values in rows.items():
        missing = set(DEPENDENCIES[key]) - rows.keys()
        if missing:
            cli.error(f'{key} also requires {sorted(missing)}')
        order = 2 if key=='Ff' else 3 if key in ('FFf','FAf','Fff','S') else 4
        if set(values)!={f'{order}q', f'{order}g'}:
            cli.error(f'{key} requires quark and gluon entries at order {order}')
    print(json.dumps(compute(rows),indent=1))


def compute(rows):
    with TemporaryDirectory() as tmp:
        src, inputs, result = [Path(tmp)/name for name in ('flavor.wls','inputs.json','result.json')]
        src.write_text(PROGRAM)
        inputs.write_text(json.dumps(rows))
        subprocess.run([KERNEL, '-noprompt', '-script', src, DIS, inputs, result],check=True,stdout=sys.stderr)
        return json.loads(result.read_text())


if __name__=='__main__':
    main()
