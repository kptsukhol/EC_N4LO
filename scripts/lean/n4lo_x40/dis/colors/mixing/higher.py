"""Spin-two DIS for ordinary Casimirs independent of nf after column rescaling."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

KERNEL = os.environ.get('WOLFRAM_KERNEL', Path.home()/'programs/WolframEngine/15.0/Executables/WolframKernel')
DIS = Path(__file__).resolve().parents[6]/'results/lean/n4lo_x40/dis'

# Retain y=CA/CF symbolically. The raw argument at index j supplies [y^(j-1)].
PROGRAM = r'''
check[test_,details_] := If[!TrueQ[test], Print["higher DIS check failed ",details]; Exit[1]];
check[Floor[$VersionNumber]==15,$Version];
$HistoryLength=0;
{root,input,output}=Take[$CommandLine,-3];
load[path_]:=Import[FileNameJoin[{root,path}],"RawJSON"];
parse[t_String]:=Module[{str=StringReplace[t,{"**"->"^",Whitespace->""}]},
 check[StringMatchQ[str,RegularExpression["(?:eps|ep|lab|z[2-7]|CA|CF|f|[0-9*/^()+-])+"]],"bad expression"];
 ToExpression[str]/.eps->ep];
canon[u_]:=Expand[Expand[u]/.{z4->2z2^2/5,z6->8z2^3/35}];
cut[u_,n_]:=canon[Normal[Series[u,{ep,0,n}]]];
equal[u_,v_]:=AllTrue[Flatten[{canon[u-v]}],#===0&];
fmt[u_]:=StringReplace[ToString[u,InputForm],"^"->"**"];
encode[u_]:=Map[fmt,u,{ArrayDepth[u]}];
basis={load["mixing/mixing.json"],load["colors/mixing/mixing.json"]};
lower[k_]:=Map[parse,basis[[1]][k],{-1}]+y Map[parse,basis[[2]][k],{-1}];

(* Moch et al. 1707.08315 (B.1), Tanaka 1811.07879 (74), Moch et al. 2111.15561 (8). *)
aq=lower["A"]+y^2 {0,0,20920/243+64z3/3,
 -1626064/2187-25744z3/27+352z4+4480z5/9+
 y (1734130/2187+34936z3/81-352z4/3-12160z5/27)};
bg=lower["B"]+y^2 {0,0,-3589/81+48z3,
 2(763868/6561-12808z3/27+2068z4/9+40z5/9+
 y (-88769/729+31112z3/81-132z4-3560z5/27))};
beta={11y/3,34y^2/3,2857y^3/54};
{b0,b1,b2}=beta;
star=-beta.{x,x^2,x^3};
xb=x-b0 x^2/ep+(b0^2/ep^2-b1/(2ep))x^3+
 (-b0^3/ep^3+7b0 b1/(6ep^2)-b2/(3ep))x^4;
check[Normal[Series[Expand[(ep x-x star)D[xb,x]-ep xb],{x,0,4}]]===0,"coupling RG"];
gg=MapThread[{{#1,#2},{0,0}}&,{aq,bg}];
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
Do[check[equal[Coefficient[v,y,0]+y Coefficient[v,y,1],lower[k]],k],
 {k,{"rho","Z","Zinv"}},{v,{Switch[k,"rho",rho,"Z",Take[zz,4],"Zinv",Take[uu,4]]}}];
check[equal[Coefficient[zz[[4,1]],y,2],{
 968/(81ep^3)-6584/(243ep^2)+8(648z3+2615)/(729ep),
 2(-242/(81ep^3)+997/(243ep^2)+(3888z3-3589)/(486ep))}],"Tanaka (75),(76)"];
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
project[v_,k_]:=Sum[y^j Coefficient[v,y,j],{j,0,k}];
polynomial[v_]:=AllTrue[Flatten[v],PolynomialQ[#,ep]&];

(* Round trip on arbitrary dimensional rows, truncated before subtraction. *)
inv=Normal[InverseSeries[Series[xb,{x,0,4}]]];
Do[
 test=Prepend[Table[Sum[(1+i+2j+3k){i+1,-i-2}ep^k y^j,{j,0,i-1},{k,0,m-i}],
  {i,m}],born];
 synth=change[multiply[test,zz],inv];
 synth=Table[cut[synth[[i+1]],m-i],{i,0,m}];
 check[equal[subtract[synth],test],{"round trip",m}];
 synth[[-1,2]]+=y^2/ep;
 check[!polynomial[subtract[synth]],"perturbed gluon pole"],{m,{3,4}},{born,{{0,0},{1,0}}}];

rows=Import[input,"RawJSON"];
ny=Length[rows]-1;
last=If[KeyExistsQ[Last[rows],"4q"],4,3];
d=4-2ep;
norm={1/8,-1/(4(d-2))};
bareL={{0,0}}; bare2={{1,0}};
Do[
 key=ToString[i]<>#&/@{"q","g"};
 raw=Sum[
   pair=Expand[parse/@Lookup[rows[[j+1]],key]];
   check[AllTrue[pair,PolynomialQ[Expand[ep^i #],ep]&&PolynomialQ[#,lab]&&Exponent[#,lab]<=1&],{i,j,"Laurent"}];
   check[AllTrue[pair/.lab->0,Exponent[#,ep]>=4-i&],{i,j,"L depth"}];
   If[i<4,check[AllTrue[Coefficient[pair,lab],Exponent[#,ep]>=3-i&],{i,j,"angular depth"}],
     check[FreeQ[pair,lab],{i,j,"4-loop projector"}]];
   y^j pair,{j,0,Min[i-1,ny]}];
 l=norm (raw/.lab->0)/(d^2-1);
 AppendTo[bareL,cut[l,4-i]];
 If[i<=3,AppendTo[bare2,cut[(norm Coefficient[raw,lab]/(d-1)+(d-1)l)/(d-2),3-i]]],
 {i,last}];
cl=project[subtract[bareL,4-last],ny]; c2=project[subtract[bare2],ny];
Do[If[!PolynomialQ[v[[i,j]],ep],check[False,{"pole",Length[v],i-1,j,cut[v[[i,j]],-1]}]],
   {v,{cl,c2}},{i,Length[v]},{j,2}];
stress[c_,depth_]:=Table[cut[c[[n+1,1]]+Sum[rho[[j+1]]c[[n-j+1,2]],{j,0,n-1}],depth-n],
 {n,0,Length[c]-1}];
(* With the lower pair only, parameterize the as-yet unmeasured fourth order.
   At x^4 the unknown L4 row enters linearly and cannot change color power. *)
unknown=y^2 {L4q,L4g}+y^3 {L4q,L4g};
lt=stress[If[last==3,Append[cl,unknown],cl],4]; ft=stress[c2,3];
den=2(d-2)ft-(d-3)Take[lt,4];
check[Expand[den[[1]]]==4-4ep,"Born"];
ratio={1};
Do[AppendTo[ratio,cut[(-(d-1)^2 lt[[n+1]]-
 Sum[den[[j+1]]ratio[[n-j+1]],{j,1,n-1}])/(4-4ep),4-n]],{n,4}];
critical=Expand[Sum[x^i(ratio[[i+1]]/.ep->star),{i,4}]];
(* Direct critical-dimension tensor identity after substituting into each Wilson row. *)
special[v_]:=Sum[x^i(v[[i+1]]/.ep->star),{i,0,Length[v]-1}];
fixed=4-2 star;
residue=critical (2(fixed-2)special[ft]-(fixed-3)special[lt])+(fixed-1)^2 special[lt];
check[equal[Normal[Series[residue,{x,0,4}]],0],"critical tensor identity"];

(* These data convert the independent fixed point calculation to four dimensions. *)
low=load["../../n4lo_x31/assembly.json"]; third=load["../../n4lo_x31/X31.json"];
lowerX=Sum[x^i star^j (parse[low["X"<>ToString[i]][ToString[j]]]/.{CF->1,CA->y,f->0}),
 {i,2},{j,1,4-i}]+x^3 star Sum[y^(i-1)parse[third[{"FFF","FFA","FAA"}[[i]]]["X31"]],{i,3}];
shift=canon[-lowerX];
ref=load["../shifts.json"]["X40_minus_rho4"];
names={"FFFF","FFFA","FFAA","FAAA"};
Do[check[equal[Coefficient[Coefficient[shift,x,4],y,j],parse[ref[names[[j+1]]]]],{"physical shift",j}],{j,0,3}];
physical=canon[critical+shift];

(* Comparisons only after subtraction and evaluation. *)
pure=load["coefficient.json"]; adj=load["colors/mixing/assembled3.json"];
Do[
 check[equal[Coefficient[Coefficient[physical,x,i],y,0],parse[pure["X"][[i+1]]]],{"pure",i}];
 If[i<=3,
  check[equal[project[Coefficient[physical,x,i],Min[ny,i-1]],
     If[i==1,-9,If[i==2,parse[low["X2"]["0"]]/.{CF->1,CA->y,f->0},
      Sum[y^(j-1)parse[third[{"FFF","FFA","FAA"}[[j]]]["X30"]],{j,Min[ny,2]+1}]]]],{"physical",i}]],
 {i,last}];
Do[v=If[k=="CL",cl,c2]/.ep->0;
 check[equal[Coefficient[v,y,0],Map[parse,Take[pure[k],Length[v]],{2}]],{k,"pure"}];
 check[equal[Coefficient[Take[v,4],y,1],Map[parse,adj[k],{2}]/.ep->0],{k,"adjoint"}],
 {k,{"CL","C2"}}];
If[ny>=2,
 check[equal[Coefficient[cl[[4]]/.ep->0,y,2],{
   548668/1215-3680z3/9+224z5,2(235283/2430-148z3/5+64z5/3)}],"Larin CL"];
 check[equal[Coefficient[c2[[4]]/.ep->0,y,2],{
   3667498/10935-46160z3/81+32z4/3+296z5,2(-3444493/87480+1828z3/405+12z4+12z5)}],"Larin C2"]];
If[last==4,
 measured=load["colors/adjoint/coefficient.json"];
 Do[check[equal[Coefficient[If[k=="CL",cl,c2],y],Map[parse,measured[k],{2}]],{k,"adjoint dimensional"}],
   {k,{"CL","C2"}}];
 check[equal[Coefficient[Coefficient[physical,x,4],y],parse[
    measured["detector"]["4"]["X"]]],"adjoint X40"]];
detector[j_,n_]:=Module[{part,at,crit,phys},
 part[v_]:=canon[Coefficient[v,y,j]];
 at=part[ratio[[n+1]]/.ep->0];
 crit=part[Coefficient[critical,x,n]];
 phys=part[Coefficient[physical,x,n]];
 If[last==3&&n==4,check[equal[phys-(phys/.{L4q->0,L4g->0}),-9(L4q+2L4g)/4],"Wilson sensitivity"]];
 <|"DIS_at_ep0"->fmt[at],"critical_shift"->fmt[Expand[crit-at]],"critical"->fmt[crit],
 "physical_shift"->fmt[Expand[phys-crit]],"X"->fmt[phys],"energy"->fmt[Expand[-phys/2]]|>];
column[j_]:=Module[{part},
 part[v_]:=encode[canon[Coefficient[v,y,j]]];
 Join[<|"CL"->part[cl],"C2"->part[c2],"CLT"->part[Take[lt,last+1]],"C2T"->part[ft]|>,detector[j,last]]];
res=If[ny==1,mix,<|"order"->last,"poles_cancelled"->True,"detector"->
 Association@Table[StringTake[names[[j+1]],-last]->column[j],{j,2,ny}]|>];
If[last==3,res["symbolic_order4"]=Association@Table[names[[j+1]]->detector[j,4],{j,2,3}]];
Export[output,res,"RawJSON"];
'''


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('FFAA', nargs='?', type=Path, help='y² raw JSON, optionally 3q and 3g alone')
    cli.add_argument('FAAA', nargs='?', type=Path, help='y³ raw JSON with 4q and 4g')
    cli.add_argument('--lower', type=Path, help='supply y² 3q and 3g in a separate JSON')
    args = cli.parse_args()
    paths = [path for path in (args.FFAA,args.FAAA) if path]
    extra = [json.loads(p.read_bytes()) for p in paths]
    if args.lower:
        lower = json.loads(args.lower.read_bytes())
        if not extra or set(extra[0])!={'4q','4g'} or set(lower)!={'3q','3g'}:
            cli.error('--lower requires separate FAA and FFAA pairs')
        extra[0].update(lower)
    order = 3 if len(extra)==1 and '4q' not in extra[0] else 4
    adjoint = 'colors/lower/raw.json' if order==3 else 'colors/adjoint/raw.json'
    rows = [json.loads((DIS/name).read_bytes()) for name in ('raw.json',adjoint)] + extra
    for j,row in enumerate(rows):
        end = 4 if j==0 else order
        if set(row)!={f'{i}{tag}' for i in range(1+j,end+1) for tag in 'qg'}:
            raise ValueError(f'unexpected order keys at y^{j}')
    with TemporaryDirectory() as tmp:
        src, inputs, result = [Path(tmp)/name for name in ('higher.wls','inputs.json','result.json')]
        src.write_text(PROGRAM)
        inputs.write_text(json.dumps(rows))
        subprocess.run([KERNEL, '-noprompt', '-script', src, DIS, inputs, result],check=True,stdout=sys.stderr)
        print(json.dumps(json.loads(result.read_text()),indent=1))


if __name__=='__main__':
    main()
