"""N=1 vector/three-form DIS to the connected, Born-normalized charge dipole."""
from pathlib import Path
import argparse
import json
import os
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
KERNEL = os.environ.get('WOLFRAM_KERNEL', Path.home()/'programs/WolframEngine/15.0/Executables/WolframKernel')

PROGRAM = r'''
check[ok_,what_]:=If[!TrueQ[ok],Print["odd charge check failed ",what];Exit[1]];
check[Floor[$VersionNumber]==15,$Version];
$HistoryLength=0;
{inputs,rawfile,output,mode}=Take[$CommandLine,-4];
base=DirectoryName[inputs];
published=mode=="published";
data=Import[inputs,"RawJSON"];
raw=Import[rawfile,"RawJSON"];
test=Length[raw]==0;
canon[u_]:=Expand[Expand[u]/.{z4->2z2^2/5,z6->8z2^3/35}];
parse[t_String]:=Module[{s=StringReplace[t,{"**"->"^",Whitespace->""}]},
 check[StringMatchQ[s,RegularExpression["(?:ep|z[2-9]|[0-9*/^()+-])+"]],"expression"];
 canon[ToExpression[s]]];
fmt[u_]:=StringReplace[ToString[canon[u],InputForm],"^"->"**"];
vars={cf,ca,h,qfa,qff};
unit["QFA"]=qfa;unit["QFF"]=qff;
deg[k_]:=If[StringStartsQ[k,"Q"],4,StringLength[k]];
unit[k_]:=Times@@(Characters[k]/.{"F"->cf,"A"->ca,"f"->h});
part[v_,k_]:=Fold[Coefficient[#1,#2,Exponent[unit[k],#2]]&,v,vars];
all=Join[Keys[data["current"]],data["fourth"]];
names=If[test||published,all,Select[all,KeyExistsQ[raw,#]&]];
n=Max[deg/@names];
read[rows_]:=Total[KeyValueMap[a^deg[#1] unit[#1] parse[#2]&,rows]];
trunc[u_]:=Sum[a^j canon[Coefficient[u,a,j]],{j,0,n}];

(* Chen and Czakon, arXiv:2112.03795 (4.1),(4.2), nf -> 2 h. *)
b0=(11ca-4h)/3; b1=34ca^2/3-(20ca/3+4cf)h;
b2=2857ca^3/54+(2cf^2-205cf ca/9-1415ca^2/27)h+(44cf/9+158ca/27)h^2;
star=-b0 a-b1 a^2-b2 a^3;
Get[FileNameJoin[{base,"fourth.wl"}]];
ab=a-b0 a^2/ep+(b0^2/ep^2-b1/(2ep))a^3+(-b0^3/ep^3+7b0 b1/(6ep^2)-b2/(3ep))a^4;
zms=1+2cf b0 a^2/ep+a^3 cf(
 ca^2 (3578/(81ep)-484/(27ep^2))-308ca cf/(9ep)+
 2ca h(176/(27ep^2)-832/(81ep))+64cf h/(9ep)+
 4h^2(8/(81ep)-16/(27ep^2)));
zf=1-4cf a+cf(22cf-107ca/9+4h/9)a^2+
 cf a^3 (ca^2(56z3-2147/27)+ca cf(5834/27-160z3)+
 2ca h(32z3/3+356/81)+cf^2(96z3-370/3)-
 2cf h(32z3/3+62/27)+208h^2/81);
z=trunc[(zms+a^4 zms4)(zf+a^4 zf4)];
gamma=trunc[(-ep a-b0 a^2-b1 a^3-b2 a^4)D[z,a]Normal[Series[1/z,{a,0,n-1}]]];
check[PolynomialQ[gamma,ep]&&canon[gamma/.ep->0]===0,"axial anomalous dimension"];
tstar=trunc[-gamma/.ep->star];
check[canon[trunc[tstar/.a^4->0]-trunc[4cf b0 a^2+(4cf b1-2cf b0(14cf-107ca/9+4h/9))a^3]]===0,
 "critical dimension"];

If[test,
 (* Synthetic round trip with arbitrary finite Wilson coefficients. *)
 toy=1+Total[MapIndexed[a^deg[#1]unit[#1](First[#2]+ep+z3 ep^2)&,names]];
 inv=a+b0 a^2/ep+(b0^2/ep^2+b1/(2ep))a^3+(b0^3/ep^3+4b0 b1/(3ep^2)+b2/(3ep))a^4;
 bare=trunc[trunc[toy Normal[Series[1/z,{a,0,n}]]]/.a->inv];
 check[canon[trunc[ab/.a->inv]-a]===0,"inverse coupling"],
 Do[v=parse[raw[k]];
    check[PolynomialQ[Expand[ep^deg[k] v],ep]&&Exponent[v,ep]>=n-deg[k],
      {k,"Laurent depth"}],{k,Keys[raw]}];
 bare=1+read[raw]];
ren=trunc[z (bare/.a->ab)];
If[test,check[canon[ren-trunc[toy]]===0,"round trip"]];
wil[k_]:=part[Coefficient[ren,a,deg[k]],k];
Do[check[PolynomialQ[wil[k],ep],{k,"pole",wil[k]}],{k,If[published,Keys[raw],names]}];
finite=1+Total[Table[a^deg[k] unit[k] Sum[ep^j Coefficient[wil[k],ep,j],
 {j,0,n-deg[k]}],{k,names}]];
column[v_,k_]:=part[Coefficient[v,a,deg[k]],k];
If[n==4&&!test,
 c1=Coefficient[finite/.ep->0,a,1];c2=Coefficient[finite/.ep->0,a,2];c3=Coefficient[finite/.ep->0,a,3];
 bj4=canon[c1^4-3c1^2 c2+2c1 c3+c2^2-bjInv4];
 If[published,finite=Expand[finite/.a^4->0]+a^4 bj4,
   Do[check[canon[column[finite,k]-part[bj4,k]]===0,{k,"Bjorken",canon[column[finite,k]-part[bj4,k]]}],{k,Intersection[names,data["fourth"]]}]]];
Get[FileNameJoin[{base,"current.wl"}]];
(* Expand log K through total degree four, with t of degree two. *)
lin=Normal[Series[PolyGamma[0,1]-PolyGamma[0,3-2ep],{ep,0,2}]];
quad=9/8-PolyGamma[1,2]-(PolyGamma[1,1]+PolyGamma[1,3]+Pi^2)/2;
check[FullSimplify[lin+3/2-(Pi^2/3-5/2)ep-(4Zeta[3]-9/2)ep^2]===0&&
 FullSimplify[quad-11/4+5Pi^2/6]===0,"kernel"];
kernel=1+(-3/2+(2z2-5/2)ep+(4z3-9/2)ep^2)tstar+(11/4-5z2)tstar^2;
fixed[u_]:=trunc[u/.ep->star];
rho=fixed[kernel*cj*finite];
check[canon[rho-trunc[fixed[kernel]trunc[fixed[cj]fixed[finite]]]]===0,"order of substitution"];
more=data["additional_slopes"];
extra[k_]:=If[KeyExistsQ[more,k],parse[more[k]],Symbol["x"<>ToString[deg[k]]<>ToString[4-deg[k]]<>k]];
unknown=Total[Table[a^deg[k] unit[k] ep^(4-deg[k]) extra[k],
 {k,{"FF","FA","FFF","FFA","FAA","FFf","FAf"}}]];
slopes=read[data["cut_slopes"]]+unknown;
shift=-fixed[slopes];
physical=trunc[rho+shift];
check[canon[fixed[physical+slopes]-rho]===0,"return to fixed point"];
one[k_]:=<|"CJ"->fmt[column[cj,k]],"C3_DIS"->fmt[column[finite,k]],
 "critical"->fmt[column[rho,k]],"physical_shift"->fmt[column[shift,k]],
 If[FreeQ[column[physical,k],x22FF|x22FA|x31FFF|x31FFA|x31FAA|x31FFf|x31FAf],"X","X_formula"]->fmt[column[physical,k]]|>;
If[test,Print["Odd DIS axial RG, synthetic raw subtraction and matching passed."];Exit[0]];
out=Association[Table[k->one[k],{k,names}]];
(* The independent earlier charge result enters only here. *)
Do[check[canon[column[physical,k]-parse[data["postcheck"][k]]]===0,
 {k,"soft-bridge comparison",out[k]["X"]}],{k,Intersection[names,Keys[data["postcheck"]]]}];
Do[check[column[physical,k]===0,{k,"protected"}],{k,Intersection[names,{"FFFF","QFA","QFF"}]}];
proj=<||>;
If[ContainsAll[names,data["fourth"]],
 vproj=canon[Coefficient[physical,a,4]/.h->11ca/4];
 check[FreeQ[vproj,x22FF|x22FA|x31FFF|x31FFA|x31FAA|x31FFf|x31FAf],"beta0 projection"];
 proj=Association[Table[k->fmt[part[vproj,k]],{k,{"FFFA","FFAA","FAAA"}}]]];
Export[output,<|"physical_beta0_zero"->proj,"poles_cancelled"->Keys[raw],"agrees_with_previous_charge_result"->Intersection[names,Keys[data["postcheck"]]],
 "fourth_DIS_source"->Which[n<4,"absent",published,"1001.3606 Eq. 11 + measured lower V",True,"bare V"],
 "detector"->out|>,"RawJSON"];
'''


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('raw', nargs='?', type=Path, help='JSON object with bare color-stripped DIS rows')
    cli.add_argument('--published',action='store_true',help='Use published 4D fourth-order Bjorken NS with measured lower DIS')
    args = cli.parse_args()
    inputs = HERE/'odd_inputs.json'
    if args.raw:
        rows = json.loads(args.raw.read_text())
        data = json.loads(inputs.read_text())
        if set(data['additional_slopes']) - {'FF','FA','FFF','FFA','FAA','FFf','FAf'}:
            cli.error('invalid additional slopes')
        names = set(data['current']) | set(data['fourth'])
        if not isinstance(rows, dict) or not rows or not rows.keys() <= names:
            cli.error('expected nonempty connected colors through fourth order')
        if args.published and set(rows)!=set(data['current']):
            cli.error('--published requires all 10 and only the 10 lower DIS rows')
        for k, v in rows.items():
            if not isinstance(v, str):
                cli.error(f'expected Laurent string for {k}')
            missing = {p for p in names if 'Q' not in p+k and all(p.count(t)<=k.count(t) for t in 'FAf')} - rows.keys()
            if missing:
                cli.error(f'{k} also requires {sorted(missing)}')
    else:
        if args.published:
            cli.error("--published requires a lower DIS file")
        rows = {}
    with tempfile.TemporaryDirectory() as temp:
        src, raw, output = [Path(temp)/s for s in ('odd.wls','raw.json','out.json')]
        src.write_text(PROGRAM)
        raw.write_text(json.dumps(rows))
        subprocess.run([KERNEL,'-noprompt','-script',src,inputs,raw,output,'published' if args.published else 'measured'],check=True)
        if rows:
            print(json.dumps(json.loads(output.read_text()),indent=1))


if __name__ == '__main__':
    main()
