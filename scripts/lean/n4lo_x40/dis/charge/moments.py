"""Spin-one N=1 DIS moments, longitudinal Ward contact and three-form projection."""
from pathlib import Path
import json, os, subprocess, sys, traceback
import sympy as sy
from graphs import DIS, DIV, g, report, inputs, projection

sys.path.insert(0,str(DIS/'colors'))
from interaction_lower import guard, prepare, reduce_isp, SETUP

ep=sy.Symbol('ep')
d=4-2*ep
born={'B':4*(d-1),'V':4*(d-1)*(d-2),'W':4}


def divide(n,mode,c,raw):
    val=sy.sympify(raw)/DIV[c]
    assert sy.cancel(val*ep**n).is_polynomial(ep)
    return sy.expand(sy.series(val/born[mode],ep,0,5-n).removeO())


def reduce(task):
    root,mode,color,n,table=task
    work=root/(str(n)+mode+color)
    if n==4 and len(table)==1:work=work.with_name(work.name+'_'+next(iter(table)))
    work.mkdir()
    (work/'form.set').write_text(SETUP)
    files={}
    for top,group in table.items():
        if not any(g.selected(group,color)):continue
        _,raw=g.encode(group,color)
        poly=work/(top+'.poly')
        mapping=root/'maps'/top
        with (work/'words').open('wb') as f:
            subprocess.run([os.environ['DIS_GLUE'],mode],input=raw,check=True,stdout=f)
        with (work/'words').open('rb') as f,poly.open('wb') as out:
            subprocess.run([os.environ['DIS_PLAIN'],mapping.with_suffix('.txt'),mapping.with_suffix('.masks')],
                           stdin=f,stdout=out,check=True)
        if poly.stat().st_size:files[top]=poly
    raw=reduce_isp(work,files) if files else '0'
    if n==4 and len(table)==1:
        top,=files
        _,meta,_=projection('4q',top,'c'+mode+color)
        answer=dict(ids=meta['ids'],source=meta['source'],raw=str(sy.expand(sy.sympify(raw)/DIV[color])))
        (work/'control.json').write_text(json.dumps(answer))
    amp=divide(n,mode,color,raw)
    if mode=='W':assert amp==0,(color,amp)
    print(n,mode,color,len(files),amp,flush=True)
    (work/'bare').write_text(str(amp))
    return True


def worker(task):
    try:return reduce(task)
    except Exception:
        traceback.print_exc()
        return False


if __name__=='__main__':
    assert __debug__
    root=Path(sys.argv[1]).resolve()
    tables={n:inputs(n) for n in (1,2,3)}
    for n,t in tables.items():report(n,t)
    # The odd Md288 row has an empty master vector. Resolve it directly
    # through the finite term and compare both Md269 rows to the jet solver.
    controls=[('V','FFff','Md288'),('B','Ffff','Md269'),('V','Ffff','Md269')]
    nf2={k:v for k,v in inputs().items() if any(any(g.selected(v,c)) for c in ('FFff','FAff'))}
    assert len(nf2)==20
    prepare(root,{**tables,4:{**nf2,**{t:inputs()[t] for _,_,t in controls}}})
    tasks=[(root,m,c,n,t) for n,t in tables.items() for c in DIV
           if any(any(g.selected(group,c)) for group in t.values()) for m in ('B','V','W')]
    assert len(tasks)==30
    tasks.extend((root,m,c,4,{t:inputs()[t]}) for m,c,t in controls)
    tasks.extend((root,m,c,4,nf2) for c in ('FFff','FAff') for m in 'BVW')
    guard.WORKER=4*guard.GIB
    if not guard.run(worker,tasks,4):raise RuntimeError('incomplete N=1 moments')
    checks={'c'+m+c+'/4q/'+t:json.loads((root/('4'+m+c+'_'+t)/'control.json').read_bytes())
            for m,c,t in controls}
    assert checks['cVFFff/4q/Md288']['raw']=='0'
    (root/'controls.json').write_text(json.dumps(checks,indent=1)+'\n')
    check2={m:{c:(root/('4'+m+c)/'bare').read_text() for c in ('FFff','FAff')} for m in 'BVW'}
    (root/'nf2.json').write_text(json.dumps(check2,indent=1)+'\n')
    for mode in 'BVW':
        out={c[4-n:]:(root/(str(n)+m+c)/'bare').read_text() for _,m,c,n,_ in tasks if mode==m and n<4}
        (root/(mode+'.json')).write_text(json.dumps(out,indent=1)+'\n')
