"""Share pinches and symmetries across many vertex topologies in Kira."""
from ibp import *
from source import words,route,EXTERNAL


def batch(wd,ns,rankcap):
    allgraphs=json.loads(gzip.decompress((ROOT/'vertex.json.gz').read_bytes()))
    done=json.loads((ROOT/'reducible.json').read_text())['words']
    tri=json.loads((ROOT/'triangle.json').read_text())
    skip=set(sum(done.values(),[])+sum((tri[k]['words'] for k in ('02','11','20')),[]))
    graphs={}
    for i,w in enumerate(sorted(allgraphs)):
        g=allgraphs[w]
        if w in skip or sum(bool(x) for x in g['base'])!=ns:
            continue
        r=max(sum(max(-int(x),0) for x in k.split(',')) for k in g['T'].keys()|g['W'].keys())
        if r not in rankcap:
            continue
        graphs[f'v{i}']=(w,g,r)
    assert graphs
    input_graph(wd,next(iter(graphs.values()))[0],0)
    cfg=wd/'config'
    families='integralfamilies:\n'
    jobs='jobs:\n  - reduce_sectors:\n      reduce:\n'
    mandatory=''
    for fam,(word,g,r) in graphs.items():
        sector=(1<<ns)-1
        assert all(g['base'][:ns]) and not any(g['base'][ns:])
        props=''.join(f'      - ["{vector(v)}",0]\n' for v in g['den'])
        families+=f'  - name: "{fam}"\n    loop_momenta: [k,l,m]\n    top_level_sectors: [{sector}]\n    propagators:\n{props}'
        targets=sorted(g['T'].keys()|g['W'].keys())
        (wd/fam).write_text(''.join(f'{fam}[{t}]\n' for t in targets))
        jobs+=f'        - {{topologies: [{fam}], sectors: [{sector}], r: 9, s: {r}, d: {max(9-ns,1)}}}\n'
        mandatory+=f'          - [{fam},{fam}]\n'
    (cfg/'integralfamilies.yaml').write_text(families)
    (wd/'jobs.yaml').write_text(jobs+"""      select_integrals:
        select_mandatory_list:
"""+mandatory+"""      run_initiate: true
      run_triangular: true
      run_back_substitution: true
  - kira2math:
      target:
"""+mandatory)
    (wd/'graphs.json').write_text(json.dumps(graphs))
    print(ns,len(graphs),rankcap,flush=True)


if __name__=='__main__':
    wd=Path(sys.argv[1])
    batch(wd,int(sys.argv[2]),list(map(int,sys.argv[3:])))
    run(wd)
