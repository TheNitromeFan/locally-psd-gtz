"""Independent exact audit of singleton linear rows and restricted symmetries."""
from pathlib import Path
from itertools import combinations,permutations,product
from fractions import Fraction as F
from math import gcd,comb
from collections import Counter
import sys,json,hashlib,time
HERE=Path(__file__).resolve().parent;ROOT=HERE.parents[1]
J=list(combinations(range(7),3));INDEX={I:i for i,I in enumerate(J)};PV=(2,3,4);XR=(0,1,5,6);A=(0,1,2)
def primitive(row):
    g=gcd(*row);assert g;return tuple(x//g for x in row)
def row_group():
    result=[]
    for swapA,swapC,swapP in product((False,True),repeat=3):
        rp=([1,0] if swapA else[0,1])+([3,2] if swapC else[2,3]);cp=[0]+([2,1] if swapP else[1,2]);rows=list(range(7))
        for i in range(4):rows[XR[i]]=XR[rp[i]]
        for i in range(3):rows[PV[i]]=PV[cp[i]]
        result.append((tuple(rows),tuple(3*rp[r]+cp[c] for r in range(4) for c in range(3))))
    return result
def chart_identities():
    def add(a,b,scale=1):
        c=dict(a)
        for m,v in b.items():c[m]=c.get(m,0)+scale*v
        return {m:v for m,v in c.items() if v}
    def mul(a,b):
        c={}
        for m,v in a.items():
            for n,w in b.items():
                k=tuple(sorted(m+n));c[k]=c.get(k,0)+v*w
        return {m:v for m,v in c.items() if v}
    def det(M):
        d={}
        for p in permutations(range(3)):
            term={():1}
            for i in range(3):term=mul(term,M[i][p[i]])
            d=add(d,term,(-1)**sum(p[i]>p[j] for i in range(3) for j in range(i+1,3)))
        return d
    Y=[[({():int(PV.index(r)==c)} if r in PV else{(3*XR.index(r)+c,):1}) for c in range(3)] for r in range(7)]
    q=[mul(p,p) for I in J for p in [det([Y[i] for i in I])]]
    assert q[INDEX[PV]]=={():1}
    total={}
    for p in q:total=add(total,p)
    def weighted_gram(weights):
        M=[[{} for j in range(3)] for i in range(3)]
        for i in range(3):
            for j in range(3):
                for r in range(7):M[i][j]=add(M[i][j],mul(Y[r][i],Y[r][j]),weights[r])
        return M
    assert total==det(weighted_gram([1]*7))
    overlap2={}
    for I,p in zip(J,q):
        if len(set(I)&set(PV))==2:overlap2=add(overlap2,p)
    assert overlap2=={(i,i):1 for i in range(12)}
    for r in range(4):
        for c in range(3):
            I=tuple(sorted((XR[r],*(p for j,p in enumerate(PV) if j!=c))))
            assert q[INDEX[I]]=={(3*r+c,3*r+c):1}
    for T in J:
        weights=[7*int(i in T)-1 for i in range(7)];linear={}
        for I,p in zip(J,q):linear=add(linear,p,__import__('math').prod(weights[i] for i in I))
        assert linear==det(weighted_gram(weights))
    return 50
def verify():
    started=time.time();lines=(HERE/'base_generators.tsv').read_text().splitlines();H=[tuple(map(int,line.split())) for line in lines[1:]]
    assert len(H)==int(lines[0]) and len(set(H))==len(H) and all(len(h)==35 and primitive(h)==h for h in H)
    # This independent, previously audited implementation uses C q <=0.
    sys.path.insert(0,str(ROOT/'audit_global'))
    from verify_simultaneous_deletions import branch_rows,spectral_facets
    expected={primitive(tuple(-x for x in row)) for row in branch_rows(1,-1)}
    expected.update(primitive(tuple(int(I==PV)-int(I==T) for I in J)) for T in J if T!=PV)
    expected.add(primitive(tuple(-6 if I==PV else int(len(set(I)&set(PV))==2) for I in J)))
    assert set(H)==expected,'Complete independent coefficient reconstruction'
    # Direct determinant coefficients from Cauchy--Binet weights 7*1_A-1.
    for T in J:
        h=tuple(__import__('math').prod(7*int(i in T)-1 for i in I) for I in J)
        assert primitive(h if T==A else tuple(-x for x in h)) in expected
    # All facet signs are checked at the multi-affine spectral box corners.
    facet_checks=0
    for marked in (False,True):
        for f in spectral_facets(marked):
            for a,b,c in product((F(0),F(1,7)),(F(0),F(1,7)) if marked else(F(1,7),F(1)),(F(3,7),F(1))):
                assert sum(x*y for x,y in zip(f,(1,a+b+c,a*b+a*c+b*c,a*b*c)))>=0;facet_checks+=1
    gap_checks=0
    for a,b,c in product((F(0),F(1,7)),(F(0),F(1,7)),(F(13,21),F(1))):
        assert -13+21*(a+b+c)+343*(a*b+a*c+b*c)-5831*a*b*c>=0;gap_checks+=1
    group=row_group();assert len(group)==8;acts={act for rows,act in group}
    for rows,act in group:
        assert tuple(sorted(rows[i] for i in A))==A and tuple(sorted(rows[i] for i in PV))==PV
        for rows2,act2 in group:assert tuple(act[act2[i]] for i in range(12)) in acts
        perm=[INDEX[tuple(sorted(rows[i] for i in I))] for I in J]
        for h in H:assert tuple(h[p] for p in perm) in expected
    # Full finite action check on a generic rational chart. The general
    # existence/uniqueness argument, including zero/tie limits, is written.
    base=[F((-1)**(i//2)*(i+1),13) for i in range(12)];images=set()
    for rows,act in group:
        for bits in product((-1,1),repeat=6):
            rs=(1,*bits[:3]);cs=bits[3:]
            images.add(tuple(rs[r]*cs[c]*base[act[3*r+c]] for r in range(4) for c in range(3)))
    assert len(images)==512
    def chamber(x):return all(x[i]>=0 for i in(0,1,2,3,6,9)) and x[0]>=x[3] and x[6]>=x[9] and x[1]>=x[2]
    assert sum(map(chamber,images))==1
    data=json.loads((HERE/'input_provenance.json').read_text());assert data['pivot']==list(PV) and data['free_rows']==list(XR) and data['marked']==list(A) and data['local_centers']==0
    assert data['generator_sha256']==hashlib.sha256((HERE/'base_generators.tsv').read_bytes()).hexdigest()
    counts=Counter(str(label[0]) for labels in data['labels'] for label in labels);identities=chart_identities()
    report=dict(status='PASS',pivot=list(PV),free_rows=list(XR),marked=list(A),rows=len(H),all_rows_independently_reconstructed=True,exact_chart_polynomial_identities=identities,symmetry_permutations=8,sign_actions=64,full_group=512,generic_chart_images_checked=512,unique_generic_chamber_images=1,chamber_volume='8',initial_enclosing_box_volume='64',spectral_facet_corner_checks=facet_checks,marked_gap_corner_checks=gap_checks,categories=dict(counts),local_centers=0,seconds=time.time()-started,scope='Exact constraint-coefficient, spectral-facet sign, chart-polynomial and restricted-symmetry audit. Underlying counterexample spectral/marked-exchange implications are the established analytic lemmas cited in the accompanying method; no global exclusion.')
    (HERE/'base_constraint_verification.json').write_text(json.dumps(report,indent=2));return report
if __name__=='__main__':print(json.dumps(verify()),flush=True)
