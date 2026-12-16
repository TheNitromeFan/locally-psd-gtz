"""Derive verifier constants from local theorem reports, not proposal TSV files."""
from pathlib import Path
from fractions import Fraction as F
import hashlib,json
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sources={}
def read(p):
    b=p.read_bytes();sources[str(p.relative_to(ROOT))]=hashlib.sha256(b).hexdigest()
    d=json.loads(b);assert d['status']=='PASS';return d
caps=[[],[],[]]
p=ROOT/'interval_dec4/all_empty_balanced/local_certificates'
d=read(p/'tetra_local_verification.json');assert d['maxvolume_chart_box_radius']=='1/256'
for C in d['canonical_center_codes']:
    caps[0].append((F(1,256),[((x>0)-(x<0),F(3,5) if abs(x)==2 else F(abs(x))) for row in C for x in row]))
assert len(caps[0])==20
for name,n,r in [('empty_five_22111_same_pair',12,F(1,128)),('empty_five_21211_separate_pairs',12,F(1,64)),('empty_five_21112_pair_singleton',1,F(1,64))]:
    d=read(p/(name+'_balanced_verification.json'));assert F(d['maximum_volume_box_radius'])==r and len(d['canonical_centers'])==n
    caps[0].extend((r,[(s,F(q)) for row in C for s,q in row]) for C in d['canonical_centers'])
p=ROOT/'audit_global/local_neighborhoods/singleton_balanced'
for name in ('singleton_canonical','singleton_second','singleton_fourdir3211'):
    d=read(p/(name+'_balanced_verification.json'));assert d['marked_triple']==[0,1,2]
    caps[2].extend((F(d['maximum_volume_box_radius']),[(s,F(q)) for row in C for s,q in row]) for C in d['canonical_centers'])
assert [len(x) for x in caps]==[45,0,4]
lines=['// Constants derived from independently verified local theorem JSON reports.','#pragma once','namespace signed_independent {','struct LocalCap { long long eps; long long sign[12],num[12],den[12]; };']
for branch in (0,2):
    encoded=[];lines.append('static const LocalCap local_caps_%d[] = {'%branch)
    for r,entries in caps[branch]:
        assert r.numerator==1 and 65536%r.denominator==0 and len(entries)==12
        assert all(s in (-1,0,1) and 0<=q<=1 and (s==0)==(q==0) and q.denominator<=65536 for s,q in entries)
        v=[[s for s,q in entries],[q.numerator for s,q in entries],[q.denominator for s,q in entries]]
        lines.append('{%d,%s},'%(65536//r.denominator,','.join('{'+','.join(map(str,a))+'}' for a in v)))
        encoded.append([r.denominator]+[x for s,q in entries for x in (s,q.numerator,q.denominator)])
    lines.append('};')
    proposal=(ROOT/'interval_dec4/all_empty_balanced/all_centers.tsv' if branch==0 else ROOT/'signed_lp_dec12/center2.txt').read_text().splitlines()
    assert int(proposal[0])==len(encoded) and [list(map(int,x.split())) for x in proposal[1:]]==encoded
lines.append('}')
target=HERE/'local_centers.hpp';target.write_text('\n'.join(lines)+'\n')
(HERE/'local_centers_provenance.json').write_text(json.dumps(dict(status='PASS',sources=sources,counts=[45,0,4],header_sha256=hashlib.sha256(target.read_bytes()).hexdigest(),scope='Exact center and radius derivation and proposal ordering check. Local exclusion theorems are inherited from the hash-pinned PASS reports.'),indent=2)+'\n')
print('PASS: 49 local centers from seven theorem reports')
