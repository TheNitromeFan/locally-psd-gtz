"""A six-row LP certificate for chart 0, input 115, using exact fractions.
This shorter certificate checks the same box as a P4 entry in the full proof.
It does not require the C++ program, its table of identities, or a solver.
"""
from fractions import Fraction as F
from itertools import combinations,product
from pathlib import Path
import sys
if not __debug__:raise RuntimeError('Enable assertions')
def times(a,b):
    v=[x*y for x,y in product(a,b)]
    return min(v),max(v)
def minus(a):return -a[1],-a[0]
def square(a):
    l,h=a
    return (0 if l<=0<=h else min(l*l,h*h),max(l*l,h*h))
def maxform(coeff,box):
    return sum(c*box[i][int(c>0)] for i,c in coeff.items())

def main(root):
    # Load the actual continuous input box. Its 12 intervals have dyadic endpoints.
    with (root/'interval_dec4/all_empty_balanced/pilot_gram_1m_frontier.tsv').open('rb') as f:
        assert f.readline().split()==[b'65536',b'625035']
        for _ in range(116):row=list(map(int,f.readline().split()))
    with (root/'signed_lp_dec12/first0.tree').open('rb') as f:
        assert f.readline().split()[:3]==[b'GTZ7',b'2',b'0']
        for _ in range(116):entry=f.readline().split()
    assert entry==[b'115',b'1000115',b'23',b'P4']
    assert row[:2]==[1000115,23]
    x=[(F(l,65536),F(h,65536)) for l,h in zip(row[2::2],row[3::2])]
    assert x==[(F(a,4),F(b,4)) for a,b in
               [(3,4),(3,4),(3,4),(3,4),(-1,0),(0,1),(0,2),(2,4),(-4,-2),(0,2),(2,4),(0,2)]]
    # Recompute all minors by expansion along each free row. After removing
    # a row a, the complementary determinant is the bracket with a replaced
    # by a pivot row, corrected for the parity of the sorting permutation.
    labels=[''.join(t) for t in combinations('0123456',3)]
    bounds={'012':(F(1),F(1))}
    for degree in (1,2,3):
        for j in labels:
            free=[i for i in j if i>'2']
            if len(free)!=degree:continue
            low,high=F(-1),F(1)
            for i in free:
                l=h=F(0)
                for c in '012':
                    if c in j:continue
                    k=j.replace(i,c)
                    minor=bounds[''.join(sorted(k))]
                    if sum(a>b for a,b in combinations(k,2))%2:minor=minus(minor)
                    s,t=times(x[3*(int(i)-3)+int(c)],minor)
                    l+=s;h+=t
                low=max(low,l);high=min(high,h)
            assert low<=high
            bounds[j]=(low,high)
    assert len(bounds)==35
    q={i:square(b) for i,b in bounds.items()}
    # h_B = sum (-6)^|I intersect B| q_I on the empty family.
    spectral={i:6*(-6)**len(set(i)&set('012'))+(-6)**len(set(i)&set('026')) for i in labels}
    initial=maxform(spectral,q)
    assert initial==F(62027,256)
    assert bounds['013']==(F(3,4),1)
    assert bounds['015']==bounds['025']==(-1,F(-1,2))
    assert bounds['023']==(-1,F(-3,4))
    # Three secants, each with coefficient 216.
    const=0
    signed={i:0 for i in labels}
    for j in ('013','015','025'):
        l,h=bounds[j]
        const-=216*l*h
        signed[j]+=216*(l+h)
        spectral[j]-=216
    # p035 = p013*p025 - p023*p015. The upper planes follow by checking
    # the four corners on each rectangle since each difference is bilinear.
    for a,b in product(bounds['013'],bounds['025']):assert a*b<=1+b-a
    for a,b in product(bounds['023'],bounds['015']):assert -a*b<=F(3,8)+F(1,2)*a+F(3,4)*b
    const+=432*F(11,8)
    for i,v in {'035':-1,'015':F(3,4),'023':F(1,2),'013':-1,'025':1}.items():signed[i]+=432*v
    ps=maxform(signed,bounds);qs=maxform(spectral,q)
    assert (const,ps,qs)==(216,F(351,2),F(-102037,256))
    assert const+ps+qs==F(-1813,256)<0
    print('PASS chart 0 root 115. Spectral bound',initial,'combined upper bound',const+ps+qs)
if __name__=='__main__':main(Path(sys.argv[1]))
