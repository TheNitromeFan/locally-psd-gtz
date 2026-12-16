"""Streaming initial-node loading: one packed queue, no duplicate node list."""
from array import array
from collections import deque
from math import prod

def load_initial(path):
    queue=deque();volume=0
    with path.open() as stream:
        header=stream.readline().split();assert len(header)==2
        scale,count=map(int,header)
        assert 0<scale<2**31 and 0<count<2**31
        seen=0
        for line in stream:
            row=list(map(int,line.split()))
            assert len(row)==26 and seen<count
            ident,depth=row[:2];lo=row[2::2];hi=row[3::2]
            assert ident==seen and 0<=depth<2**31
            assert all(-scale<=a<=b<=scale for a,b in zip(lo,hi))
            packed=array('i',row);assert packed.itemsize==4
            queue.append(packed)
            volume+=prod(b-a for a,b in zip(lo,hi));seen+=1
        assert seen==count
    return scale,count,queue,volume
