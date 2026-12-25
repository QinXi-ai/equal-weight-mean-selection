"""Refine only nonempty signed displacement intervals and keep their endpoints."""
from collections import Counter
from sys import argv
from anchor_rational import F
import review_band4_cauchy as costs
import review_band5_signed as signed
import review_band5_signed2 as signed2

stats=Counter()


class Post(signed2.Post):
    def after(self,B0,B1,y0,y1,m0,m,res):
        self.children=None
        if B0<=0 or y0<=0 or m0<=0:
            return super().after(B0,B1,y0,y1,m0,m,res)
        size=max(1-B0/B1,1-y0/y1,1-m0/m)
        parts=2 if size>F('.04') else 4 if size>F('.01') else 8 if size>F('.002') else 16
        old=signed.shift_bound
        self.children=[]
        def refine(*data):
            outer=old(*data)
            if outer is None:return None
            low,top=data[-2:]
            left=low
            for i in range(1,parts+1):
                right=low+(top-low)*i/parts
                pair=old(*data[:-2],left,right)
                stats['checks']+=1
                if pair is not None:
                    self.children.append((left,right,min(pair[0],outer[0]),min(pair[1],outer[1])))
                else:stats['empty']+=1
                left=right
            assert left==top
            return outer
        try:
            signed.shift_bound=refine
            return super().after(B0,B1,y0,y1,m0,m,res)
        finally:
            signed.shift_bound=old
            self.children=None

    def reduce(self,n0,n1,z):
        if self.children is not None:
            assert not self.prepared
            self.rows=self.children
            self.children=None
            if not self.rows:return None
        return super().reduce(n0,n1,z)


def run(*args):
    old=signed2.Post
    try:
        signed2.Post=Post
        print('adaptive displacement intervals',flush=True)
        return costs.run(*args)
    finally:
        signed2.Post=old
        print('adaptive displacement counts',stats,flush=True)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if not run(*argv[1:]):raise SystemExit(1)
