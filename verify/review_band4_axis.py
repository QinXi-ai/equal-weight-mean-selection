"""Full four-dimensional verification for a fixed integer pair in bands four or five."""
from sys import argv
from anchor_rational import F
from review_band4_water import Target
import review_band5_plan as pipeline

g=pipeline.g


class Fixed(Target):
    def preliminary(self):
        assert super().preliminary()
        self.small_ok=False

    def verify(self,R,S,x,z,width):
        assert self.args==(R,S,x,z)
        caps=self.water(width)
        assert caps
        self.small_ok=self.small(caps,self.nominal,self.cut,self.fall)
        assert self.small_ok
        return caps


def run(d,n,width='.0125',parts='8',depth='64',limit='40000',cut='.185',fall='.29',diag=False):
    target=Fixed(int(d),int(n))
    target.nominal,target.cut,target.fall=map(F,('.16',cut,fall))
    assert not hasattr(g,'fixed_profile')
    try:
        g.fixed_profile=target
        return pipeline.run(*target.args,width,cut,fall,depth,limit,'mean',n=int(parts),diagnostic=diag)
    finally:del g.fixed_profile


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    if argv[1]=='diag':run(*argv[2:],diag=True)
    elif not run(*argv[1:]):raise SystemExit(1)
