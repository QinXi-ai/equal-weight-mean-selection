"""Check both score layouts, including the original fallback on small masses."""
from anchor_rational import F
from review_band6_slope import g,box,score_fields
from review_band5_direction import evaluate as directional
from review_axis_latent import evaluate


def check():
    assert __debug__ and box.__defaults__==(False,score_fields)
    data=dict(Gfloor='-0.08',Utop='.78',g='.24',sig='.29',U='.45',beta='.026',
              Tmax='.26',pi='.085',b='.77')
    old={k:getattr(g,k) for k in data if hasattr(g,k)}
    count=0
    try:
        for k,v in data.items():setattr(g,k,F(v))
        for j in range(1,19):
            for k in range(j+1):
                f,G=F('.18'),F('.16')
                sc=g.latentscore(F(j,20),F(k,20),F('.12'),F('.1'),F('.05'),G,F('.04'),f)
                assert sc is not None and len(sc)==7
                a,Q,W,v,e,ea,rank=sc
                target=a,Q,W,v,e,ea,e,W,W,rank
                assert score_fields(sc,False)==score_fields(sc,True)==target
                other=evaluate(Q,W,e,ea,v,G,f)
                assert len(other)==7 and score_fields(other,False)==target
                special=directional(Q,W,e,ea,2*e,W/2,W,v,G,f)
                assert len(special)==10 and score_fields(special,True)==special
                assert special[6:9]==(2*e,W/2,W)
                count+=1
        for bad,flag in ((sc+(0,),True),(special,False)):
            try:score_fields(bad,flag)
            except AssertionError:pass
            else:raise RuntimeError('Accepted invalid score dimensions')
    finally:
        for k in data:
            if k in old:setattr(g,k,old[k])
            elif hasattr(g,k):delattr(g,k)
    print('PASS score fields',F.__name__,'symmetric and directional',count,'invalid rejected',2)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    check()
