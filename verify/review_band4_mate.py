"""Additional reciprocal loss if two low labels have a negative kernel entry."""
from anchor_rational import F


def remainder(z,q,D,km):
    assert z>=0 and min(q,D,km)>0
    return max(0,D-z)*max(0,q-z)**2/(km+2*z)


def excluded(eta0,eta1,beta,floorG,qlo,qhi,D,km,room,parts=12):
    assert 0<eta0<=eta1 and 0<beta<-eta1*floorG and qhi>=qlo>0
    assert room>0 and parts>0
    low=beta/eta1
    high=-floorG
    def valid(a,h):
        # g_i=-v, v in [a,h].  The other label has g_j >= beta/h.
        x=eta1+h
        neg=max(0,D-x)*max(0,eta0+a-qhi)**2/(km+2*x)
        pos=remainder(eta1-beta/h,qlo,D,km)
        return pos+neg>=room
    if valid(low,high):return True
    for i in range(parts):
        if not valid(low+(high-low)*i/parts,low+(high-low)*(i+1)/parts):
            return False
    return True
