"""Ten scalar estimates certifying W <= .67 D_V when V' < 1/4 on R7."""
from ast import literal_eval
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from math import isqrt
from pathlib import Path
import json

if not __debug__:
    raise RuntimeError("Run without -O.")

ROOT = Path(__file__).resolve().parent
LOCK = json.loads((ROOT / "review_r7_check1.json").read_bytes())
Q, STEP, CUT, FALL = F(1,4), F(".19"), F(".175"), F(".20")
E, DELTA = F(".863"), F(".618")/49
BMIN, ETA, U = F(".78"), F(".158"), F(".552")
S, H, T, C = F(".573"), F(".40"), F(".462"), F(".233")
GRID = 10**10


def up(x):
    w = F(1+isqrt((GRID*GRID*x)//1), GRID)
    assert w*w > x >= (w-F(1, GRID))**2
    return w


def lines(name):
    data = (ROOT/name).read_bytes()
    assert sha256(data).hexdigest() == LOCK["files"][name]
    return data.decode("utf-8-sig").splitlines()


def inputs():
    assert "f0=F('.19')" in lines("guard_axis_shift.py")
    inputs = {}
    cuts = Counter()
    prefix = "outward millionths "
    for name, (script,engine,key,*spec) in LOCK["jobs"]:
        assert LOCK["rows"][key][1:] == [script,spec]
        data = lines(name)
        vals, = [literal_eval(s[len(prefix):]) for s in data if s.startswith(prefix)]
        p = {k:F(v,10**6) for k,v in vals.items()}
        assert p == inputs.setdefault(key,p)
        r,end,x,z,width,cut,rate = map(F,spec)
        assert 7 <= r < end <= 8 and 0 <= x < z <= F(".81") and width > 0
        assert p["x"] == x and p["z"] == z and p["scale"] == 7
        assert p["T"] >= T and p["C"] >= C and p["U"] >= U
        assert p["b"] >= BMIN and p["eta"] >= ETA and p["H"] >= H
        assert 0 < p["S"] <= S and 0 < p["tau"] < F(1,3)
        assert 0 < p["e"] <= E and 0 < p["defect"] <= DELTA*49
        assert max(p["peak"],p["V"])-Q+DELTA < F("8.5")
        for y in (0,E):
            assert cut**2*(1-rate*y) >= CUT**2*(1-FALL*y) > 0
        if engine != "default":
            cuts[(cut,rate)] += 1
    assert len(LOCK["jobs"]) == 104 and len(inputs) == 52
    assert set(inputs) == set(LOCK["rows"])
    assert cuts == {(F(".175"),F(".10")):32, (F(".185"),F(".29")):20}
    print("PASS R7 52 profiles, 104 paired receipts, two cut groups 32 and 20")


def loss(l,h,x,z):
    u = max(U, BMIN-(Q+h)/(C*49))
    t = max(T*49, 4*x*u/(1-BMIN)**2)
    tb = max(T/8,t/512)
    assert 0 < tb < 2*Q
    A = min(z, 2*Q-tb+(Q+h)/(2*u*t)+up((1-2*tb)*(Q+h)/(u*t)))
    assert x <= A
    j = max(F(".28"), S-(1-S)*A)
    rho = (A+j)/2
    y = min(E,rho)
    if l:
        y = min(y,(3*Q-ETA/6)*(1+Q/l))
    c2 = CUT**2*(1-FALL*y)
    m = y*min(1,h/STEP**2)/c2
    pt = t-(1-ETA)*m
    assert pt >= F("5.205707") and 1-pt/t <= F(".796232")
    if not l:
        assert pt >= F("10.741451") and 1-pt/t <= F(".525513")
    d = m/(t*pt)
    assert 0 <= d < 4
    p = y if l else rho
    rr = p/(c2*max(l,STEP**2)*t*pt)
    w1 = (up(p)+up(rr)/4)**2
    w2 = rho+max(p/j,2*Q)/(2*u*pt)+(1+(rho/j)**2)*rr/16
    return min(w1,w2)/(1-d/4)


def prove():
    assert S/(1-S) < 2
    knots = list(map(F,"0 .06 .5 3 8.5".split()))
    cuts = ("0 .39 .44 .48 2", "0 .45 2", "0 .56 2", "0 .75 2")
    for l,h,grid in zip(knots[:-1],knots[1:],cuts,strict=True):
        a = list(map(F,grid.split()))
        vals = [loss(l,h,x,z) for x,z in zip(a,a[1:])]
        assert max(vals) < F(".67") if not l else (1-max(vals))*l > DELTA
        print("PASS",l,h,"W/B" if l else "W/D","upper per million",
              *(-((-v*10**6)//1) for v in vals))
    k = F(".215")
    q = 1/(4*k)-1
    assert STEP+(Q-STEP)*F(".64")**2 <= k
    assert (1+q)*F(".67") <= 1-1/(14*H)
    for v in (2*Q-2*k,2*Q):
        assert k+q*(2*Q-v)**2 <= Q-4*DELTA*v
    print("PASS 10 estimates, T0 >= 5.205707 and M/T <= .796232")
    print("PASS V' < 1/4 implies T0 >= 10.741451, M/T <= .525513, W <= .67 D_V")
    print("PASS interpolation at .215")


if __name__ == "__main__":
    inputs()
    prove()
