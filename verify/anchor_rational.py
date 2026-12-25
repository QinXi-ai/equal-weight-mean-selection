"""Exact rationals with outward decimal square roots. No hardware floats."""
from math import isqrt
from fractions import Fraction
from os import environ
from review_local_mass import spec as raw_spec

try:
    from gmpy2 import mpq as F
except ImportError:
    F=Fraction
if environ.get('COLT_FRACTION')=='1':F=Fraction

SCALE=10**10


def spec(R):
    return {k:F(v) for k,v in raw_spec(R).items()}


def lo(v):
    assert hasattr(v,'numerator') and hasattr(v,'denominator'),type(v)
    return F((v*SCALE)//1,SCALE)


def hi(v):
    return -lo(-v)


def root(v):
    assert v>=0 and hasattr(v,'numerator') and hasattr(v,'denominator'),type(v)
    return F(isqrt((v*SCALE**2)//1),SCALE)


def sqrt(v):
    return root(v)+F(1,SCALE)
