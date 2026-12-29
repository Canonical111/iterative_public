"""Directed decimal rounding of rational interval endpoints."""
from decimal import Decimal,localcontext,ROUND_FLOOR,ROUND_CEILING

def string(x,up=False):
    with localcontext() as c:
        c.prec=31
        c.rounding=ROUND_CEILING if up else ROUND_FLOOR
        return str(Decimal(x.numerator)/Decimal(x.denominator))
