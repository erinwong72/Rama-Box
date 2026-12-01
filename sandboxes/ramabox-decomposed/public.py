"""Public rules for ramabox-decomposed: what an experiment costs."""
from decimal import Decimal


def cost(request, public):
    """A total-energy assay costs 1 credit and a decomposed assay costs 1.25 credits; moving any knob away from 1 adds 1 credit."""
    base = Decimal("1.25") if request["assay"] == "decomposed" else Decimal(1)
    return base + (Decimal(1) if any(request[f"knob_{j}"] != 1 for j in (1, 2, 3)) else Decimal(0))
