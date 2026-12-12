"""Manim CLI entry point for the seven individually renderable chapters."""

from covariate_adjustment.central import (
    ExactEnumeration, Overcorrection, PredictBeforeTreatment, ReverseRandomization,
)
from covariate_adjustment.implications import MortalityRisk, Rigor, ValueOfPrecision


class CA01(PredictBeforeTreatment):
    pass


class CA02(ReverseRandomization):
    pass


class CA03(ExactEnumeration):
    pass


class CA04(Overcorrection):
    pass


class CA05(MortalityRisk):
    pass


class CA06(Rigor):
    pass


class CA07(ValueOfPrecision):
    pass
