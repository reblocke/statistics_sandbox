"""Manim entry points for the six chapters in production order."""

from covariate_adjustment.central import BaselineForecast, ReverseRandomization, SameTrial
from covariate_adjustment.precision import ExactEnumeration
from covariate_adjustment.implications import ClinicalInterpretation, MortalityRisk


class CA01(SameTrial):
    pass


class CA02(BaselineForecast):
    pass


class CA03(ReverseRandomization):
    pass


class CA04(ExactEnumeration):
    pass


class CA05(MortalityRisk):
    pass


class CA06(ClinicalInterpretation):
    pass
