"""Manim entry points for the five sequences of the intuition-first film."""

from covariate_adjustment.central import ClinicalIntuition, FixedForecasts
from covariate_adjustment.implications import ClinicalInterpretation, MortalityRisk
from covariate_adjustment.precision import PredictableError


class CA01(ClinicalIntuition):
    pass


class CA02(FixedForecasts):
    pass


class CA03(PredictableError):
    pass


class CA04(MortalityRisk):
    pass


class CA05(ClinicalInterpretation):
    pass
