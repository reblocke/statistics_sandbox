"""Manim CLI entry point. Each chapter is renderable on its own."""

from covariate_adjustment.central import (
    ExactEnumeration, PredictBeforeTreatment, ReverseRandomization, SubtractingZero,
)
from covariate_adjustment.foundations import (
    BaselineHemoglobin, FairRandomization, PrognosisPrecision, Variation,
)
from covariate_adjustment.implications import (
    MortalityRisk, RecoverInformation, Rigor, ValueOfPrecision,
)


class CA01(BaselineHemoglobin):
    pass


class CA02(Variation):
    pass


class CA03(FairRandomization):
    pass


class CA04(PredictBeforeTreatment):
    pass


class CA05(ReverseRandomization):
    pass


class CA06(SubtractingZero):
    pass


class CA07(PrognosisPrecision):
    pass


class CA08(ExactEnumeration):
    pass


class CA09(MortalityRisk):
    pass


class CA10(RecoverInformation):
    pass


class CA11(Rigor):
    pass


class CA12(ValueOfPrecision):
    pass
