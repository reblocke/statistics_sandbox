"""Manim entry points for the six chapters in the assembly manifest."""

from noninferiority_margin.historical import HistoricalEfficacy, Regulation
from noninferiority_margin.interpretation import Reporting, Utility
from noninferiority_margin.observed import MovableNull
from noninferiority_margin.planning import Feasibility


class NI03(MovableNull):
    number = "03"


class NI06(Utility):
    number = "06"


class NI04(HistoricalEfficacy):
    number = "04"


class NI07(Regulation):
    number = "07"


class NI05(Feasibility):
    number = "05"


class NI10(Reporting):
    number = "10"
