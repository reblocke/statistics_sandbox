"""Manim chapter entry points, built independently in manifest order."""

from noninferiority_margin.historical import HistoricalEfficacy
from noninferiority_margin.interpretation import IntervalClaims, Regulation, Relevance, Reporting, Utility
from noninferiority_margin.observed import MovableNull, Opening
from noninferiority_margin.planning import Feasibility, Precision


class NI01(Opening):
    number = "01"


class NI02(Relevance):
    number = "02"


class NI03(MovableNull):
    number = "03"


class NI04(HistoricalEfficacy):
    number = "04"



class NI05(Feasibility):
    number = "05"


class NI06(Utility):
    number = "06"


class NI07(Regulation):
    number = "07"


class NI08(IntervalClaims):
    number = "08"


class NI09(Precision):
    number = "09"


class NI10(Reporting):
    number = "10"
