"""Manim entry points in the five-chapter assembly order."""

from noninferiority_margin.historical import HistoricalEfficacy
from noninferiority_margin.interpretation import DecisionMargin, Reporting
from noninferiority_margin.observed import MovableNull
from noninferiority_margin.planning import Feasibility


class NI03(MovableNull):
    number = "03"


class NI04(HistoricalEfficacy):
    number = "04"


class NI05(Feasibility):
    number = "05"


class NI06(DecisionMargin):
    number = "06"


class NI10(Reporting):
    number = "10"
