"""Pure calculations for three independent, synthetic teaching examples."""

from collections.abc import Callable
from dataclasses import dataclass
from math import ceil, erfc, exp, isfinite, pi, sqrt
from statistics import NormalDist

ALPHA = 0.025
TARGET_POWER = 0.90
Z = NormalDist().inv_cdf(1 - ALPHA)
PP = 100
# Absolute scale in pp. Use only for decisions at computed interval endpoints.
BOUNDARY_TOL_PP = 1e-12


def _finite(value: float, name: str) -> None:
    if not isfinite(value):
        raise ValueError(f"{name} must be finite")


def _positive(value: float, name: str) -> None:
    _finite(value, name)
    if value <= 0:
        raise ValueError(f"{name} must be positive")


def _probability(value: float, name: str, *, open_interval: bool = False) -> None:
    valid = 0 < value < 1 if open_interval else 0 <= value <= 1
    if not valid:
        raise ValueError(f"{name} is outside the probability range")


def normal_cdf(z: float) -> float:
    """A stable lower tail even for the large negative z at +8 pp."""
    return erfc(-z / sqrt(2)) / 2


@dataclass(frozen=True)
class Interval:
    lower: float
    upper: float

    def __post_init__(self) -> None:
        _finite(self.lower, "lower limit")
        _finite(self.upper, "upper limit")
        if self.lower > self.upper:
            raise ValueError("interval limits are reversed")

    def below(self, boundary: float) -> bool:
        _finite(boundary, "boundary")
        return boundary - self.upper > BOUNDARY_TOL_PP

    def above(self, boundary: float) -> bool:
        _finite(boundary, "boundary")
        return self.lower - boundary > BOUNDARY_TOL_PP


@dataclass(frozen=True)
class ObservedResult:
    """A. Known-variance normal illustration at the estimator level, in pp."""

    estimate: float
    se: float

    def __post_init__(self) -> None:
        _finite(self.estimate, "estimate")
        _positive(self.se, "standard error")

    @property
    def interval(self) -> Interval:
        half_width = Z * self.se
        return Interval(self.estimate - half_width, self.estimate + half_width)

    def ni_p(self, margin: float) -> float:
        _finite(margin, "margin")
        return normal_cdf((self.estimate - margin) / self.se)

    def meets_ni(self, margin: float) -> bool:
        """Strict upper-limit decision equivalent to p < .025 away from equality."""
        return self.interval.below(margin)

    def p_against_zero(self) -> float:
        return 2 * normal_cdf(-abs(self.estimate / self.se))


@dataclass(frozen=True)
class ExactWorld:
    """B. Stipulated risks as proportions, with no sampling variability."""

    untreated: float
    standard: float
    new: float
    standard_toxicity: float
    new_toxicity: float

    def __post_init__(self) -> None:
        for name, risk in vars(self).items():
            _probability(risk, name)

    @property
    def historical_benefit(self) -> float:
        return PP * (self.untreated - self.standard)

    @property
    def retained_benefit(self) -> float:
        return PP * (self.untreated - self.new)

    @property
    def switching_loss(self) -> float:
        return PP * (self.new - self.standard)

    @property
    def toxicities_avoided(self) -> float:
        return PP * (self.standard_toxicity - self.new_toxicity)

    def _positive_historical_benefit(self) -> float:
        benefit = self.historical_benefit
        _positive(benefit, "historical benefit")
        return benefit

    def fraction_retained(self) -> float:
        return self.retained_benefit / self._positive_historical_benefit()

    def permitted_loss(self, minimum_retention: float) -> float:
        _probability(minimum_retention, "retention fraction")
        return (1 - minimum_retention) * self._positive_historical_benefit()

    def meets_point_rule(self, minimum_retention: float) -> bool:
        # Exactly retaining the minimum meets this point-value convention.
        return self.switching_loss - self.permitted_loss(minimum_retention) <= BOUNDARY_TOL_PP


def break_even_loss(toxicities_avoided: float, toxicities_per_death: float) -> float:
    """Known reduction per 100, converted to death-equivalent units per 100."""
    _finite(toxicities_avoided, "toxicity reduction")
    _positive(toxicities_per_death, "toxicity exchange rate")
    return toxicities_avoided / toxicities_per_death


def net_benefit(result: ObservedResult, known_gain: float) -> tuple[float, Interval]:
    """Affine confidence-set map, conditional on a fixed gain and utility weight."""
    _finite(known_gain, "known gain")
    ci = result.interval
    return known_gain - result.estimate, Interval(known_gain - ci.upper, known_gain - ci.lower)


def _minimum_sample_size(continuous_n: float, meets_target: Callable[[int], bool]) -> int:
    """Invert a monotone planning target on the integer scale using its forward calculation."""
    upper = max(1, ceil(continuous_n))
    lower = 0
    while not meets_target(upper):
        lower, upper = upper, 2 * upper
    while upper - lower > 1:
        middle = (upper + lower) // 2
        if meets_target(middle):
            upper = middle
        else:
            lower = middle
    return upper


@dataclass(frozen=True)
class Design:
    """C. Balanced groups and a fixed binomial variance proxy for planning."""

    standard_risk: float
    new_risk: float

    def __post_init__(self) -> None:
        _probability(self.standard_risk, "anticipated standard risk", open_interval=True)
        _probability(self.new_risk, "anticipated new risk", open_interval=True)

    @property
    def variance(self) -> float:
        return sum(risk * (1 - risk) for risk in (self.standard_risk, self.new_risk))

    def se(self, n: int) -> float:
        if type(n) is not int or n < 1:
            raise ValueError("n per arm must be a positive integer")
        return PP * sqrt(self.variance / n)

    def half_width(self, n: int) -> float:
        return Z * self.se(n)

    def estimate_cutoff(self, n: int, margin: float) -> float:
        _finite(margin, "margin")
        return margin - self.half_width(n)

    def power(self, n: int, margin: float, true_loss: float) -> float:
        _finite(true_loss, "anticipated true loss")
        return normal_cdf((self.estimate_cutoff(n, margin) - true_loss) / self.se(n))

    def margin_for_power(self, n: int, true_loss: float, power: float = TARGET_POWER) -> float:
        _finite(true_loss, "anticipated true loss")
        return true_loss + self._power_quantile(power) * self.se(n)

    def n_for_power(self, margin: float, true_loss: float, power: float = TARGET_POWER) -> int:
        _finite(margin, "margin")
        _finite(true_loss, "anticipated true loss")
        gap = margin - true_loss
        if gap <= 0:
            raise ValueError("the target power needs a true loss below the margin")
        continuous_n = self.variance * (PP * self._power_quantile(power) / gap) ** 2
        return _minimum_sample_size(
            continuous_n, lambda n: self.margin_for_power(n, true_loss, power) <= margin
        )

    def n_for_precision(self, half_width: float) -> int:
        _positive(half_width, "target half-width")
        continuous_n = self.variance * (PP * Z / half_width) ** 2
        return _minimum_sample_size(continuous_n, lambda n: self.half_width(n) <= half_width)

    def density(self, estimate: float, n: int, true_loss: float) -> float:
        """Density of the estimator in pp, never a density for the true effect."""
        _finite(estimate, "possible estimate")
        _finite(true_loss, "anticipated true loss")
        se = self.se(n)
        z = (estimate - true_loss) / se
        return exp(-z*z/2) / (se * sqrt(2*pi))

    @staticmethod
    def _power_quantile(power: float) -> float:
        if not ALPHA < power < 1:
            raise ValueError("planning power must be between alpha and 1")
        return Z + NormalDist().inv_cdf(power)
