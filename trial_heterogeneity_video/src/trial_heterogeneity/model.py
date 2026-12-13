"""Normal-model calculations for the synthetic examples, without rendering dependencies."""

from dataclasses import dataclass
import json
import math
from pathlib import Path
from random import Random
from statistics import NormalDist


FIXTURE = json.loads(Path(__file__).with_name("fixtures.json").read_text())
ALPHA = FIXTURE["alpha"]
STANDARD_NORMAL = NormalDist()
Z = STANDARD_NORMAL.inv_cdf(1 - ALPHA / 2)


@dataclass(frozen=True)
class Estimate:
    """An estimated effect (or contrast) and its sampling SE, in percentage points."""

    value: float
    se: float

    def __post_init__(self):
        if not math.isfinite(self.value) or not math.isfinite(self.se) or self.se <= 0:
            raise ValueError("An estimate must be finite and have a positive finite SE")

    @property
    def variance(self):
        return self.se ** 2

    @property
    def interval(self):
        half = Z * self.se
        return self.value - half, self.value + half

    @property
    def p(self):
        return math.erfc(abs(self.value / self.se) / math.sqrt(2))

    @property
    def rejects(self):
        """Strict p < alpha, expressed on the unrounded SE scale to handle ties."""
        return self.se < abs(self.value) / Z

    def minus(self, earlier):
        """Difference of independent trial estimates."""
        return Estimate(self.value - earlier.value, math.hypot(self.se, earlier.se))


TRIALS = {name: Estimate(*pair) for name, pair in FIXTURE["trials"].items()}
COLLECTIONS = {
    name: tuple(Estimate(value, FIXTURE["collection_se"]) for value in values)
    for name, values in FIXTURE["collections"].items()
}
AXES = {name: tuple(bounds) for name, bounds in FIXTURE["axes"].items()}
SAMPLING = FIXTURE["sampling"]
SAMPLING_SE = abs(SAMPLING["truth"]) / (Z + STANDARD_NORMAL.inv_cdf(SAMPLING["power"]))
SAMPLING_MODEL = NormalDist(SAMPLING["truth"], SAMPLING_SE)


def estimator_draws():
    rng = Random(SAMPLING["seed"])
    return tuple(rng.gauss(SAMPLING_MODEL.mean, SAMPLING_MODEL.stdev)
                 for _ in range(SAMPLING["count"]))


def common_effect_replications():
    """Independent five-trial collections drawn at one fixed underlying effect."""
    spec = FIXTURE["collection_simulation"]
    se = FIXTURE["collection_se"]
    rng = Random(spec["seed"])
    return tuple(tuple(Estimate(rng.gauss(spec["truth"], se), se) for _ in range(spec["trials"]))
                 for _ in range(spec["count"]))


def density_histogram(values, low, high, width):
    """Bin every draw on a fixed display scale and return edges and densities."""
    bins = round((high - low) / width)
    if not values or bins <= 0 or not math.isclose(low + bins * width, high):
        raise ValueError("Histogram requires observations and equal-width bins")
    counts = [0] * bins
    for value in values:
        if not low <= value <= high:
            raise ValueError("A draw lies outside the display range")
        counts[min(bins - 1, int((value - low) / width))] += 1
    return (tuple(low + i * width for i in range(bins + 1)),
            tuple(count / (len(values) * width) for count in counts))


def rejection_probabilities(truth, se):
    """Both tails of the test of zero under the given fixed effect."""
    limit = Z * se
    return STANDARD_NORMAL.cdf((-limit - truth) / se), STANDARD_NORMAL.cdf((truth - limit) / se)


def pair_probabilities(power):
    """Leaves in order: both reject, first only, second only, neither."""
    no = 1 - power
    return power ** 2, power * no, no * power, no ** 2


def vote_counts(trials):
    """Counts of significant benefit, nonrejection, and significant harm."""
    benefit = sum(trial.rejects and trial.value < 0 for trial in trials)
    harm = sum(trial.rejects and trial.value > 0 for trial in trials)
    return benefit, len(trials) - benefit - harm, harm


@dataclass(frozen=True)
class CommonEffect:
    estimate: Estimate
    residuals: tuple[float, ...]
    terms: tuple[float, ...]

    @property
    def df(self):
        return len(self.residuals) - 1

    @property
    def q(self):
        return math.fsum(self.terms)

    @property
    def tail(self):
        return chi_square_tail(self.q, self.df)


def standardized_distance(value, reference, se):
    return (value - reference) / se


def fit_common_effect(trials):
    if len(trials) < 2:
        raise ValueError("The common-effect comparison needs at least two estimates")
    weights = tuple(1 / trial.variance for trial in trials)
    total = math.fsum(weights)
    mean = math.fsum(trial.value * weight for trial, weight in zip(trials, weights)) / total
    residuals = tuple(standardized_distance(t.value, mean, t.se) for t in trials)
    return CommonEffect(Estimate(mean, 1 / math.sqrt(total)), residuals,
                        tuple(r ** 2 for r in residuals))


def chi_square_tail(q, df):
    """Chi-square upper-tail area for a positive integer degrees of freedom.

    Start with the exact one- or two-degree form. The recurrence adds two
    degrees at a time, adding positive terms so tiny tails avoid cancellation.
    """
    if df < 1 or not isinstance(df, int) or q < 0 or math.isnan(q):
        raise ValueError("Chi-square requires nonnegative q and positive integer df")
    if q == 0 or math.isinf(q):
        return float(q == 0)
    x = q / 2
    base = 1 if df % 2 else 2
    area = math.erfc(math.sqrt(x)) if base == 1 else math.exp(-x)
    for degree in range(base, df, 2):
        a = degree / 2
        area += math.exp(a * math.log(x) - x - math.lgamma(a + 1))
    return min(1.0, area)


def chi_square_density(q, df):
    if q < 0:
        return 0.0
    a = df / 2
    if q == 0:
        return math.inf if a < 1 else (0.5 if a == 1 else 0.0)
    return math.exp((a - 1) * math.log(q / 2) - q / 2 - math.lgamma(a)) / 2


def constructed_worlds():
    """Fixed and shifted truths, paired with the same errors and trial SEs."""
    spec = FIXTURE["worlds"]
    return tuple(
        tuple((truth, Estimate(truth + error, FIXTURE["collection_se"]))
              for truth, error in zip(truths, spec["errors"]))
        for truths in ([spec["truth"]] * len(spec["errors"]),
                       [spec["truth"] + shift for shift in spec["shifts"]])
    )
