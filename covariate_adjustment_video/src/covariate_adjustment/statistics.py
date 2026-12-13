"""Exact finite-cohort calculations and explicitly synthetic teaching examples."""

from collections.abc import Iterable, Mapping, Sequence
from dataclasses import dataclass
from fractions import Fraction
from itertools import combinations
import json
from math import sqrt
from pathlib import Path
from random import Random

DATA = Path(__file__).resolve().parents[2] / "data"
Number = int | float | Fraction


def exact(value: Number | str) -> Fraction:
    """Interpret float inputs by their printed decimal values."""
    if isinstance(value, float):
        return Fraction(str(value))
    return Fraction(value)


def _read(name: str) -> dict:
    return json.loads((DATA / f"{name}.json").read_text(encoding="utf-8"))


@dataclass(frozen=True)
class Patient:
    id: str
    baseline: Fraction
    y0: Fraction
    y1: Fraction


def trial() -> tuple[Patient, ...]:
    return tuple(
        Patient(row["id"], exact(row["baseline"]), exact(row["y0"]), exact(row["y1"]))
        for row in _read("trial")["patients"]
    )


def mean(values: Iterable[Number]) -> Fraction:
    values = tuple(exact(value) for value in values)
    if not values:
        raise ValueError("a mean requires at least one value")
    return sum(values, Fraction(0)) / len(values)


def arm_means(
    values: Mapping[str, Number], treated: Sequence[str], control: Sequence[str]
) -> tuple[Fraction, Fraction]:
    return mean(values[patient] for patient in treated), mean(
        values[patient] for patient in control
    )


def contrast(
    values: Mapping[str, Number], treated: Sequence[str], control: Sequence[str]
) -> Fraction:
    treated_mean, control_mean = arm_means(values, treated, control)
    return treated_mean - control_mean


def average_effect(patients: Sequence[Patient]) -> Fraction:
    return mean(patient.y1 - patient.y0 for patient in patients)


@dataclass(frozen=True)
class Allocation:
    treated: tuple[str, ...]
    control: tuple[str, ...]
    observed: Mapping[str, Fraction]
    score_means: tuple[Fraction, Fraction]
    outcome_means: tuple[Fraction, Fraction]
    residual_means: tuple[Fraction, Fraction]

    @property
    def d(self) -> Fraction:
        return self.score_means[0] - self.score_means[1]

    @property
    def u(self) -> Fraction:
        return self.outcome_means[0] - self.outcome_means[1]

    @property
    def v(self) -> Fraction:
        return self.residual_means[0] - self.residual_means[1]


def evaluate(
    patients: Sequence[Patient],
    treated: Iterable[str],
    scores: Mapping[str, Number] | None = None,
    b: Number = 1,
) -> Allocation:
    """Compare observed arm means before and after subtracting fixed b times score."""
    ids = tuple(patient.id for patient in patients)
    if len(set(ids)) != len(ids):
        raise ValueError("patient IDs must be unique")
    selected = tuple(treated)
    selected_ids = set(selected)
    if len(selected_ids) != len(selected) or not selected_ids <= set(ids):
        raise ValueError("treated IDs must be unique members of the cohort")
    treatment = tuple(patient_id for patient_id in ids if patient_id in selected_ids)
    control = tuple(patient_id for patient_id in ids if patient_id not in selected_ids)
    if not treatment or not control:
        raise ValueError("both arms must be nonempty")
    if scores is None:
        scores = {patient.id: patient.baseline for patient in patients}
    if set(scores) != set(ids):
        raise ValueError("scores must cover exactly the cohort")
    observed = {
        patient.id: patient.y1 if patient.id in selected_ids else patient.y0
        for patient in patients
    }
    coefficient = exact(b)
    residuals = {
        patient_id: outcome - coefficient * exact(scores[patient_id])
        for patient_id, outcome in observed.items()
    }
    return Allocation(
        treatment,
        control,
        observed,
        arm_means(scores, treatment, control),
        arm_means(observed, treatment, control),
        arm_means(residuals, treatment, control),
    )


def enumerate_assignments(
    patients: Sequence[Patient],
    n_treated: int | None = None,
    scores: Mapping[str, Number] | None = None,
    b: Number = 1,
) -> tuple[Allocation, ...]:
    """Enumerate all fixed-size allocations, with one row per equally likely choice."""
    if n_treated is None:
        n_treated = _read("trial")["n_treated"]
    if not 0 < n_treated < len(patients):
        raise ValueError("both arms must be nonempty")
    ids = tuple(patient.id for patient in patients)
    return tuple(evaluate(patients, group, scores, b) for group in combinations(ids, n_treated))


def pair_allocations(
    rows: Sequence[Allocation],
) -> tuple[tuple[Allocation, Allocation], ...]:
    """Group equal-probability complements under balanced complete randomization."""
    if not rows or any(len(row.treated) != len(row.control) for row in rows):
        raise ValueError("complement pairing requires balanced arms")
    remaining = {row.treated: row for row in rows}
    if len(remaining) != len(rows) or any(row.control not in remaining for row in rows):
        raise ValueError("each allocation needs exactly one complement")
    pairs = []
    for row in rows:
        original = remaining.pop(row.treated, None)
        if original is not None:
            pairs.append((original, remaining.pop(original.control)))
    return tuple(pairs)


def covariance(left: Iterable[Number], right: Iterable[Number]) -> Fraction:
    """Equally weighted covariance over the full assignment population."""
    left, right = tuple(left), tuple(right)
    left_mean, right_mean = mean(left), mean(right)
    return mean(
        (exact(a) - left_mean) * (exact(b) - right_mean)
        for a, b in zip(left, right, strict=True)
    )


def variance(values: Iterable[Number]) -> Fraction:
    values = tuple(values)
    return covariance(values, values)


def variance_after_adjustment(
    outcomes: Iterable[Number], imbalances: Iterable[Number], b: Number
) -> Fraction:
    """Variance identity for any fixed coefficient in the input score units."""
    outcomes, imbalances, b = tuple(outcomes), tuple(imbalances), exact(b)
    return variance(outcomes) + b**2 * variance(imbalances) - 2 * b * covariance(
        outcomes, imbalances
    )


def oracle_coefficient(outcomes: Iterable[Number], imbalances: Iterable[Number]) -> Fraction:
    """Variance-minimizing coefficient, given all possible assignments' outcomes."""
    imbalances = tuple(imbalances)
    imbalance_variance = variance(imbalances)
    if not imbalance_variance:
        raise ValueError("the oracle coefficient requires a nonconstant imbalance")
    return covariance(outcomes, imbalances) / imbalance_variance


def arbitrary_scores() -> dict[str, Fraction]:
    scores = _read("illustrations")["arbitrary_scores"]
    return {patient: exact(score) for patient, score in scores.items()}


@dataclass(frozen=True)
class StabilityMeasurement:
    baseline: Fraction
    followup: Fraction

    @property
    def residual(self) -> Fraction:
        return self.followup - self.baseline


def stability_vignette() -> tuple[StabilityMeasurement, ...]:
    return tuple(
        StabilityMeasurement(exact(row["baseline"]), exact(row["followup"]))
        for row in _read("illustrations")["stability_vignette"]
    )


@dataclass(frozen=True)
class ScoreSeries:
    """The same complete randomization distribution paired with one fixed score."""

    scores: Mapping[str, Fraction]
    rows: tuple[Allocation, ...]
    truth: Fraction

    @property
    def imbalances(self) -> tuple[Fraction, ...]:
        return tuple(row.d for row in self.rows)

    @property
    def errors(self) -> tuple[Fraction, ...]:
        return tuple(row.u - self.truth for row in self.rows)

    @property
    def imbalance_sd(self) -> float:
        return sqrt(variance(self.imbalances))

    @property
    def points(self) -> tuple[tuple[float, float], ...]:
        scale = self.imbalance_sd
        return tuple(
            (float(imbalance) / scale, float(error))
            for imbalance, error in zip(self.imbalances, self.errors, strict=True)
        )

    @property
    def covariance(self) -> float:
        """Covariance in outcome units when the imbalance is in SD units."""
        return float(covariance(self.imbalances, self.errors)) / self.imbalance_sd

    @property
    def oracle_b(self) -> float:
        # The imbalance has unit variance after standardization.
        return self.covariance

    def variance_at(self, b: float) -> float:
        """Var(error minus b times standardized imbalance), in outcome units squared."""
        return float(variance(self.errors)) + b**2 - 2 * b * self.covariance


@dataclass(frozen=True)
class RepeatedExample:
    patients: tuple[Patient, ...]
    predictive: ScoreSeries
    independent: ScoreSeries
    truth: Fraction
    seed: int


def repeated_example() -> RepeatedExample:
    """Cross every prognostic profile with both arbitrary chart numbers.

    The chart number conveys no information about either potential outcome by
    construction. The seed permutes the two numbers within each profile before
    any assignments are evaluated. It does not determine the allocation set.
    """
    fixture = _read("illustrations")["repeated_example"]
    rng = Random(fixture["chart_order_seed"])
    effect = exact(fixture["assignment_effect"])
    patients = []
    scores = {}
    for profile in fixture["profiles"]:
        chart_numbers = list(map(exact, fixture["chart_numbers"]))
        rng.shuffle(chart_numbers)
        for chart_number in chart_numbers:
            patient_id = str(len(patients) + 1)
            y0 = exact(profile["y0"])
            patients.append(Patient(patient_id, exact(profile["baseline"]), y0, y0 + effect))
            scores[patient_id] = chart_number

    cohort = tuple(patients)
    n_treated = len(cohort) // 2
    forecasts = {patient.id: patient.baseline for patient in cohort}
    predictive = ScoreSeries(
        forecasts, enumerate_assignments(cohort, n_treated, forecasts), effect
    )
    independent = ScoreSeries(scores, enumerate_assignments(cohort, n_treated, scores), effect)
    return RepeatedExample(cohort, predictive, independent, effect, fixture["chart_order_seed"])


@dataclass(frozen=True)
class MortalityExample:
    predicted: tuple[Fraction, Fraction]
    observed: tuple[Fraction, Fraction]
    illustrative_forecasts: tuple[tuple[str, Fraction], ...] = ()

    @property
    def d(self) -> Fraction:
        return self.predicted[0] - self.predicted[1]

    @property
    def u(self) -> Fraction:
        return self.observed[0] - self.observed[1]

    @property
    def v(self) -> Fraction:
        return self.u - self.d


def mortality_example() -> MortalityExample:
    data = _read("illustrations")["mortality_example"]
    treatment, control = data["treatment"], data["control"]
    return MortalityExample(
        (exact(treatment["mean_prediction"]), exact(control["mean_prediction"])),
        (
            Fraction(treatment["deaths"], treatment["patients"]),
            Fraction(control["deaths"], control["patients"]),
        ),
        tuple((item["presentation"], exact(item["usual_care_risk"]))
              for item in data["illustrative_forecasts"]),
    )


@dataclass(frozen=True)
class EfficiencyExample:
    r_squared: Fraction
    adjusted_n: int

    @property
    def variance_ratio(self) -> Fraction:
        return 1 - self.r_squared

    @property
    def se_ratio(self) -> float:
        return sqrt(self.variance_ratio)

    def unadjusted_se_at(self, total_n: int) -> float:
        """Unadjusted SE relative to the unadjusted analysis at the starting enrollment."""
        return sqrt(self.adjusted_n / total_n)

    @property
    def size_ratio(self) -> Fraction:
        return 1 / self.variance_ratio


def efficiency_examples() -> tuple[EfficiencyExample, ...]:
    fixture = _read("illustrations")["efficiency_examples"]
    return tuple(
        EfficiencyExample(exact(value), fixture["adjusted_n"]) for value in fixture["r_squared"]
    )


@dataclass(frozen=True)
class HemoglobinIntervals:
    strategies: tuple[str, str]
    outcome: str
    followup_hours: int
    units: str
    estimate: Fraction
    prespecified_rise: Fraction
    unadjusted: tuple[Fraction, Fraction]
    adjusted: tuple[Fraction, Fraction]
    sides: int
    confidence_level: Fraction


def hemoglobin_intervals() -> HemoglobinIntervals:
    def endpoints(values: list[str]) -> tuple[Fraction, Fraction]:
        left, right = values
        return exact(left), exact(right)

    case = _read("illustrations")["hemoglobin_intervals"]
    liberal, restrictive = case["strategies"]
    return HemoglobinIntervals(
        (liberal, restrictive), case["outcome"], case["followup_hours"], case["units"],
        exact(case["estimate"]), exact(case["prespecified_rise"]), endpoints(case["unadjusted"]),
        endpoints(case["adjusted"]), case["sides"], exact(case["confidence_level"]),
    )
