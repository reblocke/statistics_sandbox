"""Canonical values; the opening estimate is independent of both other examples."""

from dataclasses import replace

from .calculations import Z, Design, ExactWorld, ObservedResult

OBSERVED = ObservedResult(estimate=2, se=1.5 / Z)
ILLUSTRATIVE_MARGINS = (3, 5, 8)
PRESPECIFIED_EXAMPLE_MARGIN = 5
WORLD_A = ExactWorld(untreated=.20, standard=.10, new=.12, standard_toxicity=.20, new_toxicity=.05)
WORLD_B = replace(WORLD_A, untreated=.13)
MINIMUM_RETENTION = .50
TOXICITIES_PER_DEATH = 5
SMALLER_TOXICITY_GAIN = 5
PLANNING = Design(standard_risk=.10, new_risk=.10)
PLANNING_SIZES = (250, 500, 1000, 2000, 4000)
PLANNING_N = 1000
PLANNING_EQUAL_EFFECT = 0
PLANNING_TRUE_LOSS = 2
PRECISION_TARGET = 2.5
