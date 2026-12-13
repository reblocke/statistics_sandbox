"""Constructed trial estimates, exact historical worlds and a separate trial plan."""

from dataclasses import replace

from .calculations import Z, Design, ExactWorld, ObservedResult

# Independent fictional trials with the same new-minus-standard difference in pp.
OBSERVED = ObservedResult(estimate=2, se=1.5 / Z)  # All-cause mortality at one year
PAIN_RESULT = ObservedResult(estimate=2, se=1.5 / Z)  # Bothersome knee pain at four weeks

# Required in-person visits per participant in both trials and historical worlds.
STANDARD_VISITS = 6
NEW_VISITS = 2

ILLUSTRATIVE_MARGINS = (3, 5, 8)
PRESPECIFIED_EXAMPLE_MARGIN = 5  # Mortality trial protocol, in pp
PAIN_PANEL_MARGIN = 5  # Fictional panel's prespecified limit for knee pain, in pp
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
