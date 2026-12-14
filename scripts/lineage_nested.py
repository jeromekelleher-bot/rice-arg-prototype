"""Sensitivity to replacing a single cap with five nested clade averages."""

from lineage_controls import selected
from lineage_rice import Model, distal, hier, load, pilot
from lineage_tune import evaluate

if __name__ == "__main__":
    best = selected()
    nested = Model(hier, best.g, best.l, best.mu)
    evaluate([load(pilot), load(distal)], [nested], 50, "nested_validation")
