"""Ensemble rule selection and the per-member weights saved with each forecast."""
import csv
from numbers import Real

import numpy as np

from .errors import SubEpiPredictError


_RULES = {-1: "equal", 0: "akaike", 1: "akaike", 2: "inverse_calibration_wis", 3: "softmax_calibration_wis"}


def ensemble_weight_rule(value):
    """Resolve a numeric code or a canonical name to the code used in filenames."""
    if isinstance(value, str):
        for code in (-1, 1, 2, 3):
            if value == _RULES[code]:
                return code, value
    elif isinstance(value, Real) and value in _RULES:
        return int(value), _RULES[value]
    message = f"Unknown ensemble weighting rule {value!r}. Choose equal, akaike, inverse_calibration_wis or softmax_calibration_wis."
    raise SubEpiPredictError("SubEpiPredict:EnsembleWeights", message)


def relative_wis_weights(scores, code):
    """Relative weights for finite, strictly positive calibration WIS."""
    if code == 2:
        return scores.min() / scores
    ordered = np.sort(scores)
    lower, upper = ordered[(len(ordered) - 1) // 2], ordered[len(ordered) // 2]
    scale = lower + (upper - lower) / 2
    with np.errstate(over="ignore"):
        return np.exp(-(scores - ordered[0]) / scale)


def write_ensemble_weights(path, members, code, weights, aicc, calibration_wis):
    _, rule = ensemble_weight_rule(code)
    with open(path, "w", encoding="utf-8", newline="") as output:
        writer = csv.writer(output)
        writer.writerow(("member", "weight_code", "weight_rule", "weight", "aicc", "calibration_wis"))
        for row in zip(members, weights, aicc, calibration_wis):
            member, weight, criterion, wis = row
            writer.writerow((member, code, rule, weight, criterion, wis))
