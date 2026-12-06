"""Shared regression for the named weights and their use in each toolbox's pool."""
import csv
import numpy as np
import pytest
from subepipredict.scores import subepidemicEnsembleWeights, subepidemicWeightedQuantile
from subepipredict.weight_rules import write_ensemble_weights


def weights(code, wis):
    aicc = np.array([2., 6., 4.])
    return subepidemicEnsembleWeights(code, aicc, wis, [99, 98, 1])


def test_rule_names_and_unequal_draw_counts(tmp_path):
    wis = np.array([1., 2., 4.])
    members = [np.array([[1., 1.]]), np.array([[10.]]), np.array([[20., 20., 20.]])]
    counts = np.array([2, 1, 3])
    expected = [np.array([4, 2, 1])/7, np.array([0.5465493872661796, 0.33149896042409155, 0.12195165230972888])]
    for k, rule in enumerate(["inverse_calibration_wis", "softmax_calibration_wis"]):
        code = 2 + k
        w = weights(rule, wis)
        np.testing.assert_allclose(w, expected[k], atol=1e-14)
        np.testing.assert_allclose(weights(code, wis*100), w, atol=1e-14)
        actual = subepidemicWeightedQuantile(np.hstack(members), [0.56], np.repeat(w / counts, counts)).item()
        assert actual == pytest.approx([5.140000000000003, 5.467098151155807][k])
        path = tmp_path / "weights.csv"
        write_ensemble_weights(path, ["first", "second", "third"], code, w, [2, 6, 4], wis)
        with path.open() as stream:
            rows = list(csv.DictReader(stream))
        assert [row["weight_rule"] for row in rows] == [rule] * 3
        np.testing.assert_allclose([float(row["weight"]) for row in rows], expected[k])
    for rule in ["equal", "akaike"]:
        np.testing.assert_allclose(weights(rule, wis), weights(-1 if rule == "equal" else 1, wis))
    np.testing.assert_allclose(weights(3, [4., 4., 4.]), np.ones(3)/3)
