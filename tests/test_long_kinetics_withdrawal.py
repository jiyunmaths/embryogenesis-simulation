import numpy as np

from benchmarks.stage_response.long_kinetics_withdrawal_score import history_metrics


def test_sustained_groups_require_the_same_cells_at_all_25_readings():
    tags = np.array([[0, 0, 0, 0, 1, 1, 1, 1]])
    series = np.full((337, 1, 8), 3)
    series[0] = tags
    for hour in range(73, 337):
        pair = 2 * (hour % 2)
        series[hour, 0, pair:pair + 2] = 0
        series[hour, 0, 4+pair:6+pair] = 1
    result = history_metrics(series, tags)
    assert result["original_first"][0] == 73
    assert result["original_longest_mixed_readings"][0] == 264
    assert result["original_first_durable_start"][0] == -1
    assert not result["original_uninterrupted_from_72"][0]


def test_replacement_cells_can_restore_an_unmixed_history_on_the_last_possible_day():
    tags = np.array([[0, 0, 1, 1, 2, 2, 2, 2]])
    series = np.full((337, 1, 8), 3)
    series[0] = tags
    series[72] = tags
    series[312:, 0, 4:] = [0, 0, 1, 1]
    result = history_metrics(series, tags)
    assert result["any_first"][0] == result["any_first_durable_start"][0] == 312
    assert result["any_final_24h_fixed_cells"][0]
    assert result["original_first"][0] == -1
