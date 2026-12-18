from pathlib import Path

import numpy as np

from experiments.sequential_vaccination_transition import repair16_spots as repair
from experiments.sequential_vaccination_transition import repair16_spots_run as run
from experiments.sequential_vaccination_transition.slurm import submit_repair16_spots as submit


def test_target_rectangle_is_one_cell_halo_and_balanced_across_twelve_shards():
    config = run.load_config()
    coordinates = repair.target_coordinates(config)
    assert len(coordinates) == 552
    assert coordinates[0] == (44, 13)
    assert coordinates[-1] == (66, 36)
    assert all((i, b) in coordinates for i in range(45, 66) for b in range(14, 36))
    shards = [repair.shard_coordinates(config, shard) for shard in range(12)]
    assert [len(values) for values in shards] == [46] * 12
    assert set().union(*(set(values) for values in shards)) == set(coordinates)
    assert sum(len(values) for values in shards) == len(coordinates)


def test_wide_neighbor_inventory_is_deterministic_and_not_an_acceptance_rule():
    config = run.load_config()
    donors = repair.donor_coordinates(55, 24, config["search"]["neighbor_distances"])
    assert len(donors) == 32
    assert donors[:8] == [(54, 24), (56, 24), (55, 23), (55, 25), (54, 23), (54, 25), (56, 23), (56, 25)]
    assert len(donors) == len(set(donors))


def test_primary_winner_requires_real_improvement_and_retains_exact_tie():
    incumbent = np.r_[np.arange(8) / 20, np.zeros(4)]
    epsilon = 1e-10
    candidates = [
        {"method": "visually_smooth", "policy": (incumbent + 0.01).tolist(), "strict_scaled_score": 1.0 - 5e-11},
        {"method": "true_primary_improvement", "policy": (incumbent + 0.02).tolist(), "strict_scaled_score": 1.0 - 2e-10},
        {"method": "later_but_worse", "policy": (incumbent + 0.03).tolist(), "strict_scaled_score": 1.0 - 1.5e-10},
    ]
    policy, score, method = repair.strict_winner(incumbent, 1.0, candidates, epsilon)
    assert method == "true_primary_improvement"
    assert score == 1.0 - 2e-10
    np.testing.assert_array_equal(policy, incumbent + 0.02)
    policy, score, method = repair.strict_winner(incumbent, 1.0, candidates[:1], epsilon)
    assert method == "retain_incumbent"
    assert score == 1.0
    np.testing.assert_array_equal(policy, incumbent)


def test_scheduler_graph_uses_three_twelve_element_arrays_and_finite_resources():
    config = run.load_config()
    submit.validate_scheduler(config["scheduler"])
    assert submit.STAGES == ("preflight", "search", "freeze-search", "propagate", "freeze-propagate", "audit", "validate")
    assert submit.ARRAY_STAGES == {"search", "propagate", "audit"}
    assert submit.TASK_COUNT == 40
    assert config["scheduler"]["array_concurrency"] * config["scheduler"]["resources"]["search"]["cpus"] == 576
    script = Path("experiments/sequential_vaccination_transition/slurm/run_repair16_spots.sbatch").read_text(encoding="utf-8")
    assert "SLURM_ARRAY_TASK_ID < 12" in script
    assert "OMP_NUM_THREADS=1" in script
    assert "v2_restart_repair16_spots_r1/runtime" in script
