"""Metadata checks for the explicitly requested partial sequential preview."""
import numpy as np
import pandas as pd
import pytest

from analysis_pipeline.script_tmp import plot_sequential_vaccination_transition_restart_partial as plot


@pytest.fixture
def frame():
    initial = np.tile(np.arange(101), 101)
    budget = np.repeat(np.arange(101), 101)
    return pd.DataFrame({'profile':'v5','r0':2.0,'objective':'deaths',
        'row_id':[f'v5-2-deaths-{i}' for i in initial],
        'total_index':initial,'budget_index':budget,'initial_intensity':initial/100,
        'vaccine_budget':budget/100,'vmin':0.5,'B_final':0.5,
        'sequential_final':0.2,'source_sequential_final':0.3,
        'sequential_npi_total':0.1,'sequential_vaccine_used':budget/200,
        'sequential_vaccine_preference_pp':1.0,'sequential_npi_preference_pp':-2.0,
        'B_audit_gap':0.0,'C_audit_gap':0.0,'warning_count':0})


def test_one_completed_combination_is_valid_without_other_combinations(frame):
    assert plot.verify_frame(frame,1) is frame


@pytest.mark.parametrize('mutation',['missing','duplicate','gap','coordinate','source','vaccine','warning'])
def test_incomplete_or_invalid_combination_is_rejected(frame,mutation):
    if mutation == 'missing':
        frame = frame.iloc[:-1]
    elif mutation == 'duplicate':
        frame.iloc[0] = frame.iloc[1]
    elif mutation == 'gap':
        frame.loc[0,'C_audit_gap'] = 1.1e-6
    elif mutation == 'coordinate':
        frame.loc[0,'initial_intensity'] = 0.01
    elif mutation == 'source':
        frame.loc[0,'row_id'] = frame.loc[1,'row_id']
    elif mutation == 'vaccine':
        frame.loc[0,'sequential_vaccine_used'] = 0.2
    else:
        frame.loc[0,'warning_count'] = 0.5
    with pytest.raises(ValueError):
        plot.verify_frame(frame,1)


def test_baseline_join_uses_identity_not_row_order(frame):
    current = frame.drop(columns='source_sequential_final')
    baseline = frame.copy()
    baseline['sequential_final'] = baseline.budget_index / 100
    result = plot.add_baseline(current,baseline.iloc[::-1])
    assert np.array_equal(result.source_sequential_final,result.budget_index/100)


@pytest.mark.parametrize('mutation',['duplicate','missing','wrong_source'])
def test_bad_original_comparator_is_rejected(frame,mutation):
    current = frame.drop(columns='source_sequential_final')
    baseline = frame.copy()
    if mutation == 'duplicate':
        baseline = pd.concat([baseline,baseline.iloc[:1]])
    elif mutation == 'missing':
        baseline = baseline.iloc[:-1]
    else:
        baseline.loc[0,'profile'] = 'v7'
    with pytest.raises(ValueError):
        plot.add_baseline(current,baseline)


def test_signed_improvement_uses_unmodified_values(frame):
    frame.loc[0,'sequential_final'] = 0.5
    before = frame.copy()
    assert plot.complete.colour_scales(frame)['deaths']['improvement'] == 20000
    pd.testing.assert_frame_equal(frame,before)


def test_preference_matches_population_weighted_definition():
    assert plot.preference([1,0],[3,1],[0.5,0.5]) == 25
    assert plot.preference([0.25,0.25],[3,1],[0.5,0.5]) == 0


def test_partial_figure_cannot_escape_its_owner():
    with pytest.raises(ValueError):
        plot.complete.owned(plot.DESTINATION/'..'/'other.png',plot.DESTINATION)
