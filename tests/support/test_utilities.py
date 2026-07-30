"""Tests for small domain-independent utilities."""

from __future__ import annotations

import numpy as np
import pytest

from src.support.utilities import (
    available_history_length,
    ensure_list_entry,
    reverse_history_stop,
    split_integer,
)


def test_ensure_list_entry_creates_and_reuses_one_list() -> None:
    mapping: dict[str, object] = {}
    first = ensure_list_entry(mapping, "items")
    first.append(3)
    assert ensure_list_entry(mapping, "items") is first
    assert mapping == {"items": [3]}
    mapping["bad"] = 1
    with pytest.raises(TypeError, match="must be a list"):
        ensure_list_entry(mapping, "bad")


@pytest.mark.parametrize(
    "total, chunk_size, expected",
    [
        (10, 3, [3, 3, 3, 1]),
        (9, 3, [3, 3, 3]),
        (2, 5, [2]),
        (0, 5, []),
    ],
)
def test_split_integer(total: int, chunk_size: int, expected: list[int]) -> None:
    np.testing.assert_array_equal(split_integer(total, chunk_size), expected)


@pytest.mark.parametrize("total, chunk_size", [(-1, 2), (2, 0), (2.5, 1), (True, 1)])
def test_split_integer_rejects_invalid_inputs(total, chunk_size) -> None:
    with pytest.raises(ValueError):
        split_integer(total, chunk_size)


@pytest.mark.parametrize(
    "position, window_length, expected_stop, expected_length",
    [(0, 3, None, 1), (1, 3, None, 2), (2, 3, None, 3), (3, 3, 0, 3), (4, 3, 1, 3)],
)
def test_history_window_helpers_match_reverse_slice(position: int, window_length: int, expected_stop: int | None, expected_length: int) -> None:
    stop = reverse_history_stop(position, window_length)
    length = available_history_length(position, window_length)
    assert stop == expected_stop
    assert length == expected_length
    history = np.arange(10)
    assert len(history[position:stop:-1]) == length
