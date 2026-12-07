"""Pytest configuration for quantum_classical_bridge/tests.

Avoids Windows 32-bit C-long overflow in pytest-randomly/thinc reseeding
when running `python -m pytest quantum_classical_bridge/tests/test_all_tracks.py -v`.
"""

from __future__ import annotations


def pytest_configure(config) -> None:
    if hasattr(config.option, "randomly_reset_seed"):
        config.option.randomly_reset_seed = False
