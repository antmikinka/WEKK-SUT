"""Local pytest hook guarding against upstream pytest-randomly + thinc >2^32-1 seed overflow."""

from __future__ import annotations


def pytest_configure(config) -> None:  # noqa: ANN001
    try:
        import pytest_randomly as pr
        import thinc.util as tu

        orig = getattr(tu, "fix_random_seed", None)
        if orig is not None and not getattr(orig, "_u32_wrapped", False):
            def _safe_fix_random_seed(seed: int = 0) -> None:
                orig(int(seed) % (2**32))

            _safe_fix_random_seed._u32_wrapped = True  # type: ignore[attr-defined]
            tu.fix_random_seed = _safe_fix_random_seed
            if getattr(pr, "entrypoint_reseeds", None):
                pr.entrypoint_reseeds = [
                    _safe_fix_random_seed if fn is orig else fn
                    for fn in pr.entrypoint_reseeds
                ]
    except Exception:
        pass
