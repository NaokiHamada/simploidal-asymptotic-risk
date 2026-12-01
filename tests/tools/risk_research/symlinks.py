"""Test setup for checks that require symbolic links."""

from pathlib import Path

import pytest


def make_symlink(link: Path, target: Path, *, target_is_directory: bool = False) -> None:
    """Skip the test when the host does not grant symlink creation privileges."""
    try:
        link.symlink_to(target, target_is_directory=target_is_directory)
    except OSError as error:
        if getattr(error, "winerror", None) != 1314:
            raise
        pytest.skip("Windows denied symlink creation (WinError 1314)")
