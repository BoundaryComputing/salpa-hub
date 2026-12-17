"""portable_path (0.1.3): a path carried from a native Windows step is read in WSL.

Pure Python: core.py imports in any environment, so these run without Meeko or the runtime.
The tester's chain (smiles-to-3d on Windows, then this node in WSL) handed over
`rel:smiles\\conformers.sdf`, which Salpa 0.35.0 joined as one file name.
"""

import os

from core import portable_path


def test_rel_backslashes_read_as_slashes_on_posix():
    assert portable_path("rel:smiles\\conformers.sdf", sep="/") == "rel:smiles/conformers.sdf"
    assert portable_path("node:demo_data\\ligands.sdf", sep="/") == "node:demo_data/ligands.sdf"


def test_windows_leaves_every_value_alone():
    for value in ("rel:smiles\\conformers.sdf", "abs:C:\\work\\a.sdf", "rel:a/b.sdf"):
        assert portable_path(value, sep="\\") == value


def test_windows_absolute_path_maps_to_a_mounted_drive(tmp_path):
    (tmp_path / "c").mkdir()
    got = portable_path("abs:C:\\Users\\me\\wf\\smiles\\conformers.sdf", sep="/", mount_root=str(tmp_path))
    assert got == f"abs:{tmp_path}/c/Users/me/wf/smiles/conformers.sdf"


def test_windows_absolute_path_without_its_mount_is_left_alone(tmp_path):
    value = "abs:D:\\data\\a.sdf"
    assert portable_path(value, sep="/", mount_root=str(tmp_path)) == value


def test_other_values_come_back_unchanged():
    for value in ("rel:smiles/conformers.sdf", "abs:/mnt/c/x.sdf", "demo_data/ligands.sdf", "", None, 3):
        assert portable_path(value, sep="/") == value


def test_the_default_separator_is_this_platforms():
    expected = "rel:a/b.sdf" if os.sep == "/" else "rel:a\\b.sdf"
    assert portable_path("rel:a\\b.sdf") == expected
