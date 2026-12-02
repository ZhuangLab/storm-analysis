#!/usr/bin/env python
"""
Run each of the example notebooks in jupyter_notebooks/ from start to finish.

Together they take a few minutes, so they carry the 'notebooks' marker and
a plain pytest run leaves them out. Run them with:

  pytest -m notebooks

They need nbclient and ipykernel (pip install .[test]) and are skipped
without them. They are also skipped when the package is installed without
the repository around it, as the notebooks are not part of the package.

Every notebook runs in its own empty directory on the python3 kernel of the
interpreter running pytest, whatever kernel the notebook itself names. Cells
tagged skip-execution are not run; the one that opens the visualizer GUI is
tagged that way.

A notebook added to jupyter_notebooks/ is picked up automatically. One that
needs special handling goes in one of the tables below.
"""
import os

import pytest

nbclient = pytest.importorskip("nbclient")
nbformat = pytest.importorskip("nbformat")
pytest.importorskip("ipykernel")

import storm_analysis


notebook_directory = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                  "..", "..", "jupyter_notebooks")
notebook_directory = os.path.normpath(notebook_directory)

if not os.path.isdir(notebook_directory):
    pytest.skip("jupyter_notebooks/ not found, run from a repository checkout",
                allow_module_level = True)

# Seconds any one cell may run before the notebook counts as failed.
cell_timeout = 1200

# Notebooks that read files an earlier notebook wrote. Each group runs in
# order, in one shared directory.
notebook_groups = [
    ["multiplane_measure_psf.ipynb", "multiplane_psfs_to_splines.ipynb"],
]

# Notebooks that need packages storm-analysis does not depend on.
required_modules = {
    "dask_multiprocessing.ipynb": ["dask", "distributed"],
}

# Notebooks that cannot run unattended at all.
skip_reasons = {
    "smlm_challenge_2013_dao3d_2dfixed.ipynb":
        "needs the 2013 SMLM challenge dataset, which is downloaded by hand",
}


def notebook_cases():
    """
    Returns a list of notebook name lists, one list per test.
    """
    all_notebooks = sorted(name for name in os.listdir(notebook_directory)
                           if name.endswith(".ipynb"))
    grouped_notebooks = set(name for group in notebook_groups for name in group)

    cases = [list(group) for group in notebook_groups]
    for name in all_notebooks:
        if not name in grouped_notebooks:
            cases.append([name])
    return cases


def kernel_environment():
    """
    The kernel has to import the storm_analysis this test imported, which
    need not be an installed one: pytest run from the repository root finds
    the package in the current directory, and the kernel runs elsewhere.
    """
    package_parent = os.path.dirname(os.path.dirname(os.path.abspath(storm_analysis.__file__)))
    environment = dict(os.environ)
    python_path = environment.get("PYTHONPATH")
    if python_path:
        environment["PYTHONPATH"] = package_parent + os.pathsep + python_path
    else:
        environment["PYTHONPATH"] = package_parent
    return environment


def run_notebook(notebook_name, working_directory):
    notebook = nbformat.read(os.path.join(notebook_directory, notebook_name),
                             as_version = 4)
    client = nbclient.NotebookClient(notebook,
                                     kernel_name = "python3",
                                     timeout = cell_timeout,
                                     resources = {"metadata" : {"path" : str(working_directory)}})
    client.execute(env = kernel_environment())


def test_special_cases_name_real_notebooks():
    """
    A renamed or deleted notebook must not leave a stale entry behind, as
    the entry would silently stop applying.
    """
    named_notebooks = set(name for group in notebook_groups for name in group)
    named_notebooks.update(required_modules)
    named_notebooks.update(skip_reasons)
    for name in sorted(named_notebooks):
        assert os.path.exists(os.path.join(notebook_directory, name)), name


@pytest.mark.notebooks
@pytest.mark.parametrize("notebook_names",
                         notebook_cases(),
                         ids = lambda names: "+".join(name[:-len(".ipynb")] for name in names))
def test_notebook_runs(notebook_names, tmp_path):
    for name in notebook_names:
        if name in skip_reasons:
            pytest.skip(skip_reasons[name])
        for module_name in required_modules.get(name, []):
            pytest.importorskip(module_name)

    for name in notebook_names:
        run_notebook(name, tmp_path)


if (__name__ == "__main__"):
    import sys
    # An empty -m overrides the 'not notebooks' in addopts, so running this
    # file directly runs everything in it.
    sys.exit(pytest.main([__file__, "-m", ""]))
