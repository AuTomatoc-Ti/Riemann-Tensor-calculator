"""Run the revised notebook without installing a user/global Jupyter kernel."""
import ast
import json
from pathlib import Path
import sys

from jupyter_client import KernelManager
from jupyter_client.kernelspec import KernelSpecManager
from nbclient import NotebookClient
import nbformat
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
pytestmark = pytest.mark.integration


def test_notebook_executes_assertions_without_errors(tmp_path):
    notebook_path = REPO_ROOT / "chirstoffel-symbols-nxn.ipynb"
    notebook = nbformat.read(notebook_path, as_version=4)
    assertion_cells = []
    for index, cell in enumerate(notebook.cells):
        if cell.cell_type == "code":
            tree = ast.parse(cell.source)
            # Direct cell-level asserts cannot be hidden in uncalled functions
            # or dead conditional branches; execution_count then proves they ran.
            if any(isinstance(node, ast.Assert) for node in tree.body):
                assertion_cells.append(index)
    assert assertion_cells, "The revised notebook must include executable checks, not just displayed results."

    # Only this temporary directory is used for kernel lookup. The interpreter is
    # exactly pytest's interpreter; no `ipykernel install --user` is needed.
    kernel_root = tmp_path / "kernels"
    kernel_dir = kernel_root / "python3"
    kernel_dir.mkdir(parents=True)
    (kernel_dir / "kernel.json").write_text(json.dumps({
        "argv": [sys.executable, "-m", "ipykernel_launcher", "-f", "{connection_file}"],
        "display_name": "isolated test Python", "language": "python",
    }), encoding="utf-8")
    manager = KernelManager(
        kernel_name="python3",
        kernel_spec_manager=KernelSpecManager(kernel_dirs=[str(kernel_root)], ensure_native_kernel=False),
    )
    assert manager.kernel_spec.argv[0] == sys.executable
    client = NotebookClient(
        notebook, km=manager, timeout=180, allow_errors=False, force_raise_errors=True,
        resources={"metadata": {"path": str(REPO_ROOT)}},
    )
    try:
        executed = client.execute()
    finally:
        # A supplied KernelManager is caller-owned in nbclient. Always terminate
        # it even when a cell fails, avoiding lingering interpreter processes.
        if manager.has_kernel:
            manager.shutdown_kernel(now=True)
        manager.cleanup_resources()

    for index, cell in enumerate(executed.cells):
        if cell.cell_type != "code":
            continue
        if cell.source.strip():
            assert cell.execution_count is not None, index
        assert not any(output.output_type == "error" for output in cell.get("outputs", [])), index
    for index in assertion_cells:
        assert executed.cells[index].execution_count is not None
