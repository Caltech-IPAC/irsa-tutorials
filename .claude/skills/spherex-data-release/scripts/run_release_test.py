"""Execute SPHEREx notebooks against an IRSA pre-release host, without changing the notebooks.

Usage (from the repo root, on the IRSA network or VPN):
    python run_release_test.py <notebook.md> [<notebook.md> ...] \
        [--host https://irsatest.ipac.caltech.edu] [--kernel <name>] [--out release_test_run]

Run it with any Python that has jupytext and nbclient.
--kernel picks the Jupyter kernel that runs the notebook; use one built from the notebook's
conda env (e.g. `python -m ipykernel install --user --name spherex_sdt` inside that env).

Each notebook's folder is copied into --out/<notebook name>/ and the copy is executed;
the tracked notebook is not changed. Test-only changes to the copy:
- `https://irsa.ipac.caltech.edu` in code cells -> --host (TAP, cutout URLs, HiPS, irsaviewer).
- astroquery's Irsa SIA and TAP -> --host.
- fits.open of s3://nasa-irsa-spherex*/... (the public bucket or a staging bucket) -> the IBE
  mirror of the same path on --host (the public bucket is empty before release).
  This assumes paths inside a staging bucket match the public bucket's.
- FireflyClient.make_lab_client() -> make_client() on --host's irsaviewer. A headless run has no
  JupyterLab, and production Firefly can't load pre-release URLs. Browser tabs open; look at them.
Not redirected: S3 reads through s3fs or https://<bucket>.s3.amazonaws.com URLs.

Exits with status 1 if any cell, including the setup cell, raised an error.
"""
import argparse
import os
import shutil
import sys

import jupytext
import nbformat
from nbclient import NotebookClient

PROD = "https://irsa.ipac.caltech.edu"

ap = argparse.ArgumentParser()
ap.add_argument("notebooks", nargs="+")
ap.add_argument("--host", default="https://irsatest.ipac.caltech.edu")
ap.add_argument("--kernel", default="python3")
ap.add_argument("--out", default="release_test_run")
args = ap.parse_args()
host = args.host.rstrip("/")

SETUP = f'''
# TEST HARNESS ONLY (run_release_test.py)
import re
from astropy.io import fits
from astroquery.ipac.irsa import Irsa
Irsa.sia_url = "{host}/SIA"
Irsa.tap_url = "{host}/TAP"
_S3 = re.compile(r"s3://nasa-irsa-spherex[^/]*/")
_real_open = fits.open
def _open_via_ibe(name, *args, **kwargs):
    if isinstance(name, str) and _S3.match(name):
        kwargs.pop("fsspec_kwargs", None)
        name = _S3.sub("{host}/ibe/data/spherex/", name, count=1)
    return _real_open(name, *args, **kwargs)
fits.open = _open_via_ibe
'''

total_err = 0
for path in args.notebooks:
    name = os.path.basename(path)
    out = os.path.abspath(os.path.join(args.out, name.removesuffix(".md")))
    if os.path.exists(out):
        shutil.rmtree(out)
    shutil.copytree(os.path.dirname(os.path.abspath(path)), out)

    nb = jupytext.read(os.path.join(out, name))
    code = [c for c in nb.cells if c.cell_type == "code"]
    n_ff = 0
    for c in code:
        c.source = c.source.replace(PROD, host)
        while "FireflyClient.make_lab_client()" in c.source:
            n_ff += 1
            c.source = c.source.replace(
                "FireflyClient.make_lab_client()",
                f'FireflyClient.make_client(url="{host}/irsaviewer", channel_override="release_test_{n_ff}")',
                1)
    setup = nbformat.v4.new_code_cell(SETUP)
    nb.cells.insert(0, setup)

    print(f"Executing {name} in {out} (may take several minutes) ...", flush=True)
    NotebookClient(nb, timeout=1800, kernel_name=args.kernel, allow_errors=True,
                   resources={"metadata": {"path": out}}).execute()
    executed = os.path.join(out, name.replace(".md", ".ipynb"))
    nbformat.write(nb, executed)

    n_err = 0
    for c in [setup] + code:
        for o in c.get("outputs", []):
            if o.get("output_type") == "error":
                n_err += 1
                print("=" * 70, "\n" + c.source[:300], "\n--> ERROR", o["ename"], o["evalue"][:500])
    print(f"{name}: {len(code)} code cells, {n_err} errors. Executed copy: {executed}\n")
    total_err += n_err

sys.exit(1 if total_err else 0)
