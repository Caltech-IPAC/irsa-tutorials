# Create a conda environment using conda-spherex_spt.yml, and an associated Jupyter kernel.
# Then install tractor-spherex and spherex-pipelines, which conda-spherex_spt.yml can't handle due to --no-build-isolation and --no-deps flags.
#
# Usage: ./build-spherex_spt-env.sh [args...]
# On Fornax, all arguments are passed through to setup-conda-env unchanged.
#
# If not running on Fornax, first create and activate the env, then run this script to install the rest. For example:
#     conda env create -f conda-spherex_spt.yml
#     conda activate spherex_spt
#     python -m ipykernel install --name spherex_spt --user  # optional: Jupyter kernel
#     ./build-spherex_spt-env.sh

# Exit immediately if any command encounters a problem.
set -euo pipefail

# The Fornax command setup-conda-env (below) will name the env based on the filename syntax conda-{ENV_NAME}.yml.
# We expect conda-spherex_spt.yml, so the env name will be "spherex_spt".
ENV_NAME=spherex_spt

# If the command 'setup-conda-env' exists, we're on Fornax.
if command -v setup-conda-env >/dev/null; then
    # Fornax: create the env and kernel based on conda-spherex_spt.yml.
    setup-conda-env "$@" || exit $?

    # Activate the env so we can use the numpy and swig libraries we've installed.
    # setup-conda-env may have installed to $ENV_DIR or $USER_ENV_DIR, so check both.
    env_path="$USER_ENV_DIR/$ENV_NAME"
    [[ -d "$env_path" ]] || env_path="$ENV_DIR/$ENV_NAME"
    eval "$(micromamba shell hook --shell bash)"
    micromamba activate "$env_path"
else
    # Elsewhere: expect the env from conda-spherex_spt.yml to already be active.
    env_path="${CONDA_PREFIX:?activate the $ENV_NAME env first}"
fi

# Use uv pip if available (Fornax), else pip.
if command -v uv >/dev/null; then
    pip_install=(uv pip install --python "$env_path")
else
    pip_install=("$env_path/bin/python" -m pip install)
fi

# Install tractor-spherex (spherex-pipelines dependency).
# Use --no-build-isolation to use pre-installed numpy and swig (conda-spherex_spt.yml).
"${pip_install[@]}" --no-build-isolation git+https://github.com/Caltech-IPAC/tractor-spherex.git@066680f05b889c554f4dd30e8211ee957d66d56f

# Install spherex-pipelines (public tag 7.1.1+public.1).
# Without --no-deps it would try to install lsst_daf_butler[postgres], which brings in psycopg2, which requires a compiler.
# Instead, conda-spherex_spt.yml installs psycopg2-binary (and other spherex-pipelines dependencies) and we skip here using --no-deps.
# SETUPTOOLS_SCM_PRETEND_VERSION works around a known spherex-pipelines issue: setuptools_scm cannot parse
# public tags such as 7.1.1+public.1, so building from them fails. Remove it once a fix is released.
SETUPTOOLS_SCM_PRETEND_VERSION=7.1.1+public.1 \
    "${pip_install[@]}" --no-deps git+https://github.com/Caltech-IPAC/spherex-pipelines.git@2cd6ca41e5c204a0e1b3ecf803c666fcd052f469
