"""Machine-independent path resolution for the figure and table scripts.

Scripts resolve inputs and outputs through this module rather than through
paths relative to the current working directory, so they behave the same way
from any directory and on any machine.

The repository ships only small inputs (a few kilobytes of summary CSVs).
The large ones -- raw spectra, clustering outputs, benchmark sweep results --
are far too big to version and are located through environment variables:

  REDSHIFT_DATA_DIR     small CSV inputs shipped here      (default: data/)
  REDSHIFT_FIGURES_DIR  where figures are written          (default: figures/)
  REDSHIFT_TABLES_DIR   where LaTeX table bodies are written (default: tables/)
  REDSHIFT_SPECTRA_DIR  raw MGF/mzML datasets, one subdirectory per accession
  OXIDEMS_REPO          an oxidems_lib checkout, for the compiled Rust examples
  MSCB_RESULTS          ms-cluster-benchmark sweep results directory

See the README for how to obtain each dataset.
"""
import os
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent


def _dir_from_env(var, default_name):
    path = Path(os.environ.get(var, REPO_ROOT / default_name)).expanduser()
    return path.resolve()


DATA_DIR = _dir_from_env("REDSHIFT_DATA_DIR", "data")
FIGURES_DIR = _dir_from_env("REDSHIFT_FIGURES_DIR", "figures")
TABLES_DIR = _dir_from_env("REDSHIFT_TABLES_DIR", "tables")


def data_path(name):
    """A small input CSV shipped with the repository."""
    return DATA_DIR / name


def figure_path(name):
    """An output figure. Creates the figures directory on first use."""
    FIGURES_DIR.mkdir(parents=True, exist_ok=True)
    return FIGURES_DIR / name


def table_path(name):
    """An output LaTeX table body. Creates the tables directory on first use."""
    TABLES_DIR.mkdir(parents=True, exist_ok=True)
    return TABLES_DIR / name


def env_dir(var, what):
    """A directory supplied by the user through an environment variable.

    Fails with an actionable message rather than a stack trace deep inside
    pandas when the variable is unset or points somewhere that does not exist.
    """
    raw = os.environ.get(var)
    if not raw:
        raise SystemExit(
            f"{var} is not set. Point it at {what}, e.g.\n"
            f"  export {var}=/path/to/your/data\n"
            f"See the README section 'Data you need to supply'."
        )
    path = Path(raw).expanduser().resolve()
    if not path.exists():
        raise SystemExit(f"{var}={path} does not exist. It should be {what}.")
    return path


def spectra_dir(accession):
    """The raw-spectra directory for one dataset accession."""
    root = env_dir("REDSHIFT_SPECTRA_DIR", "the parent directory of your raw MGF/mzML datasets")
    path = root / accession
    if not path.exists():
        raise SystemExit(
            f"{path} does not exist. REDSHIFT_SPECTRA_DIR should contain one "
            f"subdirectory per accession, e.g. {root}/{accession}/*.mgf"
        )
    return path


def require_file(path, what):
    """Check an input file exists before the script does any real work."""
    path = Path(path).expanduser()
    if not path.exists():
        raise SystemExit(f"Missing {what}: {path}\nSee the README for how to produce it.")
    return path
