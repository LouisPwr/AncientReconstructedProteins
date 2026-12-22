"""Locations of inputs, outputs and external tools for the scripts in revision/.

Every location comes from an environment variable with the prefix ANCPROT_. The variables
are defined, with one comment each, in config.example.sh at the root of the repository:

    cp config.example.sh config.sh    # then edit config.sh
    source config.sh

There are no built-in defaults: if a script needs a variable that is not set, it stops with
an error that names the variable.

Use from a script in revision/<folder>/:

    import os, sys
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'common'))
    import paths

    paths.RESULTS                     # value of ANCPROT_RESULTS (error if unset)
    paths.path('RESULTS', 'stats')    # os.path.join($ANCPROT_RESULTS, 'stats')
    paths.get('ANCPROT_TMP', None)    # optional variable, None if unset
    paths.require('RESULTS', 'WORK')  # check several variables at start-up

Any upper-case attribute NAME is read from ANCPROT_NAME, so a variable added to
config.example.sh later can be used without changing this file.
"""
import os

PREFIX = 'ANCPROT_'

# The variables of the shared configuration (config.example.sh). Scripts may use others
# with the same prefix; this list is only used by describe().
KNOWN = (
    'ANCPROT_PROJECT',        # workflow project root (Snakemake results live below it)
    'ANCPROT_RESULTS',        # $ANCPROT_PROJECT/data/results
    'ANCPROT_WORK',           # root for the outputs of the revision analyses
    'ANCPROT_NR_DB',          # directory of the MMseqs2 NCBI nr database (2025-02-18)
    'ANCPROT_COLABFOLD_DB',   # local ColabFold databases (colabfold_search)
    'ANCPROT_COLABFOLD_ENV',  # localColabFold conda environment
    'ANCPROT_MMSEQS',         # MMseqs2 binary used by colabfold_search
    'ANCPROT_AFDB',           # Foldseek AlphaFold database (UniProt, model v4)
    'ANCPROT_EGGNOG_DATA',    # eggNOG 5.0.2 data directory for eggNOG-mapper
    'ANCPROT_ADDEAM',         # AdDeam checkout or installation
    'ANCPROT_ADDEAM_DEV',     # AdDeam development version of the contig screen
    'ANCPROT_PIPELINE_DIR',   # working directory of the Snakemake pipeline
    'ANCPROT_THREADS',        # maximum number of threads per tool
    'ANCPROT_TMP',            # directory for temporary files
    'ANCPROT_FIRST_VERSION',  # first-version tables read by the revision scripts (not written here)
    'ANCPROT_PREV_TABLES',    # session-2 (663) supplementary tables, comparison checks only
    'ANCPROT_NR_TAXDUMP',     # NCBI taxonomy dump downloaded with nr
    'ANCPROT_FOLDSEEK',       # Foldseek 11 binary
    'ANCPROT_KPC_ENV',        # kegg-pathways-completeness 1.3.0 environment
    'ANCPROT_EMAPPER_ENV',    # eggNOG-mapper 2.1.12 environment
    'ANCPROT_DIAMOND_ROOT',   # one folder diamond_<version>/ per DIAMOND release
    'ANCPROT_ADDEAM_ENV',     # AdDeam 1.0.0 conda environment
)

_UNSET = object()


class ConfigError(RuntimeError):
    """A required ANCPROT_ variable is not set."""


def _full(name):
    return name if name.startswith(PREFIX) else PREFIX + name


def get(name, default=_UNSET):
    """Value of ANCPROT_<name> (the prefix may be given or left out).

    Without a default, an unset or empty variable raises ConfigError naming it."""
    full = _full(name)
    value = os.environ.get(full, '')
    if value != '':
        return value
    if default is not _UNSET:
        return default
    raise ConfigError(
        f'{full} is not set. Copy config.example.sh (repository root) to config.sh, '
        f'set {full} there, and run "source config.sh" before this script.')


def require(*names):
    """Check that all given variables are set; report all missing ones at once."""
    missing = [_full(n) for n in names if os.environ.get(_full(n), '') == '']
    if missing:
        raise ConfigError(
            'Not set: ' + ', '.join(missing) + '. Copy config.example.sh (repository root) '
            'to config.sh, set these variables there, and run "source config.sh".')


def path(name, *parts):
    """os.path.join of the value of ANCPROT_<name> and the given parts."""
    return os.path.join(get(name), *parts)


def threads(default=_UNSET):
    """ANCPROT_THREADS as an integer (at least 1)."""
    value = get('THREADS', default)
    n = int(value)
    if n < 1:
        raise ConfigError(f'ANCPROT_THREADS must be at least 1, not {value!r}')
    return n


def describe():
    """Lines 'NAME=value' (or 'NAME is not set') for the known variables."""
    out = []
    for full in KNOWN:
        value = os.environ.get(full, '')
        out.append(f'{full}={value}' if value else f'{full} is not set')
    return out


def __getattr__(attr):
    # Module attributes PROJECT, RESULTS, ... are read when they are used, so importing
    # this module never fails; only a missing variable that is actually needed does.
    if attr.isupper() and not attr.startswith('_'):
        return get(attr)
    raise AttributeError(f'module {__name__!r} has no attribute {attr!r}')
