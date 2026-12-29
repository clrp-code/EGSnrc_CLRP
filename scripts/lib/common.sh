# shellcheck shell=bash
# Shared helpers for eb-setup.sh

EB_CMD=""
FROM_TARBALL=0
INSTALL_GIT=0
INSTALL_DIR=""
TARBALL_PATH=""
TARBALL_TMPDIR=""
TARBALL_PAYLOAD_ROOT=""
EGS_HOME_OVERRIDE=""
NON_INTERACTIVE=0
EB_YES=0
DRY_RUN=0
STRICT=0
STASH=0
# --jobs: empty means EGS_MAKE_JOBS, else all processors (see resolve_jobs)
JOBS=""

# Install tree chosen by this run (set by install before the tree is configured).
EB_TARGET_ROOT=""
# EGS_HOME read back from configure during install; wins over everything else.
EB_EGS_HOME_FIXED=""
# An EGS_CONFIG found in the environment that belongs to another EGSnrc install.
EB_FOREIGN_CONFIG=""
EB_FOREIGN_WARNED=0

EB_ROOT=""
REPO_ROOT=""
HEN_HOUSE=""
EGS_CONFIG_RESOLVED=""
EGS_HOME_RESOLVED=""
MY_MACHINE=""
EB_SUBMODULE=""

# Mortran embeds HEN_HOUSE/EGS_CONFIG paths in machine.macros (%C80). Long clone
# paths make pegs4 fail with "FATAL STRING OR STATEMENT TOO LONG" (configure.log).
EB_MAX_REPO_ROOT_LEN="${EB_MAX_REPO_ROOT_LEN:-42}"

log()  { printf 'eb-setup: %s\n' "$*"; }
warn() { printf 'eb-setup: warning: %s\n' "$*" >&2; }
die()  { printf 'eb-setup: error: %s\n' "$1" >&2; exit "${2:-1}"; }

need_cmd() {
    command -v "$1" >/dev/null 2>&1 || die "required command not found: $1"
}

run() {
    if (( DRY_RUN )); then
        printf 'eb-setup: [dry-run] '
        printf '%q ' "$@"
        printf '\n'
        return 0
    fi
    "$@"
}

# Number of compile jobs for this run: --jobs, else EGS_MAKE_JOBS, else all
# processors. Sets JOBS to a number and exports it as EGS_MAKE_JOBS, which is
# how configure (configure_c++ and finalize_egs_foruser) gets it.
resolve_jobs() {
    local from="--jobs"
    if [[ -z "$JOBS" ]]; then from="EGS_MAKE_JOBS"; JOBS="${EGS_MAKE_JOBS:-all}"; fi
    if [[ "$JOBS" == all ]]; then
        # nproc: Linux, Cygwin, MSYS2. sysctl: macOS, BSD.
        JOBS="$(nproc 2>/dev/null || sysctl -n hw.ncpu 2>/dev/null || echo 1)"
        [[ "$JOBS" =~ ^[1-9][0-9]*$ ]] || JOBS=1
    fi
    [[ "$JOBS" =~ ^[1-9][0-9]*$ ]] \
        || die "$from must be a positive integer or 'all', not '$JOBS'"
    export EGS_MAKE_JOBS="$JOBS"
}

# make with the number of jobs of this run.
run_make() { run make -j "$JOBS" "$@"; }

# Top of the tree this script lives in (this file is scripts/lib/common.sh).
eb_setup_root() {
    cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd
}

# Version of this eb-setup: the release it was packed with, else the git tag.
eb_setup_version() {
    local root v=""
    root="$(eb_setup_root)"
    if [[ -f "$root/.eb-setup-version" ]]; then
        v="$(head -1 "$root/.eb-setup-version" | tr -d '[:space:]')"
    elif [[ -f "$root/HEN_HOUSE/specs/release.mk" ]]; then
        v="$(grep -E '^EGS_RELEASE[[:space:]]*=' "$root/HEN_HOUSE/specs/release.mk" 2>/dev/null | head -1 \
            | sed -E 's/.*EGS_RELEASE="\\"([^"\\]+)\\"".*/\1/' || true)"
    fi
    if [[ -z "$v" ]] && command -v git >/dev/null 2>&1; then
        v="$(git -C "$root" describe --tags --match 'egs_brachy-*' --always 2>/dev/null | sed -e 's/^egs_brachy-//' || true)"
    fi
    echo "${v:-unknown}"
}

# Modification time in seconds; 0 when it cannot be read.
_mtime() {
    local m
    # GNU form first: on Linux "stat -f" reports the file system instead of
    # failing cleanly, and its output would end up in $m.
    m=$(stat -c %Y "$1" 2>/dev/null || stat -f %m "$1" 2>/dev/null || true)
    [[ "$m" =~ ^[0-9]+$ ]] || m=0
    echo "$m"
}

# Physical path of a directory; empty when it does not exist.
_phys_dir() { (cd "$1" 2>/dev/null && pwd -P) || true; }

# Fail with a clear message when an option is given without its value.
_opt_value() {
    [[ $# -ge 2 && -n "$2" && "$2" != -* ]] || die "$1 requires a value (try: help)"
}

parse_args() {
    EB_CMD=""
    # help wins over everything else on the command line
    local a
    for a in "$@"; do
        case "$a" in -h|--help|help) EB_CMD="help"; return 0 ;; esac
    done
    # the command may come before or after the options
    while [[ $# -gt 0 ]]; do
        case "$1" in
            --from-tarball)   _opt_value "$@"; FROM_TARBALL=1; TARBALL_PATH="$2"; shift 2 ;;
            --install-dir)    _opt_value "$@"; INSTALL_DIR="$2"; shift 2 ;;
            --egs-home)       _opt_value "$@"; EGS_HOME_OVERRIDE="$2"; shift 2 ;;
            --git)            INSTALL_GIT=1; shift ;;
            --jobs)           _opt_value "$@"; JOBS="$2"; shift 2 ;;
            --non-interactive) NON_INTERACTIVE=1; shift ;;
            --yes)            EB_YES=1; shift ;;
            --dry-run)        DRY_RUN=1; shift ;;
            --strict)         STRICT=1; shift ;;
            --stash)          STASH=1; shift ;;
            -*)               die "unknown option: $1 (try: help)" ;;
            *)
                [[ -z "$EB_CMD" ]] || die "unexpected argument: $1 (try: help)"
                EB_CMD="$1"
                shift
                ;;
        esac
    done
    [[ -n "$EB_CMD" ]] || EB_CMD="check"
    # Paths given on the command line are relative to where the command was
    # typed. They end up in EGS_CONFIG and EGS_HOME, which make reads after it
    # has changed directory, so they are made absolute here.
    [[ -z "$INSTALL_DIR" ]] || INSTALL_DIR="$(_abs_path "$INSTALL_DIR")"
    [[ -z "$EGS_HOME_OVERRIDE" ]] || EGS_HOME_OVERRIDE="$(_abs_path "$EGS_HOME_OVERRIDE")"
    if (( STRICT && STASH )); then die "--strict and --stash are mutually exclusive"; fi
}

usage() {
    cat <<EOF
eb-setup $(eb_setup_version) — install, update, sync, and diagnose egs_brachy

Usage:  eb-setup.sh <command> [options]

Commands:
  check     Report EGS_CONFIG, EGS_HOME, install scenario, and suggested next step
  install   Fetch or unpack release sources, run configure (if needed), sync to EGS_HOME
  update    Pull latest release (git tree) or download and merge release tarball (no-git)
  sync      Copy egs_brachy from HEN_HOUSE to EGS_HOME, rebuild, and check that it starts
  env       Print shell exports and write eb-env.sh (source this file in new terminals)
  help      Show this message

Options (global):
  --install-dir PATH   install: where the new tree goes (default: ~/EGSnrc_CLRP)
                       other commands: the installed tree to work on
  --egs-home PATH      EGS_HOME to use: offered by configure on install, and the
                       copy that sync and update work on (default: the one in use)
  --from-tarball PATH  Use a local EGSnrc_CLRP-egs_brachy-VERSION.tar.gz (install or update)
  --git                Clone EGSnrc_CLRP from GitHub instead of downloading a release tarball
  --non-interactive    install: answer configure's questions with its defaults
                       and overwrite an existing configuration (needs the
                       expect command)
  --jobs N             Compile up to N files at the same time ("all": one per
                       processor, the default; 1: one at a time). Give a number on
                       a shared computer or one with little memory
  --yes                Do not ask before sync overwrites files in EGS_HOME/egs_brachy
  --dry-run            Print planned commands without changing anything
  --strict             Also stop a git update when the checkout has untracked files
                       (other than the config files written by configure)
  --stash              Stash uncommitted changes for the git pull, then put them
                       back before the rebuild (the build includes them)

install
  From bootstrap tarball (eb-setup.sh only): download latest release → ~/EGSnrc_CLRP
  From full release tree (EGSnrc_CLRP/): configure + sync in place (or relocate to ~/EGSnrc_CLRP)
  --from-tarball PATH  Offline install from a downloaded .tar.gz
  --git                Developer install: git clone to --install-dir

update
  Release tree (no git): download latest GitHub release and merge into install tree
  Git checkout: git pull EGSnrc_CLRP, check out the egs_brachy commit it pins, rebuild
  --from-tarball PATH  Offline update from a downloaded .tar.gz (recommended when offline)

Offline or pinned release (choose one):
  ./eb-setup.sh install --from-tarball /path/to/EGSnrc_CLRP-egs_brachy-VERSION.tar.gz
      Use a tarball you already downloaded (simplest when offline)
  EB_RELEASE_TAG=VERSION ./eb-setup.sh install
      Prefix on the same line — sets a variable for this command only, then eb-setup
      fetches that GitHub release over the network (tag: egs_brachy-VERSION)
  EB_RELEASE_URL=file:///path/to/EGSnrc_CLRP-egs_brachy-VERSION.tar.gz ./eb-setup.sh install
      Same one-line prefix; download from a file:// or https:// URL instead of GitHub API

Typical end-user flow:
  tar -xzf EGSnrc_CLRP-eb-setup-VERSION.tar.gz && cd EGSnrc_CLRP-eb-setup-VERSION
  ./eb-setup.sh install --egs-home ~/scratch/egs_home/
  cd ~/EGSnrc_CLRP && source ./eb-env.sh
  ./eb-setup.sh update

Files in EGS_HOME/egs_brachy:
  sync and update only touch files that come with egs_brachy. Your own input and
  output files are left alone. A file that is replaced, or that a new release no
  longer ships, is moved to EGS_HOME/egs_brachy.pre-sync-DATE-TIME/ first.

After each build:
  install, update and sync start the compiled egs_brachy once. If it cannot
  start (usually: Fortran and C++ compilers of different versions were given
  to configure), they stop, say so, and print the command that runs
  configure again.

Another EGSnrc on the same computer:
  An EGS_CONFIG that points to a different EGSnrc installation is ignored;
  eb-setup.sh only ever works on its own EGSnrc_CLRP tree.
EOF
}

_config_value() {
    local key="$1" file="$2"
    # "|| true": a missing key gives an empty value, not a failed pipeline
    # (the caller runs under "set -e -o pipefail").
    grep -E "^${key}[[:space:]]*=" "$file" 2>/dev/null | head -1 | sed -E "s/^${key}[[:space:]]*=[[:space:]]*//" | tr -d '\r' || true
}

# Default end-user install location (short path for Mortran machine.macros).
EB_INSTALL_TREE_NAME="EGSnrc_CLRP"

eb_default_install_dir() { echo "${HOME}/${EB_INSTALL_TREE_NAME}"; }

eb_install_dest() {
    _abs_path "${INSTALL_DIR:-$(eb_default_install_dir)}"
}

# Temporarily set REPO_ROOT for Mortran path-length check on a not-yet-installed path.
check_mortran_path_lengths_for() {
    local saved="${REPO_ROOT:-}"
    REPO_ROOT="$1"
    check_mortran_path_lengths
    REPO_ROOT="$saved"
}

# Expand leading ~ (bash does not expand ~ inside quoted --egs-home values).
expand_user_path() {
    local p="$1"
    if [[ "$p" == "~" ]]; then
        echo "$HOME"
    elif [[ "$p" == "~/"* ]]; then
        echo "${HOME}/${p:2}"
    else
        echo "$p"
    fi
}

# Absolute form of a path the user gave (~ expanded, relative to the current directory).
_abs_path() {
    local p
    p="$(expand_user_path "$1")"
    [[ "$p" == /* ]] || p="$PWD/${p#./}"
    echo "$p"
}

# Present in a tree from the moment install starts to unpack it until
# configure has succeeded there. Only a tree with this marker is taken for an
# unfinished install that may be unpacked into again.
EB_INSTALL_MARKER=".eb-setup-unpacking"

# A tree that update or sync has just completed on is a working installation,
# however it came to be configured (e.g. configure finished by hand after it
# failed during install): a marker still there is stale.
clear_install_marker() {
    (( DRY_RUN )) && return 0
    [[ -n "${REPO_ROOT:-}" ]] || return 0
    rm -f "$REPO_ROOT/$EB_INSTALL_MARKER"
}

# Reads relative paths of files that are about to be copied into directory $1.
# Stops when one of them is, there, a directory that still has something in
# it: the copy cannot replace it, and what is in it is not ours to remove.
# ($2 says how to run the command again.)
stop_if_directory_in_the_way() {
    local dst="$1" again="$2" f
    while IFS= read -r f; do
        [[ -n "$f" && -d "$dst/$f" && ! -L "$dst/$f" ]] || continue
        [[ -n "$(ls -A "$dst/$f" 2>/dev/null)" ]] || continue
        die "$dst/$f is a file in the new version, but here it is a directory with files that are not part of the old one — move them somewhere else, then run: $again"
    done
}

# For every command but install, --install-dir names the tree to work on (for
# install it is where the new tree goes). Without this, a command run from the
# bootstrap installer would silently work on the tree it remembers instead.
select_tree_from_install_dir() {
    [[ -n "$INSTALL_DIR" && "$EB_CMD" != install ]] || return 0
    [[ -d "$INSTALL_DIR/HEN_HOUSE" ]] \
        || die "no EGSnrc_CLRP tree in $INSTALL_DIR (--install-dir)"
    # the physical path: it ends up in eb-env.sh
    EB_TARGET_ROOT="$(cd "$INSTALL_DIR" && pwd)"
}

# Read EGS_HOME recorded by configure/finalize, from the newest log that has one.
_egs_home_from_configure_logs() {
    local eh="" best="" best_m=-1 m log log_dir="${HEN_HOUSE%/}/log"
    [[ -d "$log_dir" ]] || return 0
    for log in "$log_dir"/configure-*.log; do
        [[ -f "$log" ]] || continue
        eh=$(grep -E '^EGS_HOME:[[:space:]]+' "$log" | head -1 \
            | sed -E 's/^EGS_HOME:[[:space:]]+//;s/[[:space:]]+$//' || true)
        if [[ -z "$eh" ]]; then
            eh=$(grep -E 'EGS_HOME[[:space:]]*=' "$log" | tail -1 \
                | sed -E 's/.*EGS_HOME[[:space:]]*=[[:space:]]*//;s/[[:space:]]+$//' || true)
        fi
        [[ -n "$eh" ]] || continue
        m="$(_mtime "$log")"
        if (( m > best_m )); then best_m=$m; best="$eh"; fi
    done
    # always return 0: callers assign the output under "set -e", and a
    # non-zero status would end the script without a message
    if [[ -n "$best" ]]; then expand_user_path "$best"; fi
    return 0
}

# Newest config file (one that defines my_machine) in a specs directory. With a
# second argument, only configs whose HEN_HOUSE is that directory count: the
# example configs shipped in specs/ belong to no installation.
_newest_config_in() {
    local spec_dir="$1" want_hh="${2:-}" f m hh newest="" newest_m=-1
    [[ -z "$want_hh" ]] || want_hh="$(_phys_dir "$want_hh")"
    for f in "$spec_dir"/*.conf; do
        [[ -f "$f" ]] || continue
        grep -q '^my_machine[[:space:]]*=' "$f" || continue
        if [[ -n "$want_hh" ]]; then
            hh="$(_config_value HEN_HOUSE "$f")"
            [[ -n "$hh" && "$(_phys_dir "$hh")" == "$want_hh" ]] || continue
        fi
        m="$(_mtime "$f")"
        if (( m > newest_m )); then newest_m=$m; newest="$f"; fi
    done
    if [[ -n "$newest" ]]; then echo "$newest"; fi
    return 0
}

# Work out which EGSnrc_CLRP tree, config and EGS_HOME this run is about.
#
# The tree is the one this script belongs to: the tree it lives in, or, for the
# bootstrap installer, the tree it installed. EGS_CONFIG from the environment
# is used only when it is a config of that tree. A config of another EGSnrc
# installation (e.g. an NRC EGSnrc set up in the shell profile) is ignored, so
# that install and update never touch it.
resolve_paths() {
    EB_ROOT="$(eb_setup_root)"
    REPO_ROOT="$EB_ROOT"
    HEN_HOUSE=""; EB_SUBMODULE=""; EGS_CONFIG_RESOLVED=""; MY_MACHINE=""
    EGS_HOME_RESOLVED=""; EB_FOREIGN_CONFIG=""

    local own="" env_hh="" env_ok=0
    if [[ -n "$EB_TARGET_ROOT" ]]; then
        own="${EB_TARGET_ROOT%/}"
    elif [[ -d "$EB_ROOT/HEN_HOUSE" ]]; then
        own="$EB_ROOT"
    elif declare -F resolve_install_root >/dev/null; then
        own="$(resolve_install_root 2>/dev/null || true)"
    fi

    if [[ -n "${EGS_CONFIG:-}" && -f "${EGS_CONFIG}" ]]; then
        env_hh="$(_config_value HEN_HOUSE "$EGS_CONFIG")"
        env_hh="${env_hh%/}"
        # a config without a usable HEN_HOUSE line: go by where the file is
        [[ -n "$env_hh" && -d "$env_hh" ]] || env_hh="$(_phys_dir "$(dirname "$EGS_CONFIG")/..")"
        if [[ -n "$own" ]]; then
            if [[ -n "$env_hh" && "$(_phys_dir "$env_hh")" == "$(_phys_dir "$own/HEN_HOUSE")" ]]; then
                env_ok=1
            fi
        elif [[ -n "$env_hh" && -d "$env_hh/user_codes/egs_brachy" ]]; then
            # bootstrap installer that does not know its install tree yet: accept
            # a configured EGSnrc_CLRP tree (it carries the egs_brachy sources)
            env_ok=1
            own="$(cd "$env_hh/.." && pwd)"
        fi
        (( env_ok )) || EB_FOREIGN_CONFIG="$EGS_CONFIG"
    fi

    if [[ -n "$own" ]]; then
        REPO_ROOT="$own"
        HEN_HOUSE="$own/HEN_HOUSE"
        EB_SUBMODULE="$HEN_HOUSE/user_codes/egs_brachy"
    fi
    if (( env_ok )); then
        EGS_CONFIG_RESOLVED="$EGS_CONFIG"
    elif [[ -n "$HEN_HOUSE" && -d "$HEN_HOUSE/specs" ]]; then
        # no usable EGS_CONFIG in this shell: use the config configure wrote here
        EGS_CONFIG_RESOLVED="$(_newest_config_in "$HEN_HOUSE/specs" "$HEN_HOUSE")"
    fi
    if [[ -n "$EGS_CONFIG_RESOLVED" ]]; then
        MY_MACHINE="$(_config_value my_machine "$EGS_CONFIG_RESOLVED")"
    fi
    if [[ -n "$EB_FOREIGN_CONFIG" ]] && (( ! EB_FOREIGN_WARNED )); then
        EB_FOREIGN_WARNED=1
        warn "EGS_CONFIG in this shell belongs to another EGSnrc installation:"
        warn "  $EB_FOREIGN_CONFIG"
        warn "ignoring it (and its EGS_HOME); that installation is not touched"
    fi

    # EGS_HOME, most specific first. During install the path read back from
    # configure wins (the user may have accepted a different one there).
    local eh=""
    if [[ -n "$EB_EGS_HOME_FIXED" ]]; then
        eh="$EB_EGS_HOME_FIXED"
    elif [[ -n "$EGS_HOME_OVERRIDE" ]]; then
        eh="$(expand_user_path "$EGS_HOME_OVERRIDE")"
    elif (( env_ok )) && [[ -n "${EGS_HOME:-}" ]]; then
        eh="$(expand_user_path "$EGS_HOME")"
    fi
    if [[ -z "$eh" && -n "$HEN_HOUSE" ]]; then
        eh="$(_egs_home_from_configure_logs)"
    fi
    # An EGS_HOME from the shell or ~/.egsnrcrc that is not tied to this tree's
    # config may be another installation's: it is not used.
    if [[ -z "$eh" && -d "${REPO_ROOT}/egs_home" ]]; then
        eh="${REPO_ROOT}/egs_home/"
    fi
    EGS_HOME_RESOLVED="$eh"
    normalize_egs_home
}

# EGSnrc makefiles use $(EGS_HOME)$(BIN_SUBDIR) — EGS_HOME must end with /
normalize_egs_home() {
    [[ -n "$EGS_HOME_RESOLVED" ]] || return 0
    EGS_HOME_RESOLVED="${EGS_HOME_RESOLVED%/}/"
}

eb_source_path() { echo "${HEN_HOUSE}/user_codes/egs_brachy/egs_brachy"; }
eb_dest_path()    { echo "${EGS_HOME_RESOLVED}egs_brachy"; }
eb_executable()   { echo "${EGS_HOME_RESOLVED}bin/${MY_MACHINE}/egs_brachy"; }

# Suggest shell profile for env snippet (matches finalize_egs_foruser logic).
shell_profile_hint() {
    local sh
    sh=$(basename "${SHELL:-bash}")
    case "$sh" in
        zsh)  echo "~/.zshrc" ;;
        bash) echo "~/.bashrc" ;;
        tcsh|csh) echo "~/.cshrc" ;;
        *)    echo "~/.profile or your shell startup file" ;;
    esac
}

# Print and save EGSnrc env lines (configure only prints these — does not edit the profile).
emit_shell_setup() {
    local profile snippet
    profile=$(shell_profile_hint)
    resolve_paths
    snippet="${REPO_ROOT:-.}/eb-env.sh"
    [[ -n "$EGS_CONFIG_RESOLVED" && -n "$EGS_HOME_RESOLVED" ]] || return 0

    # --dry-run changes nothing: show the lines without saving them
    local out="$snippet"
    if (( DRY_RUN )); then out="$(mktemp "${TMPDIR:-/tmp}/eb-env.XXXXXX")"; fi
    cat >"$out" <<EOF
# egs_brachy environment — generated by eb-setup.sh
# Add to $(shell_profile_hint), or run:  source "$snippet"
export EGS_CONFIG="$EGS_CONFIG_RESOLVED"
export EGS_HOME="$EGS_HOME_RESOLVED"
source "${HEN_HOUSE%/}/scripts/egsnrc_bashrc_additions"
EOF

    echo
    echo "================================================================================"
    echo "  Shell setup (required for new terminals)"
    echo "================================================================================"
    echo
    echo "  configure/finalize do not edit your profile. Add these lines to $profile"
    echo "  (or source the saved file below):"
    echo
    sed 's/^/    /' "$out"
    echo
    if (( DRY_RUN )); then
        rm -f "$out"
        echo "  [dry-run] not saved: $snippet"
    else
        echo "  Saved: $snippet"
        echo "  Re-print anytime:  ./eb-setup.sh env"
    fi
    echo
    echo "================================================================================"
    echo
}

export_egs_env() {
    normalize_egs_home
    [[ -n "$EGS_CONFIG_RESOLVED" ]] && export EGS_CONFIG="$EGS_CONFIG_RESOLVED"
    [[ -n "$EGS_HOME_RESOLVED" ]]    && export EGS_HOME="$EGS_HOME_RESOLVED"
    [[ -n "$HEN_HOUSE" ]]            && export HEN_HOUSE="${HEN_HOUSE%/}/"
}

# EGSnrc v2026 links Fortran user codes against libegspp through EGSPP_LIB in
# the config file. A config written by an older configure does not define it,
# and e.g. dosrznrc then fails to link. Add the line configure would write.
ensure_config_egspp_lib() {
    local conf="${EGS_CONFIG_RESOLVED:-}" hh="${HEN_HOUSE%/}"
    [[ -n "$conf" && -f "$conf" && -n "$hh" ]] || return 0
    grep -Eq '^EGSPP_LIB[[:space:]]*=' "$conf" && return 0
    # only needed once the makefiles use it
    grep -q 'EGSPP_LIB' "$hh/makefiles/standard_makefile" 2>/dev/null || return 0
    local cxx="$hh/specs/egspp_${MY_MACHINE}.conf"
    if [[ -z "${MY_MACHINE:-}" || ! -f "$cxx" ]]; then
        warn "$conf has no EGSPP_LIB and no egs++ config was found;"
        warn "Fortran user codes (e.g. dosrznrc) will not link until configure is re-run"
        return 0
    fi
    local line
    line="EGSPP_LIB = $(_config_value lib_link1 "$cxx") $(_config_value link2_prefix "$cxx")egspp$(_config_value link2_suffix "$cxx")"
    if (( DRY_RUN )); then
        log "[dry-run] would add to $conf: $line"
        return 0
    fi
    {
        printf '\n# Added by eb-setup.sh: needed by EGSnrc v2026 to link Fortran user codes\n'
        printf '# against libegspp (same definition as written by configure).\n'
        printf '%s\n' "$line"
    } >> "$conf"
    log "added EGSPP_LIB to $conf (needed by EGSnrc v2026)"
}

preflight_tools() {
    need_cmd bash; need_cmd make; need_cmd rsync
    if (( NON_INTERACTIVE )) && [[ "$EB_CMD" == install ]] && (( ! DRY_RUN )); then
        command -v expect >/dev/null 2>&1 \
            || die "--non-interactive needs the 'expect' command (install it, or drop the option)"
    fi
    if (( FROM_TARBALL )); then return 0; fi
    if is_eb_setup_bootstrap_tree 2>/dev/null; then
        (( INSTALL_GIT )) && need_cmd git
        return 0
    fi
    if is_release_install_tree 2>/dev/null; then return 0; fi
    need_cmd git
}

# Write HEN_HOUSE/specs/release.mk from git SHAs (git installs; skipped on tarball trees without .git).
write_release_mk() {
    [[ -n "$HEN_HOUSE" ]] || return 0
    (( DRY_RUN )) && return 0
    local spec_file="${HEN_HOUSE%/}/specs/release.mk"
    local clrp="" eb="" rel="" have_git=0

    # "-e .git": a release tree unpacked somewhere inside an unrelated git
    # repository is not a git install
    if [[ -n "$REPO_ROOT" && -e "$REPO_ROOT/.git" ]] \
        && git -C "$REPO_ROOT" rev-parse --is-inside-work-tree >/dev/null 2>&1; then
        have_git=1
        clrp="$(git -C "$REPO_ROOT" rev-parse --short=7 HEAD)"
        # only EGSnrc_CLRP tags name a release; NRC's (v2026) do not
        rel="$(git -C "$REPO_ROOT" describe --tags --abbrev=0 --match 'egs_brachy-*' 2>/dev/null \
            | sed -e 's/^egs_brachy-//' || true)"
    fi
    if [[ -n "${EB_SUBMODULE:-}" && -e "$EB_SUBMODULE/.git" ]] \
        && git -C "$EB_SUBMODULE" rev-parse --is-inside-work-tree >/dev/null 2>&1; then
        have_git=1
        eb="$(git -C "$EB_SUBMODULE" rev-parse --short=7 HEAD)"
    fi
    if (( ! have_git )); then
        [[ -f "$spec_file" ]] && return 0
        return 0
    fi
    mkdir -p "${HEN_HOUSE%/}/specs"
    {
        echo "# Generated by eb-setup.sh — do not edit."
        [[ -n "$rel" ]]  && printf 'EGS_RELEASE = -DEGS_RELEASE="\\"%s\\""\n' "$rel"
        [[ -n "$clrp" ]] && printf 'EGS_CLRP_HASH = -DEGS_CLRP_HASH="\\"%s\\""\n' "$clrp"
        [[ -n "$eb" ]]   && printf 'EGS_BRACHY_HASH = -DEGS_BRACHY_HASH="\\"%s\\""\n' "$eb"
    } >"$spec_file"
    log "wrote $spec_file (CLRP=${clrp:-?} egs_brachy=${eb:-?})"
}

# configure/finalize run in a subshell — pick up paths they created for this session.
pickup_egsnrc_env_after_configure() {
    local spec_dir="${HEN_HOUSE%/}/specs" newest=""
    newest="$(_newest_config_in "$spec_dir")"
    [[ -n "$newest" ]] || die "no EGSnrc config found in $spec_dir after configure"
    EGS_CONFIG_RESOLVED="$newest"
    MY_MACHINE="$(_config_value my_machine "$newest")"

    local eh=""
    eh="$(_egs_home_from_configure_logs)"
    if [[ -n "$eh" ]]; then
        EGS_HOME_RESOLVED="$eh"
    elif [[ -n "$EGS_HOME_OVERRIDE" ]]; then
        EGS_HOME_RESOLVED="$(expand_user_path "$EGS_HOME_OVERRIDE")"
    elif [[ -d "${REPO_ROOT}/egs_home" ]]; then
        EGS_HOME_RESOLVED="${REPO_ROOT}/egs_home/"
    fi
    normalize_egs_home
    [[ -n "$EGS_HOME_RESOLVED" ]] || die "could not determine EGS_HOME - use --egs-home PATH"
    EB_EGS_HOME_FIXED="$EGS_HOME_RESOLVED"
    log "detected EGS_CONFIG=$EGS_CONFIG_RESOLVED"
    log "detected EGS_HOME=$EGS_HOME_RESOLVED"
}

# Pegs4/mortran fails when absolute paths baked into machine.macros are too long.
check_mortran_path_lengths() {
    [[ -n "$REPO_ROOT" ]] || return 0
    local n=${#REPO_ROOT}
    if (( n > EB_MAX_REPO_ROOT_LEN )); then
        warn "repo path is ${n} chars (limit ~${EB_MAX_REPO_ROOT_LEN} for Mortran):"
        warn "  $REPO_ROOT"
        warn "Use a shorter install dir, e.g.:"
        warn "  --install-dir \"\$HOME/EGSnrc_CLRP\""
        if [[ "$EB_CMD" == "install" ]]; then
            die "path too long for EGSnrc configure (see configure.log pegs4 / Mortran stop 12)"
        fi
    fi
}

# One EXIT handler for the whole script: give back stashed changes and remove
# the temporary extract directory, however the run ends.
eb_on_exit() {
    local rc=$?
    trap - EXIT
    if declare -F pop_git_stashes >/dev/null; then pop_git_stashes || true; fi
    if declare -F tarball_cleanup_temp >/dev/null; then tarball_cleanup_temp || true; fi
    exit "$rc"
}

# Runs the compiled egs_brachy once, with an input file that does not exist,
# and prints its exit status. A program that works says that the file is
# missing and returns 1. One that cannot start is killed by a signal or is not
# loaded at all (status 126 or more); this happens e.g. on macOS when the
# Fortran and C++ compilers given to configure are different versions of GCC.
# Nothing is written to EGS_HOME.
eb_start_status() {
    local exe rc=0
    exe="$(eb_executable)"
    {
        (
            export_egs_env || true
            cd "$(eb_dest_path)" && exec "$exe" -i eb-setup-start-check
        ) >/dev/null 2>&1 </dev/null
    } 2>/dev/null || rc=$?
    echo "$rc"
}

# "$1 --version", first line; empty when the compiler cannot be run.
_compiler_version_line() {
    [[ -n "$1" ]] || return 0
    "$1" --version 2>/dev/null | sed -n '1p' || true
}

# Printed after a successful update.
note_rebuild_other_codes() {
    echo
    log "egs++ and egs_brachy were rebuilt. Other user codes you built yourself"
    log "(in ${EGS_HOME_RESOLVED:-EGS_HOME}) still use the old libraries: run 'make' in each"
    log "one you use."
    local bin="${HEN_HOUSE%/}/bin/${MY_MACHINE:-}"
    if [[ -n "${MY_MACHINE:-}" ]] && [[ -e "$bin/egs_view" || -e "$bin/egs_view.app" ]]; then
        log "The same goes for egs_view: run 'make' in ${HEN_HOUSE%/}/egs++/view."
    fi
}
