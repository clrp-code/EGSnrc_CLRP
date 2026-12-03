# shellcheck shell=bash
# Shared helpers for eb-setup.sh

EB_SETUP_VERSION="2026-06-23-alpha.3"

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

EB_ROOT=""
REPO_ROOT=""
HEN_HOUSE=""
EGS_CONFIG_RESOLVED=""
EGS_HOME_RESOLVED=""
MY_MACHINE=""
EB_SUBMODULE=""

# Mortran embeds HEN_HOUSE/EGS_CONFIG paths in machine.macros (%C80). Long clone
# paths make pegs4 fail with "FATAL STRING OR STATEMENT TOO LONG" (configure.log).
EB_MAX_REPO_ROOT_LEN=42

log()  { printf 'eb-setup: %s\n' "$*"; }
warn() { printf 'eb-setup: warning: %s\n' "$*" >&2; }
die()  { printf 'eb-setup: error: %s\n' "$*" >&2; exit "${2:-1}"; }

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

eb_setup_root() {
    local src="${BASH_SOURCE[1]:-${BASH_SOURCE[0]}}"
    while [[ -L "$src" ]]; do src="$(readlink "$src")"; done
    cd "$(dirname "$src")/../.." && pwd
}

parse_args() {
    EB_CMD="${1:-check}"
    shift || true
    if [[ "$EB_CMD" == "-h" || "$EB_CMD" == "--help" || "$EB_CMD" == "help" ]]; then
        EB_CMD="help"
        return 0
    fi
    while [[ $# -gt 0 ]]; do
        case "$1" in
            --from-tarball)
                [[ -n "${2:-}" && "$2" != -* ]] || die "--from-tarball requires PATH to release .tar.gz"
                FROM_TARBALL=1
                TARBALL_PATH="$2"
                shift 2
                ;;
            --install-dir)    INSTALL_DIR="${2:?}"; shift 2 ;;
            --git)            INSTALL_GIT=1; shift ;;
            --egs-home)       EGS_HOME_OVERRIDE="${2:?}"; shift 2 ;;
            --non-interactive) NON_INTERACTIVE=1; shift ;;
            --yes)            EB_YES=1; shift ;;
            --dry-run)        DRY_RUN=1; shift ;;
            --strict)         STRICT=1; shift ;;
            --stash)          STASH=1; shift ;;
            -h|--help)        EB_CMD="help"; shift ;;
            *) die "unknown option: $1" ;;
        esac
    done
    if (( STRICT && STASH )); then die "--strict and --stash are mutually exclusive"; fi
}

usage() {
    cat <<EOF
eb-setup ${EB_SETUP_VERSION} — install, update, sync, and diagnose egs_brachy

Usage:  eb-setup.sh <command> [options]

Commands:
  check     Report EGS_CONFIG, EGS_HOME, install scenario, and suggested next step
  install   Fetch or unpack release sources, run configure (if needed), sync to EGS_HOME
  update    Pull latest release (git tree) or download and merge release tarball (no-git)
  sync      Copy egs_brachy from HEN_HOUSE to EGS_HOME and rebuild
  env       Print shell exports and write eb-env.sh (source this file in new terminals)
  help      Show this message

Options (global):
  --install-dir PATH   Install tree (default: ~/EGSnrc_CLRP)
  --egs-home PATH      Suggested EGS_HOME for configure (default: ./egs_home under install tree)
  --from-tarball PATH  Use a local EGSnrc_CLRP-egs_brachy-VERSION.tar.gz (install or update)
  --git                Clone EGSnrc_CLRP from GitHub instead of downloading a release tarball
  --non-interactive    Run configure.expect where applicable
  --yes                Auto-confirm sync overwrites (and git update policy when applicable)
  --dry-run            Print planned commands without changing anything
  --strict             Abort git update if the repo tree has uncommitted changes
  --stash              Stash uncommitted changes before git update, restore after

install
  From bootstrap tarball (eb-setup.sh only): download latest release → ~/EGSnrc_CLRP
  From full release tree (EGSnrc_CLRP/): configure + sync in place (or relocate to ~/EGSnrc_CLRP)
  --from-tarball PATH  Offline install from a downloaded .tar.gz
  --git                Developer install: git clone to --install-dir

update
  Release tree (no git): download latest GitHub release and merge into install tree
  Git checkout: git pull EGSnrc_CLRP + egs_brachy submodule, rebuild
  --from-tarball PATH  Offline update from a downloaded .tar.gz (recommended when offline)

Offline or pinned release (choose one):
  ./eb-setup.sh install --from-tarball /path/to/EGSnrc_CLRP-egs_brachy-VERSION.tar.gz
      Use a tarball you already downloaded (simplest when offline)
  EB_RELEASE_TAG=2026-06-23-alpha.1 ./eb-setup.sh install
      Prefix on the same line — sets a variable for this command only, then eb-setup
      fetches that GitHub release over the network (tag: egs_brachy-2026-06-23-alpha.1)
  EB_RELEASE_URL=file:///path/to/EGSnrc_CLRP-egs_brachy-VERSION.tar.gz ./eb-setup.sh install
      Same one-line prefix; download from a file:// or https:// URL instead of GitHub API

Typical end-user flow:
  tar -xzf EGSnrc_CLRP-eb-setup-VERSION.tar.gz && cd EGSnrc_CLRP-eb-setup-VERSION
  ./eb-setup.sh install --egs-home ~/scratch/egs_home/
  cd ~/EGSnrc_CLRP && source ./eb-env.sh
  ./eb-setup.sh update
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
    expand_user_path "${INSTALL_DIR:-$(eb_default_install_dir)}"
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

# Read EGS_HOME recorded by configure/finalize (authoritative after install configure).
_egs_home_from_configure_logs() {
    local eh="" log log_dir="${HEN_HOUSE%/}/log"
    [[ -d "$log_dir" ]] || return 0
    for log in "$log_dir"/configure-*-"${USER}.log" "$log_dir"/configure-*.log; do
        [[ -f "$log" ]] || continue
        eh=$(grep -E '^EGS_HOME:[[:space:]]+' "$log" | head -1 \
            | sed -E 's/^EGS_HOME:[[:space:]]+//;s/[[:space:]]+$//' || true)
        [[ -n "$eh" ]] && break
        eh=$(grep -E 'EGS_HOME[[:space:]]*=' "$log" | tail -1 \
            | sed -E 's/.*EGS_HOME[[:space:]]*=[[:space:]]*//;s/[[:space:]]+$//' || true)
        [[ -n "$eh" ]] && break
    done
    # always return 0: callers assign the output under "set -e", and a
    # non-zero status would end the script without a message
    if [[ -n "$eh" ]]; then expand_user_path "$eh"; fi
    return 0
}

resolve_paths() {
    EB_ROOT="$(eb_setup_root)"
    REPO_ROOT="$EB_ROOT"
    if [[ -n "${EGS_CONFIG:-}" && -f "${EGS_CONFIG}" ]]; then
        EGS_CONFIG_RESOLVED="$EGS_CONFIG"
        local hh="$(_config_value HEN_HOUSE "$EGS_CONFIG")"
        hh="${hh%/}"
        if [[ -n "$hh" && -d "$hh" ]]; then
            HEN_HOUSE="$hh"
            REPO_ROOT="$(cd "$HEN_HOUSE/.." && pwd)"
        fi
        MY_MACHINE="$(_config_value my_machine "$EGS_CONFIG")"
    elif [[ -d "$EB_ROOT/HEN_HOUSE" ]]; then
        HEN_HOUSE="$EB_ROOT/HEN_HOUSE"
    elif is_eb_setup_bootstrap_tree; then
        local ir=""
        ir="$(resolve_install_root 2>/dev/null || true)"
        if [[ -n "$ir" && -d "$ir/HEN_HOUSE" ]]; then
            REPO_ROOT="$ir"
            HEN_HOUSE="${ir%/}/HEN_HOUSE"
        fi
    fi
    if [[ -n "$HEN_HOUSE" ]]; then EB_SUBMODULE="$HEN_HOUSE/user_codes/egs_brachy"; fi
    # After configure, finalize's log wins over --egs-home (user may have accepted a different path).
    local eh=""
    if [[ -n "$HEN_HOUSE" ]]; then
        eh="$(_egs_home_from_configure_logs)"
    fi
    if [[ -n "$eh" ]]; then
        EGS_HOME_RESOLVED="$eh"
    elif [[ -n "$EGS_HOME_OVERRIDE" ]]; then
        EGS_HOME_RESOLVED="$(expand_user_path "$EGS_HOME_OVERRIDE")"
    elif [[ -n "${EGS_HOME:-}" ]]; then
        EGS_HOME_RESOLVED="$(expand_user_path "$EGS_HOME")"
    elif [[ -f "$HOME/.egsnrcrc" ]]; then
        EGS_HOME_RESOLVED="$(expand_user_path "$(grep 'EGS_HOME' "$HOME/.egsnrcrc" | head -1 | sed -E 's/.*EGS_HOME[^=]*=[[:space:]]*//; s/[[:space:]]*$//')")"
    elif [[ -d "${REPO_ROOT}/egs_home" ]]; then
        EGS_HOME_RESOLVED="${REPO_ROOT}/egs_home/"
    fi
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
    snippet="${REPO_ROOT:-.}/eb-env.sh"
    resolve_paths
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

    if [[ -n "$REPO_ROOT" ]] && git -C "$REPO_ROOT" rev-parse --is-inside-work-tree >/dev/null 2>&1; then
        have_git=1
        clrp="$(git -C "$REPO_ROOT" rev-parse --short=7 HEAD)"
        rel="$(git -C "$REPO_ROOT" describe --tags --abbrev=0 2>/dev/null \
            | sed -e 's/^v//' -e 's/^egs_brachy-//' || true)"
    fi
    if [[ -n "${EB_SUBMODULE:-}" ]] && git -C "$EB_SUBMODULE" rev-parse --is-inside-work-tree >/dev/null 2>&1; then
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
    local spec_dir="${HEN_HOUSE%/}/specs" f m newest="" newest_m=0
    for f in "$spec_dir"/*.conf; do
        [[ -f "$f" ]] || continue
        grep -q '^my_machine[[:space:]]*=' "$f" || continue
        # GNU form first: on Linux "stat -f" reports the file system instead
        # of failing cleanly, and its output would end up in $m.
        m=$(stat -c %Y "$f" 2>/dev/null || stat -f %m "$f" 2>/dev/null || true)
        [[ "$m" =~ ^[0-9]+$ ]] || m=0
        if [[ -z "$newest" ]] || (( m > newest_m )); then newest_m=$m; newest=$f; fi
    done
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
