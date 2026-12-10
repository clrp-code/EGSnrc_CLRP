# shellcheck shell=bash
# Release tarball install/update (no git). See .github/workflows/release-tarball.yml.

# Set when this run downloaded the tarball itself (as opposed to --from-tarball).
TARBALL_DOWNLOADED=0
TARBALL_SHA256=""

# Slim bootstrap tree: eb-setup.sh + scripts only (no HEN_HOUSE).
is_eb_setup_bootstrap_tree() {
    [[ -n "${REPO_ROOT:-}" ]] || return 1
    [[ -f "$REPO_ROOT/eb-setup.sh" ]] || return 1
    [[ -d "$REPO_ROOT/scripts/lib" ]] || return 1
    [[ ! -f "$REPO_ROOT/HEN_HOUSE/specs/unix.spec" ]] || return 1
}

# Same test for a given directory.
is_eb_setup_bootstrap_tree_at() {
    [[ -n "${1:-}" && -f "$1/eb-setup.sh" && -d "$1/scripts/lib" \
        && ! -f "$1/HEN_HOUSE/specs/unix.spec" ]]
}

# End-user release tree: extracted tarball with eb-setup.sh, no .git at repo root.
is_release_install_tree() {
    [[ -n "${REPO_ROOT:-}" ]] || return 1
    [[ -f "$REPO_ROOT/eb-setup.sh" ]] || return 1
    [[ -f "$REPO_ROOT/HEN_HOUSE/specs/unix.spec" ]] || return 1
    # -e, not -d: .git is a file in a git worktree or submodule checkout
    [[ ! -e "$REPO_ROOT/.git" ]] || return 1
}

# Where bootstrap install placed (or will place) the full release tree.
resolve_install_root() {
    local f ir default
    default="$(eb_default_install_dir)"
    f="${EB_ROOT}/.eb-setup/install-root"
    if [[ -f "$f" ]]; then
        ir="$(expand_user_path "$(head -1 "$f")")"
        [[ -d "$ir/HEN_HOUSE" ]] && { echo "$ir"; return 0; }
    fi
    if [[ -d "$default/HEN_HOUSE" ]]; then
        echo "$default"
        return 0
    fi
    return 1
}

write_install_root() {
    local root="$1"
    mkdir -p "${EB_ROOT}/.eb-setup"
    printf '%s\n' "$(expand_user_path "$root")" > "${EB_ROOT}/.eb-setup/install-root"
}

# Is there anything at the install destination? Install only ever writes into
# a directory that is new or empty: whatever else is there may be the user's.
install_dest_taken() {
    local dest="$1"
    [[ -e "$dest" || -L "$dest" ]] || return 1
    [[ -d "$dest" ]] || return 0
    [[ -n "$(ls -A "$dest" 2>/dev/null)" ]]
}

# Downloads are kept with the tree this script lives in, never in another one.
_tarball_cache_root() {
    echo "${EB_ROOT:-$(eb_setup_root)}"
}

# Present from the start of a tarball update until its builds have succeeded.
_update_incomplete_marker() { echo "${REPO_ROOT:?}/.eb-setup/update-incomplete"; }

_read_installed_release_version() {
    local spec="${HEN_HOUSE%/}/specs/release.mk"
    [[ -f "$spec" ]] || return 0
    grep -E '^EGS_RELEASE[[:space:]]*=' "$spec" 2>/dev/null | head -1 \
        | sed -E 's/^EGS_RELEASE[[:space:]]*=[[:space:]]*-DEGS_RELEASE="\\"([^"\\]+)\\""/\1/' || true
}

# Pick end-user tarball asset URL from GitHub releases JSON (read stdin).
_tarball_pick_asset_url() {
    local repo="$1" tag="${2:-}" json
    json="$(cat)"
    need_cmd python3
    JSON_PAYLOAD="$json" python3 - "$repo" "$tag" <<'PY'
import json, os, re, sys

repo = sys.argv[1]
tag = sys.argv[2] if len(sys.argv) > 2 and sys.argv[2] else ""
data = json.loads(os.environ["JSON_PAYLOAD"])
pattern = re.compile(r"^EGSnrc_CLRP-egs_brachy-(.+)\.tar\.gz$")

def asset_url(release):
    for asset in release.get("assets") or []:
        name = asset.get("name") or ""
        if "-src" in name:
            continue
        m = pattern.match(name)
        if m:
            digest = asset.get("digest") or ""
            sha = digest[len("sha256:"):] if digest.startswith("sha256:") else ""
            return asset.get("browser_download_url") or "", m.group(1), sha
    return "", "", ""

if tag:
    want = tag if tag.startswith("egs_brachy-") else f"egs_brachy-{tag}"
    for rel in data if isinstance(data, list) else [data]:
        if rel.get("draft"):
            continue
        if rel.get("tag_name") == want:
            url, ver, sha = asset_url(rel)
            if url:
                print(url)
                print(ver)
                print(sha)
                sys.exit(0)
    sys.exit(1)

for rel in data if isinstance(data, list) else []:
    if rel.get("draft"):
        continue
    url, ver, sha = asset_url(rel)
    if url:
        print(url)
        print(ver)
        print(sha)
        sys.exit(0)
sys.exit(1)
PY
}

tarball_fetch_release_info() {
    local repo="${EB_RELEASE_REPO:-clrp-code/EGSnrc_CLRP}"
    local tag="${EB_RELEASE_TAG:-}"
    need_cmd curl
    local api_out pick_out url version
    if [[ -n "$tag" ]]; then
        local want="$tag"
        [[ "$want" == egs_brachy-* ]] || want="egs_brachy-$want"
        api_out="$(curl -fsSL "https://api.github.com/repos/${repo}/releases/tags/${want}")" \
            || die "GitHub release not found: ${want} (set EB_RELEASE_TAG or use --from-tarball)"
    else
        api_out="$(curl -fsSL "https://api.github.com/repos/${repo}/releases?per_page=30")" \
            || die "could not fetch GitHub releases for ${repo} (network? use --from-tarball PATH)"
    fi
    pick_out="$(printf '%s' "$api_out" | _tarball_pick_asset_url "$repo" "$tag")" \
        || die "no end-user tarball asset on GitHub release (expected EGSnrc_CLRP-egs_brachy-*.tar.gz)"
    # three lines: URL, version, SHA-256 (empty when GitHub does not report one)
    printf '%s\n' "$pick_out"
}

# SHA-256 of a file; empty when no tool for it is installed.
_sha256_of() {
    if command -v sha256sum >/dev/null 2>&1; then sha256sum "$1" | awk '{print $1}'
    elif command -v shasum >/dev/null 2>&1; then shasum -a 256 "$1" | awk '{print $1}'
    fi
}

# Is this file a complete download? Checked against the SHA-256 GitHub reports
# for the release asset when there is one, else that it is a readable archive.
_tarball_file_ok() {
    local file="$1" want="${2:-}" got=""
    [[ -s "$file" ]] || return 1
    if [[ -n "$want" ]]; then
        got="$(_sha256_of "$file")"
        if [[ -n "$got" ]]; then [[ "$got" == "$want" ]]; return; fi
    fi
    gzip -t "$file" 2>/dev/null
}

# Download latest (or EB_RELEASE_TAG / EB_RELEASE_URL) end-user tarball. Returns 1 if already current.
tarball_download_release() {
    local url version dest cache_dir fname installed info sha=""
    local -a curl_opts=(-fsSL)
    if [[ -n "${EB_RELEASE_URL:-}" ]]; then
        url="$EB_RELEASE_URL"
        version="$(basename "$url" .tar.gz | sed 's/^EGSnrc_CLRP-egs_brachy-//')"
    else
        # the function has already said what went wrong; "exit" because this
        # runs where "set -e" is off (callers test the return status)
        info="$(tarball_fetch_release_info)" || exit 1
        url="$(sed -n '1p' <<<"$info")"
        version="$(sed -n '2p' <<<"$info")"
        sha="$(sed -n '3p' <<<"$info")"
    fi
    [[ -n "$url" && -n "$version" ]] || die "could not work out which release to download"
    installed="$(_read_installed_release_version)"
    # same release, unless an earlier update to it stopped before its builds
    if [[ -n "$installed" && "$installed" == "$version" \
        && ! -f "${REPO_ROOT:-.}/.eb-setup/update-incomplete" ]]; then
        log "already at release $version (HEN_HOUSE/specs/release.mk)"
        return 1
    fi
    cache_dir="$(_tarball_cache_root)/.eb-setup/cache"
    fname="EGSnrc_CLRP-egs_brachy-${version}.tar.gz"
    dest="$cache_dir/$fname"
    TARBALL_PATH="$dest"
    TARBALL_SHA256="$sha"
    FROM_TARBALL=1
    if (( DRY_RUN )); then
        log "downloading release ${version}..."
        printf 'eb-setup: [dry-run] curl -fL -o %q %q\n' "$dest" "$url"
        return 0
    fi
    mkdir -p "$cache_dir"
    TARBALL_DOWNLOADED=1
    # left over from a run that stopped after the download: use it if complete
    if _tarball_file_ok "$dest" "$sha"; then
        log "using release ${version} downloaded earlier ($dest)"
        return 0
    fi
    log "downloading release ${version}..."
    # show progress when someone is watching
    if [[ -t 2 ]]; then curl_opts=(-fL --progress-bar); fi
    rm -f "$dest" "$dest.part"
    curl "${curl_opts[@]}" -o "$dest.part" "$url" \
        || { rm -f "$dest.part"; die "download failed: $url (network? use --from-tarball PATH)"; }
    if ! _tarball_file_ok "$dest.part" "$sha"; then
        rm -f "$dest.part"
        if [[ -n "$sha" ]]; then
            die "downloaded file does not match the SHA-256 published for release ${version} — try again"
        fi
        die "downloaded file is not a readable .tar.gz archive: $url"
    fi
    mv "$dest.part" "$dest"
    if [[ -n "$sha" && -n "$(_sha256_of "$dest")" ]]; then
        log "saved $dest (SHA-256 verified)"
    else
        log "saved $dest"
    fi
}

# Once an install or update has succeeded, the downloaded tarballs are of no
# further use. Never touches a file given with --from-tarball.
tarball_prune_downloads() {
    (( TARBALL_DOWNLOADED )) && (( ! DRY_RUN )) || return 0
    local cache_dir
    cache_dir="$(dirname "$TARBALL_PATH")"
    [[ "$cache_dir" == */.eb-setup/cache ]] || return 0
    rm -f "$cache_dir"/EGSnrc_CLRP-egs_brachy-*.tar.gz "$cache_dir"/EGSnrc_CLRP-egs_brachy-*.tar.gz.part
    rmdir "$cache_dir" 2>/dev/null || true
    rmdir "$(dirname "$cache_dir")" 2>/dev/null || true     # .eb-setup, when empty
    TARBALL_DOWNLOADED=0
}

tarball_require_path() {
    [[ -n "$TARBALL_PATH" ]] || die "--from-tarball PATH is required (path to release .tar.gz)"
    TARBALL_PATH="$(expand_user_path "$TARBALL_PATH")"
    [[ -f "$TARBALL_PATH" ]] || (( DRY_RUN )) || die "tarball not found: $TARBALL_PATH"
    case "$TARBALL_PATH" in
        *.tar.gz|*.tgz) ;;
        *) die "tarball must be .tar.gz or .tgz: $TARBALL_PATH" ;;
    esac
}

# Find top-level extract dir containing HEN_HOUSE/eb-setup.sh.
tarball_find_payload_root() {
    local extract_dir="$1" d
    if [[ -f "$extract_dir/HEN_HOUSE/specs/unix.spec" && -f "$extract_dir/eb-setup.sh" ]]; then
        echo "$extract_dir"
        return 0
    fi
    for d in "$extract_dir"/*; do
        [[ -d "$d" ]] || continue
        if [[ -f "$d/HEN_HOUSE/specs/unix.spec" && -f "$d/eb-setup.sh" ]]; then
            echo "$d"
            return 0
        fi
    done
    return 1
}

tarball_extract_to_temp() {
    local archive="$1" tmp
    need_cmd tar
    TARBALL_PAYLOAD_ROOT=""
    log "extracting $(basename "$archive")..."
    if (( DRY_RUN )); then
        # nothing is created in a dry run, not even the temporary directory
        tmp="${TMPDIR:-/tmp}/eb-setup-tarball.XXXXXX"
        printf 'eb-setup: [dry-run] tar -xzf %q -C %q\n' "$archive" "$tmp"
        TARBALL_PAYLOAD_ROOT="$tmp/${EB_INSTALL_TREE_NAME:-EGSnrc_CLRP}"
        return 0
    fi
    tmp="$(mktemp -d "${TMPDIR:-/tmp}/eb-setup-tarball.XXXXXX")"
    TARBALL_TMPDIR="$tmp"
    run tar -xzf "$archive" -C "$tmp"
    TARBALL_PAYLOAD_ROOT="$(tarball_find_payload_root "$tmp")" \
        || die "tarball does not look like an EGSnrc_CLRP release (missing HEN_HOUSE/specs/unix.spec)"
}

tarball_cleanup_temp() {
    [[ -n "${TARBALL_TMPDIR:-}" && -d "$TARBALL_TMPDIR" ]] || return 0
    if (( DRY_RUN )); then return 0; fi
    rm -rf "$TARBALL_TMPDIR"
    TARBALL_TMPDIR=""
}

# The files a release unpacks, one path per line. The list is shipped in the
# tarball and kept in the install tree, so that an update can tell which files
# the new release no longer has.
EB_RELEASE_FILES=".eb-setup-release-files"

# Files in an unpacked release, relative paths, sorted.
_release_file_list() {
    (cd "$1" && find . \( -type f -o -type l \) | sed 's|^\./||' | LC_ALL=C sort)
}

# Filter: drop the paths an update must never remove, whatever the list says.
# These are the paths tarball_apply_to_repo does not write either (the user's
# files, configs and builds), and anything that points outside the tree.
_release_removable() {
    grep -Ev -e '^/' -e '(^|/)\.\.(/|$)' \
        -e '^egs_home/' -e '^eb-env\.sh$' -e '^\.eb-setup/' -e '^\.eb-setup-release-files$' \
        -e '^HEN_HOUSE/(lib|bin|log)/' -e '^HEN_HOUSE/egs\+\+/dso/' \
        -e '^HEN_HOUSE/specs/[^/]*\.conf$' || true
}

# Record which files this release put into the install tree.
tarball_record_release_files() {
    _release_file_list "${TARBALL_PAYLOAD_ROOT:?}" > "${REPO_ROOT:?}/$EB_RELEASE_FILES"
}

# Files of the installed release that the new one no longer ships would stay
# in HEN_HOUSE (and sync would go on copying them to EGS_HOME). Move them to a
# backup directory in the tree. This runs before the new release is merged in:
# where a directory of the old release is a file in the new one, the merge
# cannot replace it until it is empty.
# An install made before this list existed has nothing to compare with: its
# files stay, and the list is written after the merge, for the next update.
tarball_remove_dropped_files() {
    local src="${TARBALL_PAYLOAD_ROOT:?}" dst="${REPO_ROOT:?}" old bak f n=0
    if (( DRY_RUN )); then return 0; fi
    old="$dst/$EB_RELEASE_FILES"
    if [[ -f "$old" ]]; then
        bak="$dst/.eb-setup/removed-$(date +%Y%m%d-%H%M%S)"
        while IFS= read -r f; do
            [[ -n "$f" ]] || continue
            [[ -f "$dst/$f" || -L "$dst/$f" ]] || continue
            mkdir -p "$bak/$(dirname "$f")"
            mv "$dst/$f" "$bak/$f"
            # and the directories this leaves empty
            (cd "$dst" && rmdir -p "$(dirname "$f")" 2>/dev/null) || true
            n=$((n + 1))
        done < <(LC_ALL=C comm -23 <(LC_ALL=C sort "$old") <(_release_file_list "$src") | _release_removable)
        if (( n > 0 )); then
            log "$n file(s) that this release no longer ships were moved to $bak"
        fi
    fi
}

# Merge the release tree into an existing install, keeping what configure and
# the builds made. Files are compared by content and replaced files get the
# current time, so make rebuilds what changed: the files in a tarball carry the
# time of the release, which can be older than the user's last build.
tarball_apply_to_repo() {
    local src="${TARBALL_PAYLOAD_ROOT:?}/" dst="${REPO_ROOT:?}/"
    local -a opts=(-rlpgoD --checksum)
    log "merging release into $REPO_ROOT..."
    if (( DRY_RUN )); then
        log "[dry-run] would merge $(basename "${TARBALL_PATH:-the tarball}") into $REPO_ROOT (keeping egs_home/, builds and configs)"
        return 0
    fi
    # Config files (*.conf) in specs/ are the user's, written by configure:
    # never replace one. Everything else in specs/ is updated like any source.
    rsync "${opts[@]}" \
        --exclude='egs_home/' \
        --exclude='eb-env.sh' \
        --exclude='.eb-setup/' \
        --exclude="$EB_RELEASE_FILES" \
        --exclude='HEN_HOUSE/lib/' \
        --exclude='HEN_HOUSE/bin/' \
        --exclude='HEN_HOUSE/log/' \
        --exclude='HEN_HOUSE/egs++/dso/' \
        --exclude='HEN_HOUSE/specs/*.conf' \
        "$src" "$dst"
    if [[ -d "${src}HEN_HOUSE/specs" ]]; then
        rsync "${opts[@]}" --ignore-existing --include='*.conf' --exclude='*' \
            "${src}HEN_HOUSE/specs/" "${dst}HEN_HOUSE/specs/"
    fi
}

tarball_extract_install_dir() {
    local archive="$1" dest="$2"
    dest="$(expand_user_path "$dest")"
    tarball_extract_to_temp "$archive"
    if (( DRY_RUN )); then
        printf 'eb-setup: [dry-run] rsync release to %q\n' "$dest"
        return 0
    fi
    mkdir -p "$dest"
    # marks a tree this installer is setting up, so that a later install can
    # tell an interrupted one from a directory that holds something else
    : > "$dest/$EB_INSTALL_MARKER"
    run rsync -a "${TARBALL_PAYLOAD_ROOT}/" "$dest/"
    REPO_ROOT="$dest"
    tarball_record_release_files
    # (the marker stays until configure has succeeded: see _cmd_install_finish)
    # the tree is in place: the extracted copy is not needed any more
    tarball_cleanup_temp
    HEN_HOUSE="${dest%/}/HEN_HOUSE"
    EB_SUBMODULE="${HEN_HOUSE}/user_codes/egs_brachy"
}

cmd_update_from_tarball() {
    tarball_require_path
    [[ -n "$EGS_CONFIG_RESOLVED" && -f "$EGS_CONFIG_RESOLVED" ]] \
        || die "this tree is not configured yet — run: eb-setup.sh install"
    [[ -n "$HEN_HOUSE" && -d "$HEN_HOUSE" ]] || die "HEN_HOUSE not found"
    if [[ -e "$REPO_ROOT/.git" ]]; then
        die "git checkout detected — use: eb-setup.sh update (without --from-tarball)"
    fi
    if (( STASH || STRICT )); then
        warn "--stash/--strict apply to git updates only; ignored for --from-tarball"
    fi
    tarball_extract_to_temp "$TARBALL_PATH"
    if (( ! DRY_RUN )); then
        mkdir -p "$(dirname "$(_update_incomplete_marker)")"
        : > "$(_update_incomplete_marker)"
    fi
    tarball_remove_dropped_files
    if (( ! DRY_RUN )); then
        _release_file_list "$TARBALL_PAYLOAD_ROOT" | _release_removable \
            | stop_if_directory_in_the_way "$REPO_ROOT" "eb-setup.sh update"
    fi
    tarball_apply_to_repo
    if (( DRY_RUN )); then
        log "dry-run complete (skipped egs++ rebuild and sync)"
        return 0
    fi
    tarball_record_release_files
    if [[ -f "${TARBALL_PAYLOAD_ROOT}/HEN_HOUSE/specs/release.mk" ]]; then
        mkdir -p "${HEN_HOUSE%/}/specs"
        run cp "${TARBALL_PAYLOAD_ROOT}/HEN_HOUSE/specs/release.mk" \
            "${HEN_HOUSE%/}/specs/release.mk"
        log "updated HEN_HOUSE/specs/release.mk from release tarball"
    fi
    tarball_cleanup_temp
    ensure_config_egspp_lib
    # build with this tree's config, whatever the calling shell has set
    export_egs_env
    log "rebuilding egs++..."
    run make -C "$HEN_HOUSE/egs++"
    sync_egs_brachy_from_henhouse
    ensure_egs_home_bin
    log "compiling egs_brachy..."
    run make -C "$(eb_dest_path)"
    rm -f "$(_update_incomplete_marker)"
    rmdir "$(dirname "$(_update_incomplete_marker)")" 2>/dev/null || true
    tarball_prune_downloads
    clear_install_marker
    log "tarball update complete"
    note_rebuild_other_codes
    emit_shell_setup
}
