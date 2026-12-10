# shellcheck shell=bash
# Copy egs_brachy from HEN_HOUSE to EGS_HOME.
#
# EGS_HOME/egs_brachy is also where users keep their input and output files, so
# sync only ever touches files that come with egs_brachy:
#   - a file whose content changed is replaced, and the old one is kept in a
#     backup directory next to egs_brachy (EGS_HOME/egs_brachy.pre-sync-DATE-TIME);
#   - a file that an earlier sync installed and that the release no longer ships
#     is moved to the same backup directory (the list of installed files is kept
#     in .eb-setup-manifest);
#   - anything else is left alone.
# Files are compared by content, and replaced files get the current time, so
# make always rebuilds what changed (a release tarball carries the time of the
# release, which can be older than the user's last build).

EB_SYNC_MANIFEST=".eb-setup-manifest"
EB_SYNC_RSYNC_OPTS=(-rlpgoD --checksum --exclude='eb_tests/**/results/')

# Files shipped by the source tree, relative paths, sorted.
_sync_source_files() {
    (cd "$1" && find . \( -type f -o -type l \) ! -path './eb_tests/*/results/*' | sed 's|^\./||' | LC_ALL=C sort)
}

# Files a previous sync installed that the source no longer has and that are
# still in EGS_HOME.
_sync_stale_files() {
    local src="$1" dst="$2" f
    [[ -f "$dst/$EB_SYNC_MANIFEST" ]] || return 0
    LC_ALL=C comm -23 <(LC_ALL=C sort "$dst/$EB_SYNC_MANIFEST") <(_sync_source_files "$src") \
        | while IFS= read -r f; do
            if [[ -n "$f" ]] && [[ -f "$dst/$f" || -L "$dst/$f" ]]; then echo "$f"; fi
        done
}

# Existing files in EGS_HOME that sync would replace (content differs).
_sync_changed_files() {
    rsync -n -i "${EB_SYNC_RSYNC_OPTS[@]}" "$1/" "$2/" 2>/dev/null \
        | grep -E '^>f' | grep -Ev '^>f\+' | sed -E 's/^[^[:space:]]+[[:space:]]+//' || true
}

confirm_overwrites() {
    local src dst changed stale n=0 m=0 ans
    src="$(eb_source_path)"; dst="$(eb_dest_path)"
    [[ -d "$dst" ]] || return 0
    changed="$(_sync_changed_files "$src" "$dst")"
    stale="$(_sync_stale_files "$src" "$dst")"
    [[ -n "$changed" || -n "$stale" ]] || return 0
    if [[ -n "$changed" ]]; then n=$(echo "$changed" | wc -l | tr -d ' '); fi
    if [[ -n "$stale" ]]; then m=$(echo "$stale" | wc -l | tr -d ' '); fi
    echo "In $dst:"
    if (( n > 0 )); then
        echo "  $n file(s) will be replaced by the new version (showing up to 30):"
        # sed reads all of its input; "head" stops early, and the writer then
        # dies of SIGPIPE on a long list (which "set -o pipefail" makes fatal)
        echo "$changed" | sed -n '1,30s/^/    /p'
    fi
    if (( m > 0 )); then
        echo "  $m file(s) are no longer part of egs_brachy and will be removed (showing up to 30):"
        echo "$stale" | sed -n '1,30s/^/    /p'
    fi
    echo "  The current copies are kept in a backup directory. Your own files are not touched."
    if (( EB_YES )); then return 0; fi
    if [[ ! -t 0 ]]; then
        die "sync needs a confirmation and there is no terminal to ask on — re-run with --yes"
    fi
    read -r -p "Proceed with sync? [y/N] " ans || ans=""
    if [[ "$ans" != [yY] && "$ans" != [yY][eE][sS] ]]; then
        die "sync cancelled — EGS_HOME/egs_brachy is unchanged; run './eb-setup.sh sync' to finish"
    fi
}

sync_egs_brachy_from_henhouse() {
    local src dst bak f stale
    [[ -n "$HEN_HOUSE" ]] || die "no EGSnrc_CLRP tree found — run: eb-setup.sh install"
    [[ -n "$EGS_HOME_RESOLVED" ]] \
        || die "could not determine EGS_HOME for this tree — run: source eb-env.sh, or use --egs-home PATH"
    src="$(eb_source_path)"; dst="$(eb_dest_path)"
    [[ -d "$src" ]] || die "source not found: $src"
    if (( DRY_RUN )); then
        run rsync -n -i "${EB_SYNC_RSYNC_OPTS[@]}" "$src/" "$dst/"
        return 0
    fi
    confirm_overwrites
    mkdir -p "$dst"
    bak="${dst%/}.pre-sync-$(date +%Y%m%d-%H%M%S)"
    stale="$(_sync_stale_files "$src" "$dst")"
    log "syncing egs_brachy to EGS_HOME..."
    # stale files first: where a directory of the old version is a file in the
    # new one, the copy cannot replace it until it is empty
    if [[ -n "$stale" ]]; then
        while IFS= read -r f; do
            [[ -n "$f" ]] || continue
            [[ -f "$dst/$f" || -L "$dst/$f" ]] || continue
            mkdir -p "$bak/$(dirname "$f")"
            mv "$dst/$f" "$bak/$f"
            (cd "$dst" && rmdir -p "$(dirname "$f")" 2>/dev/null) || true
        done <<<"$stale"
    fi
    _sync_source_files "$src" | stop_if_directory_in_the_way "$dst" "eb-setup.sh sync"
    rsync "${EB_SYNC_RSYNC_OPTS[@]}" --backup --backup-dir="$bak" "$src/" "$dst/"
    _sync_source_files "$src" > "$dst/$EB_SYNC_MANIFEST"
    rmdir "$bak" 2>/dev/null || true      # nothing was replaced
    if [[ -d "$bak" ]]; then
        log "previous copies of replaced and removed files are in $bak"
    fi
    write_release_mk
}

cmd_sync() {
    resolve_paths; preflight_tools
    sync_egs_brachy_from_henhouse
    if (( DRY_RUN )); then
        log "dry-run complete (skipped make)"
        return 0
    fi
    ensure_egs_home_bin
    export_egs_env
    log "compiling egs_brachy..."
    run make -C "$(eb_dest_path)"
    # (during install the marker is handled there: sync is its last step)
    if [[ "$EB_CMD" != install ]]; then clear_install_marker; fi
    log "sync complete"
}

ensure_egs_home_bin() {
    [[ -n "$EGS_HOME_RESOLVED" && -n "$MY_MACHINE" ]] || return 0
    mkdir -p "${EGS_HOME_RESOLVED}bin/${MY_MACHINE}"
}
