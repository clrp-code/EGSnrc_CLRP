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
# Files that make left in the source folder, because somebody compiled there,
# are not copied (EB_BUILD_PRODUCTS).
# Files are compared by content, and replaced files get the current time, so
# make always rebuilds what changed (a release tarball carries the time of the
# release, which can be older than the user's last build).

EB_SYNC_MANIFEST=".eb-setup-manifest"
# What make leaves in the folder where it runs. A copy of these files would get
# the current time, and make would take old objects for up-to-date ones.
EB_BUILD_PRODUCTS=('*.o' '*.obj' '*.mortlst' 'egsnrc_*.F' 'mortjob.mortran' 'build_flags_*.txt')
EB_SYNC_RSYNC_OPTS=(-rlpgoD --checksum --exclude='eb_tests/**/results/' "${EB_BUILD_PRODUCTS[@]/#/--exclude=}")

# Files shipped by the source tree, relative paths, sorted.
_sync_source_files() {
    local p
    local -a built=()
    for p in "${EB_BUILD_PRODUCTS[@]}"; do built+=('!' -name "$p"); done
    (cd "$1" && find . \( -type f -o -type l \) ! -path './eb_tests/*/results/*' "${built[@]}" | sed 's|^\./||' | LC_ALL=C sort)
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

# What an exit status of 126 or more means, in words.
_start_failure_words() {
    local rc="$1" name
    if (( rc > 128 )); then
        name="$(kill -l $((rc - 128)) 2>/dev/null || true)"
        echo "it was stopped by signal $((rc - 128))${name:+ (SIG${name#SIG})} before it printed anything"
    elif (( rc == 127 )); then
        echo "it could not be loaded (a library it needs was not found)"
    else
        echo "it could not be run (status $rc)"
    fi
}

# A build that succeeds does not show that the program runs: with compilers
# that do not go together, make finishes and egs_brachy stops as soon as it is
# started. So start it once, and say what is wrong instead of reporting a
# working installation. (No executable: a tree whose Makefile builds none, as
# in the tests; a real build that produces none has already failed in make.)
check_egs_brachy_starts() {
    local exe rc
    exe="$(eb_executable)"
    [[ -x "$exe" ]] || return 0
    rc="$(eb_start_status)"
    if (( rc < 126 )); then
        log "egs_brachy starts"
        return 0
    fi

    local f77 cc cxx cxxconf vf vx tree="${REPO_ROOT:-}"
    f77="$(_config_value F77 "$EGS_CONFIG_RESOLVED")"; f77="${f77%% *}"
    cc="$(_config_value CC "$EGS_CONFIG_RESOLVED")"; cc="${cc%% *}"
    cxxconf="${HEN_HOUSE%/}/specs/egspp_${MY_MACHINE}.conf"
    cxx="$(_config_value CXX "$cxxconf")"; cxx="${cxx%% *}"
    vf="$(_compiler_version_line "$f77")"; vx="$(_compiler_version_line "$cxx")"

    # configure has to be run again: let install do so (see _cmd_install_finish)
    if [[ -n "$tree" ]]; then : > "$tree/$EB_INSTALL_MARKER"; fi

    {
        echo
        echo "eb-setup: egs_brachy was compiled, but it does not start:"
        echo "    $exe"
        echo "    $(_start_failure_words "$rc")"
        echo
        echo "  Compilers chosen in configure ($EGS_CONFIG_RESOLVED):"
        echo "    Fortran  ${f77:-?}  ${vf:+— $vf}"
        echo "    C        ${cc:-?}  $(v="$(_compiler_version_line "$cc")"; echo "${v:+— $v}")"
        echo "    C++      ${cxx:-?}  ${vx:+— $vx}"
        echo
        if [[ -n "$vf" && -n "$vx" && "$vf$vx" != *clang* ]] \
            && [[ "$("$f77" -dumpversion 2>/dev/null | cut -d. -f1)" != "$("$cxx" -dumpversion 2>/dev/null | cut -d. -f1)" ]]; then
            echo "  The Fortran and C++ compilers are different versions of GCC. This is"
            echo "  the likely cause: a program built with both can load two copies of the"
            echo "  C++ library, and then stops as soon as it starts."
        else
            echo "  The usual cause is compilers that do not go together (for example"
            echo "  gfortran from one version of GCC and g++ from another), or a compiler"
            echo "  that was updated or removed after egs++ was built."
        fi
        echo "  To fix it, run configure again and give compilers of the same version"
        echo "  at its prompts (for example gfortran-14, gcc-14 and g++-14):"
        echo
        if [[ -n "$tree" ]]; then
            echo "    cd \"$tree\" && ./eb-setup.sh install --install-dir \"$tree\""
        else
            echo "    ./eb-setup.sh install"
        fi
        echo
        echo "  This compiles EGSnrc, egs++ and egs_brachy again from the start. Your"
        echo "  files in ${EGS_HOME_RESOLVED}egs_brachy are not touched."
    } >&2
    die "egs_brachy does not start — this installation cannot be used yet (see above)"
}

# make clean leaves the objects of the parts that have a Makefile of their
# own (eb_iaeaphsp_source). Remove every object file under DEST that did not
# come with egs_brachy, so that nothing of an earlier build is linked.
_remove_built_objects() {
    local dest="$1" f rel
    (( ! DRY_RUN )) || return 0
    while IFS= read -r f; do
        rel="${f#"$dest"/}"
        if [[ -f "$dest/$EB_SYNC_MANIFEST" ]] && grep -Fxq -- "$rel" "$dest/$EB_SYNC_MANIFEST"; then
            continue
        fi
        rm -f "$f"
    done < <(find "$dest" -type f \( -name '*.o' -o -name '*.obj' \) 2>/dev/null)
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
    if (( ${EB_REBUILD_ALL:-0} )); then
        # configure was run again on a tree that was built before, possibly
        # with other compilers: the objects in EGS_HOME are not to be reused
        log "removing the previous build of egs_brachy..."
        run make -C "$(eb_dest_path)" clean >/dev/null \
            || warn "could not remove the previous build (make clean failed) — continuing"
        _remove_built_objects "$(eb_dest_path)"
    fi
    log "compiling egs_brachy..."
    run_make -C "$(eb_dest_path)"
    check_egs_brachy_starts
    # (during install the marker is handled there: sync is its last step)
    if [[ "$EB_CMD" != install ]]; then clear_install_marker; fi
    log "sync complete"
}

ensure_egs_home_bin() {
    [[ -n "$EGS_HOME_RESOLVED" && -n "$MY_MACHINE" ]] || return 0
    mkdir -p "${EGS_HOME_RESOLVED}bin/${MY_MACHINE}"
}
