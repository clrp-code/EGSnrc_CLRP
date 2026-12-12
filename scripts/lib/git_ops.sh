# shellcheck shell=bash
# where this file and configure-defaults.exp are
EB_LIB_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
run_egsnrc_configure() {
    local cfg_dir="${HEN_HOUSE%/}/scripts"
    # --non-interactive: expect answers configure's questions (see the script)
    local answers="$EB_LIB_DIR/configure-defaults.exp"
    # configure sets my_dir=$(pwd)/$(dirname $0). Must invoke as ./configure
    # from scripts/ in this shell — bash -c 'exec ./configure' leaves $0 absolute on macOS.
    if (( DRY_RUN )); then
        if (( NON_INTERACTIVE )); then
            printf 'eb-setup: [dry-run] (cd %q && unset HEN_HOUSE EGS_HOME EGS_CONFIG && expect %q)\n' \
                "$cfg_dir" "$answers"
        else
            printf 'eb-setup: [dry-run] (cd %q && unset HEN_HOUSE EGS_HOME EGS_CONFIG && ./configure)\n' \
                "$cfg_dir"
        fi
        return 0
    fi
    [[ -f "$cfg_dir/configure" ]] || die "not found: $cfg_dir/configure"
    if (( NON_INTERACTIVE )); then
        [[ -f "$answers" ]] || die "not found: $answers"
    fi
    local cfg_status=0
    (
        unset HEN_HOUSE EGS_HOME EGS_CONFIG
        # --egs-home becomes finalize's default suggestion (still overridable interactively).
        if [[ -n "$EGS_HOME_OVERRIDE" ]]; then
            export EGS_HOME="$(expand_user_path "$EGS_HOME_OVERRIDE")"
        fi
        cd "$cfg_dir" || exit 1
        if (( NON_INTERACTIVE )); then expect "$answers"; else ./configure; fi
    ) || cfg_status=$?
    (( cfg_status == 0 )) || die "EGSnrc configure failed (see HEN_HOUSE/log/configure*.log)"
}

_git_log_branch() {
    local cur_branch="$(_git_branch "$REPO_ROOT")"
    if [[ "$cur_branch" == "egs_brachy" ]]; then
        log "on egs_brachy branch"
    else
        log "staying on branch $cur_branch (releases are made from egs_brachy)"
    fi
}

# A clone this run has just made: nothing in it is the user's yet.
_git_checkout_and_submodule() {
    _git_log_branch
    log "initializing egs_brachy submodule..."
    run git -C "$REPO_ROOT" submodule update --init --recursive
}

# Point this run at the tree install is creating (before it is configured).
_set_install_target() {
    EB_TARGET_ROOT="${1%/}"
    REPO_ROOT="$EB_TARGET_ROOT"
    HEN_HOUSE="$EB_TARGET_ROOT/HEN_HOUSE"
    EB_SUBMODULE="$HEN_HOUSE/user_codes/egs_brachy"
}

# An install tree that configure has completed for.
_install_dest_configured() {
    [[ -d "$1/HEN_HOUSE/specs" ]] || return 1
    [[ -n "$(_newest_config_in "$1/HEN_HOUSE/specs" "$1/HEN_HOUSE")" ]]
}

# What to do about a destination that already has something in it. Returns when
# install may unpack into it: it does not exist or is empty, or it holds a
# tree that this installer was setting up and that configure did not finish
# (it still has the installer's marker). Nothing else: a release tree without
# the marker may be an install that was moved, or a tree with the user's edits.
_install_check_dest() {
    local dest="$1"
    install_dest_taken "$dest" || return 0
    # the marker first: configure writes its config file before it is done, so
    # an unfinished install can have one
    if [[ ! -e "$dest/.git" && -f "$dest/$EB_INSTALL_MARKER" ]]; then
        log "found an unfinished install in $dest — unpacking again and continuing"
        return 0
    fi
    if _install_dest_configured "$dest"; then
        die "already installed in $dest (use: eb-setup.sh update)"
    fi
    die "$dest is not empty — choose a new or empty --install-dir (to set up a release tree you unpacked yourself, run ./eb-setup.sh install inside it)"
}

_cmd_install_from_tarball_file() {
    local dest
    dest="$(eb_install_dest)"
    _install_check_dest "$dest"
    check_mortran_path_lengths_for "$dest"
    tarball_require_path
    tarball_extract_install_dir "$TARBALL_PATH" "$dest"
    _set_install_target "$dest"
    if is_eb_setup_bootstrap_tree_at "$EB_ROOT" && (( ! DRY_RUN )); then
        write_install_root "$dest"
    fi
}

_cmd_install_bootstrap() {
    local dest bootstrap_root="$EB_ROOT"
    dest="$(eb_install_dest)"
    check_mortran_path_lengths_for "$dest"
    if (( INSTALL_GIT )); then
        if install_dest_taken "$dest"; then
            die "install dir is not empty: $dest (to update an existing install: eb-setup.sh update)"
        fi
        log "cloning CLRP fork to $dest..."
        run git clone https://github.com/clrp-code/EGSnrc_CLRP.git "$dest"
        _set_install_target "$dest"
        _git_checkout_and_submodule
    else
        _install_check_dest "$dest"
        log "bootstrap installer — fetching release to $dest"
        # a tree found elsewhere says nothing about what is in $dest
        HEN_HOUSE=""
        tarball_download_release \
            || die "could not download release (network? use: install --from-tarball PATH)"
        tarball_extract_install_dir "$TARBALL_PATH" "$dest"
    fi
    (( DRY_RUN )) || write_install_root "$dest"
    _set_install_target "$dest"
    if [[ "$bootstrap_root" != "$REPO_ROOT" ]]; then
        log "for day-to-day use:  cd $REPO_ROOT && source ./eb-env.sh"
    fi
}

_cmd_install_release_inplace() {
    local dest repo
    dest="$(eb_install_dest)"
    repo="$(_phys_dir "$REPO_ROOT")"
    dest="$(expand_user_path "$dest")"
    # same directory? (the destination need not exist yet, and is not created here)
    if [[ -d "$dest" && "$repo" == "$(_phys_dir "$dest")" ]]; then
        log "release tree detected — in-place install"
    else
        if install_dest_taken "$dest"; then
            die "install dir is not empty: $dest (to update an existing install: eb-setup.sh update)"
        fi
        log "installing release tree to $dest"
        check_mortran_path_lengths_for "$dest"
        run mkdir -p "$dest"
        run rsync -a "${REPO_ROOT%/}/" "${dest%/}/"
        _set_install_target "$dest"
        log "for day-to-day use:  cd $REPO_ROOT && source ./eb-env.sh"
    fi
    check_mortran_path_lengths
}

_cmd_install_git_clone() {
    local dest
    dest="$(eb_install_dest)"
    if install_dest_taken "$dest"; then
        die "install dir is not empty: $dest"
    fi
    check_mortran_path_lengths_for "$dest"
    log "cloning CLRP fork to $dest..."
    run git clone https://github.com/clrp-code/EGSnrc_CLRP.git "$dest"
    _set_install_target "$dest"
    _git_checkout_and_submodule
}

# A checkout that was there before this run. It may hold work of the user's:
# as in update, only the egs_brachy submodule is touched, and not when it is on
# a branch or has commits of its own.
_cmd_install_git_tree() {
    check_mortran_path_lengths
    _git_log_branch
    _git_update_submodule
}

_cmd_install_finish() {
    # look again: the install step above may have chosen or created the tree
    resolve_paths
    # The marker means configure has not succeeded here yet. It can have
    # written its config file all the same (it does so before its last
    # steps), so a config alone does not show that it finished.
    local unfinished=0
    if [[ -n "$REPO_ROOT" && -f "$REPO_ROOT/$EB_INSTALL_MARKER" ]]; then unfinished=1; fi
    if [[ -z "$EGS_CONFIG_RESOLVED" ]] || (( unfinished )); then
        if [[ -n "$EGS_CONFIG_RESOLVED" ]]; then
            log "configure has to run again in this tree — running it again"
            # What was built before may come from other compilers. configure
            # builds egs++ again but reuses the objects it finds; remove them,
            # and have sync rebuild egs_brachy from the start.
            if (( ! DRY_RUN )) && [[ -n "$MY_MACHINE" && -d "${HEN_HOUSE%/}/egs++/dso/$MY_MACHINE" ]]; then
                rm -rf "${HEN_HOUSE%/}/egs++/dso/$MY_MACHINE"
            fi
            EB_REBUILD_ALL=1
        fi
        log "configure EGSnrc$( (( NON_INTERACTIVE )) || echo ' (interactive)')..."
        run_egsnrc_configure
        if (( DRY_RUN )); then
            log "dry-run complete (configure, sync and the egs_brachy build were not run)"
            return 0
        fi
        pickup_egsnrc_env_after_configure
        export_egs_env
        # configured: from here on this is an installation, not an unfinished install
        clear_install_marker
        log "configure complete — continuing with sync"
    else
        log "already configured: $EGS_CONFIG_RESOLVED"
    fi
    cmd_sync
    tarball_prune_downloads
    emit_shell_setup
    log "install complete"
}

# Remote of the EGSnrc_CLRP checkout that points to the CLRP repository.
_git_release_remote() {
    local r
    for r in origin clrp $(git -C "$REPO_ROOT" remote 2>/dev/null); do
        if _is_clrp_remote "$(git -C "$REPO_ROOT" remote get-url "$r" 2>/dev/null || true)"; then
            echo "$r"; return 0
        fi
    done
    return 1
}

_git_pull_release_branch() {
    local br remote
    br="$(_git_branch "$REPO_ROOT")"
    if [[ "$br" != egs_brachy ]]; then
        warn "EGSnrc_CLRP is on '$br', not on the egs_brachy branch: not pulling"
        warn "(rebuilding and syncing the current checkout)"
        return 0
    fi
    remote="$(_git_release_remote)" \
        || die "no git remote in $REPO_ROOT points to EGSnrc_CLRP — cannot pull"
    log "pulling EGSnrc_CLRP (egs_brachy branch from $remote)..."
    # never let the pull move submodules (as it does with submodule.recurse
    # set in the user's git config): that is decided in cmd_update
    run git -C "$REPO_ROOT" -c submodule.recurse=false pull --no-recurse-submodules \
        --ff-only "$remote" egs_brachy \
        || die "git pull failed in $REPO_ROOT — nothing was rebuilt. Fix it by hand (git -C \"$REPO_ROOT\" status), then run update again"
}

# Path of the egs_brachy submodule in EGSnrc_CLRP.
EB_SUBMODULE_PATH="HEN_HOUSE/user_codes/egs_brachy"

# Is the egs_brachy submodule a checkout of the user's, which update and
# install must not move? Says why when it is. A submodule on a branch is a
# development checkout; a detached one with commits that are on no branch,
# remote branch or tag would keep them only in the reflog if it were moved.
# In update this must run before the pull.
_git_submodule_is_users() {
    local sb=""
    [[ -e "$EB_SUBMODULE/.git" ]] || return 1
    sb="$(_git_branch "$EB_SUBMODULE")"
    if [[ -n "$sb" && "$sb" != HEAD && "$sb" != unknown ]]; then
        warn "the egs_brachy submodule is on branch '$sb': leaving it there"
        warn "(to build the version EGSnrc_CLRP pins: git -C \"$REPO_ROOT\" submodule update)"
        return 0
    fi
    # On the commit EGSnrc_CLRP pins (before the pull): nothing of the user's,
    # also when that commit is on no branch or tag (a pin can be any commit).
    local pinned=""
    pinned="$(git -C "$REPO_ROOT" rev-parse -q --verify "HEAD:$EB_SUBMODULE_PATH" 2>/dev/null || true)"
    if [[ -n "$pinned" && "$(git -C "$EB_SUBMODULE" rev-parse HEAD 2>/dev/null || true)" == "$pinned" ]]; then
        return 1
    fi
    # asked of the refs, not of "git branch" output, which is translated
    if [[ -z "$(git -C "$EB_SUBMODULE" for-each-ref --contains HEAD \
            refs/heads refs/remotes refs/tags 2>/dev/null)" ]]; then
        warn "the egs_brachy submodule has commits of yours that are on no branch: leaving it as it is"
        warn "(keep them with: git -C \"$EB_SUBMODULE\" switch -c my-work)"
        return 0
    fi
    return 1
}

# Put the egs_brachy submodule on the commit EGSnrc_CLRP pins: that is the
# version a release is made of. Only this submodule: the check above looked at
# no other one, and nothing is built from the others.
_git_move_submodule() {
    log "checking out the egs_brachy version pinned by EGSnrc_CLRP..."
    run git -C "$REPO_ROOT" submodule update --init --recursive -- "$EB_SUBMODULE_PATH" \
        || die "git submodule update failed in $REPO_ROOT — nothing was built"
}

_git_update_submodule() {
    _git_submodule_is_users || _git_move_submodule
}

cmd_update() {
    resolve_paths; preflight_tools
    if is_eb_setup_bootstrap_tree_at "$EB_ROOT" && [[ -z "${HEN_HOUSE:-}" || ! -d "$HEN_HOUSE" ]]; then
        die "no installation found — run: eb-setup.sh install (default: $(eb_default_install_dir))"
    fi
    if (( FROM_TARBALL )); then
        cmd_update_from_tarball
        return
    fi
    if is_release_install_tree; then
        if tarball_download_release; then
            cmd_update_from_tarball
        else
            log "update complete (no newer release)"
        fi
        return
    fi
    [[ -n "$REPO_ROOT" ]] || die "cannot find EGSnrc repo root"
    [[ -n "$EGS_CONFIG_RESOLVED" ]] \
        || die "this tree is not configured yet — run: eb-setup.sh install"
    enforce_tier1_git_policy
    # stashed changes are given back by the EXIT handler, also when a step fails
    if (( STASH )); then stash_git_repos; fi
    # looked at before the pull, while the submodule is as the user left it
    local move_sub=1
    if _git_submodule_is_users; then move_sub=0; fi
    _git_pull_release_branch
    if (( move_sub )); then _git_move_submodule; fi
    # the user's changes go back before the builds: what is built and synced
    # is the checkout as they will see it
    pop_git_stashes \
        || die "your stashed changes were not put back (see above) — nothing was rebuilt. Sort this out, then run update again"
    ensure_config_egspp_lib
    # build with this tree's config, whatever the calling shell has set
    export_egs_env
    log "rebuilding egs++..."
    run make -C "$HEN_HOUSE/egs++"
    sync_egs_brachy_from_henhouse
    if (( DRY_RUN )); then
        log "dry-run complete (skipped make)"
        return 0
    fi
    ensure_egs_home_bin
    log "compiling egs_brachy..."
    run make -C "$(eb_dest_path)"
    clear_install_marker
    log "update complete"
    note_rebuild_other_codes
    emit_shell_setup
}

cmd_install() {
    resolve_paths; preflight_tools

    if (( FROM_TARBALL )); then
        _cmd_install_from_tarball_file
    elif is_eb_setup_bootstrap_tree_at "$EB_ROOT"; then
        # the installer itself decides: a tree it found through EGS_CONFIG or
        # in ~/EGSnrc_CLRP is never used as the source of a new install
        _cmd_install_bootstrap
    elif is_release_install_tree; then
        _cmd_install_release_inplace
    elif [[ -e "$REPO_ROOT/.git" ]]; then
        _cmd_install_git_tree
    elif (( INSTALL_GIT )); then
        _cmd_install_git_clone
    else
        die "cannot install from this location (extract eb-setup tarball, or use install --git)"
    fi

    _cmd_install_finish
}

cmd_env() {
    resolve_paths
    emit_shell_setup
}
