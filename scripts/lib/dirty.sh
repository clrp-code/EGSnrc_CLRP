# shellcheck shell=bash
declare -a EB_STASH_REFS=()

# A submodule that sits on another commit than the one pinned is not a local
# change: update puts it back on the pinned commit.
_git_tracked_clean() {
    git -C "$1" diff --quiet --ignore-submodules 2>/dev/null \
        && git -C "$1" diff --cached --quiet --ignore-submodules 2>/dev/null
}
# Untracked files, without the ones every configured checkout has: configure
# writes its config files into the tree, and they are not ignored by git.
_git_untracked_files() {
    git -C "$1" ls-files --others --exclude-standard 2>/dev/null \
        | grep -Ev -e '^HEN_HOUSE/specs/[^/]*\.conf$' -e '^HEN_HOUSE/egs\+\+/view/Makefile_[^/]*$' || true
}
_git_has_untracked() { [[ -n "$(_git_untracked_files "$1")" ]]; }

_git_dirty_kind() {
    local repo="$1"
    if ! _git_tracked_clean "$repo"; then echo tracked
    elif _git_has_untracked "$repo"; then echo untracked
    else echo clean; fi
}

# The repositories update works on: the EGSnrc_CLRP checkout and, once it is
# initialized, the egs_brachy submodule. (In an empty submodule directory git
# answers for the outer repository.)
_git_update_repos() {
    if [[ -n "$REPO_ROOT" && -e "$REPO_ROOT/.git" ]] && git -C "$REPO_ROOT" rev-parse --git-dir >/dev/null 2>&1; then
        echo "EGSnrc_CLRP:$REPO_ROOT"
    fi
    if [[ -n "$EB_SUBMODULE" && -e "$EB_SUBMODULE/.git" ]]; then
        echo "egs_brachy:$EB_SUBMODULE"
    fi
}

enforce_tier1_git_policy() {
    local entry repo label kind
    while IFS= read -r entry; do
        [[ -n "$entry" ]] || continue
        label="${entry%%:*}"; repo="${entry#*:}"
        kind="$(_git_dirty_kind "$repo")"
        [[ "$kind" == clean ]] && continue
        if [[ "$kind" == tracked ]]; then
            if (( STASH )); then continue; fi
            git -C "$repo" status --short --ignore-submodules | sed 's/^/  /'
            die "aborting: ${label} has uncommitted changes in $repo (try --stash)" 2
        fi
        if [[ "$kind" == untracked ]]; then
            if (( STRICT )); then
                _git_untracked_files "$repo" | sed 's/^/  /'
                die "aborting: ${label} has untracked files (--strict)" 2
            fi
            warn "${label} has untracked files (continuing; --strict stops here)"
        fi
    done < <(_git_update_repos)
}

_git_stash_top() { git -C "$1" rev-parse -q --verify refs/stash 2>/dev/null || true; }

# Stash uncommitted changes to tracked files. Untracked files are left where
# they are: the config files written by configure are untracked, and the
# builds need them.
stash_git_repos() {
    local entry repo before after msg
    msg="eb-setup-$(date +%Y%m%d-%H%M%S)"
    EB_STASH_REFS=()
    while IFS= read -r entry; do
        [[ -n "$entry" ]] || continue
        repo="${entry#*:}"
        [[ "$(_git_dirty_kind "$repo")" == tracked ]] || continue
        log "stashing changes in ${entry%%:*}..."
        if (( DRY_RUN )); then run git -C "$repo" stash push -m "$msg"; continue; fi
        before="$(_git_stash_top "$repo")"
        git -C "$repo" stash push -m "$msg" >/dev/null \
            || die "git stash failed in $repo"
        # "git stash" succeeds without saving anything when there is nothing it
        # can stash; only remember a stash that was really made
        after="$(_git_stash_top "$repo")"
        if [[ -n "$after" && "$after" != "$before" ]]; then
            EB_STASH_REFS+=("$repo|$after")
        fi
    done < <(_git_update_repos)
}

# Give stashed changes back. Also runs from the EXIT handler, so that a failed
# or cancelled update does not leave them in the stash; it must not exit.
# Returns 1 when a stash could not be given back cleanly. Git keeps such a
# stash, so nothing is lost.
pop_git_stashes() {
    local repo sha idx i ref failed=0 n=${#EB_STASH_REFS[@]}
    (( n > 0 )) || return 0
    for (( i=n-1; i>=0; i-- )); do
        repo="${EB_STASH_REFS[$i]%%|*}"; sha="${EB_STASH_REFS[$i]#*|}"
        log "restoring stashed changes in $(basename "$repo")..."
        # pop the stash made above, wherever it now is in the list
        idx="$(git -C "$repo" stash list --format=%H 2>/dev/null | grep -n "^${sha}\$" | head -1 | cut -d: -f1 || true)"
        if [[ -z "$idx" ]]; then
            failed=1
            warn "could not find the stash with your changes in $repo; see:  git -C \"$repo\" stash list"
        elif ref="stash@{$((idx - 1))}"; git -C "$repo" stash pop --index "$ref" >/dev/null 2>&1; then
            :   # staged changes are staged again
        elif git -C "$repo" stash pop "$ref" >/dev/null 2>&1; then
            # git could not put the staged part back as staged (the update
            # touched the same files). A stash holds the index as its second
            # parent: say so only when something was staged.
            if ! git -C "$repo" diff --quiet "$sha^1" "$sha^2" 2>/dev/null; then
                warn "changes you had staged in $repo are back, but no longer staged (git add them again)"
            fi
        else
            failed=1
            warn "your stashed changes in $repo could not be put back cleanly"
            if [[ -n "$(git -C "$repo" diff --name-only --diff-filter=U 2>/dev/null)" ]]; then
                warn "they conflict with the update in these files, which now have conflict markers:"
                git -C "$repo" diff --name-only --diff-filter=U 2>/dev/null | sed 's/^/eb-setup: warning:   /' >&2
                warn "edit them, then:  git -C \"$repo\" add <file>  and  git -C \"$repo\" stash drop"
            fi
            warn "your changes are also still in the stash; see:  git -C \"$repo\" stash list"
        fi
    done
    EB_STASH_REFS=()
    return "$failed"
}
