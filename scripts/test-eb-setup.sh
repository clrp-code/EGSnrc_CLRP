#!/usr/bin/env bash
# Regression checks for eb-setup.sh — run before pushing changes to it.
# Works on throw-away trees under a temporary directory; needs no installation.
# No pipefail: grep -q stops at its first match, and "echo ... | grep -q" would then
# fail now and then, because echo writes to a closed pipe.
set -eu

# the tests must not depend on the EGSnrc set up in the calling shell
unset EGS_CONFIG EGS_HOME HEN_HOUSE

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

pass=0
fail=0

ok()   { printf 'ok: %s\n' "$*"; pass=$((pass + 1)); }
bad()  { printf 'FAIL: %s\n' "$*" >&2; fail=$((fail + 1)); }

# 1) configure launcher dry-run (no doubled my_dir path), on a throw-away tree
#    that is not configured (the checkout the tests run from may be)
tmp1=$(mktemp -d)
mkdir -p "$tmp1/scripts" "$tmp1/HEN_HOUSE/specs"
cp "$ROOT/eb-setup.sh" "$tmp1/"; cp -R "$ROOT/scripts/lib" "$tmp1/scripts/"
touch "$tmp1/HEN_HOUSE/specs/unix.spec"
out=$(cd "$tmp1" && EB_MAX_REPO_ROOT_LEN=500 ./eb-setup.sh install --dry-run --install-dir "$tmp1" 2>&1 || true)
rm -rf "$tmp1"
if echo "$out" | grep -q 'HEN_HOUSE/scripts && unset HEN_HOUSE EGS_HOME EGS_CONFIG && ./configure'; then
    ok 'configure dry-run uses cd + ./configure'
else
    bad 'configure dry-run missing expected cd ./configure pattern'
fi

# 2) subshell ./configure must not double scripts path in my_dir
if [[ -f HEN_HOUSE/scripts/configure ]]; then
    my_dir=$(
        unset HEN_HOUSE EGS_HOME EGS_CONFIG
        cd HEN_HOUSE/scripts
        sh -c 'my_dir=$(pwd)/$(dirname $0); echo "$my_dir"' ./configure
    )
    if [[ "$my_dir" == *"/scripts//"* ]] || [[ "$my_dir" == *"//Users/"* ]]; then
        bad "configure my_dir doubled: $my_dir"
    else
        ok "configure my_dir sane: $my_dir"
    fi
else
    bad 'HEN_HOUSE/scripts/configure not found'
fi

# 3) path-length guard rejects long REPO_ROOT on install
guard_out=$(bash -c '
    source "'"$ROOT"'/scripts/lib/common.sh"
    REPO_ROOT="/Users/marc/Developer/scratch/EGSnrc_CLRP-test"
    EB_CMD=install
    check_mortran_path_lengths
' 2>&1 || true)
if echo "$guard_out" | grep -q 'path too long'; then
    ok 'Mortran path guard rejects long clone path on install'
else
    bad 'Mortran path guard did not reject long path'
fi

# 4) expand_user_path
if [[ "$(bash -c 'source "'"$ROOT"'/scripts/lib/common.sh"; expand_user_path "~/foo/bar"')" == "${HOME}/foo/bar" ]]; then
    ok 'expand_user_path handles ~/'
else
    bad 'expand_user_path'
fi

# 5) tarball install-dir arg (must capture $2; ~ expanded)
tar_out=$(bash -c '
    source "'"$ROOT"'/scripts/lib/common.sh"
    source "'"$ROOT"'/scripts/lib/tarball.sh"
    DRY_RUN=1
    tarball_extract_install_dir "/fake/archive.tar.gz" "~/tarball-test/eb-release"
' 2>&1)
if echo "$tar_out" | grep -q "${HOME}/tarball-test/eb-release"; then
    ok 'tarball_extract_install_dir expands install-dir'
else
    bad "tarball_extract_install_dir: $tar_out"
fi

# 6) EGS_HOME: --egs-home, then the newest configure log (not the first by name)
tmp6=$(mktemp -d)
mkdir -p "$tmp6/scripts" "$tmp6/HEN_HOUSE/specs" "$tmp6/HEN_HOUSE/log"
cp "$ROOT/eb-setup.sh" "$tmp6/"; cp -R "$ROOT/scripts/lib" "$tmp6/scripts/"
printf 'my_machine = t\nHEN_HOUSE = %s/HEN_HOUSE/\n' "$tmp6" > "$tmp6/HEN_HOUSE/specs/t.conf"
printf 'EGS_HOME:      /old/egs_home/\n' > "$tmp6/HEN_HOUSE/log/configure-a.log"
printf 'EGS_HOME:      /new/egs_home/\n' > "$tmp6/HEN_HOUSE/log/configure-b.log"
touch -t 202001010000 "$tmp6/HEN_HOUSE/log/configure-b.log"
touch -t 202201010000 "$tmp6/HEN_HOUSE/log/configure-a.log"
resolve6=$(bash -c '
    set -euo pipefail
    source "'"$tmp6"'/scripts/lib/common.sh"
    resolve_paths; echo "log:$EGS_HOME_RESOLVED"
    touch -t 202301010000 "'"$tmp6"'/HEN_HOUSE/log/configure-b.log"
    resolve_paths; echo "newest:$EGS_HOME_RESOLVED"
    EGS_HOME_OVERRIDE=/explicit/home; resolve_paths; echo "option:$EGS_HOME_RESOLVED"
' 2>&1 || true)
rm -rf "$tmp6"
if echo "$resolve6" | grep -q '^log:/old/egs_home/$' \
    && echo "$resolve6" | grep -q '^newest:/new/egs_home/$' \
    && echo "$resolve6" | grep -q '^option:/explicit/home/$'; then
    ok 'EGS_HOME comes from --egs-home, else from the newest configure log'
else
    bad "EGS_HOME resolution: $resolve6"
fi

# 8) eb-env.sh is EGSnrc-only (no CLRP bashrc additions)
env_out=$(bash -c '
    tmp=$(mktemp -d)
    mkdir -p "$tmp/HEN_HOUSE/scripts" "$tmp/HEN_HOUSE/specs"
    printf "my_machine = linux\nHEN_HOUSE = %s/HEN_HOUSE\n" "$tmp" > "$tmp/HEN_HOUSE/specs/test.conf"
    source "'"$ROOT"'/scripts/lib/common.sh"
    EB_TARGET_ROOT="$tmp"
    EGS_HOME_OVERRIDE="'"$HOME"'/scratch/egs_home/"
    emit_shell_setup >/dev/null
    cat "$tmp/eb-env.sh"
    rm -rf "$tmp"
' 2>&1 || true)
if echo "$env_out" | grep -q 'egsnrc_bashrc_additions' \
    && ! echo "$env_out" | grep -q 'clrp_bashrc_additions'; then
    ok 'eb-env.sh sources egsnrc_bashrc_additions only'
else
    bad "eb-env.sh should not reference clrp_bashrc_additions: $env_out"
fi

# 9) release tarball: release.mk with EGS_RELEASE and both hashes, and the list
#    of the release's files (built from a stand-in tree, not in this checkout)
tmp9=$(mktemp -d)
mkdir -p "$tmp9/HEN_HOUSE/specs" "$tmp9/HEN_HOUSE/user_codes/egs_brachy/egs_brachy"
cp "$ROOT/eb-setup.sh" "$tmp9/"; cp -R "$ROOT/scripts" "$tmp9/"
touch "$tmp9/HEN_HOUSE/specs/unix.spec" "$tmp9/HEN_HOUSE/user_codes/egs_brachy/egs_brachy/Makefile"
( export GIT_CONFIG_GLOBAL=/dev/null GIT_AUTHOR_NAME=tester GIT_AUTHOR_EMAIL=tester@example.invalid \
         GIT_COMMITTER_NAME=tester GIT_COMMITTER_EMAIL=tester@example.invalid
  # egs_brachy is a repository of its own, as the submodule is
  cd "$tmp9/HEN_HOUSE/user_codes/egs_brachy" && git init -q && git add -A && git commit -qm eb \
    && cd "$tmp9" && git init -q && git add -A && git commit -qm one ) >/dev/null 2>&1
clrp9="$(git -C "$tmp9" rev-parse --short=7 HEAD 2>/dev/null || true)"
eb9="$(git -C "$tmp9/HEN_HOUSE/user_codes/egs_brachy" rev-parse --short=7 HEAD 2>/dev/null || true)"
rm_out="$("$tmp9/scripts/build-release-tarball.sh" 9.9.9-test 2>&1)" || true
rel_mk="$tmp9/dist/EGSnrc_CLRP/HEN_HOUSE/specs/release.mk"
list9="$(tar -xzOf "$tmp9/dist/EGSnrc_CLRP-egs_brachy-9.9.9-test.tar.gz" EGSnrc_CLRP/.eb-setup-release-files 2>/dev/null || true)"
if [[ -f "$rel_mk" ]] \
    && grep -q 'EGS_RELEASE.*9.9.9-test' "$rel_mk" \
    && [[ -n "$clrp9" && -n "$eb9" && "$clrp9" != "$eb9" ]] \
    && grep -q "EGS_CLRP_HASH.*$clrp9" "$rel_mk" \
    && grep -q "EGS_BRACHY_HASH.*$eb9" "$rel_mk" \
    && grep -qx 'eb-setup.sh' <<<"$list9" && grep -qx 'HEN_HOUSE/specs/release.mk' <<<"$list9" \
    && grep -qx 'HEN_HOUSE/user_codes/egs_brachy/egs_brachy/Makefile' <<<"$list9" \
    && ! grep -q '^dist/\|^\.git/' <<<"$list9"; then
    ok 'build-release-tarball.sh writes release.mk with both hashes and the file list'
else
    bad "build-release-tarball.sh: $rm_out | $list9"
fi
rm -rf "$tmp9"

# 10) write_release_mk: hashes on a git checkout; a release tree unpacked inside
#     an unrelated git repository keeps the release.mk it came with
tmp10=$(mktemp -d)
out10=$(
    export GIT_CONFIG_GLOBAL=/dev/null GIT_CONFIG_COUNT=2
    export GIT_CONFIG_KEY_0=user.name GIT_CONFIG_VALUE_0=tester
    export GIT_CONFIG_KEY_1=user.email GIT_CONFIG_VALUE_1=tester@example.invalid
    set +e
    mkdir -p "$tmp10/outer/rel/HEN_HOUSE/specs"
    cd "$tmp10/outer" && git init -q && echo x > f && git add f && git commit -qm one
    echo 'EGS_RELEASE = shipped' > rel/HEN_HOUSE/specs/release.mk
    bash -c '
        source "'"$ROOT"'/scripts/lib/common.sh"
        REPO_ROOT="'"$tmp10"'/outer"; HEN_HOUSE="$REPO_ROOT/rel/HEN_HOUSE"; EB_SUBMODULE=""
        HEN_HOUSE="'"$tmp10"'/outer/HEN_HOUSE"; mkdir -p "$HEN_HOUSE"
        write_release_mk >/dev/null; grep -c EGS_CLRP_HASH "$HEN_HOUSE/specs/release.mk" | sed "s/^/git:/"
        REPO_ROOT="'"$tmp10"'/outer/rel"; HEN_HOUSE="$REPO_ROOT/HEN_HOUSE"
        write_release_mk >/dev/null; echo "nested:$(cat "$HEN_HOUSE/specs/release.mk")"
    ' 2>&1
)
rm -rf "$tmp10"
if echo "$out10" | grep -q '^git:1$' && echo "$out10" | grep -q '^nested:EGS_RELEASE = shipped$'; then
    ok 'write_release_mk: git checkout gets hashes, a nested release tree is left alone'
else
    bad "write_release_mk: $out10"
fi

# 11) is_release_install_tree tells a release tree from a git checkout. The
#     trees are throw-away ones: the tests can be run from either kind.
fake_tree=$(mktemp -d)
# remove it even if a step below fails and set -e stops the script
trap 'rm -rf "$fake_tree"' EXIT
mkdir -p "$fake_tree/HEN_HOUSE/specs"
touch "$fake_tree/eb-setup.sh" "$fake_tree/HEN_HOUSE/specs/unix.spec"
tree_kind() {
    bash -c '
        source "'"$ROOT"'/scripts/lib/common.sh"
        source "'"$ROOT"'/scripts/lib/tarball.sh"
        REPO_ROOT="$1"
        is_release_install_tree && echo release || echo not-release
    ' sh "$fake_tree" 2>&1
}
tree_release=$(tree_kind)
# a git checkout has .git, a directory (or a file in a worktree or submodule)
mkdir "$fake_tree/.git"; tree_git_dir=$(tree_kind)
rmdir "$fake_tree/.git"; touch "$fake_tree/.git"; tree_git_file=$(tree_kind)
rm -rf "$fake_tree"
trap - EXIT
if [[ "$tree_git_dir" == not-release && "$tree_git_file" == not-release ]]; then
    ok 'is_release_install_tree false on git dev tree'
else
    bad "is_release_install_tree should be false on git tree:" \
        ".git directory: $tree_git_dir, .git file: $tree_git_file"
fi
if [[ "$tree_release" == release ]]; then
    ok 'is_release_install_tree true on fake release tree'
else
    bad "is_release_install_tree fake tree: $tree_release"
fi

# 12) GitHub release JSON asset picker (offline fixture)
pick_out=$(bash -c '
    source "'"$ROOT"'/scripts/lib/common.sh"
    source "'"$ROOT"'/scripts/lib/tarball.sh"
    printf "%s" '"'"'[{"draft":false,"tag_name":"egs_brachy-1.0.0","assets":[{"name":"EGSnrc_CLRP-egs_brachy-1.0.0-src.tar.gz","browser_download_url":"https://example/src"},{"name":"EGSnrc_CLRP-egs_brachy-1.0.0.tar.gz","browser_download_url":"https://example/enduser"}]}]'"'"' \
        | _tarball_pick_asset_url clrp-code/EGSnrc_CLRP ""
' 2>&1)
if echo "$pick_out" | grep -q 'https://example/enduser' \
    && echo "$pick_out" | grep -q '^1\.0\.0$'; then
    ok '_tarball_pick_asset_url skips -src asset'
else
    bad "_tarball_pick_asset_url: $pick_out"
fi

# 13) is_eb_setup_bootstrap_tree
bootstrap=$(mktemp -d)
mkdir -p "$bootstrap/scripts/lib"
cp "$ROOT/eb-setup.sh" "$bootstrap/"
cp -R "$ROOT/scripts/lib" "$bootstrap/scripts/"
boot_out=$(bash -c '
    source "'"$ROOT"'/scripts/lib/common.sh"
    source "'"$ROOT"'/scripts/lib/tarball.sh"
    EB_ROOT="'"$bootstrap"'"
    REPO_ROOT="'"$bootstrap"'"
    is_eb_setup_bootstrap_tree && echo bootstrap || echo no
' 2>&1)
rm -rf "$bootstrap"
if [[ "$boot_out" == bootstrap ]]; then
    ok 'is_eb_setup_bootstrap_tree true on slim installer tree'
else
    bad "is_eb_setup_bootstrap_tree: $boot_out"
fi

# 14) default install dir
def_out=$(bash -c 'source "'"$ROOT"'/scripts/lib/common.sh"; eb_default_install_dir')
if [[ "$def_out" == "${HOME}/EGSnrc_CLRP" ]]; then
    ok 'eb_default_install_dir is ~/EGSnrc_CLRP'
else
    bad "eb_default_install_dir: $def_out"
fi

# 15) build-eb-setup-tarball.sh layout
if [[ -x "$ROOT/scripts/build-eb-setup-tarball.sh" ]]; then
    tmp15=$(mktemp -d)
    cp "$ROOT/eb-setup.sh" "$tmp15/"; cp -R "$ROOT/scripts" "$tmp15/"
    eb_out="$("$tmp15/scripts/build-eb-setup-tarball.sh" 9.9.9-eb-test 2>&1)" || true
    # List the archive into a variable first. With "tar | grep -q" under
    # pipefail, grep exits at the first match and tar can be killed while it
    # is still writing, which fails the test at random.
    eb_list="$(tar -tzf "$tmp15/dist/EGSnrc_CLRP-eb-setup-9.9.9-eb-test.tar.gz" 2>/dev/null || true)"
    if [[ "$eb_list" == *"/eb-setup.sh"* && "$eb_list" == *"/scripts/lib/tarball.sh"* \
        && "$eb_list" == *"/.eb-setup-version"* ]]; then
        ok 'build-eb-setup-tarball.sh packs eb-setup.sh + scripts'
    else
        bad "build-eb-setup-tarball.sh: $eb_out"
    fi
    rm -rf "$tmp15"
else
    bad 'build-eb-setup-tarball.sh not executable'
fi

# 16) bootstrap install dry-run uses default install dir
boot16=$(mktemp -d)
mkdir -p "$boot16/scripts/lib"
cp "$ROOT/eb-setup.sh" "$boot16/"
cp -R "$ROOT/scripts" "$boot16/"
boot_install_out=$(bash -c '
    cd "'"$boot16"'"
    unset EGS_CONFIG HEN_HOUSE EGS_HOME
    export HOME="'"$boot16"'/home" EB_MAX_REPO_ROOT_LEN=500
    EB_RELEASE_URL=https://example/fake/EGSnrc_CLRP-egs_brachy-9.9.9.tar.gz \
        ./eb-setup.sh install --dry-run 2>&1
    echo "left: $(ls -A "'"$boot16"'" | tr "\n" " ")"
' 2>&1 || true)
rm -rf "$boot16"
if echo "$boot_install_out" | grep -q 'bootstrap installer' \
    && echo "$boot_install_out" | grep -q "/home/EGSnrc_CLRP" \
    && echo "$boot_install_out" | grep -q 'dry-run complete' \
    && echo "$boot_install_out" | grep -q '^left: eb-setup.sh scripts $'; then
    ok 'bootstrap install dry-run targets ~/EGSnrc_CLRP'
else
    bad "bootstrap install dry-run: $boot_install_out"
fi

# 17) update adds EGSPP_LIB to a pre-v2026 config, once, as configure writes it
egspp_out=$(bash -c '
    tmp=$(mktemp -d)
    mkdir -p "$tmp/HEN_HOUSE/specs" "$tmp/HEN_HOUSE/makefiles"
    printf "my_machine = old\nIAEA_LIB = -L\$(abs_dso) -liaea_phsp\n" > "$tmp/HEN_HOUSE/specs/old.conf"
    printf "lib_link1 = -L\$(abs_dso) -Wl,-rpath,\$(abs_dso)\nlink2_prefix = -l\nlink2_suffix = \n" \
        > "$tmp/HEN_HOUSE/specs/egspp_old.conf"
    echo "... \$(EGSPP_LIB)" > "$tmp/HEN_HOUSE/makefiles/standard_makefile"
    source "'"$ROOT"'/scripts/lib/common.sh"
    HEN_HOUSE="$tmp/HEN_HOUSE"; MY_MACHINE=old
    EGS_CONFIG_RESOLVED="$tmp/HEN_HOUSE/specs/old.conf"
    DRY_RUN=1; ensure_config_egspp_lib >/dev/null
    echo "dry:$(grep -c "^EGSPP_LIB" "$EGS_CONFIG_RESOLVED")"
    DRY_RUN=0; ensure_config_egspp_lib >/dev/null; ensure_config_egspp_lib >/dev/null
    echo "n:$(grep -c "^EGSPP_LIB" "$EGS_CONFIG_RESOLVED")"
    grep "^EGSPP_LIB" "$EGS_CONFIG_RESOLVED"
    rm -rf "$tmp"
' 2>&1 || true)
if echo "$egspp_out" | grep -q '^dry:0$' && echo "$egspp_out" | grep -q '^n:1$' \
    && echo "$egspp_out" | grep -Fq 'EGSPP_LIB = -L$(abs_dso) -Wl,-rpath,$(abs_dso) -legspp'; then
    ok 'update adds EGSPP_LIB to a pre-v2026 config'
else
    bad "ensure_config_egspp_lib: $egspp_out"
fi

# 18) pickup after configure picks the newest config (GNU and BSD stat)
tmp18=$(mktemp -d)
mkdir -p "$tmp18/HEN_HOUSE/specs" "$tmp18/egs_home"
printf 'my_machine = old\n' > "$tmp18/HEN_HOUSE/specs/old.conf"
printf 'my_machine = new\n' > "$tmp18/HEN_HOUSE/specs/new.conf"
printf 'no machine here\n'  > "$tmp18/HEN_HOUSE/specs/other.conf"
touch -t 202001010000 "$tmp18/HEN_HOUSE/specs/old.conf"
pickup18=$(bash -c '
    set -euo pipefail
    source "'"$ROOT"'/scripts/lib/common.sh"
    HEN_HOUSE="'"$tmp18"'/HEN_HOUSE"
    REPO_ROOT="'"$tmp18"'"
    pickup_egsnrc_env_after_configure >/dev/null
    echo "$MY_MACHINE|$EGS_CONFIG_RESOLVED"
' 2>&1 || true)
rm -rf "$tmp18"
if [[ "$pickup18" == "new|"*"/specs/new.conf" ]]; then
    ok 'pickup after configure selects the newest config'
else
    bad "pickup after configure: $pickup18"
fi

# 19) a configure log without EGS_HOME does not end the script silently
tmp19=$(mktemp -d)
mkdir -p "$tmp19/HEN_HOUSE/log" "$tmp19/HEN_HOUSE/specs"
printf 'nothing useful\n' > "$tmp19/HEN_HOUSE/log/configure-test.log"
printf 'no release line\n' > "$tmp19/HEN_HOUSE/specs/release.mk"
log19=$(bash -c '
    set -euo pipefail
    source "'"$ROOT"'/scripts/lib/common.sh"
    source "'"$ROOT"'/scripts/lib/tarball.sh"
    HEN_HOUSE="'"$tmp19"'/HEN_HOUSE"
    eh="$(_egs_home_from_configure_logs)"
    ver="$(_read_installed_release_version)"
    echo "reached:[$eh][$ver]"
' 2>&1 || true)
rm -rf "$tmp19"
if [[ "$log19" == "reached:[][]" ]]; then
    ok 'missing EGS_HOME / EGS_RELEASE lines do not stop the script'
else
    bad "missing EGS_HOME / EGS_RELEASE lines: $log19"
fi

# 20) env --dry-run prints the shell setup without writing eb-env.sh
tmp20=$(mktemp -d)
mkdir -p "$tmp20/scripts" "$tmp20/HEN_HOUSE/specs" "$tmp20/egs_home"
cp "$ROOT/eb-setup.sh" "$tmp20/"; cp -R "$ROOT/scripts/lib" "$tmp20/scripts/"
printf 'my_machine = t\nHEN_HOUSE = %s/HEN_HOUSE/\n' "$tmp20" > "$tmp20/HEN_HOUSE/specs/t.conf"
env20=$(bash -c '
    cd "'"$tmp20"'"
    unset HEN_HOUSE
    export EGS_CONFIG="'"$tmp20"'/HEN_HOUSE/specs/t.conf" EGS_HOME="'"$tmp20"'/egs_home/"
    ./eb-setup.sh env --dry-run 2>&1
    [[ -e eb-env.sh ]] && echo "written:yes" || echo "written:no"
    ./eb-setup.sh env >/dev/null 2>&1
    [[ -e eb-env.sh ]] && echo "saved:yes" || echo "saved:no"
' 2>&1 || true)
rm -rf "$tmp20"
if echo "$env20" | grep -q '^written:no$' && echo "$env20" | grep -q '^saved:yes$' \
    && echo "$env20" | grep -q 'export EGS_CONFIG='; then
    ok 'env --dry-run does not write eb-env.sh'
else
    bad "env --dry-run: $env20"
fi

# --- helpers for the tests below: throw-away trees --------------------------

# make_fake_tree DIR: the smallest tree eb-setup.sh takes for a configured
# EGSnrc_CLRP release tree (config "t", stand-in makefiles).
make_fake_tree() {
    local d="$1"
    mkdir -p "$d/scripts" "$d/HEN_HOUSE/specs" "$d/HEN_HOUSE/egs++" "$d/HEN_HOUSE/makefiles" \
        "$d/HEN_HOUSE/user_codes/egs_brachy/egs_brachy" "$d/egs_home"
    cp "$ROOT/eb-setup.sh" "$d/"; cp -R "$ROOT/scripts/lib" "$d/scripts/"
    touch "$d/HEN_HOUSE/specs/unix.spec" "$d/HEN_HOUSE/makefiles/standard_makefile"
    printf 'my_machine = t\nHEN_HOUSE = %s/HEN_HOUSE/\n' "$d" > "$d/HEN_HOUSE/specs/t.conf"
    # records which config the egs++ build ran with; fails on request
    printf 'all:\n\t@test -z "$$EB_TEST_FAIL"\n\t@test -f "$$EGS_CONFIG"\n\t@echo "$$EGS_CONFIG" > built-with\n' \
        > "$d/HEN_HOUSE/egs++/Makefile"
    printf 'all:\n\t@true\nclean:\n\t@true\n' > "$d/HEN_HOUSE/user_codes/egs_brachy/egs_brachy/Makefile"
}

# make_other_egsnrc DIR: another, unrelated EGSnrc installation; prints its config.
make_other_egsnrc() {
    mkdir -p "$1/HEN_HOUSE/specs" "$1/egs_home"
    printf 'my_machine = other\nHEN_HOUSE = %s/HEN_HOUSE/\n' "$1" > "$1/HEN_HOUSE/specs/other.conf"
    echo "$1/HEN_HOUSE/specs/other.conf"
}

# 21) an EGS_CONFIG of another EGSnrc installation does not stop a bootstrap install
tmp21=$(mktemp -d)
mkdir -p "$tmp21/boot/scripts" "$tmp21/home"
cp "$ROOT/eb-setup.sh" "$tmp21/boot/"; cp -R "$ROOT/scripts/lib" "$tmp21/boot/scripts/"
other21=$(make_other_egsnrc "$tmp21/nrc")
out21=$(bash -c '
    cd "'"$tmp21"'/boot"
    export HOME="'"$tmp21"'/home" EB_MAX_REPO_ROOT_LEN=500
    export EGS_CONFIG="'"$other21"'" EGS_HOME="'"$tmp21"'/nrc/egs_home/"
    EB_RELEASE_URL=https://example/fake/EGSnrc_CLRP-egs_brachy-9.9.9.tar.gz \
        ./eb-setup.sh install --dry-run 2>&1
    echo "rc:$?"
' 2>&1 || true)
rm -rf "$tmp21"
if echo "$out21" | grep -q 'belongs to another EGSnrc installation' \
    && echo "$out21" | grep -q 'bootstrap installer' \
    && echo "$out21" | grep -q '/home/EGSnrc_CLRP' \
    && echo "$out21" | grep -q '^rc:0$' \
    && ! echo "$out21" | grep -q '/nrc/HEN_HOUSE/user_codes'; then
    ok 'install ignores an EGS_CONFIG of another EGSnrc installation'
else
    bad "install with a foreign EGS_CONFIG: $out21"
fi

# 22) the command may follow the options; a missing option value is reported
out22a=$(./eb-setup.sh --dry-run check 2>&1 || true)
out22b=$(./eb-setup.sh install --install-dir 2>&1 || true)
out22c=$(./eb-setup.sh sync --egs-home --yes 2>&1 || true)
out22d=$(./eb-setup.sh --bogus --egs-home help 2>&1 || true)
if echo "$out22a" | grep -q 'checking egs_brachy installation' \
    && echo "$out22d" | grep -q '^Usage:' \
    && echo "$out22b" | grep -q -- '--install-dir requires a value' \
    && echo "$out22c" | grep -q -- '--egs-home requires a value'; then
    ok 'options before the command; clear message for a missing value'
else
    bad "option parsing: $out22a | $out22b | $out22c"
fi

# 23) sync replaces egs_brachy files only: user files stay, old copies are kept
tmp23=$(mktemp -d)
make_fake_tree "$tmp23"
src23="$tmp23/HEN_HOUSE/user_codes/egs_brachy/egs_brachy"
dst23="$tmp23/egs_home/egs_brachy"
mkdir -p "$src23/lib" "$dst23/lib"
echo new  > "$src23/a.cpp"; echo same > "$src23/lib/same.h"
echo old  > "$dst23/a.cpp"; echo same > "$dst23/lib/same.h"
echo mine > "$dst23/my.egsinp"; echo out > "$dst23/lib/run.3ddose"
echo gone > "$dst23/lib/gone.h"
printf 'a.cpp\nlib/gone.h\nlib/same.h\n' > "$dst23/.eb-setup-manifest"
out23=$(bash -c '
    cd "'"$tmp23"'"
    ./eb-setup.sh sync </dev/null >/dev/null 2>&1; echo "noterm:$? $(cat egs_home/egs_brachy/a.cpp)"
    ./eb-setup.sh sync --yes >/dev/null 2>&1;      echo "yes:$?"
    cd egs_home
    echo "a:$(cat egs_brachy/a.cpp) mine:$(cat egs_brachy/my.egsinp) out:$(cat egs_brachy/lib/run.3ddose)"
    [[ -e egs_brachy/lib/gone.h ]] && echo "gone:still there" || echo "gone:removed"
    echo "backup:$(cat egs_brachy.pre-sync-*/a.cpp) $(cat egs_brachy.pre-sync-*/lib/gone.h)"
    echo "backed-up-files:$(find egs_brachy.pre-sync-* -type f | wc -l | tr -d " ")"
    grep -c . egs_brachy/.eb-setup-manifest | sed "s/^/manifest:/"
' 2>&1 || true)
rm -rf "$tmp23"
if echo "$out23" | grep -q '^noterm:1 old$' && echo "$out23" | grep -q '^yes:0$' \
    && echo "$out23" | grep -q '^a:new mine:mine out:out$' \
    && echo "$out23" | grep -q '^gone:removed$' \
    && echo "$out23" | grep -q '^backup:old gone$' \
    && echo "$out23" | grep -q '^backed-up-files:2$' \
    && echo "$out23" | grep -q '^manifest:3$'; then
    ok 'sync keeps user files, backs up replaced and removed egs_brachy files'
else
    bad "sync: $out23"
fi

# 24) tarball update: uses the tree's own config, updates specs but not the
#     user's config, replaces a changed file even when the new one looks older
tmp24=$(mktemp -d)
make_fake_tree "$tmp24/inst"
other24=$(make_other_egsnrc "$tmp24/nrc")
inst24="$tmp24/inst"
echo 'old spec' > "$inst24/HEN_HOUSE/specs/all_common.spec"
echo 'old1' > "$inst24/HEN_HOUSE/egs++/a.cpp"
echo 'mine' > "$inst24/egs_home/my-notes.txt"
# an example config as shipped in specs/: newer, but of no installation
printf 'my_machine = example\nHEN_HOUSE = /nowhere/HEN_HOUSE/\n' > "$inst24/HEN_HOUSE/specs/zz_example.conf"
pay24="$tmp24/pay/EGSnrc_CLRP"
mkdir -p "$tmp24/pay"; cp -R "$inst24" "$pay24"; rm -rf "$pay24/egs_home"
echo 'new spec' > "$pay24/HEN_HOUSE/specs/all_common.spec"
echo 'from tarball' > "$pay24/HEN_HOUSE/specs/t.conf"
echo 'new1' > "$pay24/HEN_HOUSE/egs++/a.cpp"
touch -t 202001010000 "$pay24/HEN_HOUSE/egs++/a.cpp"
echo 'v2' > "$pay24/HEN_HOUSE/user_codes/egs_brachy/egs_brachy/version"
printf 'EGS_RELEASE = -DEGS_RELEASE="\\"2.0\\""\n' > "$pay24/HEN_HOUSE/specs/release.mk"
tar -czf "$tmp24/EGSnrc_CLRP-egs_brachy-2.0.tar.gz" -C "$tmp24/pay" EGSnrc_CLRP
# a second, identical install for the failed-update check further down
cp -R "$inst24" "$tmp24/inst-b"
printf 'my_machine = t\nHEN_HOUSE = %s/HEN_HOUSE/\n' "$tmp24/inst-b" > "$tmp24/inst-b/HEN_HOUSE/specs/t.conf"
printf 'EGS_RELEASE = -DEGS_RELEASE="\\"1.0\\""\n' > "$tmp24/inst-b/HEN_HOUSE/specs/release.mk"
touch -t 202101010000 "$tmp24/ref"
out24=$(bash -c '
    cd "'"$inst24"'"
    export EGS_CONFIG="'"$other24"'" EGS_HOME="'"$tmp24"'/nrc/egs_home/"
    ./eb-setup.sh update --yes --from-tarball "'"$tmp24"'/EGSnrc_CLRP-egs_brachy-2.0.tar.gz" >"'"$tmp24"'/log" 2>&1
    echo "rc:$?"
    echo "spec:$(cat HEN_HOUSE/specs/all_common.spec)"
    grep -q "^my_machine = t" HEN_HOUSE/specs/t.conf && echo "conf:kept" || echo "conf:replaced"
    echo "src:$(cat HEN_HOUSE/egs++/a.cpp)"
    [[ HEN_HOUSE/egs++/a.cpp -nt "'"$tmp24"'/ref" ]] && echo "time:new" || echo "time:old"
    echo "built-with:$(cat HEN_HOUSE/egs++/built-with)"
    echo "synced:$(cat egs_home/egs_brachy/version) notes:$(cat egs_home/my-notes.txt)"
    [[ -f "'"$tmp24"'/EGSnrc_CLRP-egs_brachy-2.0.tar.gz" ]] && echo "tarball:kept"
    [[ -e "'"$tmp24"'/nrc/egs_home/egs_brachy" ]] && echo "other:touched" || echo "other:untouched"
' 2>&1 || true)
if echo "$out24" | grep -q '^rc:0$' && echo "$out24" | grep -q '^spec:new spec$' \
    && echo "$out24" | grep -q '^conf:kept$' && echo "$out24" | grep -q '^src:new1$' \
    && echo "$out24" | grep -q '^time:new$' \
    && echo "$out24" | grep -q "^built-with:.*/inst/HEN_HOUSE/specs/t.conf$" \
    && echo "$out24" | grep -q '^synced:v2 notes:mine$' \
    && echo "$out24" | grep -q '^tarball:kept$' && echo "$out24" | grep -q '^other:untouched$'; then
    ok 'tarball update: own config, specs updated, user config kept, rebuild forced'
else
    bad "tarball update: $out24 $(cat "$tmp24/log" 2>/dev/null)"
fi

# 24b) a downloaded update whose build fails is finished by running update again
out24b=$(bash -c '
    cd "'"$tmp24"'/inst-b"
    export HOME="'"$tmp24"'/home"
    export EB_RELEASE_URL="file://'"$tmp24"'/EGSnrc_CLRP-egs_brachy-2.0.tar.gz"
    EB_TEST_FAIL=1 ./eb-setup.sh update --yes >"'"$tmp24"'/log-b1" 2>&1
    echo "first:$? synced=$([[ -e egs_home/egs_brachy/version ]] && echo yes || echo no)"
    ./eb-setup.sh update --yes >"'"$tmp24"'/log-b2" 2>&1
    echo "second:$? synced=$(cat egs_home/egs_brachy/version 2>/dev/null) cache=$([[ -e .eb-setup ]] && echo left || echo removed)"
    ./eb-setup.sh update --yes 2>&1 | grep -c "already at release 2.0" | sed "s/^/third:/"
' 2>&1 || true)
if echo "$out24b" | grep -q '^first:[1-9][0-9]* synced=no$' \
    && echo "$out24b" | grep -q '^second:0 synced=v2 cache=removed$' \
    && echo "$out24b" | grep -q '^third:1$'; then
    ok 'an update that failed in the build is completed by the next update'
else
    bad "update after a failed build: $out24b $(tail -n 4 "$tmp24"/log-b* 2>/dev/null)"
fi
rm -rf "$tmp24"

# 25) git update: pinned egs_brachy commit, stash given back, failures stop it
tmp25=$(mktemp -d)
out25=$(
    export GIT_CONFIG_GLOBAL=/dev/null GIT_CONFIG_COUNT=3
    export GIT_CONFIG_KEY_0=protocol.file.allow GIT_CONFIG_VALUE_0=always
    export GIT_CONFIG_KEY_1=user.name GIT_CONFIG_VALUE_1=tester
    export GIT_CONFIG_KEY_2=user.email GIT_CONFIG_VALUE_2=tester@example.invalid
    set +e
    cd "$tmp25"
    # upstream egs_brachy and upstream EGSnrc_CLRP (which pins it as a submodule)
    git init -q -b main eb.git
    ( cd eb.git && mkdir egs_brachy && printf 'all:\n\t@true\n' > egs_brachy/Makefile \
        && echo v1 > egs_brachy/version && git add -A && git commit -qm v1 )
    make_fake_tree "$tmp25/EGSnrc_CLRP.git"
    up="$tmp25/EGSnrc_CLRP.git"; work="$tmp25/work"; sub=HEN_HOUSE/user_codes/egs_brachy
    rm -rf "$up/$sub" "$up/egs_home" "$up/HEN_HOUSE/specs/t.conf"
    ( cd "$up" && git init -q -b egs_brachy \
        && cp "$ROOT/.gitignore" .gitignore && echo built-with >> .gitignore \
        && echo tracked > notes.txt \
        && git submodule -q add ../eb.git "$sub" && git add -A && git commit -qm one ) >/dev/null 2>&1
    git clone -q --recurse-submodules "$up" "$work" >/dev/null 2>&1
    printf 'my_machine = t\nHEN_HOUSE = %s/HEN_HOUSE/\n' "$work" > "$work/HEN_HOUSE/specs/t.conf"
    mkdir -p "$work/egs_home"
    cd "$work"

    # a) the submodule was moved off the pinned commit (as older versions of
    #    update did), and the user has a stash of their own
    ( cd "$tmp25/eb.git" && echo v2 > egs_brachy/version && git commit -qam v2 )
    git -C "$sub" pull -q origin main >/dev/null 2>&1
    echo mine >> notes.txt; git stash push -q -m mine
    ./eb-setup.sh update --stash --yes >"$tmp25/log-a" 2>&1
    echo "a:rc=$? version=$(cat egs_home/egs_brachy/version) stashes=$(git stash list | wc -l | tr -d ' ')"

    # b) EGSnrc_CLRP moves its pin; the user has an uncommitted change
    ( cd "$up" && git -C "$sub" pull -q origin main && git commit -qam bump ) >/dev/null 2>&1
    echo local >> notes.txt
    ./eb-setup.sh update --yes >"$tmp25/log-b1" 2>&1
    echo "b1:rc=$? version=$(cat egs_home/egs_brachy/version)"
    ./eb-setup.sh update --stash --yes >"$tmp25/log-b2" 2>&1
    echo "b2:rc=$? version=$(cat egs_home/egs_brachy/version) notes=$(tail -1 notes.txt) stashes=$(git stash list | wc -l | tr -d ' ')"

    # c) a build failure during update --stash: the change comes back
    ( cd "$up" && echo more > other.txt && git add -A && git commit -qm more ) >/dev/null 2>&1
    EB_TEST_FAIL=1 ./eb-setup.sh update --stash --yes >"$tmp25/log-c" 2>&1
    echo "c:rc=$? notes=$(tail -1 notes.txt) stashes=$(git stash list | wc -l | tr -d ' ')"

    # d) a pull that cannot fast-forward stops the update before any build
    git commit -qam 'local commit'
    ( cd "$up" && echo again > other.txt && git commit -qam again ) >/dev/null 2>&1
    rm -f HEN_HOUSE/egs++/built-with
    ./eb-setup.sh update --yes >"$tmp25/log-d" 2>&1
    echo "d:rc=$? $(grep -c 'git pull failed' "$tmp25/log-d") built=$([[ -e HEN_HOUSE/egs++/built-with ]] && echo yes || echo no)"
)
if echo "$out25" | grep -q '^a:rc=0 version=v1 stashes=1$' \
    && echo "$out25" | grep -q '^b1:rc=2 version=v1$' \
    && echo "$out25" | grep -q '^b2:rc=0 version=v2 notes=local stashes=1$' \
    && echo "$out25" | grep -q '^c:rc=[1-9][0-9]* notes=local stashes=1$' \
    && echo "$out25" | grep -q '^d:rc=1 1 built=no$'; then
    ok 'git update: pinned submodule, stash restored, failed pull or build stops it'
else
    bad "git update: $out25 $(tail -n 5 "$tmp25"/log-* 2>/dev/null)"
fi
rm -rf "$tmp25"

# 26) downloads: checked, reused when complete, removed after use
tmp26=$(mktemp -d)
mkdir -p "$tmp26/boot/scripts" "$tmp26/rel"
cp "$ROOT/eb-setup.sh" "$tmp26/boot/"; cp -R "$ROOT/scripts/lib" "$tmp26/boot/scripts/"
echo payload > "$tmp26/rel/file"
tar -czf "$tmp26/rel/EGSnrc_CLRP-egs_brachy-3.0.tar.gz" -C "$tmp26/rel" file
head -c 20 "$tmp26/rel/EGSnrc_CLRP-egs_brachy-3.0.tar.gz" > "$tmp26/rel/EGSnrc_CLRP-egs_brachy-3.1.tar.gz"
out26=$(bash -c '
    source "'"$tmp26"'/boot/scripts/lib/common.sh"
    source "'"$tmp26"'/boot/scripts/lib/tarball.sh"
    export HOME="'"$tmp26"'/home"
    resolve_paths
    good="'"$tmp26"'/rel/EGSnrc_CLRP-egs_brachy-3.0.tar.gz"
    sha="$(_sha256_of "$good")"
    _tarball_file_ok "$good" "$sha" && echo "sha:ok"
    _tarball_file_ok "$good" "0000" || echo "badsha:rejected"
    _tarball_file_ok "'"$tmp26"'/rel/EGSnrc_CLRP-egs_brachy-3.1.tar.gz" "" || echo "truncated:rejected"
    printf "%s" "[{\"draft\":false,\"tag_name\":\"egs_brachy-3.0\",\"assets\":[{\"name\":\"EGSnrc_CLRP-egs_brachy-3.0.tar.gz\",\"browser_download_url\":\"https://example/x\",\"digest\":\"sha256:abc123\"}]}]" \
        | _tarball_pick_asset_url clrp-code/EGSnrc_CLRP "" | sed -n 3p | sed "s/^/digest:/"
    ( EB_RELEASE_URL="file://$good" tarball_download_release >/dev/null 2>&1
      echo "download:$? $(ls "'"$tmp26"'/boot/.eb-setup/cache")"
      tarball_prune_downloads
      [[ -e "'"$tmp26"'/boot/.eb-setup/cache" ]] && echo "cache:left" || echo "cache:removed" )
    ( EB_RELEASE_URL="file://'"$tmp26"'/rel/EGSnrc_CLRP-egs_brachy-3.1.tar.gz" tarball_download_release 2>&1 \
        | grep -c "not a readable" | sed "s/^/truncated-download:/" )
    ls "'"$tmp26"'/boot/.eb-setup/cache" 2>/dev/null | wc -l | tr -d " " | sed "s/^/left-in-cache:/"
' 2>&1 || true)
rm -rf "$tmp26"
if echo "$out26" | grep -q '^sha:ok$' && echo "$out26" | grep -q '^badsha:rejected$' \
    && echo "$out26" | grep -q '^truncated:rejected$' && echo "$out26" | grep -q '^digest:abc123$' \
    && echo "$out26" | grep -q '^download:0 EGSnrc_CLRP-egs_brachy-3.0.tar.gz$' \
    && echo "$out26" | grep -q '^cache:removed$' \
    && echo "$out26" | grep -q '^truncated-download:1$' && echo "$out26" | grep -q '^left-in-cache:0$'; then
    ok 'downloads are verified, and removed once used'
else
    bad "downloads: $out26"
fi

# 27) what install does with a destination that is not empty
tmp27=$(mktemp -d)
mkdir -p "$tmp27/boot/scripts" "$tmp27/pay"
cp "$ROOT/eb-setup.sh" "$tmp27/boot/"; cp -R "$ROOT/scripts/lib" "$tmp27/boot/scripts/"
make_fake_tree "$tmp27/pay/EGSnrc_CLRP"
rm -rf "$tmp27/pay/EGSnrc_CLRP/HEN_HOUSE/specs/t.conf" "$tmp27/pay/EGSnrc_CLRP/egs_home"
echo 'EGS_RELEASE = x' > "$tmp27/pay/EGSnrc_CLRP/HEN_HOUSE/specs/release.mk"
echo shipped > "$tmp27/pay/EGSnrc_CLRP/HEN_HOUSE/file"
tar -czf "$tmp27/rel.tar.gz" -C "$tmp27/pay" EGSnrc_CLRP
# a) a release tree from an install that stopped before configure
cp -R "$tmp27/pay/EGSnrc_CLRP" "$tmp27/unfinished"; rm "$tmp27/unfinished/HEN_HOUSE/file"
: > "$tmp27/unfinished/.eb-setup-unpacking"
# e) a release tree without the installer's marker: an install that was moved
#    (its config names the old place), with a file the user edited
make_fake_tree "$tmp27/moved-from"; cp "$tmp27/pay/EGSnrc_CLRP/HEN_HOUSE/specs/release.mk" "$tmp27/moved-from/HEN_HOUSE/specs/"
echo edited > "$tmp27/moved-from/HEN_HOUSE/file"; mv "$tmp27/moved-from" "$tmp27/moved"
# b) a git checkout with work in it
mkdir -p "$tmp27/checkout/HEN_HOUSE" "$tmp27/checkout/.git"; echo mine > "$tmp27/checkout/HEN_HOUSE/file"
# c) a configured install, known to the shell through EGS_CONFIG
make_fake_tree "$tmp27/installed"; echo theirs > "$tmp27/installed/HEN_HOUSE/file"
out27=$(bash -c '
    cd "'"$tmp27"'/boot"
    export HOME="'"$tmp27"'/home" EB_MAX_REPO_ROOT_LEN=500
    t="'"$tmp27"'"
    # stops at configure (the stand-in tree has none), after unpacking
    ./eb-setup.sh install --from-tarball "$t/rel.tar.gz" --install-dir "$t/unfinished" 2>&1 | grep -c "unfinished install" | sed "s/^/a:/"
    echo "a-file:$(cat "$t/unfinished/HEN_HOUSE/file")"
    [[ -e "$t/unfinished/.eb-setup-unpacking" ]] && echo "a-marker:kept"
    # a first install that stops at configure, then a second one: it resumes
    ./eb-setup.sh install --from-tarball "$t/rel.tar.gz" --install-dir "$t/fresh" >/dev/null 2>&1
    [[ -e "$t/fresh/.eb-setup-unpacking" ]] && echo "f-marker:kept"
    ./eb-setup.sh install --from-tarball "$t/rel.tar.gz" --install-dir "$t/fresh" 2>&1 | grep -c "unfinished install" | sed "s/^/f:/"
    ./eb-setup.sh install --from-tarball "$t/rel.tar.gz" --install-dir "$t/checkout" 2>&1 | grep -c "is not empty" | sed "s/^/b:/"
    echo "b-file:$(cat "$t/checkout/HEN_HOUSE/file")"
    ./eb-setup.sh install --from-tarball "$t/rel.tar.gz" --install-dir "$t/moved" 2>&1 | grep -c "is not empty" | sed "s/^/e:/"
    echo "e-file:$(cat "$t/moved/HEN_HOUSE/file")"
    ./eb-setup.sh install --from-tarball "$t/rel.tar.gz" --install-dir "$t/installed" 2>&1 | grep -c "already installed in" | sed "s/^/c:/"
    # the bootstrap knows of the installed tree through EGS_CONFIG: a new
    # install somewhere else must fetch the release, not copy that tree
    rm -rf "$t/boot/.eb-setup"
    export EGS_CONFIG="$t/installed/HEN_HOUSE/specs/t.conf"
    EB_RELEASE_URL="file://$t/rel.tar.gz" ./eb-setup.sh install --install-dir "$t/new" >"$t/log-d" 2>&1
    echo "d:$(grep -c "bootstrap installer" "$t/log-d") copied=$(grep -c "installing release tree" "$t/log-d") file=$(cat "$t/new/HEN_HOUSE/file" 2>/dev/null)"
    ./eb-setup.sh install --dry-run --install-dir "$t/never" >/dev/null 2>&1
    [[ -e "$t/never" ]] && echo "dry:created" || echo "dry:nothing"
' 2>&1 || true)
if echo "$out27" | grep -q '^a:1$' && echo "$out27" | grep -q '^a-file:shipped$' \
    && echo "$out27" | grep -q '^a-marker:kept$' \
    && echo "$out27" | grep -q '^f-marker:kept$' && echo "$out27" | grep -q '^f:1$' \
    && echo "$out27" | grep -q '^b:1$' && echo "$out27" | grep -q '^b-file:mine$' \
    && echo "$out27" | grep -q '^c:1$' \
    && echo "$out27" | grep -q '^e:1$' && echo "$out27" | grep -q '^e-file:edited$' \
    && echo "$out27" | grep -q '^d:1 copied=0 file=shipped$' \
    && echo "$out27" | grep -q '^dry:nothing$'; then
    ok 'install resumes its own unfinished tree and never unpacks over anything else'
else
    bad "install into a used destination: $out27 $(tail -n 5 "$tmp27/log-d" 2>/dev/null)"
fi
rm -rf "$tmp27"

# 28) no release information (network down): the run stops there, also in a dry run
tmp28=$(mktemp -d)
make_fake_tree "$tmp28/inst"
mkdir -p "$tmp28/bin"
printf '#!/bin/sh\necho "curl: (6) could not resolve host" >&2\nexit 6\n' > "$tmp28/bin/curl"
chmod +x "$tmp28/bin/curl"
out28=$(bash -c '
    cd "'"$tmp28"'/inst"
    export HOME="'"$tmp28"'/home" PATH="'"$tmp28"'/bin:$PATH"
    ./eb-setup.sh update --dry-run 2>&1; echo "dry-rc:$?"
    ./eb-setup.sh update --yes 2>&1;     echo "rc:$?"
' 2>&1 || true)
rm -rf "$tmp28"
if echo "$out28" | grep -q '^dry-rc:1$' && echo "$out28" | grep -q '^rc:1$' \
    && echo "$out28" | grep -q 'could not fetch GitHub releases' \
    && ! echo "$out28" | grep -q 'dry-run complete' && ! echo "$out28" | grep -q 'downloading release'; then
    ok 'update stops when the release list cannot be fetched'
else
    bad "update without network: $out28"
fi

# 29) install never unpacks into a directory that holds something else, and a
#     relative --install-dir gives an install that builds
tmp29=$(mktemp -d)
mkdir -p "$tmp29/boot/scripts" "$tmp29/pay" "$tmp29/mine/scripts"
cp "$ROOT/eb-setup.sh" "$tmp29/boot/"; cp -R "$ROOT/scripts/lib" "$tmp29/boot/scripts/"
pay29="$tmp29/pay/EGSnrc_CLRP"
make_fake_tree "$pay29"
rm -rf "$pay29/HEN_HOUSE/specs/t.conf" "$pay29/egs_home"
mkdir -p "$pay29/HEN_HOUSE/scripts" "$pay29/HEN_HOUSE/log"
echo 'release readme' > "$pay29/README.md"
# the build fails unless it finds its config from where make runs
printf 'all:\n\t@test -f "$$EGS_CONFIG"\n' > "$pay29/HEN_HOUSE/user_codes/egs_brachy/egs_brachy/Makefile"
# stand-in for configure: writes absolute paths, as the real one does
cat > "$pay29/HEN_HOUSE/scripts/configure" <<'CONF'
#!/bin/sh
hh="$(cd "$(pwd)/$(dirname "$0")/.." && pwd)"
printf 'my_machine = t\nHEN_HOUSE = %s/\n' "$hh" > "$hh/specs/t.conf"
mkdir -p "$hh/../egs_home"
printf 'EGS_HOME: %s/egs_home/\n' "$(cd "$hh/.." && pwd)" > "$hh/log/configure-1.log"
CONF
chmod +x "$pay29/HEN_HOUSE/scripts/configure"
tar -czf "$tmp29/rel.tar.gz" -C "$tmp29/pay" EGSnrc_CLRP
echo 'my project' > "$tmp29/mine/README.md"; echo mine > "$tmp29/mine/scripts/run.sh"
out29=$(bash -c '
    t="'"$tmp29"'"; cd "$t"
    export HOME="$t/home" EB_MAX_REPO_ROOT_LEN=500
    ./boot/eb-setup.sh install --yes --from-tarball "$t/rel.tar.gz" --install-dir "$t/mine" >"$t/log-a" 2>&1
    echo "a:rc=$? $(grep -c "is not empty" "$t/log-a") readme=$(cat "$t/mine/README.md") hh=$([[ -e "$t/mine/HEN_HOUSE" ]] && echo yes || echo no)"
    ./boot/eb-setup.sh install --yes --from-tarball "$t/rel.tar.gz" --install-dir rel/inst >"$t/log-b" 2>&1
    echo "b:rc=$? $(grep -c "install complete" "$t/log-b") list=$(grep -c "^README.md$" "$t/rel/inst/.eb-setup-release-files" 2>/dev/null) marker=$([[ -e "$t/rel/inst/.eb-setup-unpacking" ]] && echo left || echo removed)"
    grep -q "EGS_CONFIG=\"$t/rel/inst/HEN_HOUSE/specs/t.conf\"" "$t/rel/inst/eb-env.sh" && echo "b-env:absolute"
' 2>&1 || true)
if echo "$out29" | grep -q '^a:rc=1 1 readme=my project hh=no$' \
    && echo "$out29" | grep -q '^b:rc=0 1 list=1 marker=removed$' && echo "$out29" | grep -q '^b-env:absolute$'; then
    ok 'install leaves an unrelated directory alone; a relative --install-dir works'
else
    bad "install destination: $out29 $(tail -n 5 "$tmp29"/log-* 2>/dev/null)"
fi
rm -rf "$tmp29"

# 30) tarball update removes the files the new release no longer ships, from
#     HEN_HOUSE and (through sync) from EGS_HOME, and nothing else
tmp30=$(mktemp -d)
inst30="$tmp30/inst"; eb30=HEN_HOUSE/user_codes/egs_brachy/egs_brachy
make_fake_tree "$inst30"
echo old > "$inst30/$eb30/dropped.cpp"; echo v1 > "$inst30/$eb30/version"
mkdir -p "$inst30/HEN_HOUSE/data/olddir"; echo old > "$inst30/HEN_HOUSE/data/olddir/gone.dat"
# directories of the old release that are files in the new one
mkdir -p "$inst30/HEN_HOUSE/swap" "$inst30/$eb30/sw"
echo old > "$inst30/HEN_HOUSE/swap/a.dat"; echo old > "$inst30/$eb30/sw/a.h"
mkdir -p "$tmp30/pay"; cp -R "$inst30" "$tmp30/pay/EGSnrc_CLRP"; pay30="$tmp30/pay/EGSnrc_CLRP"
# the installed release's list, as its tarball shipped it; with entries a
# damaged list could have, which must never be acted on
( cd "$inst30" && { find . -type f | sed 's|^\./||'; echo 'egs_home/my.egsinp'; echo '../outside.txt'; \
    echo 'HEN_HOUSE/specs/t.conf'; } | LC_ALL=C sort > "$tmp30/list" && mv "$tmp30/list" .eb-setup-release-files )
echo outside > "$tmp30/outside.txt"
echo mine > "$inst30/egs_home/my.egsinp"; echo mine > "$inst30/HEN_HOUSE/data/my-own.dat"
( cd "$inst30" && ./eb-setup.sh sync --yes >/dev/null 2>&1 ) || true
rm -rf "$pay30/egs_home" "$pay30/$eb30/dropped.cpp" "$pay30/HEN_HOUSE/data" "$pay30/HEN_HOUSE/specs/t.conf"
echo v2 > "$pay30/$eb30/version"; echo new > "$pay30/$eb30/added.cpp"
rm -rf "$pay30/HEN_HOUSE/swap" "$pay30/$eb30/sw"
echo 'a file' > "$pay30/HEN_HOUSE/swap"; echo 'a file' > "$pay30/$eb30/sw"
tar -czf "$tmp30/EGSnrc_CLRP-egs_brachy-2.0.tar.gz" -C "$tmp30/pay" EGSnrc_CLRP
out30=$(bash -c '
    t="'"$tmp30"'"; eb="'"$eb30"'"; cd "$t/inst"
    ./eb-setup.sh update --yes --from-tarball "$t/EGSnrc_CLRP-egs_brachy-2.0.tar.gz" >"$t/log" 2>&1
    echo "rc:$? version=$(cat egs_home/egs_brachy/version)"
    echo "hen_house:$([[ -e $eb/dropped.cpp ]] && echo kept || echo removed) $([[ -e HEN_HOUSE/data/olddir ]] && echo dir-kept || echo dir-removed)"
    echo "egs_home:$([[ -e egs_home/egs_brachy/dropped.cpp ]] && echo kept || echo removed)"
    echo "backup:$(cat .eb-setup/removed-*/$eb/dropped.cpp 2>/dev/null)"
    echo "own:$(cat egs_home/my.egsinp) $(cat HEN_HOUSE/data/my-own.dat) $(cat "$t/outside.txt") conf=$(grep -c "^my_machine = t" HEN_HOUSE/specs/t.conf)"
    echo "list:$(grep -c "dropped.cpp" .eb-setup-release-files) $(grep -c "added.cpp" .eb-setup-release-files)"
    echo "swap:$(cat HEN_HOUSE/swap) / $(cat egs_home/egs_brachy/sw)"
' 2>&1 || true)
if echo "$out30" | grep -q '^rc:0 version=v2$' \
    && echo "$out30" | grep -q '^hen_house:removed dir-removed$' \
    && echo "$out30" | grep -q '^egs_home:removed$' && echo "$out30" | grep -q '^backup:old$' \
    && echo "$out30" | grep -q '^own:mine mine outside conf=1$' \
    && echo "$out30" | grep -q '^list:0 1$' \
    && echo "$out30" | grep -q '^swap:a file / a file$'; then
    ok 'tarball update removes files dropped from the release, keeps everything else'
else
    bad "tarball update, dropped files: $out30 $(tail -n 5 "$tmp30/log" 2>/dev/null)"
fi
rm -rf "$tmp30"

# 31) git update: a stash that conflicts with the update is an error, not a
#     silent success; update and install in an existing checkout do not move
#     submodules other than egs_brachy
tmp31=$(mktemp -d)
out31=$(
    export GIT_CONFIG_GLOBAL=/dev/null GIT_CONFIG_COUNT=3
    export GIT_CONFIG_KEY_0=protocol.file.allow GIT_CONFIG_VALUE_0=always
    export GIT_CONFIG_KEY_1=user.name GIT_CONFIG_VALUE_1=tester
    export GIT_CONFIG_KEY_2=user.email GIT_CONFIG_VALUE_2=tester@example.invalid
    set +e
    cd "$tmp31"
    git init -q -b main eb.git
    ( cd eb.git && mkdir egs_brachy && printf 'all:\n\t@true\n' > egs_brachy/Makefile \
        && echo v1 > egs_brachy/version && git add -A && git commit -qm v1 )
    git init -q -b main tool.git
    ( cd tool.git && echo t1 > tool.txt && git add -A && git commit -qm t1 )
    make_fake_tree "$tmp31/EGSnrc_CLRP.git"
    up="$tmp31/EGSnrc_CLRP.git"; work="$tmp31/work"; sub=HEN_HOUSE/user_codes/egs_brachy
    rm -rf "$up/$sub" "$up/egs_home" "$up/HEN_HOUSE/specs/t.conf"
    ( cd "$up" && git init -q -b egs_brachy \
        && cp "$ROOT/.gitignore" .gitignore && echo built-with >> .gitignore \
        && echo tracked > notes.txt \
        && git submodule -q add ../eb.git "$sub" && git submodule -q add ../tool.git third-party/tool \
        && git add -A && git commit -qm one ) >/dev/null 2>&1
    git clone -q --recurse-submodules "$up" "$work" >/dev/null 2>&1
    printf 'my_machine = t\nHEN_HOUSE = %s/HEN_HOUSE/\n' "$work" > "$work/HEN_HOUSE/specs/t.conf"
    mkdir -p "$work/egs_home"
    cd "$work"
    # a commit of the user's in another submodule (detached, on no branch)
    ( cd third-party/tool && echo mine > tool.txt && git commit -qam mine )
    tool_before=$(git -C third-party/tool rev-parse HEAD)
    EB_MAX_REPO_ROOT_LEN=500 ./eb-setup.sh install --yes >"$tmp31/log-install" 2>&1
    echo "install:rc=$? $([[ "$(git -C third-party/tool rev-parse HEAD)" == "$tool_before" ]] && echo unmoved || echo moved)"
    # upstream and the user change the same line
    ( cd "$up" && echo upstream > notes.txt && git commit -qam up )
    echo local > notes.txt
    ./eb-setup.sh update --stash --yes >"$tmp31/log" 2>&1
    echo "rc=$? built=$([[ -e HEN_HOUSE/egs++/built-with ]] && echo yes || echo no) complete=$(grep -c 'update complete' "$tmp31/log") named=$(grep -c 'warning:   notes.txt' "$tmp31/log") stashes=$(git stash list | wc -l | tr -d ' ')"
    [[ "$(git -C third-party/tool rev-parse HEAD)" == "$tool_before" ]] && echo "tool:unmoved" || echo "tool:moved"
)
if echo "$out31" | grep -q '^rc=1 built=no complete=0 named=1 stashes=1$' && echo "$out31" | grep -q '^tool:unmoved$' \
    && echo "$out31" | grep -q '^install:rc=0 unmoved$'; then
    ok 'git update: a conflicting stash is reported as an error; other submodules stay'
else
    bad "git update, stash conflict: $out31 $(tail -n 8 "$tmp31"/log* 2>/dev/null)"
fi
rm -rf "$tmp31"

# 32) a sync with a long list of changed files gets past its preview
tmp32=$(mktemp -d)
make_fake_tree "$tmp32"
dir32="$tmp32/HEN_HOUSE/user_codes/egs_brachy/egs_brachy/lib/geometry/sources/some_long_directory_name"
mkdir -p "$dir32"
for k in $(seq 1 4000); do echo a > "$dir32/source_file_number_$k.geom"; done
( cd "$tmp32" && ./eb-setup.sh sync --yes >/dev/null 2>&1 ) || true
for f in "$dir32"/*; do echo b > "$f"; done
out32=$(cd "$tmp32" && { ./eb-setup.sh sync --yes >"$tmp32/log" 2>&1; echo "rc=$?"; \
    echo "shown=$(grep -c '^    lib/' "$tmp32/log") synced=$(cat egs_home/egs_brachy/lib/geometry/sources/some_long_directory_name/source_file_number_1.geom)"; })
if echo "$out32" | grep -q '^rc=0$' && echo "$out32" | grep -q '^shown=30 synced=b$'; then
    ok 'sync with 4000 changed files: preview of 30, sync done'
else
    bad "sync with a long preview: $out32 $(tail -n 3 "$tmp32/log" 2>/dev/null)"
fi
rm -rf "$tmp32"

# 33) build-release-tarball.sh refuses a staging name that is a path
out33=$(EB_INSTALL_TREE_NAME=../elsewhere "$ROOT/scripts/build-release-tarball.sh" 9.9.9-test 2>&1; echo "rc=$?")
if echo "$out33" | grep -q 'must be a plain directory name' && echo "$out33" | grep -q '^rc=1$'; then
    ok 'build-release-tarball.sh rejects a path in EB_INSTALL_TREE_NAME'
else
    bad "build-release-tarball.sh staging name: $out33"
fi

# 34) git update and the user's work: an egs_brachy submodule with commits on
#     no branch, or on a branch, is not moved (also with submodule.recurse set);
#     --stash puts changes back before the build, staged ones as staged;
#     --strict passes with only configure's files untracked
tmp34=$(mktemp -d)
out34=$(
    export GIT_CONFIG_GLOBAL=/dev/null GIT_CONFIG_COUNT=3
    export GIT_CONFIG_KEY_0=protocol.file.allow GIT_CONFIG_VALUE_0=always
    export GIT_CONFIG_KEY_1=user.name GIT_CONFIG_VALUE_1=tester
    export GIT_CONFIG_KEY_2=user.email GIT_CONFIG_VALUE_2=tester@example.invalid
    set +e
    cd "$tmp34"
    git init -q -b main eb.git
    ( cd eb.git && mkdir egs_brachy && printf 'all:\n\t@true\n' > egs_brachy/Makefile \
        && echo v1 > egs_brachy/version && git add -A && git commit -qm v1 )
    make_fake_tree "$tmp34/EGSnrc_CLRP.git"
    up="$tmp34/EGSnrc_CLRP.git"; work="$tmp34/work"; sub=HEN_HOUSE/user_codes/egs_brachy
    rm -rf "$up/$sub" "$up/egs_home" "$up/HEN_HOUSE/specs/t.conf"
    ( cd "$up" && git init -q -b egs_brachy \
        && cp "$ROOT/.gitignore" .gitignore && echo built-with >> .gitignore \
        && echo tracked > notes.txt && printf 'l1\nl2\nl3\nl4\nl5\nl6\nl7\nl8\n' > lines.txt \
        && git submodule -q add ../eb.git "$sub" && git add -A && git commit -qm one ) >/dev/null 2>&1
    git clone -q --recurse-submodules "$up" "$work" >/dev/null 2>&1
    printf 'my_machine = t\nHEN_HOUSE = %s/HEN_HOUSE/\n' "$work" > "$work/HEN_HOUSE/specs/t.conf"
    mkdir -p "$work/egs_home"
    cd "$work"
    # upstream: a new egs_brachy commit ($1 = shell command making the change), pinned by EGSnrc_CLRP
    bump() {
        ( cd "$tmp34/eb.git" && eval "$1" && git add -A && git commit -qm next ) >/dev/null 2>&1
        ( cd "$up" && git -C "$sub" pull -q origin main && git commit -qam bump ) >/dev/null 2>&1
    }

    # a) a commit of the user's in the submodule, detached, on no branch
    ( cd "$sub" && echo mine > egs_brachy/mine.cpp && git add -A && git commit -qm mine )
    mine=$(git -C "$sub" rev-parse HEAD)
    bump 'echo v2 > egs_brachy/version'
    ./eb-setup.sh update --yes >"$tmp34/log-a" 2>&1
    echo "a:rc=$? warned=$(grep -c 'on no branch' "$tmp34/log-a") $([[ "$(git -C "$sub" rev-parse HEAD)" == "$mine" ]] && echo kept || echo moved)"

    # b) the same with submodule.recurse set, which makes "git pull" move submodules
    bump 'echo v3 > egs_brachy/version'
    GIT_CONFIG_COUNT=4 GIT_CONFIG_KEY_3=submodule.recurse GIT_CONFIG_VALUE_3=true \
        ./eb-setup.sh update --yes >"$tmp34/log-b" 2>&1
    echo "b:rc=$? warned=$(grep -c 'on no branch' "$tmp34/log-b") $([[ "$(git -C "$sub" rev-parse HEAD)" == "$mine" ]] && echo kept || echo moved)"

    # c) the submodule on a branch of the user's
    git -C "$sub" switch -q -c my-work
    ./eb-setup.sh update --yes >"$tmp34/log-c" 2>&1
    echo "c:rc=$? warned=$(grep -c "on branch 'my-work'" "$tmp34/log-c") $([[ "$(git -C "$sub" rev-parse HEAD)" == "$mine" ]] && echo kept || echo moved)"

    # d) --stash: an edit in the submodule and a staged change in EGSnrc_CLRP
    git submodule -q update >/dev/null 2>&1
    echo local > "$sub/egs_brachy/version"
    echo staged >> notes.txt; git add notes.txt
    bump 'echo new > egs_brachy/new.txt'
    ./eb-setup.sh update --stash --yes >"$tmp34/log-d" 2>&1
    echo "d:rc=$? built=$(cat egs_home/egs_brachy/version) new=$(cat egs_home/egs_brachy/new.txt 2>/dev/null) notes=[$(git status --short notes.txt)] stashes=$(git stash list | wc -l | tr -d ' ')"

    git -C "$sub" checkout -q egs_brachy/version; git reset -q --hard

    # f) EGSnrc_CLRP pins an egs_brachy commit that is on no branch or tag
    #    (only on a pull request ref): it is not the user's, and the next
    #    update moves the submodule on
    ( cd "$tmp34/eb.git" && git config uploadpack.allowAnySHA1InWant true && git checkout -q --detach \
        && echo v5 > egs_brachy/version && git commit -qam v5 && git update-ref refs/pull/1/head HEAD \
        && git checkout -q main ) >/dev/null 2>&1
    pr=$(git -C "$tmp34/eb.git" rev-parse refs/pull/1/head)
    ( cd "$up" && git -C "$sub" fetch -q origin refs/pull/1/head && git -C "$sub" checkout -q "$pr" \
        && git commit -qam pin ) >/dev/null 2>&1
    ./eb-setup.sh update --yes >"$tmp34/log-f1" 2>&1
    echo "f1:rc=$? built=$(cat egs_home/egs_brachy/version)"
    ( cd "$tmp34/eb.git" && echo v6 > egs_brachy/version && git commit -qam v6 ) >/dev/null 2>&1
    ( cd "$up" && git -C "$sub" fetch -q origin main && git -C "$sub" checkout -q FETCH_HEAD \
        && git commit -qam pin2 ) >/dev/null 2>&1
    ./eb-setup.sh update --yes >"$tmp34/log-f2" 2>&1
    echo "f2:rc=$? built=$(cat egs_home/egs_brachy/version) warned=$(grep -c 'on no branch' "$tmp34/log-f2")"

    # g) a staged change two lines from one the update makes: git merges it
    #    into the file but cannot stage it again, and update says so
    sed 's/^l4$/l4 mine/' lines.txt > lines.new && mv lines.new lines.txt; git add lines.txt
    ( cd "$up" && sed 's/^l2$/l2 up/' lines.txt > lines.new && mv lines.new lines.txt && git commit -qam lines ) >/dev/null 2>&1
    ./eb-setup.sh update --stash --yes >"$tmp34/log-g" 2>&1
    echo "g:rc=$? said=$(grep -c 'no longer staged' "$tmp34/log-g") lines=[$(git status --short lines.txt)] l2=$(sed -n 2p lines.txt) l4=$(sed -n 4p lines.txt)"
    git reset -q --hard

    # e) --strict: the files written by configure are untracked in every
    #    configured checkout and do not count; any other untracked file does
    mkdir -p HEN_HOUSE/egs++/view; echo x > HEN_HOUSE/egs++/view/Makefile_t
    ./eb-setup.sh update --strict --yes >"$tmp34/log-e1" 2>&1; echo "e1:rc=$?"
    echo junk > junk.txt
    ./eb-setup.sh update --strict --yes >"$tmp34/log-e2" 2>&1
    echo "e2:rc=$? $(grep -c 'untracked files (--strict)$' "$tmp34/log-e2") listed=$(grep -c '^  junk.txt$' "$tmp34/log-e2")"
)
if echo "$out34" | grep -q '^a:rc=0 warned=1 kept$' && echo "$out34" | grep -q '^b:rc=0 warned=1 kept$' \
    && echo "$out34" | grep -q '^c:rc=0 warned=1 kept$' \
    && echo "$out34" | grep -q '^d:rc=0 built=local new=new notes=\[M  notes.txt\] stashes=0$' \
    && echo "$out34" | grep -q '^f1:rc=0 built=v5$' && echo "$out34" | grep -q '^f2:rc=0 built=v6 warned=0$' \
    && echo "$out34" | grep -q '^g:rc=0 said=1 lines=\[ M lines.txt\] l2=l2 up l4=l4 mine$' \
    && echo "$out34" | grep -q '^e1:rc=0$' && echo "$out34" | grep -q '^e2:rc=2 1 listed=1$'; then
    ok "git update: the user's submodule commits stay, --stash is built in, --strict works"
else
    bad "git update and the user's work: $out34 $(tail -n 6 "$tmp34"/log-* 2>/dev/null)"
fi
rm -rf "$tmp34"

# 35) --install-dir on update names the tree to work on (the bootstrap installer
#     would otherwise update the tree it remembers)
tmp35=$(mktemp -d)
mkdir -p "$tmp35/boot/scripts" "$tmp35/boot/.eb-setup" "$tmp35/pay" "$tmp35/home"
cp "$ROOT/eb-setup.sh" "$tmp35/boot/"; cp -R "$ROOT/scripts/lib" "$tmp35/boot/scripts/"
make_fake_tree "$tmp35/one"; make_fake_tree "$tmp35/two"
make_fake_tree "$tmp35/pay/EGSnrc_CLRP"
rm -rf "$tmp35/pay/EGSnrc_CLRP/egs_home" "$tmp35/pay/EGSnrc_CLRP/HEN_HOUSE/specs/t.conf"
echo v2 > "$tmp35/pay/EGSnrc_CLRP/HEN_HOUSE/user_codes/egs_brachy/egs_brachy/version"
tar -czf "$tmp35/EGSnrc_CLRP-egs_brachy-2.0.tar.gz" -C "$tmp35/pay" EGSnrc_CLRP
echo "$tmp35/one" > "$tmp35/boot/.eb-setup/install-root"
out35=$(bash -c '
    t="'"$tmp35"'"; cd "$t/boot"; export HOME="$t/home"
    ./eb-setup.sh update --yes --install-dir "$t/two" --from-tarball "$t/EGSnrc_CLRP-egs_brachy-2.0.tar.gz" >"$t/log" 2>&1
    echo "rc=$? one=[$(cat "$t/one/egs_home/egs_brachy/version" 2>/dev/null)] two=[$(cat "$t/two/egs_home/egs_brachy/version" 2>/dev/null)]"
    ./eb-setup.sh check --install-dir "$t/two" 2>&1 | grep -c "$t/two/HEN_HOUSE/specs/t.conf" | sed "s/^/check:/"
    echo more > "$t/two/HEN_HOUSE/user_codes/egs_brachy/egs_brachy/more.txt"
    ./eb-setup.sh sync --yes --install-dir "$t/two" >/dev/null 2>&1
    echo "sync:rc=$? two=[$(cat "$t/two/egs_home/egs_brachy/more.txt" 2>/dev/null)] one=[$(ls "$t/one/egs_home" | tr -d "\n")]"
    # a relative path is stored in its plain absolute form
    ( cd "$t/one" && "$t/boot/eb-setup.sh" env --dry-run --install-dir ../two 2>&1 | grep "export EGS_CONFIG=" | head -1 | sed "s|$t|T|;s/^ *//" )
    ./eb-setup.sh update --yes --install-dir "$t/nowhere" --from-tarball "$t/EGSnrc_CLRP-egs_brachy-2.0.tar.gz" 2>&1 | grep -c "no EGSnrc_CLRP tree in" | sed "s/^/missing:/"
' 2>&1 || true)
if echo "$out35" | grep -q '^rc=0 one=\[\] two=\[v2\]$' && echo "$out35" | grep -q '^missing:1$' \
    && echo "$out35" | grep -Eq '^check:[1-9]' && echo "$out35" | grep -q '^sync:rc=0 two=\[more\] one=\[\]$' \
    && echo "$out35" | grep -q '^export EGS_CONFIG="T/two/HEN_HOUSE/specs/t.conf"$'; then
    ok '--install-dir on update, check, sync and env works on the tree it names'
else
    bad "update --install-dir: $out35 $(tail -n 5 "$tmp35/log" 2>/dev/null)"
fi
rm -rf "$tmp35"

# 36) sync also removes a symlink that egs_brachy no longer ships
tmp36=$(mktemp -d)
make_fake_tree "$tmp36"
src36="$tmp36/HEN_HOUSE/user_codes/egs_brachy/egs_brachy"
echo a > "$src36/a.cpp"; ln -s a.cpp "$src36/alias.cpp"
out36=$(cd "$tmp36" && {
    ./eb-setup.sh sync --yes >/dev/null 2>&1; echo "first:$? $([[ -L egs_home/egs_brachy/alias.cpp ]] && echo link || echo nolink)"
    rm "$src36/alias.cpp"
    ./eb-setup.sh sync --yes >/dev/null 2>&1; echo "second:$? $([[ -L egs_home/egs_brachy/alias.cpp ]] && echo link || echo nolink) a=$(cat egs_home/egs_brachy/a.cpp)"
})
rm -rf "$tmp36"
if echo "$out36" | grep -q '^first:0 link$' && echo "$out36" | grep -q '^second:0 nolink a=a$'; then
    ok 'sync removes a symlink dropped from egs_brachy'
else
    bad "sync and a dropped symlink: $out36"
fi

# 37) a configure that fails after it has written its config: the install is
#     still unfinished (the marker stays), install runs configure again, and a
#     later update clears the marker so that the tree is never unpacked over
tmp37=$(mktemp -d)
mkdir -p "$tmp37/boot/scripts" "$tmp37/pay"
cp "$ROOT/eb-setup.sh" "$tmp37/boot/"; cp -R "$ROOT/scripts/lib" "$tmp37/boot/scripts/"
pay37="$tmp37/pay/EGSnrc_CLRP"
make_fake_tree "$pay37"
rm -rf "$pay37/HEN_HOUSE/specs/t.conf" "$pay37/egs_home"
mkdir -p "$pay37/HEN_HOUSE/scripts" "$pay37/HEN_HOUSE/log"
echo shipped > "$pay37/HEN_HOUSE/file"
# stand-in for configure: writes its config, then fails on request
cat > "$pay37/HEN_HOUSE/scripts/configure" <<'CONF'
#!/bin/sh
hh="$(cd "$(pwd)/$(dirname "$0")/.." && pwd)"
printf 'my_machine = t\nHEN_HOUSE = %s/\n' "$hh" > "$hh/specs/t.conf"
mkdir -p "$hh/../egs_home"
printf 'EGS_HOME: %s/egs_home/\n' "$(cd "$hh/.." && pwd)" > "$hh/log/configure-1.log"
echo ran >> "$hh/log/configure-runs"
[ -z "$EB_TEST_CONFIGURE_FAIL" ] || exit 1
CONF
chmod +x "$pay37/HEN_HOUSE/scripts/configure"
tar -czf "$tmp37/EGSnrc_CLRP-egs_brachy-1.0.tar.gz" -C "$tmp37/pay" EGSnrc_CLRP
out37=$(bash -c '
    t="'"$tmp37"'"; cd "$t/boot"; tb="$t/EGSnrc_CLRP-egs_brachy-1.0.tar.gz"
    export HOME="$t/home" EB_MAX_REPO_ROOT_LEN=500
    m() { [[ -e "$1/.eb-setup-unpacking" ]] && echo marker || echo nomarker; }
    # a) configure fails late; a dry run changes nothing; install again finishes
    EB_TEST_CONFIGURE_FAIL=1 ./eb-setup.sh install --yes --from-tarball "$tb" --install-dir "$t/a" >"$t/log-a1" 2>&1
    echo "a1:rc=$? $(m "$t/a") conf=$([[ -f "$t/a/HEN_HOUSE/specs/t.conf" ]] && echo yes || echo no)"
    ./eb-setup.sh install --dry-run --from-tarball "$tb" --install-dir "$t/a" >/dev/null 2>&1
    echo "a2:$(m "$t/a")"
    ./eb-setup.sh install --yes --from-tarball "$tb" --install-dir "$t/a" >"$t/log-a3" 2>&1
    echo "a3:rc=$? $(m "$t/a") runs=$(grep -c ran "$t/a/HEN_HOUSE/log/configure-runs") again=$(grep -c "running it again" "$t/log-a3")"
    # b) configure fails late, the user goes on with update: the marker goes,
    #    and the tree, moved and edited, is not taken for an unfinished install
    EB_TEST_CONFIGURE_FAIL=1 ./eb-setup.sh install --yes --from-tarball "$tb" --install-dir "$t/b" >/dev/null 2>&1
    ( cd "$t/b" && ./eb-setup.sh update --yes --from-tarball "$tb" >"$t/log-b1" 2>&1; echo "b1:rc=$? $(m "$t/b")" )
    echo edited > "$t/b/HEN_HOUSE/file"; mv "$t/b" "$t/b-moved"
    ./eb-setup.sh install --yes --from-tarball "$tb" --install-dir "$t/b-moved" >"$t/log-b2" 2>&1
    echo "b2:rc=$? $(grep -c "is not empty" "$t/log-b2") file=$(cat "$t/b-moved/HEN_HOUSE/file")"
' 2>&1 || true)
if echo "$out37" | grep -q '^a1:rc=1 marker conf=yes$' && echo "$out37" | grep -q '^a2:marker$' \
    && echo "$out37" | grep -q '^a3:rc=0 nomarker runs=2 again=1$' \
    && echo "$out37" | grep -q '^b1:rc=0 nomarker$' \
    && echo "$out37" | grep -q '^b2:rc=1 1 file=edited$'; then
    ok 'install after a late configure failure: finished by install, or cleared by update'
else
    bad "late configure failure: $out37 $(tail -n 4 "$tmp37"/log-* 2>/dev/null)"
fi
rm -rf "$tmp37"

# 38) sync: a directory that is a file in the new version, with a file of the
#     user's in it, stops sync with a message; nothing of the user's is touched
tmp38=$(mktemp -d)
make_fake_tree "$tmp38"
src38="$tmp38/HEN_HOUSE/user_codes/egs_brachy/egs_brachy"
mkdir -p "$src38/sw"; echo a > "$src38/sw/a.h"
out38=$(cd "$tmp38" && {
    ./eb-setup.sh sync --yes >/dev/null 2>&1
    echo mine > egs_home/egs_brachy/sw/mine.egsinp
    rm -rf "$src38/sw"; echo 'a file' > "$src38/sw"
    ./eb-setup.sh sync --yes >"$tmp38/log" 2>&1
    echo "blocked:rc=$? $(grep -c 'move them somewhere else' "$tmp38/log") mine=$(cat egs_home/egs_brachy/sw/mine.egsinp)"
    mv egs_home/egs_brachy/sw/mine.egsinp egs_home/
    ./eb-setup.sh sync --yes >/dev/null 2>&1
    echo "after:rc=$? sw=$(cat egs_home/egs_brachy/sw) mine=$(cat egs_home/mine.egsinp)"
})
rm -rf "$tmp38"
if echo "$out38" | grep -q '^blocked:rc=1 1 mine=mine$' && echo "$out38" | grep -q '^after:rc=0 sw=a file mine=mine$'; then
    ok "sync stops, with a message, at a directory of the user's that is now a file"
else
    bad "sync and a directory in the way: $out38"
fi

# 39) a build that succeeds but gives a program that cannot start (compilers
#     that do not go together): sync stops and says so instead of reporting a
#     working installation, check reports it, and install then runs configure
#     again and rebuilds from the start
tmp39=$(mktemp -d)
make_fake_tree "$tmp39"
src39="$tmp39/HEN_HOUSE/user_codes/egs_brachy/egs_brachy"
# stand-in for egs_brachy: aborts at once while egs_home/broken exists,
# otherwise answers as the real one does to an input file that is not there
printf '#!/bin/sh\n[ ! -f "$EGS_HOME/broken" ] || kill -ABRT $$\necho "no such input file"; exit 1\n' > "$src39/exe.sh"
printf 'all:\n\t@mkdir -p "$$EGS_HOME/bin/t" && cp exe.sh "$$EGS_HOME/bin/t/egs_brachy" && chmod +x "$$EGS_HOME/bin/t/egs_brachy"\nclean:\n\t@echo cleaned >> "$$EGS_HOME/cleaned"\n' > "$src39/Makefile"
mkdir -p "$tmp39/HEN_HOUSE/scripts" "$tmp39/HEN_HOUSE/log" "$tmp39/HEN_HOUSE/egs++/dso/t"
echo old > "$tmp39/HEN_HOUSE/egs++/dso/t/old.o"
# an object of the earlier build that make clean does not reach
mkdir -p "$tmp39/egs_home/egs_brachy/part"; echo old > "$tmp39/egs_home/egs_brachy/part/old.o"
cat > "$tmp39/HEN_HOUSE/scripts/configure" <<'CONF'
#!/bin/sh
hh="$(cd "$(pwd)/$(dirname "$0")/.." && pwd)"
printf 'my_machine = t\nHEN_HOUSE = %s/\n' "$hh" > "$hh/specs/t.conf"
printf 'EGS_HOME: %s/egs_home/\n' "$(cd "$hh/.." && pwd)" > "$hh/log/configure-1.log"
echo ran >> "$hh/log/configure-runs"
CONF
chmod +x "$tmp39/HEN_HOUSE/scripts/configure"
out39=$(cd "$tmp39" && {
    export HOME="$tmp39/home" EB_MAX_REPO_ROOT_LEN=500
    m() { [[ -e .eb-setup-unpacking ]] && echo marker || echo nomarker; }
    touch egs_home/broken
    ./eb-setup.sh sync --yes >log-1 2>&1
    echo "broken:rc=$? $(m) msg=$(grep -c 'was compiled, but it does not start' log-1) sig=$(grep -c 'signal 6' log-1) done=$(grep -c 'sync complete' log-1) fix=$(grep -c 'install --install-dir' log-1)"
    ./eb-setup.sh check >log-2 2>&1
    echo "check:$(grep -c 'built but does not start' log-2)"
    rm egs_home/broken
    ./eb-setup.sh install --yes --install-dir "$tmp39" >log-3 2>&1
    echo "fixed:rc=$? $(m) runs=$(grep -c ran HEN_HOUSE/log/configure-runs) old=$([[ -e HEN_HOUSE/egs++/dso/t/old.o ]] && echo kept || echo gone) cleaned=$(grep -c cleaned egs_home/cleaned 2>/dev/null) obj=$([[ -e egs_home/egs_brachy/part/old.o ]] && echo kept || echo gone) starts=$(grep -c 'egs_brachy starts' log-3)"
    ./eb-setup.sh check >log-4 2>&1
    echo "check2:$(grep -c 'Fully installed' log-4)"
    ls egs_home/egs_brachy | grep -c 'eb-setup-start-check' | sed 's/^/left:/'
} 2>&1 || true)
if echo "$out39" | grep -q '^broken:rc=1 marker msg=1 sig=1 done=0 fix=1$' && echo "$out39" | grep -q '^check:1$' \
    && echo "$out39" | grep -q '^fixed:rc=0 nomarker runs=1 old=gone cleaned=1 obj=gone starts=1$' \
    && echo "$out39" | grep -q '^check2:1$' && echo "$out39" | grep -q '^left:0$'; then
    ok 'a built egs_brachy that cannot start: reported, and fixed by install'
else
    bad "egs_brachy that cannot start: $out39 $(tail -n 5 "$tmp39"/log-* 2>/dev/null)"
fi
rm -rf "$tmp39"

# 40) --non-interactive: configure's questions are answered with its defaults,
#     an existing configuration is overwritten, and --egs-home reaches it
if command -v expect >/dev/null 2>&1; then
    tmp40=$(mktemp -d)
    make_fake_tree "$tmp40"
    mkdir -p "$tmp40/HEN_HOUSE/scripts" "$tmp40/HEN_HOUSE/log" "$tmp40/eh"
    touch "$tmp40/.eb-setup-unpacking"
    # stand-in for configure: asks as the real one does, and asks again until
    # it is told to overwrite; it only works when started as ./configure
    cat > "$tmp40/HEN_HOUSE/scripts/configure" <<'CONF'
#!/bin/sh
hh="$(cd "$(pwd)/$(dirname "$0")/.." && pwd)"
printf 'Press enter to continue.\n' >&2; read a
printf 'Input fortran compiler:   [f77] ' >&2; read f; echo "f77=[$f]" > "$hh/log/answers"
while true; do
    printf 'Choose a configuration name:   [t.conf] ' >&2; read a
    printf 'Do you want to overwrite ? (yes/no) ' >&2; read yn
    echo "overwrite=[$yn]" >> "$hh/log/answers"
    [ "$yn" = yes ] && break
done
printf 'Do you want to finalize for you? (yes/no): ' >&2; read a; echo "finalize=[$a]" >> "$hh/log/answers"
printf 'Choose a directory for your user codes:   [%s] ' "$EGS_HOME" >&2; read a
printf 'Choose 1 (all), 2 (some) or 3 (none):   [3] ' >&2; read a; echo "codes=[$a]" >> "$hh/log/answers"
printf 'my_machine = t\nHEN_HOUSE = %s/\n' "$hh" > "$hh/specs/t.conf"
printf 'EGS_HOME: %s/\n' "${EGS_HOME%/}" > "$hh/log/configure-1.log"
[ ! -f "$hh/log/fail" ] || exit 3
CONF
    chmod +x "$tmp40/HEN_HOUSE/scripts/configure"
    out40=$(cd "$tmp40" && {
        export HOME="$tmp40/home" EB_MAX_REPO_ROOT_LEN=500
        ./eb-setup.sh install --yes --non-interactive --install-dir "$tmp40" --egs-home "$tmp40/eh" >log-1 2>&1 </dev/null
        echo "a:rc=$? $(tr '\n' ' ' < HEN_HOUSE/log/answers)done=$(grep -c 'install complete' log-1) home=$(grep -c "detected EGS_HOME=.*/eh/" log-1)"
        touch .eb-setup-unpacking HEN_HOUSE/log/fail
        ./eb-setup.sh install --yes --non-interactive --install-dir "$tmp40" --egs-home "$tmp40/eh" >log-2 2>&1 </dev/null
        echo "b:rc=$? failed=$(grep -c 'EGSnrc configure failed' log-2) done=$(grep -c 'install complete' log-2)"
    } 2>&1 || true)
    if echo "$out40" | grep -q '^a:rc=0 f77=\[\] overwrite=\[yes\] finalize=\[yes\] codes=\[\] done=1 home=1$' \
        && echo "$out40" | grep -q '^b:rc=1 failed=1 done=0$'; then
        ok '--non-interactive answers configure and reports its failure'
    else
        bad "--non-interactive: $out40 $(tail -n 8 "$tmp40"/log-* 2>/dev/null)"
    fi
    rm -rf "$tmp40"
else
    ok '--non-interactive (not run: the expect command is not installed)'
fi

# 41) --jobs: the number of jobs reaches every make and configure; without it
#     EGS_MAKE_JOBS counts, then all processors; a bad value stops the script
tmp41=$(mktemp -d)
make_fake_tree "$tmp41/t"
mkdir -p "$tmp41/bin" "$tmp41/t/HEN_HOUSE/scripts" "$tmp41/t/HEN_HOUSE/log"
# a make that writes down how it was called
printf '#!/bin/sh\necho "$*" >> "%s/calls"\nexec %s "$@"\n' "$tmp41" "$(command -v make)" > "$tmp41/bin/make"
cat > "$tmp41/t/HEN_HOUSE/scripts/configure" <<'CONF'
#!/bin/sh
hh="$(cd "$(pwd)/$(dirname "$0")/.." && pwd)"
echo "$EGS_MAKE_JOBS" > "$hh/log/jobs"
printf 'my_machine = t\nHEN_HOUSE = %s/\n' "$hh" > "$hh/specs/t.conf"
printf 'EGS_HOME: %s/egs_home/\n' "$(cd "$hh/.." && pwd)" > "$hh/log/configure-1.log"
CONF
chmod +x "$tmp41/bin/make" "$tmp41/t/HEN_HOUSE/scripts/configure"
ncpu41=$(nproc 2>/dev/null || sysctl -n hw.ncpu)
out41=$(cd "$tmp41/t" && {
    export HOME="$tmp41/home" EB_MAX_REPO_ROOT_LEN=500 PATH="$tmp41/bin:$PATH"
    unset EGS_MAKE_JOBS
    # the -j of the last make call
    last_j() { tail -n 1 "$tmp41/calls" | sed 's/ -C.*//'; }
    ./eb-setup.sh sync --yes --jobs 3 >/dev/null 2>&1; echo "option:rc=$? $(last_j)"
    EGS_MAKE_JOBS=2 ./eb-setup.sh sync --yes >/dev/null 2>&1; echo "variable:$(last_j)"
    EGS_MAKE_JOBS=2 ./eb-setup.sh sync --yes --jobs 5 >/dev/null 2>&1; echo "both:$(last_j)"
    ./eb-setup.sh sync --yes >/dev/null 2>&1; echo "default:$(last_j)"
    for j in 0 abc 2.5; do
        ./eb-setup.sh sync --yes --jobs $j >log-bad 2>&1; echo "bad:rc=$? $(grep -c 'must be a positive integer' log-bad)"
    done
    # commands that compile nothing do not look at it
    for c in check env; do
        EGS_MAKE_JOBS=0 ./eb-setup.sh $c >log-bad 2>&1 || true
        echo "unused:$(grep -c 'must be a positive integer' log-bad)"
    done
    touch .eb-setup-unpacking
    ./eb-setup.sh install --yes --jobs 4 --install-dir "$tmp41/t" >/dev/null 2>&1 </dev/null
    echo "configure:$(cat HEN_HOUSE/log/jobs)"
} 2>&1 || true)
if echo "$out41" | grep -q '^option:rc=0 -j 3$' && echo "$out41" | grep -q '^variable:-j 2$' \
    && echo "$out41" | grep -q '^both:-j 5$' && echo "$out41" | grep -q "^default:-j $ncpu41\$" \
    && [[ "$(echo "$out41" | grep -c '^bad:rc=1 1$')" == 3 ]] \
    && [[ "$(echo "$out41" | grep -c '^unused:0$')" == 2 ]] && echo "$out41" | grep -q '^configure:4$'; then
    ok '--jobs reaches make and configure'
else
    bad "--jobs: $out41"
fi
rm -rf "$tmp41"

# 42) sync does not copy what make left in the source folder: the copies would
#     look newer than the source files. Objects that an earlier sync copied are
#     moved to the backup directory, and those built in EGS_HOME stay
tmp42=$(mktemp -d)
make_fake_tree "$tmp42"
src42="$tmp42/HEN_HOUSE/user_codes/egs_brachy/egs_brachy"
dst42="$tmp42/egs_home/egs_brachy"
mkdir -p "$src42/lib" "$src42/sub" "$dst42"
echo new > "$src42/a.cpp"; echo F > "$src42/lib/keep.F"; echo flags > "$src42/lib/build_flags.md"
for f in a_t.o a_t.obj sub/b_t.o egsnrc_t.F egsnrc_t.mortlst mortjob.mortran build_flags_t.txt; do
    echo source > "$src42/$f"
done
echo home > "$dst42/a_t.o"; echo home > "$dst42/build_flags_t.txt"; echo copied > "$dst42/old_t.o"
echo old_t.o > "$dst42/.eb-setup-manifest"
out42=$(bash -c '
    cd "'"$tmp42"'"
    ./eb-setup.sh sync --yes >/dev/null 2>&1; echo "rc:$?"
    cd egs_home
    (cd egs_brachy && echo "files:$(find . -type f | LC_ALL=C sort | tr "\n" " ")")
    echo "home:$(cat egs_brachy/a_t.o) $(cat egs_brachy/build_flags_t.txt)"
    echo "backup:$(cd egs_brachy.pre-sync-* && find . -type f | tr "\n" " ")"
    echo "manifest:$(tr "\n" " " < egs_brachy/.eb-setup-manifest)"
' 2>&1 || true)
rm -rf "$tmp42"
if echo "$out42" | grep -q '^rc:0$' \
    && echo "$out42" | grep -q '^files:\./\.eb-setup-manifest \./Makefile \./a\.cpp \./a_t\.o \./build_flags_t\.txt \./lib/build_flags\.md \./lib/keep\.F $' \
    && echo "$out42" | grep -q '^home:home home$' \
    && echo "$out42" | grep -q '^backup:\./old_t\.o $' \
    && echo "$out42" | grep -q '^manifest:Makefile a\.cpp lib/build_flags\.md lib/keep\.F $'; then
    ok 'sync leaves out the files of a build in the source folder'
else
    bad "sync after a build in the source folder: $out42"
fi

echo "---"
printf '%d passed, %d failed\n' "$pass" "$fail"
(( fail == 0 ))
