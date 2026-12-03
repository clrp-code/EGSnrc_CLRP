#!/usr/bin/env bash
# Quick regression checks for eb-setup.sh — run before pushing feature/eb-setup.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"

pass=0
fail=0

ok()   { printf 'ok: %s\n' "$*"; pass=$((pass + 1)); }
bad()  { printf 'FAIL: %s\n' "$*" >&2; fail=$((fail + 1)); }

# 1) configure launcher dry-run (no doubled my_dir path)
out=$(unset EGS_CONFIG HEN_HOUSE EGS_HOME; ./eb-setup.sh install --dry-run 2>&1 || true)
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

# 6) configure log EGS_HOME wins over a conflicting --egs-home
resolve_out=$(bash -c '
    source "'"$ROOT"'/scripts/lib/common.sh"
    export EGS_CONFIG="'"$HOME"'/scratch/tarball-test/eb-release/HEN_HOUSE/specs/tarball.conf"
    EGS_HOME_OVERRIDE="/tmp/eb-setup-wrong-egs_home"
    resolve_paths
    echo "$EGS_HOME_RESOLVED"
' 2>&1)
if [[ -f "$HOME/scratch/tarball-test/eb-release/HEN_HOUSE/log/configure-tarball-marc.log" ]]; then
    log_home=$(grep -E '^EGS_HOME:[[:space:]]+' \
        "$HOME/scratch/tarball-test/eb-release/HEN_HOUSE/log/configure-tarball-marc.log" \
        | head -1 | sed -E 's/^EGS_HOME:[[:space:]]+//;s/[[:space:]]+$//')
    if [[ -n "$log_home" && "$resolve_out" == "${log_home%/}/" ]]; then
        ok 'resolve_paths prefers finalize log over --egs-home'
    else
        bad "resolve_paths should use configure log ($log_home), got: $resolve_out"
    fi
else
    ok 'resolve_paths configure-log test skipped (no tarball install)'
fi

# 7) pickup after configure (uses scratch install if present)
if [[ -f "$HOME/scratch/eb/HEN_HOUSE/specs/test.conf" ]]; then
    pickup_out=$(bash -c '
        source "'"$ROOT"'/scripts/lib/common.sh"
        HEN_HOUSE="'"$HOME"'/scratch/eb/HEN_HOUSE"
        REPO_ROOT="'"$HOME"'/scratch/eb"
        pickup_egsnrc_env_after_configure
        echo "$EGS_CONFIG_RESOLVED|$EGS_HOME_RESOLVED"
    ' 2>&1)
    if echo "$pickup_out" | grep -q 'specs/test.conf' && echo "$pickup_out" | grep -q 'egs_home'; then
        ok 'pickup_egsnrc_env_after_configure finds test.conf + egs_home'
    else
        bad "pickup failed: $pickup_out"
    fi
fi

# 8) eb-env.sh is EGSnrc-only (no CLRP bashrc additions)
env_out=$(bash -c '
    tmp=$(mktemp -d)
    mkdir -p "$tmp/HEN_HOUSE/scripts" "$tmp/HEN_HOUSE/specs"
    printf "my_machine = linux\nHEN_HOUSE = %s/HEN_HOUSE\n" "$tmp" > "$tmp/HEN_HOUSE/specs/test.conf"
    source "'"$ROOT"'/scripts/lib/common.sh"
    REPO_ROOT="$tmp"
    HEN_HOUSE="$tmp/HEN_HOUSE"
    EGS_CONFIG_RESOLVED="$tmp/HEN_HOUSE/specs/test.conf"
    EGS_HOME_RESOLVED="'"$HOME"'/scratch/egs_home/"
    emit_shell_setup >/dev/null
    cat "$tmp/eb-env.sh"
' 2>&1)
if echo "$env_out" | grep -q 'egsnrc_bashrc_additions' \
    && ! echo "$env_out" | grep -q 'clrp_bashrc_additions'; then
    ok 'eb-env.sh sources egsnrc_bashrc_additions only'
else
    bad "eb-env.sh should not reference clrp_bashrc_additions: $env_out"
fi

# 9) release tarball injects release.mk with EGS_RELEASE + both SHAs
if [[ -f "$ROOT/HEN_HOUSE/user_codes/egs_brachy/egs_brachy/Makefile" ]]; then
    rm_out="$("$ROOT/scripts/build-release-tarball.sh" 9.9.9-test 2>&1)" || true
    rel_mk="$ROOT/dist/EGSnrc_CLRP/HEN_HOUSE/specs/release.mk"
    if [[ -f "$rel_mk" ]] \
        && grep -q 'EGS_RELEASE.*9.9.9-test' "$rel_mk" \
        && grep -q 'EGS_CLRP_HASH' "$rel_mk" \
        && grep -q 'EGS_BRACHY_HASH' "$rel_mk"; then
        ok 'build-release-tarball.sh writes release.mk with dual SHAs'
        rm -rf "$ROOT/dist/EGSnrc_CLRP" \
               "$ROOT/dist/EGSnrc_CLRP-egs_brachy-9.9.9-test.tar.gz"
    else
        bad "build-release-tarball.sh release.mk: $rm_out"
    fi
else
    ok 'release.mk test skipped (egs_brachy submodule not initialized)'
fi

# 10) write_release_mk on git install tree
if [[ -d "$HOME/scratch/eb/.git" && -f "$HOME/scratch/eb/HEN_HOUSE/specs/test.conf" ]]; then
    wmk_out=$(bash -c '
        source "'"$ROOT"'/scripts/lib/common.sh"
        export EGS_CONFIG="'"$HOME"'/scratch/eb/HEN_HOUSE/specs/test.conf"
        resolve_paths
        write_release_mk
        cat "'"$HOME"'/scratch/eb/HEN_HOUSE/specs/release.mk"
    ' 2>&1)
    if echo "$wmk_out" | grep -q 'EGS_CLRP_HASH' && echo "$wmk_out" | grep -q 'EGS_BRACHY_HASH'; then
        ok 'write_release_mk writes dual SHAs on git install'
    else
        bad "write_release_mk: $wmk_out"
    fi
fi

# 11) is_release_install_tree detects extracted tarball layout
tree_out=$(bash -c '
    source "'"$ROOT"'/scripts/lib/common.sh"
    source "'"$ROOT"'/scripts/lib/tarball.sh"
    REPO_ROOT="'"$ROOT"'"
    is_release_install_tree && echo release || echo git
' 2>&1)
if [[ "$tree_out" == git ]]; then
    ok 'is_release_install_tree false on git dev tree'
else
    bad "is_release_install_tree should be false on git tree: $tree_out"
fi
fake_tree=$(mktemp -d)
mkdir -p "$fake_tree/HEN_HOUSE/specs"
touch "$fake_tree/eb-setup.sh" "$fake_tree/HEN_HOUSE/specs/unix.spec"
tree_out2=$(bash -c '
    source "'"$ROOT"'/scripts/lib/common.sh"
    source "'"$ROOT"'/scripts/lib/tarball.sh"
    REPO_ROOT="'"$fake_tree"'"
    is_release_install_tree && echo release || echo no
' 2>&1)
rm -rf "$fake_tree"
if [[ "$tree_out2" == release ]]; then
    ok 'is_release_install_tree true on fake release tree'
else
    bad "is_release_install_tree fake tree: $tree_out2"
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
    eb_out="$("$ROOT/scripts/build-eb-setup-tarball.sh" 9.9.9-eb-test 2>&1)" || true
    # List the archive into a variable first. With "tar | grep -q" under
    # pipefail, grep exits at the first match and tar can be killed while it
    # is still writing, which fails the test at random.
    eb_list="$(tar -tzf "$ROOT/dist/EGSnrc_CLRP-eb-setup-9.9.9-eb-test.tar.gz" 2>/dev/null || true)"
    if [[ "$eb_list" == *"/eb-setup.sh"* && "$eb_list" == *"/scripts/lib/tarball.sh"* ]]; then
        ok 'build-eb-setup-tarball.sh packs eb-setup.sh + scripts'
    else
        bad "build-eb-setup-tarball.sh: $eb_out"
    fi
    rm -rf "$ROOT/dist/EGSnrc_CLRP-eb-setup-9.9.9-eb-test" \
           "$ROOT/dist/EGSnrc_CLRP-eb-setup-9.9.9-eb-test.tar.gz"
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
    DRY_RUN=1 EB_RELEASE_URL=https://example/fake/EGSnrc_CLRP-egs_brachy-9.9.9.tar.gz \
        ./eb-setup.sh install 2>&1
' 2>&1 || true)
rm -rf "$boot16"
if echo "$boot_install_out" | grep -q 'bootstrap installer' \
    && echo "$boot_install_out" | grep -q "${HOME}/EGSnrc_CLRP"; then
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
if [[ "$log19" == "reached:[][no release line]" || "$log19" == "reached:[][]" ]]; then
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

echo "---"
printf '%d passed, %d failed\n' "$pass" "$fail"
(( fail == 0 ))
