# eb-setup: notes for maintainers

`eb-setup.sh` installs, updates and syncs egs_brachy for end users. This file
is for the people who change the script or cut a release. Users should read
the Installation section and the `eb-setup.sh` appendix of the
[egs_brachy user manual](https://clrp-code.github.io/egs_brachy/pdf/egs_brachy_user_manual.pdf),
or run `./eb-setup.sh help`.

## What is here

| File | Role |
|---|---|
| `../eb-setup.sh` | Entry point: parses the command line, sets the EXIT handler, calls one `cmd_*` function |
| `lib/common.sh` | Options, messages, `resolve_paths` (which tree, config and `EGS_HOME` this run is about), `eb-env.sh`, `release.mk` |
| `lib/detect.sh` | The `check` report and the "scenario" it prints |
| `lib/git_ops.sh` | `install` (all variants) and the git `update` |
| `lib/configure-defaults.exp` | `--non-interactive`: an `expect` script that answers `configure` with its defaults, started from `HEN_HOUSE/scripts` by `run_egsnrc_configure`. EGSnrc's own `configure.expect` is not used: it must be started from the top of the tree, clears `EGS_HOME` (so `--egs-home` is lost) and stops at an existing configuration (so `install` cannot run it again) |
| `lib/tarball.sh` | Release lookup and download, unpacking, the tarball `update` |
| `lib/sync.sh` | `sync`: copy egs_brachy from `HEN_HOUSE` to `EGS_HOME/egs_brachy` |
| `lib/dirty.sh` | Uncommitted changes in a git checkout: the checks, `--stash`, `--strict` |
| `build-release-tarball.sh` | Builds `dist/EGSnrc_CLRP-egs_brachy-VERSION.tar.gz` (the full tree, no `.git`) |
| `build-eb-setup-tarball.sh` | Builds `dist/EGSnrc_CLRP-eb-setup-VERSION.tar.gz` (the bootstrap installer: `eb-setup.sh` and `scripts/` only) |
| `build-test-tarballs.sh` | Builds two releases (`1.0.0-alpha.1` and `.2`) for trying install and update by hand |
| `test-eb-setup.sh` | The regression tests |

The script runs from three kinds of trees and must behave the same in each:
the bootstrap installer (no `HEN_HOUSE`), a release tree (has `HEN_HOUSE`, no
`.git`), and a git checkout of EGSnrc_CLRP. `is_eb_setup_bootstrap_tree`,
`is_release_install_tree` and a test for `.git` tell them apart.

## Rules the code must keep

These are the properties that reviews of this script kept finding broken.
Check a change against each of them.

1. **Only its own tree.** `resolve_paths` decides the tree once: the tree the
   script is in, the tree the bootstrap installer installed
   (`.eb-setup/install-root`), or the one named with `--install-dir`. An
   `EGS_CONFIG` or `EGS_HOME` from the environment is used only when it
   belongs to that tree. Users commonly have an NRC EGSnrc set up in their
   shell profile; the script must never pull, unpack or sync into it.
2. **The user's files are never deleted or overwritten without a copy.**
   - `EGS_HOME/egs_brachy` is also where users keep input and output files.
     `sync` touches only files that egs_brachy ships, and moves the old copy
     to `EGS_HOME/egs_brachy.pre-sync-DATE-TIME/` first.
   - `install` unpacks only into a directory that is new, empty, or carries
     its own marker.
   - The one exception, by design: a tarball update replaces changed release
     files in `HEN_HOUSE` without a copy. The manual says so.
3. **Git work is never lost.** `update` does not move an egs_brachy submodule
   that is on a branch or has commits on no branch, never touches other
   submodules, and pulls with `--ff-only` and without submodule recursion.
   Stashes are popped by their commit id, never by position.
4. **No success message over a broken state.** If a step fails, the script
   stops there with a non-zero status and says what to do. A run that stopped
   must be recoverable by running the same command again.
5. **`--dry-run` changes nothing.** No directory, no download, no marker
   removed.
6. **`make` decides what is compiled again.** `update` and `sync` call plain
   `make`, also when headers of egs++ have changed. An object that `make` does
   not compile again keeps the old layout of the classes, and can then give
   wrong results without any message. So the makefiles must list every header
   that an object uses. `HEN_HOUSE/egs++/tests/header_dependencies` checks this
   for egs++, egs_brachy, `egs_app`, `egs_cbct` and `egs_fac`. For the same
   reason, `sync` does not copy objects and other files that `make` left in the
   source folder (`EB_BUILD_PRODUCTS` in `lib/sync.sh`): the copies would get
   the current time.
7. **A build that succeeds is not a working installation.** `make` finishes
   with compilers that do not go together (on macOS: `gfortran` from one
   version of GCC, `g++` from another), and the program then aborts before
   it prints anything. After every build, `check_egs_brachy_starts` runs
   egs_brachy once with an input file that does not exist: a working
   program returns 1, one that cannot start is killed by a signal or not
   loaded (status 126 or more). On failure the script names the compilers,
   puts the install marker back, and prints the `install` command that runs
   `configure` again. That run removes the old egs++ objects and does
   `make clean` in `EGS_HOME/egs_brachy`, because `configure` and `make`
   would otherwise reuse objects from the old compilers. It also deletes
   the object files that `make clean` leaves (`_remove_built_objects`):
   `eb_iaeaphsp_source` has a Makefile of its own, and an object left there
   from another C++ compiler makes the link fail. The probe uses
   `-i`, not `-h`: egs_brachy without an input file crashes even when it
   is healthy.

## State the script keeps

| File | Where | Meaning |
|---|---|---|
| `.eb-setup-unpacking` | install tree | Install marker: present from the start of unpacking until `configure` has succeeded, and put back when the built egs_brachy cannot start (rule 7). Only a tree with it may be unpacked into again. `configure` writes its config before its last steps, so a config alone does not mean it finished. A completed `update` or `sync` removes a leftover marker. |
| `.eb-setup-release-files` | install tree, and shipped in the release tarball | The files of the installed release. A tarball update moves files on the old list that the new release lacks to `.eb-setup/removed-DATE-TIME/`, before it copies the new files. |
| `.eb-setup/update-incomplete` | install tree | A tarball update started and its builds have not succeeded. Makes the next `update` continue instead of saying "already at release". |
| `.eb-setup/install-root` | bootstrap installer | The tree this installer installed. |
| `.eb-setup/cache/` | next to the script | The release being downloaded. Removed after a successful run. |
| `.eb-setup-manifest` | `EGS_HOME/egs_brachy` | The files the last `sync` installed. A file on it that the source no longer has is stale and is moved to the backup directory. |
| `HEN_HOUSE/specs/release.mk` | install tree | Release version and the two commit hashes, as compiler flags. Shipped in the tarball; rewritten from git in a checkout. Also how `update` knows the installed release. |

The paths that an update must never write or remove are listed twice and must
stay in step: the `--exclude` options in `tarball_apply_to_repo` and the
patterns in `_release_removable` (both in `lib/tarball.sh`).

## Writing shell for this script

The script runs under `set -euo pipefail`, on macOS (bash 3.2, BSD tools,
openrsync) and on Linux (GNU tools). Things that have gone wrong:

- **No `head` on a pipe.** `cmd | head -30` kills the writer with SIGPIPE on
  long input, and `pipefail` makes that fatal. Use `sed -n '1,30p'`, or add
  `|| true` when only the first line of a short output is wanted.
- **`grep` with no match fails.** End such pipelines with `|| true`.
- **A function used as a condition** (`if f`, `f || ...`) runs with `set -e`
  off inside it. Functions that must stop the script call `die` or `exit`.
- **`die MESSAGE [STATUS]`** takes one message argument. Status 2 means "your
  checkout has local changes"; everything else is 1.
- **Do not parse git's messages.** They are translated. Ask with plumbing
  commands (`rev-parse`, `for-each-ref`, `diff --quiet`).
- **Relative paths.** `--install-dir` and `--egs-home` are made absolute when
  the command line is parsed, because they end up in `EGS_CONFIG` and
  `EGS_HOME`, which `make -C` reads from another directory.
- **`stat`, `sed -i`, `readlink -f`** differ between BSD and GNU. See `_mtime`
  for the pattern; avoid the other two.
- **Call make with `run_make`**, which adds the number of jobs (`--jobs`).
  `configure` gets that number through `EGS_MAKE_JOBS`.
- **Paths with spaces** occur. Quote everything; read lists with
  `while IFS= read -r`.

## Tests

```bash
bash scripts/test-eb-setup.sh
```

It takes about two minutes, needs no installation and no network, and works
on throw-away trees under the temporary directory. It does not run the real
`configure` or a real build: `make_fake_tree` builds the smallest tree the
script accepts, with stand-in makefiles.

- Add a test with every fix, and check that it fails without the fix.
- Git tests set `GIT_CONFIG_GLOBAL=/dev/null` and their own identity, so the
  developer's git configuration does not change the result.
- For temporary paths, set `EB_MAX_REPO_ROOT_LEN=500`: the 42-character limit
  on the install path would otherwise stop the script.

What the tests do not cover: a real `configure` and build, the real GitHub
download (they use `file://` URLs through `EB_RELEASE_URL`), the interactive
sync prompt, and Linux unless you run them there. Before a release, run the
tests and one real `./eb-setup.sh install` on Linux and on macOS.

Variables that help when testing by hand:

| Variable | Effect |
|---|---|
| `EB_RELEASE_URL` | Download this tarball (`file://` or `https://`) instead of asking GitHub |
| `EB_RELEASE_TAG` | Use this release instead of the latest |
| `EB_RELEASE_REPO` | Look for releases in another repository (default `clrp-code/EGSnrc_CLRP`) |
| `EB_MAX_REPO_ROOT_LEN` | Install path limit (default 42) |

## Building and releasing

`build-release-tarball.sh VERSION` copies the checkout, without `.git`, build
products and `egs_home/`, to `dist/EGSnrc_CLRP/`, writes `release.mk` and
`.eb-setup-release-files` into it, and packs it. The egs_brachy submodule must
be initialised. `build-eb-setup-tarball.sh VERSION` packs the installer and
writes the version to `.eb-setup-version`.

Releases are built by `.github/workflows/release-tarball.yml`, which calls
these two scripts when a tag `egs_brachy-VERSION` is pushed. The steps of a
release, and the branches they use, are in [RELEASING.md](../RELEASING.md).

The asset names are part of the interface: `_tarball_pick_asset_url` looks for
`EGSnrc_CLRP-egs_brachy-VERSION.tar.gz` and skips names containing `-src`.

When the behaviour of a command changes, update the built-in help
(`usage` in `lib/common.sh`) and the `eb-setup.sh` appendix of the user
manual.
