# Development and release process (CLRP)

This repository is EGSnrc with the CLRP additions needed by egs_brachy. The
full release checklist is in `RELEASING.md` of `clrp-code/egs_brachy`; this
file covers the part done here. Notes on the installer itself are in
`scripts/README.md`.

## Branches

| Branch | Purpose |
|---|---|
| `egs_brachy` | The last release. Default branch. `eb-setup.sh update` pulls it in git checkouts, so anything merged here reaches users at once. |
| `egs_brachy-develop` | Integration of work for the next release. |
| `master`, `develop` | Not used by CLRP. They are NRC's. |

Development work is done on a branch created from `egs_brachy-develop` and
proposed as a pull request against it.

Both CLRP branches are protected: every change is a pull request (no
approving review is required), and neither can be force-pushed or deleted.
`.github/CODEOWNERS` is NRC's file, so "require review from code owners" is
left off.

`egs_brachy` must never be rewritten (no force push): `eb-setup.sh update`
pulls with `--ff-only` and stops if the branch cannot be fast-forwarded.

## The egs_brachy submodule

`HEN_HOUSE/user_codes/egs_brachy` records one commit of
`clrp-code/egs_brachy`.

- On `egs_brachy-develop` it may point to any commit of egs_brachy
  `develop`. Move it forward when a change here depends on a change there,
  and before testing for a release. Do this in a pull request of its own or
  together with the change that needs it, and say so in the description.
- On `egs_brachy` it always points to a tagged release.

## Changes to EGSnrc itself

A fix or feature in EGSnrc code (egs++, Mortran sources, HEN_HOUSE data)
that is not specific to egs_brachy should also be proposed to NRC, as a pull
request against `develop` of `nrc-cnrc/EGSnrc`. It can be merged here first
when egs_brachy needs it before NRC's next release.

## Merging a new EGSnrc release

When NRC publishes a release (tag `v2027` on their `master`):

1. Create a branch from `egs_brachy-develop` and merge the NRC tag into it.
2. Resolve conflicts. For each CLRP change that NRC has since merged, take
   NRC's version.
3. Run the egs_brachy test suite and `scripts/test-eb-setup.sh`.
4. Open a pull request against `egs_brachy-develop`. Merge it with a merge
   commit, so NRC's history stays intact.

## Making a release

Do this after the release of `clrp-code/egs_brachy` has been tagged.

1. On a branch from `egs_brachy-develop`, move the submodule to the tagged
   commit of egs_brachy and open a pull request against
   `egs_brachy-develop`.
2. Optional test of the tarballs: run the "Release tarball" workflow by hand
   on that branch with the version as input
   (`gh workflow run release-tarball.yml --ref <branch> -f version=v2027`).
   It builds the tarballs as workflow artifacts and creates no release.
   Install from the artifact and run the test suite. The install path must be
   short (42 characters at most).
3. Merge the pull request of step 1.
4. Open a pull request from `egs_brachy-develop` into `egs_brachy`, titled
   "Release egs_brachy v2027". Merge it with "Create a merge commit". Do not
   squash or rebase.
5. Tag the merge commit and push the tag:
   `git tag -a egs_brachy-v2027 -m "egs_brachy v2027" && git push origin egs_brachy-v2027`.
   The workflow builds `EGSnrc_CLRP-egs_brachy-v2027.tar.gz`,
   `EGSnrc_CLRP-eb-setup-v2027.tar.gz` and a `-src` tarball, and creates the
   GitHub release.
6. Replace the generated body of the release with the release notes.
7. Bring the integration branch level with the release:
   `git switch egs_brachy-develop && git merge --ff-only origin/egs_brachy && git push`.
   This push needs an administrator: the protection of the branch lets
   administrators push, and a pull request cannot fast-forward.
8. Check the result: `./eb-setup.sh update` in an existing installation, and
   a new installation from the `eb-setup` tarball.

Rules for the tag:

- Use an annotated tag (`-a`). When a beta and the final release are on the
  same commit, `git describe` prefers an annotated tag, so a lightweight
  final tag would leave git checkouts showing the beta name.
- Keep the release name to 33 characters or fewer. It is compiled into a
  fixed-form Fortran line.
- A tag containing `alpha` or `beta` gives a draft pre-release, to be
  published by hand. `update` and `install` skip drafts but not published
  pre-releases.
- The names of the tarballs are part of the interface of `eb-setup.sh`. Do
  not change them without changing `scripts/lib/tarball.sh`.

## Fixes between releases

As in egs_brachy: branch from `egs_brachy`, pull request against
`egs_brachy`, tag `egs_brachy-v2026a`, then merge `egs_brachy` into
`egs_brachy-develop`. If the fix is in egs_brachy only, release it there
first, then move the submodule here in that pull request.

## v2026

`egs_brachy-develop` was created before v2026 was tagged, and work for the
next release was already merged into it. v2026 is therefore not released
from `egs_brachy-develop`: the submodule is moved to egs_brachy `v2026` on
`egs_brachy` (pull request), `egs_brachy-v2026` is tagged there, and
`egs_brachy` is then merged into `egs_brachy-develop`. The procedure above
applies from the release after v2026.

## Contributing

`README.md` is NRC's and is kept as it is, so that merging NRC releases does
not conflict. For CLRP work on this repository: create your branch from
`egs_brachy-develop` and open the pull request against `egs_brachy-develop`,
not `egs_brachy`, which holds the last release. Changes to egs_brachy itself
go to the `develop` branch of
[clrp-code/egs_brachy](https://github.com/clrp-code/egs_brachy).
