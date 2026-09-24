# First GitHub upload

This directory is a reviewed source staging tree. It is intentionally not a
Git repository yet.

Before the first commit:

1. confirm with Wuhan University and all contributors that the project can be
   released under Apache-2.0;
2. choose the final repository name and public/private visibility;
3. review `GITHUB_RELEASE_CHECKLIST.md`.

Apache-2.0 applies to CrossParGen only. BOSS is not included and remains governed by
the terms supplied by its developers. A user's right to run BOSS-dependent
CrossParGen backends is separate from the user's right to use CrossParGen itself.

After those decisions, initialize the local repository:

```bash
cd /path/to/CrossParGen
git init -b main
git config user.name "吕行"
git config user.email "YOUR_GITHUB_EMAIL_OR_NOREPLY_ADDRESS"
git add .
git status --short
git commit -m "Initial CrossParGen source release"
```

Create an empty repository named `CrossParGen` on GitHub. Do not initialize it with
a README, license, or `.gitignore`, because those files already exist locally.
Then connect and push it with SSH:

```bash
git remote add origin git@github.com:OWNER/CrossParGen.git
git remote -v
git push -u origin main
```

For HTTPS, replace the remote URL with
`https://github.com/OWNER/CrossParGen.git`. GitHub account passwords are not accepted
for Git operations; enter a personal access token when Git asks for the HTTPS
password. SSH is preferable on a regularly used workstation.

Do not add production trajectories, generated force-field packages, Conda
environments, licensed BOSS/ORCA files, BOSS parameter databases, or local
credentials to this source repository. Users of BOSS-dependent backends must
obtain their own properly authorized BOSS installation and provide `BOSSdir`.
Large validation datasets are deliberately excluded from this first source
release. They can later be published through a DOI-backed archive, with stable
checksums recorded in the repository.

Full internal numerical regressions can be enabled without committing their
fixtures:

```bash
export CROSSPARGEN_BOSS_REFERENCE_DIR=/authorized/path/to/reproduction_final_v2
export CROSSPARGEN_LIGPARGEN_REFERENCE_DIR=/authorized/path/to/ligpargen_reference
python -m pytest -q
```
