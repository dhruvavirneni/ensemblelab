# Releasing EnsembleLab

Releases are built and uploaded by `.github/workflows/release.yml` using PyPI
Trusted Publishing, so no API tokens are stored in the repository. Every
release goes to TestPyPI first, and nothing reaches the real PyPI until a
required reviewer approves the `pypi` environment in GitHub Actions.

PyPI and TestPyPI never accept the same version number twice, even after a
file is deleted. Treat every upload as permanent.

## One-time setup

1. Create accounts on [PyPI](https://pypi.org/account/register/) and
   [TestPyPI](https://test.pypi.org/account/register/) (they are separate) and
   turn on two-factor authentication for both.
2. On each site, add a pending trusted publisher under
   "Your account" > "Publishing" with:
   - PyPI project name: `ensemblelab`
   - Owner: `dhruvavirneni`
   - Repository name: `ensemblelab`
   - Workflow name: `release.yml`
   - Environment name: `testpypi` on TestPyPI, `pypi` on PyPI
3. In the GitHub repository, go to Settings > Environments and create:
   - `testpypi`, with no protection rules needed.
   - `pypi`, with "Required reviewers" set to yourself. Optionally restrict
     deployments to tags matching `v*`.

## Dry run (once, on the current 0.2.0 code)

This tests the pipeline itself before a real release.

1. In the Actions tab, open the `release` workflow, choose "Run workflow" on
   `main`. A manual run uploads to TestPyPI only and never to PyPI.
2. When it finishes, install from TestPyPI in a fresh environment. TestPyPI
   does not host rdkit, ase, or numpy, so dependencies come from the real
   PyPI:

   ```bash
   python -m venv /tmp/el-test
   source /tmp/el-test/bin/activate
   pip install --index-url https://test.pypi.org/simple/ \
       --extra-index-url https://pypi.org/simple/ ensemblelab==0.2.0
   python -c "import ensemblelab; e = ensemblelab.generate('CCO', n_confs=3); print(len(e.conformers))"
   ```

3. Check that the page at https://test.pypi.org/p/ensemblelab shows the README
   with working links.

If the dry run has to be repeated, TestPyPI will refuse 0.2.0 again. Run it
from a throwaway branch with a development version such as `0.2.1.dev1` in
`pyproject.toml`.

## Each release (for example 0.3.0)

1. On your release branch, update the version everywhere it appears:
   `pyproject.toml`, `CITATION.cff`, and the version badge in `README.md`.
   Move the `[Unreleased]` entries in `CHANGELOG.md` under the new version.
2. Merge the pull request into `main`.
3. Tag the merge commit and push the tag:

   ```bash
   git checkout main && git pull
   git tag -a v0.3.0 -m "EnsembleLab 0.3.0"
   git push origin v0.3.0
   ```

   The workflow fails early if the tag does not match the version in
   `pyproject.toml`.
4. The workflow builds, checks, and smoke-tests the distributions, then uploads
   them to TestPyPI. Install from TestPyPI as in the dry run (with
   `ensemblelab==0.3.0`) and check it works.
5. In the Actions tab, the `Publish to PyPI` job is waiting for review.
   Approve it, and the same files that went to TestPyPI are uploaded to PyPI.
   If something is wrong, reject it instead, fix it, and release a new patch
   version.
6. Optionally create a GitHub Release from the tag with the changelog notes.
