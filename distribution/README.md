# Public distribution

The public repository [ITALOccult/AstDyn](https://github.com/ITALOccult/AstDyn) contains only the
files listed in `allowlist.txt`, taken from the development repository. They are the library,
its tests, `ioccultcalc`, `bsp_info`, the data installer, the basic examples, the repeatable
validation and the documents. Nothing is copied by hand.

## Generating the branch `clean`

```bash
python3 distribution/make_clean_branch.py              # from HEAD onto the local branch clean
python3 distribution/make_clean_branch.py --dry-run    # only reports the tree it would write
```

The script builds the tree with git alone (a temporary index, `write-tree`, `commit-tree`), so
the same commit always gives the same tree. It stops when:

- a file in the allowlist does not exist;
- a text file contains a personal path (`/Users/<name>`, `/home/<name>`).

## The workflow `.github/workflows/distribution.yml`

It runs at every push to `main` of `manvalan/ITALOccultLibrary`, or by hand from the Actions tab.
It does these steps in order:

1. Regenerates `clean` and exports it.
2. Builds the export from scratch on macOS, with tests, examples and validation.
3. Installs the external data with `ioccultcalc_setup.py`. The ephemerides are cached between runs.
4. Runs the unit tests with the external data and then `run_validation.py`.
5. **Only if everything passed**, pushes `clean` and opens a pull request to `main` of
   `ITALOccult/AstDyn`, or comments on the one already open.

`clean` has its own history. So the PR commit has the `clean` tree with the public `main` as
its parent, and is pushed to the branch `distribution/update` of the public repository. The PR
shows exactly what changes in the public repository. It is never merged automatically.

## The secret `ITALOCCULT_PR_TOKEN`

Only an owner of the ITALOccult organisation can create it.

1. On GitHub, go to *Settings → Developer settings → Personal access tokens → Fine-grained tokens →
   Generate new token*.
2. Fill in:
   - **Resource owner**: `ITALOccult`. If the organisation requires approval for fine-grained
     tokens, approve it in the organisation settings under *Personal access tokens*.
   - **Repository access**: *Only select repositories* → `ITALOccult/AstDyn`.
   - **Permissions → Repository**: *Contents* read and write (to push `distribution/update`),
     and *Pull requests* read and write (to open the PR). *Metadata* read-only is added
     automatically.
   - **Expiration**: as short as is practical, for example 90 days. The workflow fails visibly
     when the token expires.
3. In `manvalan/ITALOccultLibrary`, go to *Settings → Secrets and variables → Actions → New
   repository secret*. Use the name `ITALOCCULT_PR_TOKEN` and paste the token as the value.

With *Contents* write access, the token could also push directly to `main`. The workflow never does
that, but the protection should not depend on the workflow: add a branch protection rule on `main`
of ITALOccult/AstDyn that requires a pull request.
