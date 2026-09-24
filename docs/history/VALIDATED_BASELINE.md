# Validated baseline

The current frozen dry-2D workflow baseline is:

`baselines/dry2d-v1.0.0-20260820/`

It was validated on systems181, 271, and 361 with all formal hard gates and 43
tests passing both before and after snapshotting. Treat that directory as
read-only. Continue development in the active mainline or a new directory, and
create a new versioned baseline only after rerunning the complete regression.

Verification command:

```bash
bash baselines/dry2d-v1.0.0-20260820/VERIFY.sh
```
