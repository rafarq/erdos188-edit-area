# A local edit-area bound for Erdős problem 188

This is a partial result about one specific coloring, not a solution of the problem or an improvement to the bounds on its answer. The starting point is [Hu and Liu's periodic coloring](https://github.com/pretzeledkoala/l2-lines), which avoids a red unit-distance pair and a blue unit-step progression of length 32.

The theorem concerns what it would take to modify that coloring so as to avoid length 31 instead. A red set with no red unit-distance pair that meets all the progressions in three specified translation patches must add and delete, separately, outer area at least `π · 0.00502241`, compared with Hu and Liu's red set. For replacements invariant under the original period lattice this holds per period cell. See [the proof, scope and attribution](local-obstruction.md).

## Verify the stated theorem

Run from this directory with any recent Python 3. Verification uses only the standard library.

```sh
mkdir -p data
curl -fsSL 'https://raw.githubusercontent.com/pretzeledkoala/l2-lines/e7938fa1e2ff7f25d544feacff2288eb9fcb7338/polygon-coloring/coloring-32.txt' -o data/hu-liu-coloring-32.txt
python3 verify_release.py
```

Expected first output line: `Verified theorem: 3 patches, radii 0.0521, 0.0372, 0.0304, 93 red and 93 blue disks.` The verifier checks the SHA-256 of the pinned upstream data before reading any geometry. If the data file is elsewhere, pass `--data PATH`. The two generic checkers can also be run separately:

```sh
python3 witness_disks.py --verify
python3 multipatch.py --verify
python3 test_verifier.py
```

The proof data are `witness-torus.json` and `multipatch.json`. Their geometric checks use arbitrary-precision integers, with no floating-point approximation. The pinned polygon file is third-party data, not a new construction, and is not included in this repository. The geometric theorem proved here does not depend on replaying the separate upstream 32-point avoidance certificate.

## Rebuild the certificates (optional)

The search uses NumPy and, for the raster screening below, SciPy. It is a finite heuristic, not evidence of optimality. The certificate hashes do not need to be matched to verify the theorem; if rebuilding, use temporary outputs to keep the checked files unchanged.

```sh
python3 witness_disks.py --certificate /tmp/erdos188-one.json
python3 multipatch.py --seeds screened-patches.json --certificate /tmp/erdos188-three.json
```

`screened-patches.json` saves the starting guesses that led to the two additional progressions. It is not used by `--verify`. The screening can be rerun from the pinned data with `python3 screen_periodic.py --power 21 --n 600 --out /tmp/erdos188-seeds.json`. The numerical screening and local optimization may vary by version; final candidates must pass the integer checker.

## References

- T. F. Bloom, [Erdős Problem 188](https://www.erdosproblems.com/188), for the exact question.
- R. Hoff, G. Hu and Y. Liu, [Euclidean Ramsey Theory for Lines and Finite Configurations](https://arxiv.org/html/2611.14131), for the seven-term unavoidability result and background.
- G. Hu and Y. Liu, [periodic coloring and certificates](https://github.com/pretzeledkoala/l2-lines), for the 32-avoiding construction and its own local saturation example.
