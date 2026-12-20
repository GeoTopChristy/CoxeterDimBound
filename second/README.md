# A second implementation of the Part III checks

Use CPython 3.12 with assertions enabled. All programs in this directory
use the standard library. From the repository root, run

~~~sh
python -B -S second/run.py
~~~

The driver launches up to four workers. Keep the checkout writable and
run only one copy at a time. The inputs are in [partIII/](../partIII/).
No network connection, TeX installation, or separate data download is
needed. The two implementations can be run in either order.

The [verification index](CHECKS.md) links each stage to the corresponding
program or data table and lists the intermediate counts.

## What the program checks

The workers reconstruct candidate sets, inequalities and branch decisions
without importing the Python programs in `partIII/`. They share the
geometric hypotheses, numerical certificates and indexing conventions
of the first implementation. A failed search for multipliers cannot
justify eliminating a case. When a search uses floating point to propose
multipliers, the final comparison uses integer or rational bounds.

| Calculation | Starting points |
|---|---|
| Face projections and chain bounds for the reduction in dimension | [recursion](recursion/audit.py) |
| Ideal vertex links, exceptional factors and height intervals | [ideal](ideal/audit.py), [table checks](covered.py) |
| Connected finite vertex diagrams | [chains](chain_ref.py), [types B and D](connected/audit.py), [dimension 25](cone_ref.py) |
| Disconnected diagrams and initial price bounds | [initial lists](initials.py), [forest](forest/audit.py), [isolated directions](roots.py) |
| Branches and terminal certificates in dimensions 22 through 25 | [middle stages](middle.py), [late](late/), [tail](tail/) |
| Transitions, path checks and negative controls | [ledger](ledger.py), [paths](paths.py), [controls](adversarial.py) |

The full run also checks auxiliary calculations in dimensions 26 through
39 and separate calculations for the simply laced case. The geometric
arguments justifying the reductions and the ranges to enumerate are
mathematical inputs to the program.

## Reading a run

Each line from the driver gives the worker name, exit code and elapsed
seconds. A failed check raises an exception. See the corresponding file
in `second/logs/` for details. A successful full run produces the
following files locally under `second/`.

- `SUMMARY.json` gives the grouped counts. The initial labelled lists
  have 169454, 101338, 48899 and 23202 rows for dimensions 22 to 25.
- `ledger.tsv` records the 76 table transitions. The final two rows in
  each of `rim24` and `rim25` continue to the short-completion checks.
  The files `exits22.tsv` through `exits25.tsv` record the last stage
  for each original row.
- `paths.tsv` records the size and depth of trees for which the workers
  emit complete binary paths. The structural check of these paths repeats
  part of the verification. Its counts overlap those of the workers.
- `coverage.tsv` lists which workers read each input table or certificate
  file. `processes.tsv` indexes worker logs. These records track inputs
  and outputs separately from the mathematical checks.

To check an existing run again without repeating the enumeration, run
`python -B -S second/summary.py`. It compares file hashes and cross-checks
the counts. A fresh calculation requires `second/run.py`.
