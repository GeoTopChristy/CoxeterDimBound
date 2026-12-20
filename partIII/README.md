# Part III verification

Use CPython 3.12 with assertions enabled. All checks in this directory
use the standard library. From the repository root, check the file hashes,
then replay all 197 entries in a temporary directory. Full replay can take
more than an hour.

~~~sh
python -B -S partIII/replay24.py --hash-only
python -B -S partIII/replay24.py
~~~

For a short check of the table transitions and the descent calculations, run

~~~sh
python -B -S partIII/replay24.py endcheck
~~~

The three scripts in [recursion/](recursion/) check the face calculations,
polynomial identities and chain bounds. [STATUS.md](STATUS.md) lists all
entry points for individual execution. Each entry runs from its own source
directory. Run the complete replay to check the arithmetic underlying the
transitions. The final routing check reads several expected logs.

| Calculation | Selected entry points |
|---|---|
| Ideal vertex links | cusp24to26.py, cuspcorner.py |
| Connected diagrams | idealhalf/path.py, wallscan.py, fantree.py |
| Disconnected diagrams | firstlow.py, start24.py, start25.py, startaudit.py |
| Dimension 22 | cragcheck.py, oakcheck.py |
| Dimension 23 | fanlast.py, top23.py |
| Dimension 24 | close24.py, shortend24.py |
| Dimension 25 | conecheck25.py, shortend25.py, spincheck25.py |

The JSON and TSV files contain numerical inputs, certificates and tables
of cases. The log files give expected outputs for comparison. Some programs
also generate intermediate data in a temporary directory. References in
source comments to working notes identify geometric arguments. The
mathematical interpretation of the local inequalities and the coverage
of the geometric cases require separate proofs.
