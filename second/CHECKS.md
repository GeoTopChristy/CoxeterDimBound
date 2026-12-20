# Verification index

Use the repository root as the working directory. The first three commands
below check the Part III input files, run the 197 original entries, and run
the separate implementation. Both implementations use CPython 3.12 and the
standard library. Leave assertions enabled.

~~~sh
python -B -S partIII/replay24.py --hash-only
python -B -S partIII/replay24.py
python -B -S second/run.py
~~~

For a shorter comparison of the tables and selected recorded outputs, run
`python -B -S partIII/replay24.py endcheck`. This skips the full certificate
replay. See [all entry points](../partIII/STATUS.md) and the
[second verifier](README.md) for details.

The earlier calculations have their own [environment and commands](../README.md).
The extension routines `possible_arm` and `safe_weight` are in
[diagram_checks.py](../supplementary/edge/verification/diagram_checks.py).
The [tree directory](../supplementary/tree/) contains the generator, records
and a separate certificate checker.

## Selected Part III entries

Each link below points to a program. To run a subset, pass the names without
the `.py` suffix after `python -B -S partIII/replay24.py`.

| Check | Entry points |
|---|---|
| Dimension reduction and final routing | [endcheck](../partIII/endcheck.py) |
| Ideal links and factor lists | [audit_ideal](../partIII/audit_ideal.py), [idealseed](../partIII/idealseed.py), [cuspcover](../partIII/cuspcover.py) |
| Supports and height bounds | [sphereaudit](../partIII/sphereaudit.py), [cuspcentre](../partIII/cuspcentre.py) |
| Multiple exceptional factors | [pairaudit](../partIII/pairaudit.py), [cuspmixed](../partIII/cuspmixed.py) |
| Single E8 without E7 | [cuspeight](../partIII/cuspeight.py) |
| Irreducible links and remaining products | [forkaudit](../partIII/forkaudit.py), [cuspcorner](../partIII/cuspcorner.py) |
| Connected diagrams | [wallscan](../partIII/wallscan.py), [fantree](../partIII/fantree.py), [fanearly](../partIII/fanearly.py), [fanpair](../partIII/fanpair.py), [fancycle](../partIII/fancycle.py), [fanlast](../partIII/fanlast.py) |
| Initial component bounds | [forestbase](../partIII/forestbase.py), [forestextra](../partIII/forestextra.py), [forestfeed](../partIII/forestfeed.py), [firstlow](../partIII/firstlow.py), [start24](../partIII/start24.py), [start25](../partIII/start25.py) |
| Refinement | [firstaudit](../partIII/firstaudit.py), [startaudit](../partIII/startaudit.py), [refinecheck22](../partIII/refinecheck22.py), [refinecheck23](../partIII/refinecheck23.py), [refineshort](../partIII/refineshort.py) |
| Pure walls and small blocks | [reduce24](../partIII/reduce24.py), [reduce25](../partIII/reduce25.py), [forcelow](../partIII/forcelow.py), [nine24](../partIII/nine24.py), [nine25](../partIII/nine25.py), [ordinary25](../partIII/ordinary25.py), [pairlow](../partIII/pairlow.py), [pair25](../partIII/pair25.py) |
| Intermediate checks | [sprigcheck](../partIII/sprigcheck.py), [sprigreview](../partIII/sprigreview.py), [basilreview](../partIII/basilreview.py), [orchidcheck](../partIII/orchidcheck.py), [orchidreview](../partIII/orchidreview.py) |
| Dimension 22 | [cragcheck](../partIII/cragcheck.py), [grovecheck](../partIII/grovecheck.py), [elmcheck](../partIII/elmcheck.py), [ash](../partIII/ash.py), [oakcheck](../partIII/oakcheck.py) |
| Dimension 23 | [fanlast](../partIII/fanlast.py), [top23](../partIII/top23.py) |
| Dimension 24 | [close24](../partIII/close24.py), [finite24](../partIII/finite24.py), [rim24](../partIII/rim24.py), [shortend24](../partIII/shortend24.py) |
| Dimension 25 | [conecheck25](../partIII/conecheck25.py), [finite25](../partIII/finite25.py), [rim25](../partIII/rim25.py), [shortend25](../partIII/shortend25.py), [spincheck25](../partIII/spincheck25.py) |

## Ideal links

Counts from [idealseed.log](../partIII/idealseed.log).

| Dimension | Initial | Variance test passed | Both tests passed |
|---|---:|---:|---:|
| 22 | 142414 | 18873 | 1424 |
| 23 | 218587 | 15957 | 1056 |
| 24 | 331969 | 13101 | 747 |
| 25 | 502237 | 10559 | 548 |

## Connected diagrams in dimensions 22 and 23

Entries count sets of walls in the linked tables. A dash means that
the previous table carries over unchanged.

| Program | 22 | 23 |
|---|---:|---:|
| [middle26](../partIII/middle26.py) | [107](../partIII/middle22.tsv) | [57](../partIII/middle23.tsv) |
| [earlylow](../partIII/earlylow.py) | [81](../partIII/early22.tsv) | [41](../partIII/early23.tsv) |
| [ball18](../partIII/ball18.py) | [77](../partIII/unit22.tsv) | [36](../partIII/unit23.tsv) |
| [fourlow](../partIII/fourlow.py) | [65](../partIII/four22.tsv) | [25](../partIII/four23.tsv) |
| [endpair23](../partIII/endpair23.py) | — | [16](../partIII/split23.tsv) |
| [seventeen23](../partIII/seventeen23.py) | — | [14](../partIII/seventeen23.tsv) |
| [armslow](../partIII/armslow.py) | [57](../partIII/arms22.tsv) | [10](../partIII/arms23.tsv) |
| [eighteen23](../partIII/eighteen23.py) | — | [8](../partIII/eighteen23.tsv) |
| [cycle23](../partIII/cycle23.py) | — | [7](../partIII/cycle23.tsv) |
| [leaf23](../partIII/leaf23.py) | — | [4](../partIII/leaf23.tsv) |
| [forklow](../partIII/forklow.py) | [51](../partIII/fork22.tsv) | [2](../partIII/fork23.tsv) |
| [lastc23](../partIII/lastc23.py) | [46](../partIII/lastc22.tsv) | [0](../partIII/lastc23.tsv) |

## Disconnected diagrams

These counts distinguish the branch label as well as the diagram. The
initial rows come from [firstlow](../partIII/firstlow.log),
[start24](../partIII/start24.log) and [start25](../partIII/start25.log).

| Dimension | all | low | ordinary | Total |
|---|---:|---:|---:|---:|
| 22 | 156449 | 8439 | 4566 | 169454 |
| 23 | 84813 | 11837 | 4688 | 101338 |
| 24 | 33099 | 12990 | 2810 | 48899 |
| 25 | 11022 | 11302 | 878 | 23202 |

### Table transitions

The full run of [ledger.py](ledger.py) writes `second/ledger.tsv`. The
following 76 entries give the input and output sizes. Each stage links to
its output table in `partIII/`. The final rows of `rim24` and `rim25` pass
to the short-completion checks. A count of remaining rows alone cannot
certify that any particular deletion was valid.

#### Dimension 22

| Output table | Input rows | Removed | Output rows | Relabelled |
|---|---:|---:|---:|---:|
| [first22](../partIII/first22.tsv) | 169454 | 163697 | 5757 | 0 |
| [refine22](../partIII/refine22.tsv) | 5757 | 3347 | 2410 | 0 |
| [together22](../partIII/together22.tsv) | 2410 | 528 | 1882 | 0 |
| [twins22](../partIII/twins22.tsv) | 1882 | 285 | 1597 | 0 |
| [force22](../partIII/force22.tsv) | 1597 | 519 | 1078 | 0 |
| [pair22](../partIII/pair22.tsv) | 1078 | 108 | 970 | 0 |
| [tiny22](../partIII/tiny22.tsv) | 970 | 380 | 590 | 0 |
| [weave22](../partIII/weave22.tsv) | 590 | 164 | 426 | 0 |
| [collar22](../partIII/collar22.tsv) | 426 | 23 | 403 | 0 |
| [arc22](../partIII/arc22.tsv) | 403 | 22 | 381 | 0 |
| [turn22](../partIII/turn22.tsv) | 381 | 27 | 354 | 0 |
| [truss22](../partIII/truss22.tsv) | 354 | 49 | 305 | 0 |
| [cuff22](../partIII/cuff22.tsv) | 305 | 10 | 295 | 0 |
| [knot22](../partIII/knot22.tsv) | 295 | 13 | 282 | 0 |
| [hinge22](../partIII/hinge22.tsv) | 282 | 56 | 226 | 0 |
| [pivot22](../partIII/pivot22.tsv) | 226 | 2 | 224 | 0 |
| [span22](../partIII/span22.tsv) | 224 | 53 | 171 | 0 |
| [brace22](../partIII/brace22.tsv) | 171 | 10 | 161 | 0 |
| [sprig22](../partIII/sprig22.tsv) | 161 | 49 | 112 | 0 |
| [gold22](../partIII/gold22.tsv) | 112 | 5 | 107 | 0 |
| [lilac22](../partIII/lilac22.tsv) | 107 | 9 | 98 | 0 |
| [iris22](../partIII/iris22.tsv) | 98 | 19 | 79 | 0 |
| [grove22](../partIII/grove22.tsv) | 79 | 23 | 56 | 0 |
| [elm22](../partIII/elm22.tsv) | 56 | 54 | 2 | 0 |
| [oak22](../partIII/oak22.tsv) | 2 | 2 | 0 | 0 |

#### Dimension 23

| Output table | Input rows | Removed | Output rows | Relabelled |
|---|---:|---:|---:|---:|
| [first23](../partIII/first23.tsv) | 101338 | 98541 | 2797 | 0 |
| [refine23](../partIII/refine23.tsv) | 2797 | 1671 | 1126 | 0 |
| [together23](../partIII/together23.tsv) | 1126 | 311 | 815 | 0 |
| [twins23](../partIII/twins23.tsv) | 815 | 325 | 490 | 0 |
| [force23](../partIII/force23.tsv) | 490 | 213 | 277 | 0 |
| [pair23](../partIII/pair23.tsv) | 277 | 42 | 235 | 0 |
| [tiny23](../partIII/tiny23.tsv) | 235 | 70 | 165 | 0 |
| [weave23](../partIII/weave23.tsv) | 165 | 57 | 108 | 0 |
| [collar23](../partIII/collar23.tsv) | 108 | 14 | 94 | 0 |
| [arc23](../partIII/arc23.tsv) | 94 | 7 | 87 | 0 |
| [turn23](../partIII/turn23.tsv) | 87 | 3 | 84 | 0 |
| [truss23](../partIII/truss23.tsv) | 84 | 24 | 60 | 0 |
| [cuff23](../partIII/cuff23.tsv) | 60 | 8 | 52 | 0 |
| [knot23](../partIII/knot23.tsv) | 52 | 9 | 43 | 0 |
| [hinge23](../partIII/hinge23.tsv) | 43 | 4 | 39 | 0 |
| [pivot23](../partIII/pivot23.tsv) | 39 | 2 | 37 | 0 |
| [anchor23](../partIII/anchor23.tsv) | 37 | 2 | 35 | 0 |
| [span23](../partIII/span23.tsv) | 35 | 6 | 29 | 0 |
| [brace23](../partIII/brace23.tsv) | 29 | 3 | 26 | 0 |
| [sprig23](../partIII/sprig23.tsv) | 26 | 11 | 15 | 0 |
| [gold23](../partIII/gold23.tsv) | 15 | 4 | 11 | 0 |
| [lilac23](../partIII/lilac23.tsv) | 11 | 4 | 7 | 0 |
| [iris23](../partIII/iris23.tsv) | 7 | 3 | 4 | 0 |
| [top23](../partIII/top23.tsv) | 4 | 4 | 0 | 0 |

#### Dimension 24

| Output table | Input rows | Removed | Output rows | Relabelled |
|---|---:|---:|---:|---:|
| [start24](../partIII/start24.tsv) | 48899 | 46003 | 2896 | 0 |
| [reduce24](../partIII/reduce24.tsv) | 2896 | 2025 | 871 | 0 |
| [together24](../partIII/together24.tsv) | 871 | 141 | 730 | 0 |
| [special24](../partIII/special24.tsv) | 730 | 7 | 723 | 0 |
| [nine24](../partIII/nine24.tsv) | 723 | 220 | 503 | 0 |
| [pair24](../partIII/pair24.tsv) | 503 | 116 | 387 | 0 |
| [axis24](../partIII/axis24.tsv) | 387 | 233 | 154 | 0 |
| [joint24](../partIII/joint24.tsv) | 154 | 92 | 62 | 0 |
| [link24](../partIII/link24.tsv) | 62 | 29 | 33 | 0 |
| [side24](../partIII/side24.tsv) | 33 | 15 | 18 | 0 |
| [rays24](../partIII/rays24.tsv) | 18 | 10 | 8 | 0 |
| [mix24](../partIII/mix24.tsv) | 8 | 4 | 4 | 0 |
| [rim24](../partIII/rim24.tsv) | 4 | 2 | 2 | 2 |

#### Dimension 25

| Output table | Input rows | Removed | Output rows | Relabelled |
|---|---:|---:|---:|---:|
| [start25](../partIII/start25.tsv) | 23202 | 22373 | 829 | 0 |
| [reduce25](../partIII/reduce25.tsv) | 829 | 609 | 220 | 0 |
| [together25](../partIII/together25.tsv) | 220 | 61 | 159 | 0 |
| [special25](../partIII/special25.tsv) | 159 | 3 | 156 | 0 |
| [nine25](../partIII/nine25.tsv) | 156 | 31 | 125 | 0 |
| [ordinary25](../partIII/ordinary25.tsv) | 125 | 26 | 99 | 0 |
| [pair25](../partIII/pair25.tsv) | 99 | 17 | 82 | 0 |
| [joint25](../partIII/joint25.tsv) | 82 | 30 | 52 | 0 |
| [last16](../partIII/last16.tsv) | 52 | 9 | 43 | 0 |
| [tri25](../partIII/tri25.tsv) | 43 | 11 | 32 | 0 |
| [rank25](../partIII/rank25.tsv) | 32 | 8 | 24 | 0 |
| [rays25](../partIII/rays25.tsv) | 24 | 12 | 12 | 0 |
| [small25](../partIII/small25.tsv) | 12 | 8 | 4 | 0 |
| [rim25](../partIII/rim25.tsv) | 4 | 2 | 2 | 2 |

### Selected checks on the final tables

| Entry | Counts from the corresponding logs |
|---|---|
| [grove](../partIII/grove.log) | 23 trees, 260 joint checks |
| [elm](../partIII/elmcheck.log) | 54 trees, 879 joint checks, 3240 positions |
| [ash](../partIII/ash.log) | 387 trees in two diagrams |
| [finite24](../partIII/finite24.log), [rim24](../partIII/rim24.log) | 253 and 124 trees |
| [finite25](../partIII/finite25.log), [rim25](../partIII/rim25.log) | 577 and 37 trees |

See [the second implementation](README.md) for the generated branch
records and the scope of the checks.
