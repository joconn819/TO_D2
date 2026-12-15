# Large-grid checkpoint and scientific-pair coverage

The supported checkpoint path was checked at 512×256 for single-load 2D
elasticity, MMA, two-field density filtering and RAMP continuation from q=0
to 2.4 over 12 updates. The run uses native matrix-free CGMG, one thread,
on-the-fly filtering, and a 4 GiB address-space cap. Checkpoints are written
every five updates. The first run ends at update 10 and the resumed run
continues to update 20.

| Run | Updates reported | Wall s | Peak RSS MiB | Maximum true residual |
| --- | ---: | ---: | ---: | ---: |
| Checkpoint off | 20 | 62.29 | 242.6 | 4.82e−9 |
| First checkpoint | 10 | 30.12 | 229.0 | 4.82e−9 |
| Resumed | 20 | 35.21 | 237.3 | 4.82e−9 |

The uninterrupted and resumed histories and summaries are byte-identical.
All 21 solver trace rows agree after excluding timing fields. Final volume
is 0.4 and compliance is 3.140147526605377. The 20-update run remains
iteration-capped. The resumed wall time includes only the second segment.

The [archive](../docs/assets/data/c3-checkpoint-20261215/) contains the
[input cases](../cases/c3-checkpoint/), manifests, histories and both checkpoint
files. Run the comparison with

```sh
python3 tools/c3_compare_checkpoint.py \
  docs/assets/data/c3-checkpoint-20261215/off \
  docs/assets/data/c3-checkpoint-20261215/resumed
```

The checkpoint implementation remains restricted to the 2D single-load
MMA/RAMP path without projection or regularization. The routine export test
checks resumed realization separately.

## Scientific option pairs

`tools/c3_manifest_coverage.py` scans scale manifests for the four canonical
large grids on CPU Serial. It counts completed runs with a recorded true
residual at most 1e−8 and final volume at most the target plus 0.001.
It reports representative manifest paths for each observed setting and pair.
The pair inventory covers OC/MMA, mapping and projection schedules, SIMP/RAMP
linear/fixed/continued settings, and four regularization settings. Solver,
filter storage, output and checkpoint values are also listed individually.
These counts describe measured pairs, including short probes, and do not
establish convergence.

The [initial coverage snapshot](../docs/assets/data/c3-checkpoint-20261215/coverage.json)
has 54 of 128 scientific pairs for 2D elasticity and 48 of 128 for each other
grid. `tools/c3_schedule_pairs.py` generates preflighted two-update probes
greedily to cover missing pairs. The generated [schedule](../cases/c3-pairs/schedule.json)
contains 129 cases. Run them sequentially with

```sh
python3 tools/c3_run_schedule.py cases/c3-pairs FRESH \
  --executable build/repo-serial/topd2
python3 tools/c3_manifest_coverage.py FRESH --output FRESH/coverage.json
```

The runner caps each process at 4 GiB and 360 seconds, pins threads to one,
records timeouts and skips previously recorded attempts. Failed or
unqualified probes require diagnosis and a 20-update promotion after repair.
The original 2D heat probe uses CG-Jacobi. Subsequent 2D heat probes use
geometric multigrid.
